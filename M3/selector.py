"""M3 metadata-first candidate discovery, v2 Holo-priority CCD prescreening, and ranking.

Public seams:
- `classify_ccd_component(comp_meta, cfg)`: pure per-CCD classification (EXCLUDED / CANDIDATE_ORGANIC_SMALL_MOLECULE / UNCERTAIN).
- `classify_coverage_tier(mapped_residues, uniprot_seq_length, cfg)`: pure tiered UniProt coverage classification.
- `discover_holo_candidates_for_target(...)`: v2 deep module executing candidate pool verification,
  Top-10 review scoping, batch RCSB GraphQL + REST fallback CCD prescreening, and candidate Holo ranking.
- Legacy v1 entrypoints (`discover_candidate_pool`, `finalize_m3_selection`) preserved for backward compatibility.
"""

from __future__ import annotations

import hashlib
import json
import re
import urllib.error
from pathlib import Path
from typing import Any, Protocol

from common.io_utils import (
    http_get_json,
    http_post_json,
    utc_now,
    write_json,
)
from M4.evidence_collector import (
    CATALYTIC_OR_STRUCTURAL_METALS,
    GLYCAN_LIPID_IDS,
    INORGANIC_PROBE_IONS,
    ORGANIC_COFACTOR_IDS,
    SOLVENT_BUFFER_ADDITIVE_IDS,
)

# Unambiguous buffer/PEG/detergent/lipid substrings safe against IUPAC false positives
# (deliberately excludes bare "urea", "acetate", "phosphate", "sulfate", etc., which occur in
# real diarylurea / ester / phosphonate drugs and are handled by exact CCD ID or exact name).
M3_UNAMBIGUOUS_BUFFER_LIPID_SUBSTRINGS: tuple[str, ...] = (
    "polyethylene glycol",
    "hexaethylene glycol",
    "pentaethylene glycol",
    "tetraethylene glycol",
    "triethylene glycol",
    "diethylene glycol",
    "ethylene glycol",
    "monoolein",
    "maltoside",
    "glucopyranoside",
    "dodecyl sulfate",
    "polysorbate",
    "phosphatidylcholine",
    "phosphatidylethanolamine",
    "cholesteryl",
    "cholesterol",
)

M3_EXACT_EXCLUDED_NAMES: frozenset[str] = frozenset(
    {
        "urea",
        "glycerol",
        "hepes",
        "tris",
        "mes",
        "citrate",
        "citric acid",
        "acetate",
        "acetic acid",
        "formate",
        "formic acid",
        "tartrate",
        "tartaric acid",
        "malonate",
        "malonic acid",
        "sucrose",
        "trehalose",
        "palmitic acid",
        "oleic acid",
        "stearic acid",
        "myristic acid",
        "lauric acid",
        "2-mercaptoethanol",
        "dithiothreitol",
        "dimethyl sulfoxide",
    }
)

_RANGE_RE = re.compile(r"(\d+)\s*-\s*(\d+)")
_FORMULA_TOKEN_RE = re.compile(r"\b([A-Z][a-z]?)(\d*)\b")

# Canonical and common post-translationally modified free amino acids (non-drug when free monomer)
FREE_OR_MODIFIED_AA_IDS: frozenset[str] = frozenset(
    {
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
        "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
        "SEP", "TPO", "PTR", "CSO", "MLY", "M3L", "PCA", "KCX", "CME", "CSD",
        "OCS", "MSE", "HYP", "LLP", "FME", "ACE", "NH2",
    }
)

NUCLEIC_ACID_MONOMER_IDS: frozenset[str] = frozenset(
    {"DA", "DC", "DG", "DT", "DU", "A", "C", "G", "U", "T", "I"}
)

# Common crystallographic buffers / detergents / precipitants complementing M4 sets
EXTRA_M3_EXCLUDED_SOLVENTS_DETERGENTS: frozenset[str] = frozenset(
    {
        "TAM", "2HP", "CHS", "DDM", "HTG", "P33", "MPO", "BES", "TES", "POP",
        "PE8", "P4G", "7PE", "1PG", "C10", "C12", "C15", "HED", "PEO", "PG5",
        "PG6", "XPE", "PE5", "PE3", "PE7", "P3G", "2PE", "1PE", "PG4", "PEG",
        "PGE", "EPE", "MES", "TRS", "CIT", "FLC", "TLA", "TAR", "DTT", "BME",
        "MPD", "MRD", "GOL", "EDO", "DMS", "ACT", "ACY", "FMT", "URE", "IPA",
        "EOH", "MOH", "ACN", "B3P", "C8E", "LDA", "SDS", "BOG", "LMT", "DMU",
    }
)

RCSB_BATCH_GRAPHQL_QUERY = """
query ($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    exptl {
      method
    }
    rcsb_entry_info {
      resolution_combined
      experimental_method
      nonpolymer_entity_count
      solvent_entity_count
    }
    pdbx_database_status {
      pdb_format_compatible
      status_code
    }
    nonpolymer_entities {
      rcsb_nonpolymer_entity_container_identifiers {
        entity_id
        nonpolymer_comp_id
        auth_asym_ids
      }
      nonpolymer_comp {
        chem_comp {
          id
          name
          type
          formula
          formula_weight
        }
        rcsb_chem_comp_info {
          atom_count_heavy
        }
      }
    }
  }
}
""".strip()


class M3DataAdapter(Protocol):
    def fetch_uniprot(self, uniprot_id: str) -> tuple[dict[str, Any], dict[str, Any]]: ...
    def fetch_rcsb_entries_batch(self, pdb_ids: list[str]) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]]]: ...
    def fetch_pdbe_sifts(self, pdb_id: str) -> tuple[dict[str, Any], dict[str, Any]]: ...


def _parse_chain_span(chains_str: str | None) -> int:
    if not chains_str:
        return 0
    best = 0
    for m in _RANGE_RE.finditer(chains_str):
        span = abs(int(m.group(2)) - int(m.group(1))) + 1
        if span > best:
            best = span
    return best


def _parse_res_float(val: Any) -> float | None:
    if val is None:
        return None
    if isinstance(val, (int, float)):
        return float(val) if float(val) > 0 else None
    s = str(val).strip().upper().replace("A", "").replace("Å", "").strip()
    if not s or s == "-":
        return None
    try:
        f = float(s.split()[0])
        return f if f > 0 else None
    except ValueError:
        return None


def _parse_formula_counts(formula: str | None) -> tuple[int | None, int | None]:
    """Parse chemical formula like 'C17 H19 F3 N6 O' -> (heavy_atom_count, carbon_atom_count)."""
    if not formula or not formula.strip():
        return None, None
    heavy = 0
    carbons = 0
    found_any = False
    for elem, cnt_str in _FORMULA_TOKEN_RE.findall(formula):
        found_any = True
        cnt = int(cnt_str) if cnt_str else 1
        if elem in ("H", "D"):
            continue
        heavy += cnt
        if elem == "C":
            carbons += cnt
    if not found_any:
        return None, None
    return heavy, carbons


def classify_coverage_tier(
    *,
    mapped_residues: int,
    uniprot_seq_length: int,
    cfg: dict[str, Any],
) -> dict[str, Any]:
    """Classify target UniProt sequence coverage into frozen HIGH / MEDIUM / LOW / EXCLUDED_FRAGMENT tiers."""
    seq_len = max(int(uniprot_seq_length or 0), 0)
    mapped = max(int(mapped_residues or 0), 0)
    ratio = min(1.0, mapped / seq_len) if seq_len > 0 else 0.0

    high_ratio = float(cfg.get("coverage_high_min_ratio", 0.50))
    high_res = int(cfg.get("coverage_high_min_residues", 200))
    med_ratio = float(cfg.get("coverage_medium_min_ratio", 0.20))
    med_res = int(cfg.get("coverage_medium_min_residues", 80))
    low_res = int(cfg.get("coverage_low_min_residues", 20))
    excl_max_ratio = float(cfg.get("coverage_exclude_max_ratio", 0.15))

    if mapped <= 0:
        return {
            "mapped_residues": mapped,
            "uniprot_seq_length": seq_len,
            "coverage_ratio": round(ratio, 4),
            "coverage_tier": "EXCLUDED_FRAGMENT",
            "coverage_tier_rank": 99,
            "domain_bucket": 99,
            "low_coverage_review_flag": False,
            "tier_reason": "ZERO_MAPPED_TARGET_RESIDUES",
        }
    if ratio >= high_ratio or mapped >= high_res:
        return {
            "mapped_residues": mapped,
            "uniprot_seq_length": seq_len,
            "coverage_ratio": round(ratio, 4),
            "coverage_tier": "HIGH",
            "coverage_tier_rank": 1,
            "domain_bucket": 0,
            "low_coverage_review_flag": False,
            "tier_reason": f"HIGH_COVERAGE(res={mapped},ratio={ratio:.3f})",
        }
    if ratio >= med_ratio or mapped >= med_res:
        return {
            "mapped_residues": mapped,
            "uniprot_seq_length": seq_len,
            "coverage_ratio": round(ratio, 4),
            "coverage_tier": "MEDIUM",
            "coverage_tier_rank": 2,
            "domain_bucket": 0,
            "low_coverage_review_flag": False,
            "tier_reason": f"MEDIUM_COVERAGE(res={mapped},ratio={ratio:.3f})",
        }
    if mapped >= low_res or ratio >= excl_max_ratio:
        return {
            "mapped_residues": mapped,
            "uniprot_seq_length": seq_len,
            "coverage_ratio": round(ratio, 4),
            "coverage_tier": "LOW",
            "coverage_tier_rank": 3,
            "domain_bucket": 1,
            "low_coverage_review_flag": True,
            "tier_reason": f"LOW_COVERAGE_DOMAIN_CHECK(res={mapped},ratio={ratio:.3f})",
        }
    return {
        "mapped_residues": mapped,
        "uniprot_seq_length": seq_len,
        "coverage_ratio": round(ratio, 4),
        "coverage_tier": "EXCLUDED_FRAGMENT",
        "coverage_tier_rank": 99,
        "domain_bucket": 99,
        "low_coverage_review_flag": False,
        "tier_reason": f"EXCLUDED_SHORT_PEPTIDE_FRAGMENT(res={mapped}<{low_res},ratio={ratio:.3f}<{excl_max_ratio})",
    }


def classify_ccd_component(
    comp_meta: dict[str, Any],
    cfg: dict[str, Any],
) -> dict[str, Any]:
    """Classify a single non-polymer CCD component into EXCLUDED, CANDIDATE_ORGANIC_SMALL_MOLECULE, or UNCERTAIN."""
    cid = str(comp_meta.get("ccd_id") or "").strip().upper()
    name = str(comp_meta.get("name") or "").strip()
    ctype = str(comp_meta.get("type") or "").strip()
    formula = str(comp_meta.get("formula") or "").strip()
    fw_raw = comp_meta.get("formula_weight")
    fw = round(float(fw_raw), 2) if fw_raw is not None else None
    rules_ver = str(cfg.get("ccd_rules_version", "ccd_prescreen_v2.0"))
    min_heavy = int(cfg.get("min_candidate_heavy_atoms", 10))
    min_carbon = int(cfg.get("min_candidate_carbon_atoms", 1))
    max_fw = float(cfg.get("max_candidate_formula_weight", 1500.0))

    f_heavy, f_carbon = _parse_formula_counts(formula)
    raw_heavy = comp_meta.get("heavy_atom_count")
    heavy = int(raw_heavy) if raw_heavy is not None else f_heavy
    carbons = f_carbon

    base = {
        "ccd_id": cid,
        "name": name,
        "type": ctype,
        "formula": formula,
        "formula_weight": fw,
        "heavy_atom_count": heavy,
        "carbon_atom_count": carbons,
        "auth_asym_ids": list(comp_meta.get("auth_asym_ids") or []),
        "rules_version": rules_ver,
    }

    if comp_meta.get("query_failed"):
        err = str(comp_meta.get("query_error") or "UNKNOWN_ERROR")
        return {
            **base,
            "category": "UNCERTAIN",
            "rule_reason": f"UNCERTAIN_CCD_QUERY_FAILED:{err[:120]}",
        }

    # 1. Explicit authoritative exclusion sets (checked by CCD ID)
    if cid in ORGANIC_COFACTOR_IDS:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_ORGANIC_COFACTOR"}
    if cid in CATALYTIC_OR_STRUCTURAL_METALS:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_CATALYTIC_OR_STRUCTURAL_METAL"}
    if cid in INORGANIC_PROBE_IONS:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_INORGANIC_PROBE_ION"}
    if cid in SOLVENT_BUFFER_ADDITIVE_IDS or cid in EXTRA_M3_EXCLUDED_SOLVENTS_DETERGENTS:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_SOLVENT_BUFFER_ADDITIVE"}
    if cid in GLYCAN_LIPID_IDS:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_GLYCAN_OR_LIPID"}
    if cid in FREE_OR_MODIFIED_AA_IDS:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_FREE_OR_MODIFIED_AMINO_ACID"}
    if cid in NUCLEIC_ACID_MONOMER_IDS:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_NUCLEIC_ACID_MONOMER"}

    # 2. Missing metadata MUST stay UNCERTAIN (never silently dropped or accepted as drug)
    if not name and heavy is None and not formula:
        return {**base, "category": "UNCERTAIN", "rule_reason": "UNCERTAIN_MISSING_CCD_METADATA"}

    # 3. Name and CCD type exclusions (unambiguous PEG/detergent/lipid substrings + exact buffer names)
    low_name = name.lower()
    low_type = ctype.lower()
    if low_name in M3_EXACT_EXCLUDED_NAMES:
        return {
            **base,
            "category": "EXCLUDED",
            "rule_reason": f"EXCLUDED_BUFFER_SOLVENT_EXACT_NAME:{low_name}",
        }
    for kw in M3_UNAMBIGUOUS_BUFFER_LIPID_SUBSTRINGS:
        if kw in low_name:
            return {
                **base,
                "category": "EXCLUDED",
                "rule_reason": f"EXCLUDED_BUFFER_LIPID_NAME_KEYWORD:{kw}",
            }
    if "saccharide" in low_type:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_CCD_TYPE_SACCHARIDE"}
    if "dna" in low_type or "rna" in low_type:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_CCD_TYPE_NUCLEIC_ACID"}

    # 4. Quantitative organic small-molecule checks
    if heavy is None or carbons is None:
        return {
            **base,
            "category": "UNCERTAIN",
            "rule_reason": "UNCERTAIN_MISSING_FORMULA_OR_ATOM_COUNT",
        }
    if carbons < min_carbon:
        return {**base, "category": "EXCLUDED", "rule_reason": "EXCLUDED_NO_CARBON_SKELETON"}
    if heavy < min_heavy:
        return {
            **base,
            "category": "EXCLUDED",
            "rule_reason": f"EXCLUDED_SMALL_ADDITIVE_HEAVY_LT_{min_heavy}",
        }
    if "peptide" in low_type:
        return {
            **base,
            "category": "UNCERTAIN",
            "rule_reason": "UNCERTAIN_PEPTIDE_LINKING_COMPONENT",
        }
    if fw is not None and fw > max_fw:
        return {
            **base,
            "category": "UNCERTAIN",
            "rule_reason": f"UNCERTAIN_HIGH_FORMULA_WEIGHT_GT_{max_fw:g}",
        }
    if not name:
        return {**base, "category": "UNCERTAIN", "rule_reason": "UNCERTAIN_MISSING_CCD_NAME"}

    return {
        **base,
        "category": "CANDIDATE_ORGANIC_SMALL_MOLECULE",
        "rule_reason": "CANDIDATE_ORGANIC_SMALL_MOLECULE",
    }


def _extract_nonpolymer_ccds_from_rcsb_entry(rcsb_entry: dict[str, Any]) -> list[dict[str, Any]]:
    """Normalize RCSB GraphQL or REST-assembled entry dict into per-CCD metadata dicts."""
    out: list[dict[str, Any]] = []
    seen_ids: set[str] = set()
    for npe in rcsb_entry.get("nonpolymer_entities") or []:
        if not isinstance(npe, dict):
            continue
        ids_obj = npe.get("rcsb_nonpolymer_entity_container_identifiers") or {}
        comp_wrap = npe.get("nonpolymer_comp") or {}
        cc = comp_wrap.get("chem_comp") or {}
        cc_info = comp_wrap.get("rcsb_chem_comp_info") or {}
        cid = str(cc.get("id") or ids_obj.get("nonpolymer_comp_id") or "").strip().upper()
        if not cid or cid in seen_ids:
            continue
        seen_ids.add(cid)
        out.append(
            {
                "ccd_id": cid,
                "name": cc.get("name"),
                "type": cc.get("type"),
                "formula": cc.get("formula"),
                "formula_weight": cc.get("formula_weight"),
                "heavy_atom_count": cc_info.get("atom_count_heavy"),
                "auth_asym_ids": list(ids_obj.get("auth_asym_ids") or []),
                "query_failed": bool(npe.get("query_failed", False)),
                "query_error": npe.get("query_error"),
            }
        )
    return out


class LiveM3DataAdapter:
    """Cached live adapter for UniProt REST, RCSB GraphQL (+ single REST fallback), and PDBe SIFTS."""

    def __init__(
        self,
        *,
        cache_dir: Path,
        m3_cfg: dict[str, Any],
        readonly_fallback_cache_dir: Path | None = None,
    ) -> None:
        self.cache_dir = cache_dir
        self.m3_cfg = m3_cfg
        self.readonly_fb = readonly_fallback_cache_dir
        self.graphql_url = str(m3_cfg.get("rcsb_graphql_url", "https://data.rcsb.org/graphql"))
        self.batch_size = max(1, int(m3_cfg.get("rcsb_graphql_batch_size", 50)))
        self.retries = max(1, int(m3_cfg.get("api_retries", 3)))
        self.timeout = max(5, int(m3_cfg.get("api_timeout_seconds", 30)))

    def _fb_list(self, subdir: str) -> list[Path] | None:
        if self.readonly_fb is None:
            return None
        cand = self.readonly_fb / subdir
        return [cand] if cand.is_dir() else None

    def fetch_uniprot(self, uniprot_id: str) -> tuple[dict[str, Any], dict[str, Any]]:
        uid = uniprot_id.strip().upper()
        ts = utc_now()
        data, from_cache = http_get_json(
            f"https://rest.uniprot.org/uniprotkb/{uid}.json",
            cache_dir=self.cache_dir / "uniprot",
            cache_key=f"{uid}.json",
            readonly_fallback_cache_dirs=self._fb_list("uniprot"),
            timeout=self.timeout,
            retries=self.retries,
        )
        return data, {
            "source": "uniprot_cache" if from_cache else "uniprot_rest_v2",
            "queried_at": ts,
            "from_cache": from_cache,
            "retries": 0,
        }

    def fetch_pdbe_sifts(self, pdb_id: str) -> tuple[dict[str, Any], dict[str, Any]]:
        pid = pdb_id.strip().upper()
        ts = utc_now()
        data, from_cache = http_get_json(
            f"https://www.ebi.ac.uk/pdbe/api/v2/mappings/uniprot/{pid.lower()}",
            cache_dir=self.cache_dir / "pdbe",
            cache_key=f"{pid}.json",
            readonly_fallback_cache_dirs=self._fb_list("pdbe"),
            timeout=self.timeout,
            retries=self.retries,
        )
        return data, {
            "source": "pdbe_sifts_cache" if from_cache else "pdbe_sifts_v2",
            "queried_at": ts,
            "from_cache": from_cache,
            "retries": 0,
        }

    def _fallback_fetch_single_rcsb(self, pdb_id: str) -> tuple[dict[str, Any] | None, list[dict[str, Any]]]:
        """Single-entry RCSB REST fallback when GraphQL batch fails or omits an entry."""
        pid = pdb_id.strip().upper()
        errs: list[dict[str, Any]] = []
        try:
            entry, _ = http_get_json(
                f"https://data.rcsb.org/rest/v1/core/entry/{pid}",
                cache_dir=self.cache_dir / "rcsb",
                cache_key=f"{pid}.json",
                readonly_fallback_cache_dirs=self._fb_list("rcsb"),
                timeout=self.timeout,
                retries=self.retries,
            )
        except Exception as exc:
            errs.append(
                {
                    "pdb_id": pid,
                    "endpoint": f"https://data.rcsb.org/rest/v1/core/entry/{pid}",
                    "error": f"{type(exc).__name__}: {exc}",
                    "retries": self.retries,
                    "timestamp": utc_now(),
                }
            )
            return None, errs

        np_ids = (
            (entry.get("rcsb_entry_container_identifiers") or {}).get("non_polymer_entity_ids") or []
        )
        nonpolymer_entities: list[dict[str, Any]] = []
        for eid in np_ids:
            try:
                npe, _ = http_get_json(
                    f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{eid}",
                    cache_dir=self.cache_dir / "rcsb_nonpolymer",
                    cache_key=f"{pid}_{eid}.json",
                    timeout=self.timeout,
                    retries=self.retries,
                )
                npe_ids = npe.get("rcsb_nonpolymer_entity_container_identifiers") or {}
                cid = str(npe_ids.get("nonpolymer_comp_id") or "").strip().upper()
                if not cid:
                    continue
                try:
                    ccd_doc, _ = http_get_json(
                        f"https://data.rcsb.org/rest/v1/core/chemcomp/{cid}",
                        cache_dir=self.cache_dir / "ccd",
                        cache_key=f"{cid}.json",
                        readonly_fallback_cache_dirs=self._fb_list("ccd"),
                        timeout=self.timeout,
                        retries=self.retries,
                    )
                    nonpolymer_entities.append(
                        {
                            "rcsb_nonpolymer_entity_container_identifiers": npe_ids,
                            "nonpolymer_comp": {
                                "chem_comp": ccd_doc.get("chem_comp") or {"id": cid},
                                "rcsb_chem_comp_info": ccd_doc.get("rcsb_chem_comp_info") or {},
                            },
                        }
                    )
                except Exception as ccd_exc:
                    errs.append(
                        {
                            "pdb_id": pid,
                            "ccd_id": cid,
                            "endpoint": f"https://data.rcsb.org/rest/v1/core/chemcomp/{cid}",
                            "error": f"{type(ccd_exc).__name__}: {ccd_exc}",
                            "retries": self.retries,
                            "timestamp": utc_now(),
                        }
                    )
                    nonpolymer_entities.append(
                        {
                            "rcsb_nonpolymer_entity_container_identifiers": npe_ids,
                            "nonpolymer_comp": {"chem_comp": {"id": cid}},
                            "query_failed": True,
                            "query_error": f"{type(ccd_exc).__name__}: {ccd_exc}",
                        }
                    )
            except Exception as npe_exc:
                errs.append(
                    {
                        "pdb_id": pid,
                        "entity_id": str(eid),
                        "endpoint": f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{eid}",
                        "error": f"{type(npe_exc).__name__}: {npe_exc}",
                        "retries": self.retries,
                        "timestamp": utc_now(),
                    }
                )
                nonpolymer_entities.append(
                    {
                        "rcsb_nonpolymer_entity_container_identifiers": {"entity_id": str(eid), "nonpolymer_comp_id": f"ENTITY_{eid}"},
                        "nonpolymer_comp": {"chem_comp": {"id": f"ENTITY_{eid}"}},
                        "query_failed": True,
                        "query_error": f"{type(npe_exc).__name__}: {npe_exc}",
                    }
                )

        assembled = {
            "rcsb_id": pid,
            "exptl": entry.get("exptl") or [],
            "rcsb_entry_info": entry.get("rcsb_entry_info") or {},
            "pdbx_database_status": entry.get("pdbx_database_status") or {},
            "nonpolymer_entities": nonpolymer_entities,
            "_data_source": "rcsb_rest_single_fallback",
            "_queried_at": utc_now(),
        }
        return assembled, errs

    def fetch_rcsb_entries_batch(
        self, pdb_ids: list[str]
    ) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]]]:
        """Batch-fetch RCSB entry + non-polymer CCD metadata via GraphQL with per-entry REST fallback."""
        ordered_unique = list(dict.fromkeys(pid.strip().upper() for pid in pdb_ids if pid.strip()))
        results: dict[str, dict[str, Any]] = {}
        api_errors: list[dict[str, Any]] = []

        # 1. Check per-PDB normalized GraphQL cache first
        gql_cache_dir = self.cache_dir / "rcsb_graphql_entries"
        gql_cache_dir.mkdir(parents=True, exist_ok=True)
        to_query: list[str] = []
        for pid in ordered_unique:
            cached_file = gql_cache_dir / f"{pid}.json"
            if cached_file.is_file() and cached_file.stat().st_size > 0:
                try:
                    results[pid] = json.loads(cached_file.read_text(encoding="utf-8"))
                    continue
                except Exception:
                    pass
            to_query.append(pid)

        # 2. Query missing entries in batches via RCSB GraphQL
        for i in range(0, len(to_query), self.batch_size):
            chunk = to_query[i : i + self.batch_size]
            payload = {"query": RCSB_BATCH_GRAPHQL_QUERY, "variables": {"ids": chunk}}
            batch_key = "batch_" + hashlib.sha256(",".join(sorted(chunk)).encode("utf-8")).hexdigest()[:16] + ".json"
            missing_in_chunk: list[str] = []
            try:
                resp, from_cache, attempts = http_post_json(
                    self.graphql_url,
                    payload,
                    cache_dir=self.cache_dir / "rcsb_graphql_batches",
                    cache_key=batch_key,
                    timeout=self.timeout,
                    retries=self.retries,
                )
                ts = utc_now()
                if resp.get("errors"):
                    api_errors.append(
                        {
                            "pdb_id": ",".join(chunk),
                            "endpoint": self.graphql_url,
                            "error": f"GRAPHQL_ERRORS: {str(resp['errors'])[:300]}",
                            "retries": max(0, attempts - 1),
                            "timestamp": ts,
                        }
                    )
                returned_entries = (resp.get("data") or {}).get("entries") or []
                returned_by_id: dict[str, dict[str, Any]] = {}
                for ent in returned_entries:
                    if isinstance(ent, dict) and ent.get("rcsb_id"):
                        pid = str(ent["rcsb_id"]).strip().upper()
                        ent_rec = {
                            **ent,
                            "_data_source": "rcsb_graphql_cache" if from_cache else "rcsb_graphql_v2",
                            "_queried_at": ts,
                            "_attempts": attempts,
                        }
                        returned_by_id[pid] = ent_rec
                        write_json(gql_cache_dir / f"{pid}.json", ent_rec)
                        results[pid] = ent_rec
                missing_in_chunk = [pid for pid in chunk if pid not in returned_by_id]
            except Exception as exc:
                api_errors.append(
                    {
                        "pdb_id": ",".join(chunk),
                        "endpoint": self.graphql_url,
                        "error": f"{type(exc).__name__}: {exc}",
                        "retries": self.retries,
                        "timestamp": utc_now(),
                    }
                )
                missing_in_chunk = list(chunk)

            # 3. Single-entry REST fallback for any missing / failed entries in this chunk
            for pid in missing_in_chunk:
                fb_entry, fb_errs = self._fallback_fetch_single_rcsb(pid)
                api_errors.extend(fb_errs)
                if fb_entry is not None:
                    write_json(gql_cache_dir / f"{pid}.json", fb_entry)
                    results[pid] = fb_entry

        return results, api_errors


def _sifts_max_mapped_residues(
    sifts_doc: dict[str, Any],
    pdb_id: str,
    uniprot_id: str,
) -> tuple[int, list[dict[str, Any]]]:
    """Compute per-chain merged UniProt residue coverage and SIFTS chain mapping list."""
    entry_obj = sifts_doc.get(pdb_id.lower()) or sifts_doc.get(pdb_id.upper()) or {}
    uni_map = (entry_obj.get("UniProt") or {}).get(uniprot_id.upper())
    if not uni_map:
        return 0, []

    intervals_by_chain: dict[str, list[tuple[int, int]]] = {}
    sifts_chains: list[dict[str, Any]] = []
    for m in uni_map.get("mappings") or []:
        u_start = int(m.get("unp_start") or 0)
        u_end = int(m.get("unp_end") or 0)
        lo, hi = (min(u_start, u_end), max(u_start, u_end)) if (u_start and u_end) else (0, 0)
        span = (hi - lo + 1) if (lo and hi) else 0
        auth_ch = str(m.get("chain_id") or m.get("struct_asym_id") or "")
        if span > 0 and auth_ch:
            intervals_by_chain.setdefault(auth_ch, []).append((lo, hi))
        sifts_chains.append(
            {
                "entity_id": str(m.get("entity_id", "")),
                "label_asym_id": m.get("struct_asym_id"),
                "auth_asym_id": m.get("chain_id"),
                "unp_start": u_start,
                "unp_end": u_end,
                "span": span,
            }
        )

    best_merged = 0
    for ivs in intervals_by_chain.values():
        ivs.sort()
        merged: list[list[int]] = []
        for lo, hi in ivs:
            if not merged or lo > merged[-1][1] + 1:
                merged.append([lo, hi])
            else:
                merged[-1][1] = max(merged[-1][1], hi)
        total = sum(hi - lo + 1 for lo, hi in merged)
        best_merged = max(best_merged, total)
    return best_merged, sifts_chains


def discover_holo_candidates_for_target(
    *,
    target_label: str,
    uniprot_id: str | None,
    explicit_pdb_ids: list[str],
    stage_dir: Path,
    cache_dir: Path,
    config: dict[str, Any],
    readonly_fallback_cache_dir: Path | None = None,
    data_adapter: M3DataAdapter | None = None,
) -> dict[str, Any]:
    """M3 v2 deep module: build eligible PDB pool, batch CCD-prescreen Top-10, and rank candidate Holos.

    Never uses a <=3.0 A hard resolution cutoff and never backfills candidate_holo_queue with Apo entries.
    """
    stage_dir.mkdir(parents=True, exist_ok=True)
    m3_cfg = dict(config.get("m3_v2") or {})
    top_k = int(m3_cfg.get("review_scope_top_k", 10))
    include_no_res = bool(m3_cfg.get("include_structures_without_resolution", True))
    adapter = data_adapter or LiveM3DataAdapter(
        cache_dir=cache_dir,
        m3_cfg=m3_cfg,
        readonly_fallback_cache_dir=readonly_fallback_cache_dir,
    )

    api_errors: list[dict[str, Any]] = []
    technical_failures: list[dict[str, Any]] = []
    uniprot_summary: dict[str, Any] = {}
    seq_len = 0
    raw_entries: list[dict[str, Any]] = []
    excluded: list[dict[str, Any]] = []

    # 1. Discover ALL raw PDB cross-references from UniProt (ZERO pre-SIFTS span/resolution drops!)
    if uniprot_id:
        try:
            uni_data, uni_meta = adapter.fetch_uniprot(uniprot_id)
        except Exception as exc:
            err_rec = {
                "target_label": target_label,
                "uniprot_id": uniprot_id,
                "pdb_id": "",
                "endpoint": f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json",
                "error": f"{type(exc).__name__}: {exc}",
                "timestamp": utc_now(),
            }
            api_errors.append(err_rec)
            technical_failures.append(
                {
                    "pdb_id": "",
                    "stage": "UNIPROT_FETCH",
                    "reason": f"UNIPROT_API_ERROR:{type(exc).__name__}",
                    "rcsb_resolution_sort_key": None,
                    "could_affect_top10": True,
                }
            )
            fail_doc = {
                "stage": "M3_V2_HOLO_DISCOVERY",
                "strategy_version": str(m3_cfg.get("strategy_version", "m3_holo_priority_v2.0")),
                "discovered_at": utc_now(),
                "target_label": target_label,
                "uniprot_id": uniprot_id,
                "uniprot": {"uniprot_id": uniprot_id},
                "status": "FAILED_UNIPROT_API",
                "top10_provably_complete": False,
                "metadata_completeness_status": "INCOMPLETE_METADATA",
                "eligible_count": 0,
                "top10_count": 0,
                "eligible_below_top10": True,
                "top10_review_scope": [],
                "eligible_pool": [],
                "candidate_holo_count": 0,
                "candidate_holo_queue": [],
                "candidate_holo_pdb_ids": [],
                "top10_pdb_ids": [],
                "excluded": [],
                "technical_failures": technical_failures,
                "blocking_technical_failures": technical_failures,
                "api_errors": api_errors,
                "completeness_counts": {
                    "raw_discovered_count": 0,
                    "rcsb_verified_count": 0,
                    "rcsb_excluded_count": 0,
                    "sifts_verified_count": 0,
                    "sifts_excluded_count": 0,
                    "unverified_provably_worse_count": 0,
                    "technical_failure_count": 1,
                    "blocking_technical_failure_count": 1,
                    "eligible_verified_count": 0,
                    "top10_count": 0,
                    "mapping_conflict_count": 0,
                },
            }
            write_json(stage_dir / "candidate_pool_v2.json", fail_doc)
            return fail_doc

        seq_len = int((uni_data.get("sequence") or {}).get("length") or 0)
        uniprot_summary = {
            "uniprot_id": uniprot_id,
            "entry_name": uni_data.get("uniProtkbId"),
            "sequence_length": seq_len,
            "query_meta": uni_meta,
        }
        explicit_set = {p.upper() for p in explicit_pdb_ids}
        seen_raw: set[str] = set()
        for xref in uni_data.get("uniProtKBCrossReferences") or []:
            if xref.get("database") != "PDB":
                continue
            pid = str(xref.get("id") or "").strip().upper()
            if len(pid) != 4 or pid in seen_raw:
                continue
            if explicit_set and pid not in explicit_set:
                continue
            seen_raw.add(pid)
            props = {
                p.get("key"): p.get("value")
                for p in (xref.get("properties") or [])
                if isinstance(p, dict)
            }
            raw_entries.append(
                {
                    "pdb_id": pid,
                    "method": str(props.get("Method") or "").strip(),
                    "uniprot_resolution": _parse_res_float(props.get("Resolution")),
                    "uniprot_chains": props.get("Chains"),
                    "uniprot_mapped_span": _parse_chain_span(props.get("Chains")),
                }
            )
    else:
        for pid in dict.fromkeys(p.strip().upper() for p in explicit_pdb_ids if p.strip()):
            raw_entries.append(
                {
                    "pdb_id": pid,
                    "method": "EXPLICIT",
                    "uniprot_resolution": None,
                    "uniprot_chains": None,
                    "uniprot_mapped_span": 0,
                }
            )

    raw_discovered_count = len(raw_entries)

    # 2. Batch-verify 100% of raw_entries via RCSB GraphQL (+ single REST fallback) for authoritative resolution & PDB compatibility
    all_pids = [e["pdb_id"] for e in raw_entries]
    rcsb_map, batch_errs = adapter.fetch_rcsb_entries_batch(all_pids) if all_pids else ({}, [])
    for err in batch_errs:
        api_errors.append({"target_label": target_label, "uniprot_id": uniprot_id, **err})

    rcsb_valid_entries: list[dict[str, Any]] = []
    rcsb_verified_count = 0
    rcsb_excluded_count = 0
    for item in raw_entries:
        pid = item["pdb_id"]
        rcsb = rcsb_map.get(pid)
        if rcsb is None:
            technical_failures.append(
                {
                    "pdb_id": pid,
                    "stage": "RCSB_VERIFICATION",
                    "reason": "RCSB_ENTRY_FETCH_FAILED_OR_MISSING",
                    "uniprot_resolution": item["uniprot_resolution"],
                    "uniprot_mapped_span": item["uniprot_mapped_span"],
                    "rcsb_resolution_sort_key": None,
                }
            )
            continue
        rcsb_verified_count += 1

        status_obj = rcsb.get("pdbx_database_status") or {}
        compat = str(status_obj.get("pdb_format_compatible") or "Y").upper()
        status_code = str(status_obj.get("status_code") or "REL").upper()
        if status_code not in ("REL", ""):
            rcsb_excluded_count += 1
            excluded.append(
                {
                    "pdb_id": pid,
                    "stage": "RCSB_STATUS",
                    "reason": f"NON_RELEASED_ENTRY_STATUS:{status_code}",
                    "uniprot_resolution": item["uniprot_resolution"],
                    "mapping_conflict": False,
                }
            )
            continue
        if compat == "N":
            rcsb_excluded_count += 1
            excluded.append(
                {
                    "pdb_id": pid,
                    "stage": "RCSB_PDB_COMPATIBILITY",
                    "reason": "MMCIF_ONLY_NOT_PDB_COMPATIBLE",
                    "uniprot_resolution": item["uniprot_resolution"],
                    "uniprot_mapped_span": item["uniprot_mapped_span"],
                    "mapping_conflict": False,
                }
            )
            continue

        res_list = (rcsb.get("rcsb_entry_info") or {}).get("resolution_combined") or []
        rcsb_res = _parse_res_float(res_list[0] if res_list else None)
        if rcsb_res is None and not include_no_res:
            rcsb_excluded_count += 1
            excluded.append(
                {
                    "pdb_id": pid,
                    "stage": "RCSB_RESOLUTION",
                    "reason": "MISSING_RCSB_RESOLUTION",
                    "mapping_conflict": False,
                }
            )
            continue

        exptl_list = rcsb.get("exptl") or [{}]
        exptl_method = str(
            (exptl_list[0] if isinstance(exptl_list[0], dict) else {}).get("method")
            or (rcsb.get("rcsb_entry_info") or {}).get("experimental_method")
            or item["method"]
        )
        rcsb_valid_entries.append(
            {
                **item,
                "rcsb": rcsb,
                "experimental_method": exptl_method,
                "rcsb_resolution": rcsb_res,
                "resolution_sort_key": rcsb_res if rcsb_res is not None else 999.0,
            }
        )

    # Sort ALL RCSB-valid entries strictly ascending by authoritative (rcsb_resolution_sort_key, pdb_id)
    rcsb_valid_entries.sort(key=lambda e: (e["resolution_sort_key"], e["pdb_id"]))

    # 3. Scan strictly in ascending (rcsb_resolution_sort_key, pdb_id) order verifying PDBe SIFTS.
    # Mathematical Early-Stop Theorem:
    # Once `top_k` entries with `domain_bucket == 0` (HIGH/MEDIUM) are verified, every remaining uninspected
    # entry has `(rcsb_resolution_sort_key, pdb_id) > (10th.res, 10th.pdb_id)`, so even in the best possible
    # case (`domain_bucket == 0`), it is provably worse than all top_k verified entries.
    bucket0_eligible: list[dict[str, Any]] = []
    bucket1_eligible: list[dict[str, Any]] = []
    sifts_verified_count = 0
    sifts_excluded_count = 0
    mapping_conflict_count = 0
    early_stop_applied = False
    early_stop_proof_bound: list[Any] | None = None
    unverified_provably_worse: list[dict[str, Any]] = []

    for idx, item in enumerate(rcsb_valid_entries):
        if len(bucket0_eligible) >= top_k:
            tenth = bucket0_eligible[top_k - 1]
            early_stop_applied = True
            early_stop_proof_bound = [tenth["resolution_sort_key"], tenth["pdb_id"]]
            unverified_provably_worse = [
                {
                    "pdb_id": rem["pdb_id"],
                    "rcsb_resolution": rem["rcsb_resolution"],
                    "resolution_sort_key": rem["resolution_sort_key"],
                    "uniprot_mapped_span": rem["uniprot_mapped_span"],
                    "reason": f"PROVABLY_WORSE_THAN_TOP{top_k}_BOUND({tenth['resolution_sort_key']},{tenth['pdb_id']})",
                }
                for rem in rcsb_valid_entries[idx:]
            ]
            break

        pid = item["pdb_id"]
        rcsb = item["rcsb"]
        rcsb_res = item["rcsb_resolution"]
        exptl_method = item["experimental_method"]

        sifts_chains: list[dict[str, Any]] = []
        sifts_status = "NOT_APPLICABLE"
        sifts_meta: dict[str, Any] = {}
        effective_mapped_res = int(item["uniprot_mapped_span"])
        mapping_conflict = False

        if uniprot_id:
            try:
                sifts_doc, sifts_meta = adapter.fetch_pdbe_sifts(pid)
                sifts_verified_count += 1
                sifts_mapped, sifts_chains = _sifts_max_mapped_residues(sifts_doc, pid, uniprot_id)
                if not sifts_chains:
                    mapping_conflict = int(item["uniprot_mapped_span"]) >= 20
                    if mapping_conflict:
                        mapping_conflict_count += 1
                    sifts_excluded_count += 1
                    excluded.append(
                        {
                            "pdb_id": pid,
                            "stage": "PDBE_SIFTS",
                            "reason": "NO_PDBE_SIFTS_TARGET_MAPPING",
                            "resolution_angstrom": rcsb_res,
                            "experimental_method": exptl_method,
                            "uniprot_mapped_span": item["uniprot_mapped_span"],
                            "mapping_conflict": mapping_conflict,
                        }
                    )
                    continue
                sifts_status = "VERIFIED"
                # Flag large conflict between preliminary UniProt span and verified SIFTS span
                if item["uniprot_mapped_span"] > 0 and (
                    (item["uniprot_mapped_span"] >= 80 and sifts_mapped < 20)
                    or abs(sifts_mapped - item["uniprot_mapped_span"]) >= 150
                ):
                    mapping_conflict = True
                    mapping_conflict_count += 1
                effective_mapped_res = sifts_mapped
            except urllib.error.HTTPError as exc:
                if exc.code == 404:
                    sifts_verified_count += 1
                    mapping_conflict = int(item["uniprot_mapped_span"]) >= 20
                    if mapping_conflict:
                        mapping_conflict_count += 1
                    sifts_excluded_count += 1
                    excluded.append(
                        {
                            "pdb_id": pid,
                            "stage": "PDBE_SIFTS",
                            "reason": "NO_PDBE_SIFTS_ENTRY_404",
                            "resolution_angstrom": rcsb_res,
                            "experimental_method": exptl_method,
                            "uniprot_mapped_span": item["uniprot_mapped_span"],
                            "mapping_conflict": mapping_conflict,
                        }
                    )
                    continue
                api_errors.append(
                    {
                        "target_label": target_label,
                        "uniprot_id": uniprot_id,
                        "pdb_id": pid,
                        "endpoint": f"https://www.ebi.ac.uk/pdbe/api/v2/mappings/uniprot/{pid.lower()}",
                        "error": f"HTTPError {exc.code}: {exc}",
                        "timestamp": utc_now(),
                    }
                )
                technical_failures.append(
                    {
                        "pdb_id": pid,
                        "stage": "PDBE_SIFTS",
                        "reason": f"TECHNICAL_SIFTS_API_ERROR:HTTP_{exc.code}",
                        "rcsb_resolution_sort_key": item["resolution_sort_key"],
                        "resolution_angstrom": rcsb_res,
                    }
                )
                continue
            except Exception as exc:
                api_errors.append(
                    {
                        "target_label": target_label,
                        "uniprot_id": uniprot_id,
                        "pdb_id": pid,
                        "endpoint": f"https://www.ebi.ac.uk/pdbe/api/v2/mappings/uniprot/{pid.lower()}",
                        "error": f"{type(exc).__name__}: {exc}",
                        "timestamp": utc_now(),
                    }
                )
                technical_failures.append(
                    {
                        "pdb_id": pid,
                        "stage": "PDBE_SIFTS",
                        "reason": f"TECHNICAL_SIFTS_API_ERROR:{type(exc).__name__}",
                        "rcsb_resolution_sort_key": item["resolution_sort_key"],
                        "resolution_angstrom": rcsb_res,
                    }
                )
                continue

        cov_info = (
            classify_coverage_tier(
                mapped_residues=effective_mapped_res,
                uniprot_seq_length=seq_len,
                cfg=m3_cfg,
            )
            if uniprot_id
            else {
                "mapped_residues": 0,
                "uniprot_seq_length": 0,
                "coverage_ratio": 0.0,
                "coverage_tier": "MEDIUM",
                "coverage_tier_rank": 2,
                "domain_bucket": 0,
                "low_coverage_review_flag": False,
                "tier_reason": "EXPLICIT_PDB_INPUT",
            }
        )
        if cov_info["coverage_tier"] == "EXCLUDED_FRAGMENT":
            sifts_excluded_count += 1
            excluded.append(
                {
                    "pdb_id": pid,
                    "stage": "SIFTS_COVERAGE_FILTER",
                    "reason": cov_info["tier_reason"],
                    "resolution_angstrom": rcsb_res,
                    "mapped_residues": effective_mapped_res,
                    "uniprot_mapped_span": item["uniprot_mapped_span"],
                    "coverage_ratio": cov_info["coverage_ratio"],
                    "mapping_conflict": mapping_conflict,
                }
            )
            continue

        entry_rec = {
            "target_label": target_label,
            "uniprot_id": uniprot_id,
            "pdb_id": pid,
            "experimental_method": exptl_method,
            "resolution_angstrom": rcsb_res,
            "resolution_sort_key": item["resolution_sort_key"],
            "uniprot_prelim_resolution": item["uniprot_resolution"],
            "uniprot_prelim_span": item["uniprot_mapped_span"],
            "sifts_verification_status": sifts_status,
            "sifts_chains": sifts_chains,
            "mapping_conflict": mapping_conflict,
            "target_chain_ids": sorted(
                {str(c["auth_asym_id"]) for c in sifts_chains if c.get("auth_asym_id")}
            ),
            "mapped_residues": cov_info["mapped_residues"],
            "uniprot_seq_length": cov_info["uniprot_seq_length"],
            "coverage_ratio": cov_info["coverage_ratio"],
            "coverage_tier": cov_info["coverage_tier"],
            "coverage_tier_rank": cov_info["coverage_tier_rank"],
            "domain_bucket": cov_info["domain_bucket"],
            "low_coverage_review_flag": cov_info["low_coverage_review_flag"],
            "coverage_tier_reason": cov_info["tier_reason"],
            "ccd_query_status": "NOT_IN_TOP10",
            "nonpolymer_ccd_count": 0,
            "ccd_classifications": [],
            "candidate_organic_ccd_ids": [],
            "uncertain_ccd_ids": [],
            "excluded_ccd_ids": [],
            "prescreen_confidence": "NOT_EVALUATED_OUTSIDE_TOP10",
            "ligand_prescreen_rank": 99,
            "enters_candidate_holo_queue": False,
            "_rcsb_raw": rcsb,
            "data_sources": {
                "rcsb": rcsb.get("_data_source", "rcsb_adapter"),
                "rcsb_queried_at": rcsb.get("_queried_at"),
                "sifts": sifts_meta.get("source"),
                "sifts_queried_at": sifts_meta.get("queried_at"),
            },
        }
        if cov_info["domain_bucket"] == 0:
            bucket0_eligible.append(entry_rec)
        else:
            bucket1_eligible.append(entry_rec)

    # 4. Assemble final verified eligible list and lock Top-10 review scope (R4.4: CCD prescreen strictly on final Top-10!)
    verified_eligible = sorted(
        bucket0_eligible + bucket1_eligible,
        key=lambda e: (e["domain_bucket"], e["resolution_sort_key"], e["pdb_id"]),
    )
    for idx, entry in enumerate(verified_eligible, start=1):
        entry["eligible_rank"] = idx
        entry["in_top10_review_scope"] = idx <= top_k
        entry["top10_rank"] = idx if idx <= top_k else None
        rcsb = entry.pop("_rcsb_raw")
        if entry["in_top10_review_scope"]:
            raw_ccds = _extract_nonpolymer_ccds_from_rcsb_entry(rcsb)
            ccd_classes = [classify_ccd_component(c, m3_cfg) for c in raw_ccds]
            cand_organics = [c for c in ccd_classes if c["category"] == "CANDIDATE_ORGANIC_SMALL_MOLECULE"]
            uncertains = [c for c in ccd_classes if c["category"] == "UNCERTAIN"]
            excl_ccds = [c for c in ccd_classes if c["category"] == "EXCLUDED"]
            has_query_fail = any("QUERY_FAILED" in c["rule_reason"] for c in uncertains)
            if cand_organics:
                prescreen_conf, prescreen_rank, enters_holo = "HIGH_CONFIDENCE_ORGANIC", 1, True
            elif uncertains:
                prescreen_conf, prescreen_rank, enters_holo = "UNCERTAIN_COMPONENT", 2, True
            else:
                prescreen_conf, prescreen_rank, enters_holo = "NO_CANDIDATE_LIGAND", 99, False
            entry.update(
                {
                    "ccd_query_status": "PARTIAL_API_ERROR" if has_query_fail else "OK",
                    "nonpolymer_ccd_count": len(ccd_classes),
                    "ccd_classifications": ccd_classes,
                    "candidate_organic_ccd_ids": [c["ccd_id"] for c in cand_organics],
                    "uncertain_ccd_ids": [c["ccd_id"] for c in uncertains],
                    "excluded_ccd_ids": [c["ccd_id"] for c in excl_ccds],
                    "prescreen_confidence": prescreen_conf,
                    "ligand_prescreen_rank": prescreen_rank,
                    "enters_candidate_holo_queue": enters_holo,
                }
            )

    top10_scope = [e for e in verified_eligible if e["in_top10_review_scope"]]
    eligible_below_top10 = len(top10_scope) < top_k

    # 5. Evaluate mathematical Top-10 completeness against technical failures (R4.2 & R5.1)
    bound_key = (
        (top10_scope[-1]["domain_bucket"], top10_scope[-1]["resolution_sort_key"], top10_scope[-1]["pdb_id"])
        if len(top10_scope) >= top_k
        else None
    )
    blocking_technical_failures: list[dict[str, Any]] = []
    for tf in technical_failures:
        tf_res = tf.get("rcsb_resolution_sort_key")
        if bound_key is None or tf_res is None:
            could_affect = True
        else:
            could_affect = (0, float(tf_res), str(tf.get("pdb_id") or "")) <= bound_key
        tf["could_affect_top10"] = could_affect
        if could_affect:
            blocking_technical_failures.append(tf)

    top10_provably_complete = len(blocking_technical_failures) == 0
    metadata_completeness_status = "COMPLETE" if top10_provably_complete else "INCOMPLETE_METADATA"

    # 6. Build candidate Holo queue STRICTLY from final Top-10 entries with >=1 organic or uncertain CCD (ZERO Apo backfill!)
    holo_candidates = [dict(e) for e in top10_scope if e["enters_candidate_holo_queue"]]
    holo_candidates.sort(
        key=lambda e: (
            e["coverage_tier_rank"],
            e["ligand_prescreen_rank"],
            e["resolution_sort_key"],
            e["pdb_id"],
        )
    )
    candidate_ccd_records: list[dict[str, Any]] = []
    for h_idx, h in enumerate(holo_candidates, start=1):
        h["holo_rank"] = h_idx
        h["holo_sort_key"] = [
            h["coverage_tier_rank"],
            h["ligand_prescreen_rank"],
            h["resolution_sort_key"],
            h["pdb_id"],
        ]
        for ccd in h["ccd_classifications"]:
            if ccd["category"] in ("CANDIDATE_ORGANIC_SMALL_MOLECULE", "UNCERTAIN"):
                candidate_ccd_records.append(
                    {
                        "target_label": target_label,
                        "uniprot_id": uniprot_id,
                        "pdb_id": h["pdb_id"],
                        "holo_rank": h_idx,
                        "top10_rank": h["top10_rank"],
                        "coverage_tier": h["coverage_tier"],
                        "coverage_ratio": h["coverage_ratio"],
                        "resolution_angstrom": h["resolution_angstrom"],
                        "ccd_id": ccd["ccd_id"],
                        "ccd_name": ccd["name"],
                        "ccd_type": ccd["type"],
                        "ccd_formula": ccd["formula"],
                        "ccd_formula_weight": ccd["formula_weight"],
                        "ccd_heavy_atoms": ccd["heavy_atom_count"],
                        "ccd_category": ccd["category"],
                        "ccd_rule_reason": ccd["rule_reason"],
                        "ccd_rules_version": ccd["rules_version"],
                        "target_chain_ids": h["target_chain_ids"],
                    }
                )

    completeness_counts = {
        "raw_discovered_count": raw_discovered_count,
        "rcsb_verified_count": rcsb_verified_count,
        "rcsb_excluded_count": rcsb_excluded_count,
        "sifts_verified_count": sifts_verified_count,
        "sifts_excluded_count": sifts_excluded_count,
        "unverified_provably_worse_count": len(unverified_provably_worse),
        "technical_failure_count": len(technical_failures),
        "blocking_technical_failure_count": len(blocking_technical_failures),
        "eligible_verified_count": len(verified_eligible),
        "top10_count": len(top10_scope),
        "mapping_conflict_count": mapping_conflict_count,
    }

    pool_result = {
        "stage": "M3_V2_HOLO_DISCOVERY",
        "strategy_version": str(m3_cfg.get("strategy_version", "m3_holo_priority_v2.0")),
        "ccd_rules_version": str(m3_cfg.get("ccd_rules_version", "ccd_prescreen_v2.0")),
        "top10_sort_order": list(m3_cfg.get("top10_sort_order", ["domain_bucket", "resolution", "pdb_id"])),
        "holo_sort_order": list(
            m3_cfg.get("holo_sort_order", ["coverage_tier", "ligand_prescreen_confidence", "resolution", "pdb_id"])
        ),
        "review_scope_top_k": top_k,
        "discovered_at": utc_now(),
        "target_label": target_label,
        "uniprot_id": uniprot_id,
        "uniprot": uniprot_summary,
        "top10_provably_complete": top10_provably_complete,
        "metadata_completeness_status": metadata_completeness_status,
        "early_stop_applied": early_stop_applied,
        "early_stop_proof_bound": early_stop_proof_bound,
        "early_stop_proof_fields": ["domain_bucket", "rcsb_resolution_sort_key", "pdb_id"],
        "completeness_counts": completeness_counts,
        "total_uniprot_pdb_xrefs_after_prelim_filter": raw_discovered_count,
        "eligible_count": len(verified_eligible),
        "top10_count": len(top10_scope),
        "eligible_below_top10": eligible_below_top10,
        "eligible_pool_note": (
            f"ELIGIBLE_BELOW_TOP10({len(top10_scope)}/{top_k})" if eligible_below_top10 else "FULL_TOP10"
        ),
        "candidate_holo_count": len(holo_candidates),
        "candidate_holo_pdb_ids": [h["pdb_id"] for h in holo_candidates],
        "top10_pdb_ids": [e["pdb_id"] for e in top10_scope],
        "eligible_pool": verified_eligible,
        "top10_review_scope": top10_scope,
        "candidate_holo_queue": holo_candidates,
        "candidate_ccd_records": candidate_ccd_records,
        "excluded": excluded,
        "technical_failures": technical_failures,
        "blocking_technical_failures": blocking_technical_failures,
        "uninspected_beyond_window_count": len(unverified_provably_worse),
        "uninspected_beyond_window": unverified_provably_worse,
        "api_errors": api_errors,
        "status": "PASS" if (top10_scope and top10_provably_complete) else ("INCOMPLETE_METADATA" if not top10_provably_complete else "NO_ELIGIBLE_STRUCTURES"),
    }
    write_json(stage_dir / "candidate_pool_v2.json", pool_result)
    write_json(
        stage_dir / "candidate_holo_v2.json",
        {
            "stage": "M3_V2_CANDIDATE_HOLO",
            "created_at": utc_now(),
            "target_label": target_label,
            "uniprot_id": uniprot_id,
            "strategy_version": pool_result["strategy_version"],
            "holo_sort_order": pool_result["holo_sort_order"],
            "candidate_holo_count": len(holo_candidates),
            "candidate_holo_pdb_ids": pool_result["candidate_holo_pdb_ids"],
            "candidate_holo_queue": holo_candidates,
            "candidate_ccd_records": candidate_ccd_records,
        },
    )
    return pool_result


# ---------------------------------------------------------------------------
# Legacy v1 M3 entrypoints retained for backward compatibility with v1 tests
# ---------------------------------------------------------------------------


def discover_candidate_pool(
    *,
    target_label: str,
    uniprot_id: str | None,
    explicit_pdb_ids: list[str],
    stage_dir: Path,
    cache_dir: Path,
    pool_limit: int = 6,
    min_domain_residues: int = 50,
) -> dict[str, Any]:
    """Legacy v1 metadata-first candidate discovery (retained for regression compatibility)."""
    stage_dir.mkdir(parents=True, exist_ok=True)
    raw_dir = stage_dir / "raw_api"
    raw_dir.mkdir(parents=True, exist_ok=True)

    uniprot_summary: dict[str, Any] = {}
    if uniprot_id:
        uni_url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
        uni_data, _ = http_get_json(
            uni_url, cache_dir=cache_dir / "uniprot", cache_key=f"{uniprot_id}.json"
        )
        write_json(raw_dir / f"uniprot_{uniprot_id}.json", uni_data)
        seq_len = uni_data.get("sequence", {}).get("length", 0)
        uniprot_summary = {
            "uniprot_id": uniprot_id,
            "entry_name": uni_data.get("uniProtkbId"),
            "sequence_length": seq_len,
        }
        raw_pdb_entries: list[dict[str, Any]] = []
        for xref in uni_data.get("uniProtKBCrossReferences", []):
            if xref.get("database") != "PDB":
                continue
            pid = str(xref.get("id", "")).strip().upper()
            if len(pid) != 4:
                continue
            if explicit_pdb_ids and pid not in explicit_pdb_ids:
                continue
            props = {
                p.get("key"): p.get("value")
                for p in xref.get("properties", [])
                if isinstance(p, dict)
            }
            res = _parse_res_float(props.get("Resolution"))
            span = _parse_chain_span(props.get("Chains"))
            method = str(props.get("Method") or "")
            raw_pdb_entries.append(
                {
                    "pdb_id": pid,
                    "method": method,
                    "uniprot_resolution": res,
                    "chains": props.get("Chains"),
                    "uniprot_mapped_span": span,
                }
            )
        with_res = [e for e in raw_pdb_entries if e["uniprot_resolution"] is not None]
        domain_entries = [e for e in with_res if e["uniprot_mapped_span"] >= min_domain_residues]
        eligible = domain_entries if domain_entries else with_res
        eligible.sort(key=lambda x: (x["uniprot_resolution"], x["pdb_id"]))
    else:
        eligible = [
            {
                "pdb_id": pid,
                "method": "EXPLICIT",
                "uniprot_resolution": None,
                "chains": None,
                "uniprot_mapped_span": 0,
            }
            for pid in explicit_pdb_ids
        ]

    verified_pool: list[dict[str, Any]] = []
    skipped: list[dict[str, Any]] = []
    for item in eligible[: max(pool_limit * 3, 12)]:
        pid = item["pdb_id"]
        try:
            rcsb_url = f"https://data.rcsb.org/rest/v1/core/entry/{pid}"
            rcsb, _ = http_get_json(rcsb_url, cache_dir=cache_dir / "rcsb", cache_key=f"{pid}.json")
            write_json(raw_dir / f"rcsb_{pid}.json", rcsb)
            compat = (
                rcsb.get("pdbx_database_status", {}).get("pdb_format_compatible", "Y")
                if isinstance(rcsb.get("pdbx_database_status"), dict)
                else "Y"
            )
            if str(compat).upper() == "N":
                skipped.append({"pdb_id": pid, "reason": "MMCIF_ONLY_NOT_PDB_COMPATIBLE"})
                continue
            res_list = rcsb.get("rcsb_entry_info", {}).get("resolution_combined") or []
            rcsb_res = _parse_res_float(res_list[0] if res_list else item["uniprot_resolution"])
            if rcsb_res is None:
                skipped.append({"pdb_id": pid, "reason": "MISSING_RCSB_RESOLUTION"})
                continue
            sifts_chains: list[dict[str, Any]] = []
            if uniprot_id:
                pdbe_url = f"https://www.ebi.ac.uk/pdbe/api/v2/mappings/uniprot/{pid.lower()}"
                pdbe, _ = http_get_json(
                    pdbe_url, cache_dir=cache_dir / "pdbe", cache_key=f"{pid}.json"
                )
                write_json(raw_dir / f"pdbe_{pid}.json", pdbe)
                entry_obj = pdbe.get(pid.lower()) or pdbe.get(pid.upper()) or {}
                uni_map = (entry_obj.get("UniProt") or {}).get(uniprot_id.upper())
                if not uni_map:
                    skipped.append({"pdb_id": pid, "reason": "NO_PDBE_SIFTS_TARGET_MAPPING"})
                    continue
                max_sifts_span = 0
                for m in uni_map.get("mappings", []):
                    u_start = int(m.get("unp_start") or 0)
                    u_end = int(m.get("unp_end") or 0)
                    span = abs(u_end - u_start) + 1 if (u_start and u_end) else 0
                    max_sifts_span = max(max_sifts_span, span)
                    sifts_chains.append(
                        {
                            "entity_id": str(m.get("entity_id", "")),
                            "label_asym_id": m.get("struct_asym_id"),
                            "auth_asym_id": m.get("chain_id"),
                            "unp_start": u_start,
                            "unp_end": u_end,
                            "span": span,
                        }
                    )
                if (
                    eligible
                    and item["uniprot_mapped_span"] >= min_domain_residues
                    and max_sifts_span < min_domain_residues
                ):
                    skipped.append(
                        {"pdb_id": pid, "reason": f"SIFTS_SPAN_BELOW_DOMAIN_MIN:{max_sifts_span}"}
                    )
                    continue
            verified_pool.append(
                {
                    "pdb_id": pid,
                    "experimental_method": rcsb.get("exptl", [{}])[0].get("method", item["method"]),
                    "resolution_angstrom": rcsb_res,
                    "uniprot_mapped_span": item["uniprot_mapped_span"],
                    "sifts_chains": sifts_chains,
                }
            )
            if len(verified_pool) >= pool_limit:
                break
        except Exception as exc:
            skipped.append({"pdb_id": pid, "reason": f"API_ERROR:{exc}"})

    verified_pool.sort(key=lambda x: (x["resolution_angstrom"], x["pdb_id"]))
    candidates = verified_pool[:pool_limit]
    result = {
        "stage": "M3_DISCOVERY",
        "discovered_at": utc_now(),
        "target_label": target_label,
        "uniprot": uniprot_summary,
        "candidate_pdb_ids": [c["pdb_id"] for c in candidates],
        "candidates": candidates,
        "skipped": skipped,
        "status": "PASS" if candidates else "NO_ELIGIBLE_STRUCTURES",
    }
    write_json(stage_dir / "candidate_pool.json", result)
    return result


def finalize_m3_selection(
    *,
    target_label: str,
    uniprot_id: str | None,
    candidate_pool: dict[str, Any],
    m2_manifest: dict[str, Any],
    m2_dir: Path,
    stage_dir: Path,
    max_models: int = 3,
) -> dict[str, Any]:
    """Legacy v1 post-M2 Top-N selection."""
    m2_by_pdb = {
        s["pdb_id"]: s for s in m2_manifest.get("structures", []) if s.get("status") == "COMPLETED"
    }
    selected: list[dict[str, Any]] = []
    rank = 1
    for cand in candidate_pool.get("candidates", []):
        pid = cand["pdb_id"]
        m2_rec = m2_by_pdb.get(pid)
        if not m2_rec:
            continue
        selected.append(
            {
                "rank": rank,
                "pdb_id": pid,
                "resolution_angstrom": cand["resolution_angstrom"],
                "experimental_method": cand["experimental_method"],
                "uniprot_mapped_span": cand["uniprot_mapped_span"],
                "sifts_chains": cand["sifts_chains"],
                "m2_files": m2_rec,
                "m2_root": str(m2_dir.resolve()),
            }
        )
        rank += 1
        if len(selected) >= max_models:
            break
    handoff = {
        "stage": "M3",
        "created_at": utc_now(),
        "target_label": target_label,
        "uniprot_id": uniprot_id,
        "selected_count": len(selected),
        "selected_pdb_ids": [s["pdb_id"] for s in selected],
        "selected_structures": selected,
        "status": "COMPLETED" if selected else "FAILED",
    }
    write_json(stage_dir / "selected_structures.json", handoff)
    write_json(stage_dir / "m3_manifest.json", handoff)
    return handoff
