"""Deterministic zero-coordinate M4 Evidence Package collector (gemmi + M2 + RCSB/PDBe/CCD + Europe PMC).

Design principles (CKB_DataProcess_LLM v0.3 Section 8.2):
- NEVER embeds raw 3D atomic coordinates in the Evidence Package JSON.
- NEVER prematurely drops heteromultimer partner chains, antigenic/substrate peptides,
  organic cofactors, catalytic metals, or active-site probe ions (e.g. PO4).
- Emits an authoritative candidate whitelist for deterministic downstream validation.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import gemmi

from benchmark.adapters.literature_fetcher import fetch_primary_literature
from common.io_utils import ensure_external_path, http_get_bytes, http_get_json, utc_now

ORGANIC_COFACTOR_IDS: frozenset[str] = frozenset(
    {
        "NAD",
        "NAI",
        "NAP",
        "NDP",
        "NAH",
        "FAD",
        "FDA",
        "FMN",
        "HEM",
        "HEC",
        "HEA",
        "HEB",
        "ATP",
        "ADP",
        "AMP",
        "ANP",
        "ACP",
        "GTP",
        "GDP",
        "GMP",
        "GNP",
        "GCP",
        "SAM",
        "SAH",
        "SFG",
        "COA",
        "ACO",
        "PLP",
        "PMP",
        "TPP",
        "THP",
        "THF",
        "FFO",
        "BTN",
        "BH4",
        "H4B",
        "PQQ",
        "MGD",
        "UDP",
        "UTP",
        "CTP",
        "CDP",
    }
)

CATALYTIC_OR_STRUCTURAL_METALS: frozenset[str] = frozenset(
    {"MG", "ZN", "CA", "MN", "FE", "FE2", "CU", "CU1", "CO", "NI", "MO", "K", "NA"}
)

INORGANIC_PROBE_IONS: frozenset[str] = frozenset(
    {"PO4", "SO4", "VO4", "WO4", "ALF", "BEF", "SE4", "NO3", "CO3", "PI"}
)

SOLVENT_BUFFER_ADDITIVE_IDS: frozenset[str] = frozenset(
    {
        "HOH",
        "DOD",
        "WAT",
        "CL",
        "IOD",
        "BR",
        "F",
        "LI",
        "RB",
        "CS",
        "SR",
        "BA",
        "CD",
        "HG",
        "AZI",
        "SCN",
        "CAC",
        "ARS",
        "EDO",
        "GOL",
        "PEG",
        "PGE",
        "1PE",
        "P6G",
        "2PE",
        "PE4",
        "PG4",
        "TEG",
        "DMS",
        "ACT",
        "FMT",
        "TRS",
        "EPE",
        "MES",
        "CIT",
        "MPD",
        "MRD",
        "BME",
        "DTT",
        "URE",
        "IPA",
        "EOH",
        "MOH",
        "ACN",
        "IMD",
        "BIS",
        "BIC",
        "TLA",
        "TAR",
        "SIN",
        "MLI",
        "MLT",
        "SUC",
        "B3P",
        "C8E",
        "PG0",
        "FLC",
        "ACY",
        "NH4",
        "NHE",
        "HEZ",
        "BU3",
        "PGO",
    }
)

GLYCAN_LIPID_IDS: frozenset[str] = frozenset(
    {
        "NAG",
        "NDG",
        "BMA",
        "MAN",
        "FUC",
        "GAL",
        "GLC",
        "BGC",
        "SIA",
        "XYS",
        "CLR",
        "OLC",
        "OLA",
        "OLB",
        "PLM",
        "STE",
        "MYR",
        "BOG",
        "LMT",
        "DAO",
        "SDS",
        "LDA",
        "PCW",
        "LFA",
        "PTY",
        "DMU",
        "D10",
        "D12",
        "C14",
        "PC1",
        "PEK",
        "P1O",
        "7PH",
        "Y01",
    }
)

BUFFER_LIPID_NAME_KEYWORDS = (
    "polyethylene glycol",
    "ethylene glycol",
    "glycerol",
    "cholester",
    "monoolein",
    "oleoyl",
    "palmitoyl",
    "maltoside",
    "glucoside",
    "hepes",
    "tris(",
    "sulfate",
    "acetate",
    "citrate",
    "tartrate",
    "formate",
    "malonate",
    "pentanediol",
    "butanediol",
    "urea",
)


def _fetch_ccd_info(comp_id: str, cache_dir: Path) -> dict[str, Any]:
    cid = comp_id.upper()
    try:
        data, _ = http_get_json(
            f"https://data.rcsb.org/rest/v1/core/chemcomp/{cid}",
            cache_dir=cache_dir / "ccd",
            cache_key=f"{cid}.json",
            timeout=25,
        )
        cc = data.get("chem_comp") or {}
        fw = cc.get("formula_weight")
        return {
            "ccd_name": str(cc.get("name") or ""),
            "ccd_type": str(cc.get("type") or ""),
            "formula": str(cc.get("formula") or ""),
            "formula_weight": round(float(fw), 2) if fw is not None else None,
        }
    except Exception:
        return {"ccd_name": "", "ccd_type": "", "formula": "", "formula_weight": None}


def _classify_component(
    comp_id: str,
    heavy_atoms: int,
    carbon_atoms: int,
    ccd_info: dict[str, Any],
) -> str:
    cid = comp_id.upper()
    if cid in ORGANIC_COFACTOR_IDS:
        return "ORGANIC_COFACTOR"
    if cid in CATALYTIC_OR_STRUCTURAL_METALS:
        return "CATALYTIC_OR_STRUCTURAL_METAL"
    if cid in INORGANIC_PROBE_IONS:
        return "INORGANIC_PROBE_ION"
    if cid in SOLVENT_BUFFER_ADDITIVE_IDS:
        return "SOLVENT_BUFFER_ADDITIVE"
    if cid in GLYCAN_LIPID_IDS:
        return "GLYCAN_OR_LIPID"

    low_name = (ccd_info.get("ccd_name") or "").lower()
    low_type = (ccd_info.get("ccd_type") or "").lower()
    if any(kw in low_name for kw in BUFFER_LIPID_NAME_KEYWORDS):
        return "SOLVENT_BUFFER_ADDITIVE"
    if "saccharide" in low_type:
        return "GLYCAN_OR_LIPID"
    if "peptide" in low_type:
        return "PEPTIDE_LIKE_COMPONENT"
    if heavy_atoms < 10 or carbon_atoms == 0:
        return "SMALL_ADDITIVE_OR_ION"
    return "DRUG_LIKE_OR_SMALL_MOLECULE"


def _parse_pdb_residues_and_atoms(pdb_path: Path) -> tuple[list[tuple[str, int, str, str]], int, int]:
    """Return unique (chain, seq, icode, resname), heavy_atom_count, carbon_count without storing coords."""
    seen_res: dict[tuple[str, int, str], str] = {}
    heavy = 0
    carbons = 0
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM") or len(line) < 54:
            continue
        atom_name = line[12:16].strip()
        res_name = line[17:20].strip()
        chain_id = line[21:22].strip()
        try:
            res_seq = int(line[22:26].strip())
        except ValueError:
            res_seq = 0
        icode = line[26:27].strip()
        elem = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not elem:
            elem = "".join(ch for ch in atom_name if ch.isalpha())[:1].upper()
        if elem != "H":
            heavy += 1
            if elem == "C":
                carbons += 1
        seen_res.setdefault((chain_id, res_seq, icode), res_name)
    residues = [(k[0], k[1], k[2], v) for k, v in seen_res.items()]
    return residues, heavy, carbons


def _extract_sifts_chain_summary(
    cif_block: gemmi.cif.Block,
    pdbe_json: dict[str, Any],
    pdb_id: str,
) -> tuple[dict[tuple[str, int], set[str]], dict[str, list[dict[str, Any]]]]:
    """Build residue-level (auth_chain, auth_seq) -> UniProt set and per-chain SIFTS summary."""
    scheme_tbl = cif_block.find(
        "_pdbx_poly_seq_scheme.",
        ["asym_id", "entity_id", "seq_id", "pdb_strand_id", "pdb_seq_num"],
    )
    label_to_auth: dict[tuple[str, int], tuple[str, int]] = {}
    for row in scheme_tbl:
        asym = gemmi.cif.as_string(row[0]).strip()
        seq_str = gemmi.cif.as_string(row[2]).strip()
        auth_ch = gemmi.cif.as_string(row[3]).strip()
        auth_num_str = gemmi.cif.as_string(row[4]).strip()
        if seq_str in ("", ".", "?") or auth_num_str in ("", ".", "?"):
            continue
        try:
            label_to_auth[(asym, int(seq_str))] = (auth_ch, int(auth_num_str))
        except ValueError:
            continue

    entry = pdbe_json.get(pdb_id.lower()) or pdbe_json.get(pdb_id.upper()) or {}
    uni_block = entry.get("UniProt") or {}
    res_map: dict[tuple[str, int], set[str]] = {}
    per_chain: dict[str, list[dict[str, Any]]] = {}

    for acc, info in uni_block.items():
        acc_u = acc.upper()
        uni_name = str(info.get("name") or "")
        for m in info.get("mappings", []):
            asym = str(m.get("struct_asym_id") or "").strip()
            auth_ch = str(m.get("chain_id") or "").strip()
            unp_start = int(m.get("unp_start") or 0)
            unp_end = int(m.get("unp_end") or 0)
            span = abs(unp_end - unp_start) + 1 if (unp_start and unp_end) else 0
            if auth_ch:
                per_chain.setdefault(auth_ch, []).append(
                    {
                        "uniprot_id": acc_u,
                        "uniprot_name": uni_name,
                        "label_asym_id": asym,
                        "entity_id": str(m.get("entity_id") or ""),
                        "unp_start": unp_start,
                        "unp_end": unp_end,
                        "mapped_span": span,
                    }
                )
            start = (m.get("start") or {}).get("residue_number")
            end = (m.get("end") or {}).get("residue_number")
            if isinstance(start, int) and isinstance(end, int) and asym:
                for lseq in range(min(start, end), max(start, end) + 1):
                    mapped_auth = label_to_auth.get((asym, lseq))
                    if mapped_auth:
                        res_map.setdefault(mapped_auth, set()).add(acc_u)
            else:
                a_start = (m.get("start") or {}).get("author_residue_number")
                a_end = (m.get("end") or {}).get("author_residue_number")
                if isinstance(a_start, int) and isinstance(a_end, int) and auth_ch:
                    for aseq in range(min(a_start, a_end), max(a_start, a_end) + 1):
                        res_map.setdefault((auth_ch, aseq), set()).add(acc_u)

    return res_map, per_chain


def _extract_entity_descriptions(cif_block: gemmi.cif.Block) -> dict[str, dict[str, str]]:
    """Map auth_chain_id -> {entity_id, description, polymer_type} from mmCIF."""
    ent_desc: dict[str, str] = {}
    for row in cif_block.find("_entity.", ["id", "pdbx_description"]):
        ent_desc[gemmi.cif.as_string(row[0]).strip()] = gemmi.cif.as_string(row[1]).strip()

    ent_poly_type: dict[str, str] = {}
    for row in cif_block.find("_entity_poly.", ["entity_id", "type", "pdbx_strand_id"]):
        eid = gemmi.cif.as_string(row[0]).strip()
        ptype = gemmi.cif.as_string(row[1]).strip()
        ent_poly_type[eid] = ptype

    chain_info: dict[str, dict[str, str]] = {}
    for row in cif_block.find("_entity_poly.", ["entity_id", "type", "pdbx_strand_id"]):
        eid = gemmi.cif.as_string(row[0]).strip()
        ptype = gemmi.cif.as_string(row[1]).strip()
        strands = [s.strip() for s in gemmi.cif.as_string(row[2]).split(",") if s.strip()]
        for ch in strands:
            chain_info[ch] = {
                "entity_id": eid,
                "description": ent_desc.get(eid, ""),
                "polymer_type": ptype,
            }
    return chain_info


def _extract_biological_assemblies(cif_block: gemmi.cif.Block) -> list[dict[str, Any]]:
    # Build label_asym_id -> auth_asym_id map from _struct_asym + _atom_site or _pdbx_poly_seq_scheme
    label_to_auth_chain: dict[str, str] = {}
    for row in cif_block.find("_pdbx_poly_seq_scheme.", ["asym_id", "pdb_strand_id"]):
        la = gemmi.cif.as_string(row[0]).strip()
        aa = gemmi.cif.as_string(row[1]).strip()
        if la and aa and la not in label_to_auth_chain:
            label_to_auth_chain[la] = aa

    details_by_id: dict[str, dict[str, str]] = {}
    for row in cif_block.find(
        "_pdbx_struct_assembly.",
        ["id", "details", "oligomeric_details", "oligomeric_count"],
    ):
        aid = gemmi.cif.as_string(row[0]).strip()
        details_by_id[aid] = {
            "details": gemmi.cif.as_string(row[1]).strip(),
            "oligomeric_details": gemmi.cif.as_string(row[2]).strip(),
            "oligomeric_count": gemmi.cif.as_string(row[3]).strip(),
        }

    assemblies: list[dict[str, Any]] = []
    for row in cif_block.find(
        "_pdbx_struct_assembly_gen.", ["assembly_id", "asym_id_list", "oper_expression"]
    ):
        aid = gemmi.cif.as_string(row[0]).strip()
        asyms = [s.strip() for s in gemmi.cif.as_string(row[1]).split(",") if s.strip()]
        auth_poly_chains = sorted(
            {label_to_auth_chain[a] for a in asyms if a in label_to_auth_chain}
        )
        assemblies.append(
            {
                "assembly_id": aid,
                "oper_expression": gemmi.cif.as_string(row[2]).strip(),
                "polymer_auth_chains": auth_poly_chains,
                **details_by_id.get(aid, {}),
            }
        )
    return assemblies


def _extract_covalent_links(cif_block: gemmi.cif.Block) -> list[dict[str, Any]]:
    """Extract non-disulfide covalent bonds involving ligands, modified residues, or crosslinks."""
    links: list[dict[str, Any]] = []
    tbl = cif_block.find(
        "_struct_conn.",
        [
            "conn_type_id",
            "ptnr1_auth_asym_id",
            "ptnr1_auth_comp_id",
            "ptnr1_auth_seq_id",
            "ptnr1_label_atom_id",
            "ptnr2_auth_asym_id",
            "ptnr2_auth_comp_id",
            "ptnr2_auth_seq_id",
            "ptnr2_label_atom_id",
            "pdbx_dist_value",
        ],
    )
    std_aa = {
        "ALA",
        "ARG",
        "ASN",
        "ASP",
        "CYS",
        "GLN",
        "GLU",
        "GLY",
        "HIS",
        "ILE",
        "LEU",
        "LYS",
        "MET",
        "PHE",
        "PRO",
        "SER",
        "THR",
        "TRP",
        "TYR",
        "VAL",
    }
    for row in tbl:
        ctype = gemmi.cif.as_string(row[0]).strip().lower()
        if ctype != "covale":
            continue
        c1 = gemmi.cif.as_string(row[2]).strip().upper()
        c2 = gemmi.cif.as_string(row[6]).strip().upper()
        # Keep links where at least one partner is non-standard (ligand/cofactor/glycan/modified aa)
        if c1 in std_aa and c2 in std_aa:
            continue
        dist_raw = gemmi.cif.as_string(row[9]).strip()
        try:
            dist = round(float(dist_raw), 2)
        except ValueError:
            dist = None
        links.append(
            {
                "partner1": {
                    "chain_id": gemmi.cif.as_string(row[1]).strip(),
                    "comp_id": c1,
                    "res_seq": gemmi.cif.as_string(row[3]).strip(),
                    "atom": gemmi.cif.as_string(row[4]).strip(),
                },
                "partner2": {
                    "chain_id": gemmi.cif.as_string(row[5]).strip(),
                    "comp_id": c2,
                    "res_seq": gemmi.cif.as_string(row[7]).strip(),
                    "atom": gemmi.cif.as_string(row[8]).strip(),
                },
                "distance_angstrom": dist,
            }
        )
    return links


def _extract_mutations(cif_block: gemmi.cif.Block) -> list[dict[str, Any]]:
    """Extract engineered mutations / point variants from _struct_ref_seq_dif."""
    muts: list[dict[str, Any]] = []
    seen: set[tuple[str, str, str, str]] = set()
    tbl = cif_block.find(
        "_struct_ref_seq_dif.",
        ["pdbx_pdb_strand_id", "db_mon_id", "pdbx_auth_seq_num", "mon_id", "details"],
    )
    for row in tbl:
        det = gemmi.cif.as_string(row[4]).strip()
        det_low = det.lower()
        if not any(k in det_low for k in ("mutat", "variant", "conflict", "chromophore")):
            continue
        ch = gemmi.cif.as_string(row[0]).strip()
        wt = gemmi.cif.as_string(row[1]).strip()
        seq = gemmi.cif.as_string(row[2]).strip()
        mut = gemmi.cif.as_string(row[3]).strip()
        key = (ch, wt, seq, mut)
        if key in seen:
            continue
        seen.add(key)
        muts.append(
            {
                "chain_id": ch,
                "wt_res": wt,
                "auth_seq_num": seq,
                "mut_res": mut,
                "details": det,
            }
        )
    return muts


def _compute_gemmi_contacts(
    cif_path: Path,
    protein_chains: set[str],
    component_specs: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """Use gemmi.NeighborSearch to compute zero-coordinate inter-chain and component-chain contacts."""
    st = gemmi.read_structure(str(cif_path))
    if len(st) == 0:
        return [], {}

    model = st[0]
    ns = gemmi.NeighborSearch(model, st.cell, 5.2).populate(include_h=False)

    # 1. Pairwise polymer-chain interface contacts (<= 4.5 A heavy-atom pairs)
    pair_atom_counts: dict[tuple[str, str], int] = {}
    pair_res_a: dict[tuple[str, str], set[str]] = {}
    pair_res_b: dict[tuple[str, str], set[str]] = {}

    for ch in model:
        if ch.name not in protein_chains:
            continue
        for res in ch:
            if res.het_flag != "A":
                continue
            rkey_a = f"{res.name}{res.seqid}"
            for atom in res:
                if atom.is_hydrogen():
                    continue
                for mark in ns.find_atoms(atom.pos, "\0", radius=4.5):
                    cra = mark.to_cra(model)
                    ch_b = cra.chain.name
                    if ch_b == ch.name or ch_b not in protein_chains:
                        continue
                    if cra.residue.het_flag != "A":
                        continue
                    pair = (ch.name, ch_b) if ch.name < ch_b else (ch_b, ch.name)
                    pair_atom_counts[pair] = pair_atom_counts.get(pair, 0) + 1
                    rkey_b = f"{cra.residue.name}{cra.residue.seqid}"
                    if ch.name < ch_b:
                        pair_res_a.setdefault(pair, set()).add(rkey_a)
                        pair_res_b.setdefault(pair, set()).add(rkey_b)
                    else:
                        pair_res_a.setdefault(pair, set()).add(rkey_b)
                        pair_res_b.setdefault(pair, set()).add(rkey_a)

    inter_chain_contacts: list[dict[str, Any]] = []
    for (c1, c2), raw_pairs in sorted(pair_atom_counts.items()):
        # Each pair is visited from both sides -> divide by 2
        atom_pairs = max(1, raw_pairs // 2)
        inter_chain_contacts.append(
            {
                "chain_1": c1,
                "chain_2": c2,
                "heavy_atom_pairs_4_5A": atom_pairs,
                "chain_1_contact_residues": len(pair_res_a.get((c1, c2), set())),
                "chain_2_contact_residues": len(pair_res_b.get((c1, c2), set())),
            }
        )
    inter_chain_contacts.sort(key=lambda x: -x["heavy_atom_pairs_4_5A"])

    # 2. Component contacts to EVERY polymer chain within 5.0 A
    comp_contacts: dict[str, dict[str, Any]] = {}
    for spec in component_specs:
        fname = spec["filename"]
        ch_id = spec.get("chain_id")
        comp_id = (spec.get("component_id") or "").upper()
        res_seq_hint = spec.get("res_seq_hint")

        matched_residues: list[gemmi.Residue] = []
        ch_obj = model.find_chain(ch_id) if ch_id else None
        if ch_obj is not None:
            for r in ch_obj:
                if r.name.upper() != comp_id:
                    continue
                if res_seq_hint is not None and str(r.seqid.num) != str(res_seq_hint):
                    continue
                matched_residues.append(r)

        per_chain_res: dict[str, set[str]] = {}
        min_dist_by_chain: dict[str, float] = {}
        atom_pairs_by_chain: dict[str, int] = {}

        for r in matched_residues:
            for atom in r:
                if atom.is_hydrogen():
                    continue
                for mark in ns.find_atoms(atom.pos, "\0", radius=5.0):
                    cra = mark.to_cra(model)
                    target_ch = cra.chain.name
                    if target_ch not in protein_chains or cra.residue.het_flag != "A":
                        continue
                    dist = atom.pos.dist(cra.atom.pos)
                    per_chain_res.setdefault(target_ch, set()).add(
                        f"{cra.residue.name}{cra.residue.seqid}"
                    )
                    atom_pairs_by_chain[target_ch] = atom_pairs_by_chain.get(target_ch, 0) + 1
                    prev_d = min_dist_by_chain.get(target_ch)
                    if prev_d is None or dist < prev_d:
                        min_dist_by_chain[target_ch] = dist

        chain_list = []
        for tch in sorted(per_chain_res):
            res_sorted = sorted(per_chain_res[tch])
            chain_list.append(
                {
                    "chain_id": tch,
                    "contacted_residue_count_5A": len(res_sorted),
                    "atom_pairs_5A": atom_pairs_by_chain[tch],
                    "min_distance_angstrom": round(min_dist_by_chain[tch], 2),
                    "sample_contact_residues": res_sorted[:12],
                }
            )
        chain_list.sort(key=lambda x: (-x["contacted_residue_count_5A"], x["chain_id"]))
        comp_contacts[fname] = {
            "contacts_by_chain": chain_list,
            "total_contacted_chains": len(chain_list),
            "max_contacted_residues": chain_list[0]["contacted_residue_count_5A"]
            if chain_list
            else 0,
            "min_distance_angstrom": min(min_dist_by_chain.values())
            if min_dist_by_chain
            else None,
        }
        if comp_contacts[fname]["min_distance_angstrom"] is not None:
            comp_contacts[fname]["min_distance_angstrom"] = round(
                comp_contacts[fname]["min_distance_angstrom"], 2
            )

    return inter_chain_contacts, comp_contacts


def _parse_component_filename(filename: str) -> tuple[str | None, str | None, str | None]:
    """Parse MCCS split component filenames like `A_PO4_400.pdb`, `B_MTX_191.pdb`, `A_HEM.pdb`."""
    stem = Path(filename).stem
    parts = stem.split("_")
    if len(parts) >= 3:
        return parts[0], parts[1].upper(), parts[2]
    if len(parts) == 2:
        return parts[0], parts[1].upper(), None
    return None, None, None


def collect_evidence_package(
    *,
    case_id: str,
    pdb_id: str,
    target_label: str,
    target_uniprot_id: str | None,
    m2_pdb_dir: Path,
    cache_dir: Path,
    include_literature: bool = True,
) -> dict[str, Any]:
    """Build a complete, zero-coordinate, deterministic Evidence Package JSON for one PDB structure."""
    pdb_u = pdb_id.upper()
    target_acc = target_uniprot_id.upper() if target_uniprot_id else None
    cache_dir = ensure_external_path(cache_dir, "evidence_cache_dir")

    # 1. Authoritative cached RCSB / PDBe / mmCIF
    rcsb, _ = http_get_json(
        f"https://data.rcsb.org/rest/v1/core/entry/{pdb_u}",
        cache_dir=cache_dir / "rcsb",
        cache_key=f"{pdb_u}.json",
    )
    pdbe, _ = http_get_json(
        f"https://www.ebi.ac.uk/pdbe/api/v2/mappings/uniprot/{pdb_u.lower()}",
        cache_dir=cache_dir / "pdbe",
        cache_key=f"{pdb_u}.json",
    )
    cif_bytes, _ = http_get_bytes(
        f"https://files.rcsb.org/download/{pdb_u}.cif",
        cache_dir=cache_dir / "mmcif",
        cache_key=f"{pdb_u}.cif",
        timeout=60,
    )
    cif_path = cache_dir / "mmcif" / f"{pdb_u}.cif"
    if not cif_path.is_file():
        cif_path.parent.mkdir(parents=True, exist_ok=True)
        cif_path.write_bytes(cif_bytes)

    doc = gemmi.cif.read_file(str(cif_path))
    block = doc.sole_block()
    res_uniprot_map, sifts_per_chain = _extract_sifts_chain_summary(block, pdbe, pdb_u)
    entity_descs = _extract_entity_descriptions(block)
    assemblies = _extract_biological_assemblies(block)
    covalent_links = _extract_covalent_links(block)
    mutations = _extract_mutations(block)

    # 2. Inventory ALL M2 split files (protein chains & non-water components)
    protein_chain_files: list[dict[str, Any]] = []
    component_specs: list[dict[str, Any]] = []
    m2_protein_chains_set: set[str] = set()

    for f in sorted(m2_pdb_dir.iterdir()):
        if not f.is_file() or not f.name.lower().endswith(".pdb") or f.stat().st_size == 0:
            continue
        if f.name.upper() == f"{pdb_u}.PDB":
            continue
        if f.name.endswith("_AminoAcids.pdb"):
            ch_id = f.name.split("_")[0]
            m2_protein_chains_set.add(ch_id)
            residues, heavy, _ = _parse_pdb_residues_and_atoms(f)
            explicit_target_res = 0
            fusion_accs: set[str] = set()
            other_accs: set[str] = set()
            for r_ch, r_seq, _, _ in residues:
                accs = res_uniprot_map.get((r_ch or ch_id, r_seq), set())
                if target_acc:
                    if target_acc in accs:
                        explicit_target_res += 1
                    elif accs:
                        other_accs.update(accs)
            if explicit_target_res > 0 and other_accs:
                fusion_accs = set(other_accs)

            sifts_list = sifts_per_chain.get(ch_id, [])
            ent = entity_descs.get(ch_id, {})
            protein_chain_files.append(
                {
                    "filename": f.name,
                    "chain_id": ch_id,
                    "residue_count": len(residues),
                    "heavy_atom_count": heavy,
                    "is_short_peptide": len(residues) < 40,
                    "maps_to_target_uniprot": explicit_target_res > 0,
                    "explicit_target_residue_count": explicit_target_res,
                    "detected_fusion_uniprot_ids": sorted(fusion_accs),
                    "other_uniprot_ids": sorted(other_accs),
                    "sifts_mappings": sifts_list,
                    "entity_description": ent.get("description", ""),
                    "polymer_type": ent.get("polymer_type", ""),
                }
            )
        else:
            ch_id, comp_id, seq_hint = _parse_component_filename(f.name)
            residues, heavy, carbons = _parse_pdb_residues_and_atoms(f)
            if not comp_id and residues:
                comp_id = residues[0][3].upper()
            if not ch_id and residues:
                ch_id = residues[0][0]
            if not seq_hint and residues:
                seq_hint = str(residues[0][1])
            ccd_info = _fetch_ccd_info(comp_id or "", cache_dir) if comp_id else {}
            prelim = _classify_component(comp_id or "", heavy, carbons, ccd_info)
            component_specs.append(
                {
                    "filename": f.name,
                    "chain_id": ch_id,
                    "component_id": comp_id,
                    "res_seq_hint": seq_hint,
                    "heavy_atom_count": heavy,
                    "carbon_count": carbons,
                    "preliminary_class": prelim,
                    **ccd_info,
                }
            )

    # 3. Zero-coordinate gemmi spatial contact analysis
    inter_chain_contacts, comp_contacts = _compute_gemmi_contacts(
        cif_path, m2_protein_chains_set, component_specs
    )
    for spec in component_specs:
        cmeta = comp_contacts.get(spec["filename"], {})
        spec["contacts_by_chain"] = cmeta.get("contacts_by_chain", [])
        spec["max_contacted_residues_5A"] = cmeta.get("max_contacted_residues", 0)
        spec["min_distance_angstrom"] = cmeta.get("min_distance_angstrom")
        # Flag whether this component participates in any covalent link
        cid = (spec.get("component_id") or "").upper()
        ch = spec.get("chain_id")
        seq = spec.get("res_seq_hint")
        cov_hits = [
            lk
            for lk in covalent_links
            if (
                (lk["partner1"]["comp_id"] == cid and lk["partner1"]["chain_id"] == ch and (not seq or lk["partner1"]["res_seq"] == seq))
                or (lk["partner2"]["comp_id"] == cid and lk["partner2"]["chain_id"] == ch and (not seq or lk["partner2"]["res_seq"] == seq))
            )
        ]
        spec["covalent_links"] = cov_hits

    # 4. Primary literature evidence via Europe PMC (anchored to RCSB primary citation PMID)
    lit_keywords = [target_label, pdb_u]
    for s in component_specs:
        if s["preliminary_class"] in {"DRUG_LIKE_OR_SMALL_MOLECULE", "ORGANIC_COFACTOR"}:
            if s.get("component_id"):
                lit_keywords.append(s["component_id"])
            if s.get("ccd_name") and len(s["ccd_name"]) <= 40:
                lit_keywords.append(s["ccd_name"])
    literature = (
        fetch_primary_literature(
            pdb_id=pdb_u,
            rcsb_entry=rcsb,
            cache_dir=cache_dir,
            extra_keywords=lit_keywords,
        )
        if include_literature
        else None
    )

    # 5. Deterministic complexity & ambiguity signals (for hybrid gating)
    target_chains = [c for c in protein_chain_files if c["maps_to_target_uniprot"]]
    non_target_domain_chains = [
        c for c in protein_chain_files if not c["maps_to_target_uniprot"] and not c["is_short_peptide"]
    ]
    peptide_chains = [c for c in protein_chain_files if c["is_short_peptide"]]
    cofactor_comps = [c for c in component_specs if c["preliminary_class"] == "ORGANIC_COFACTOR"]
    drug_like_comps = [
        c
        for c in component_specs
        if c["preliminary_class"] == "DRUG_LIKE_OR_SMALL_MOLECULE"
        and c["max_contacted_residues_5A"] >= 4
    ]
    probe_comps = [
        c
        for c in component_specs
        if c["preliminary_class"] == "INORGANIC_PROBE_ION" and c["max_contacted_residues_5A"] >= 3
    ]
    has_fusion = any(c["detected_fusion_uniprot_ids"] for c in target_chains)
    has_covalent_drug = any(
        c["covalent_links"] and c["preliminary_class"] in {"DRUG_LIKE_OR_SMALL_MOLECULE", "ORGANIC_COFACTOR"}
        for c in component_specs
    )
    distinct_drug_comp_ids = sorted({c["component_id"] for c in drug_like_comps if c.get("component_id")})

    complexity_signals: list[str] = []
    if non_target_domain_chains:
        complexity_signals.append("HETEROMULTIMER_NON_TARGET_PARTNER_PRESENT")
    if peptide_chains:
        complexity_signals.append("BOUND_PEPTIDE_CHAIN_PRESENT")
    if cofactor_comps:
        complexity_signals.append("ORGANIC_COFACTOR_PRESENT")
    if len(distinct_drug_comp_ids) >= 2:
        complexity_signals.append("MULTI_LIGAND_COMPETITION")
    if has_covalent_drug:
        complexity_signals.append("COVALENT_LIGAND_LINK_DETECTED")
    if has_fusion:
        complexity_signals.append("CHIMERIC_FUSION_CONSTRUCT")
    if mutations:
        complexity_signals.append("ENGINEERED_MUTATIONS_PRESENT")
    if not drug_like_comps and (peptide_chains or probe_comps):
        complexity_signals.append("PSEUDO_APO_PEPTIDE_OR_PROBE_SIGNAL")
    if not drug_like_comps and not peptide_chains and not probe_comps:
        complexity_signals.append("TRUE_APO_CANDIDATE")

    is_simple_single_chain_holo = (
        len(distinct_drug_comp_ids) == 1
        and not non_target_domain_chains
        and not peptide_chains
        and not cofactor_comps
        and not has_covalent_drug
        and not has_fusion
        and len(mutations) == 0
    )

    res_list = (rcsb.get("rcsb_entry_info") or {}).get("resolution_combined") or [None]
    exptl_method = ((rcsb.get("exptl") or [{}])[0]).get("method", "")

    package: dict[str, Any] = {
        "schema_version": "1.0",
        "collected_at": utc_now(),
        "case_id": case_id,
        "pdb_id": pdb_u,
        "target_label": target_label,
        "target_uniprot_id": target_acc,
        "rcsb_metadata": {
            "title": (rcsb.get("struct") or {}).get("title", ""),
            "experimental_method": exptl_method,
            "resolution_angstrom": res_list[0],
            "keywords": (rcsb.get("struct_keywords") or {}).get("pdbx_keywords", ""),
            "text_keywords": (rcsb.get("struct_keywords") or {}).get("text", ""),
        },
        "biological_assemblies": assemblies,
        "protein_chain_files": protein_chain_files,
        "inter_chain_contacts": inter_chain_contacts[:20],
        "component_files": component_specs,
        "covalent_links": covalent_links,
        "engineered_mutations": mutations[:30],
        "literature": literature,
        "complexity_signals": complexity_signals,
        "is_simple_single_chain_holo": is_simple_single_chain_holo,
        "whitelist": {
            "protein_chain_files": [c["filename"] for c in protein_chain_files],
            "component_files": [c["filename"] for c in component_specs],
            "chain_ids": [c["chain_id"] for c in protein_chain_files],
            "component_by_file": {c["filename"]: c["component_id"] for c in component_specs},
        },
    }
    digest = hashlib.sha256(
        json.dumps(
            {k: v for k, v in package.items() if k != "collected_at"},
            sort_keys=True,
            ensure_ascii=False,
        ).encode("utf-8")
    ).hexdigest()
    package["evidence_sha256"] = digest
    return package
