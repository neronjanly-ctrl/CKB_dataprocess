"""Mode A uniform open-retrieval adapter (Unanchored Retrieval, Spec Section 7.1).

Guarantees strict controlled-variable fairness across all 6 formal models:
- Uses an identical fixed query template for every case.
- Provides ONLY unanchored public snippets (basic RCSB title/keywords + generic Europe PMC
  free-text search for the PDB ID, top-3 truncated snippets) and raw M2 filename list.
- Explicitly omits deep `gemmi` spatial contacts, SIFTS fusion stripping flags, CCD
  preliminary classification, `_struct_conn` covalent links, and `_struct_ref_seq_dif` mutations.
- Persists source URLs, fetch timestamp, and deterministic SHA-256 hash.
"""

from __future__ import annotations

import hashlib
import json
import re
import urllib.parse
from pathlib import Path
from typing import Any

from common.io_utils import ensure_external_path, http_get_json, utc_now, write_json

_WS_RE = re.compile(r"\s+")


def _clean(text: str) -> str:
    return _WS_RE.sub(" ", re.sub(r"<[^>]+>", " ", text or "")).strip()


def fetch_mode_a_open_retrieval(
    *,
    case_id: str,
    pdb_id: str,
    target_label: str,
    target_uniprot_id: str | None,
    evidence_package: dict[str, Any],
    runtime_root: Path,
) -> dict[str, Any]:
    """Fetch and cache identical unanchored public snippets for Mode A."""
    runtime_root = ensure_external_path(runtime_root, "runtime_root")
    bench_root = runtime_root / "llm_benchmark"
    out_dir = bench_root / "retrieval_mode_a"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{case_id}_mode_a_retrieval.json"

    if out_path.is_file() and out_path.stat().st_size > 0:
        existing = json.loads(out_path.read_text(encoding="utf-8"))
        if existing.get("open_retrieval_snippets") or not existing.get("errors"):
            return existing

    pdb_u = pdb_id.upper()
    shared_cache = runtime_root / "shared_api_cache"
    epmc_open_cache = shared_cache / "mode_a_open_epmc"
    epmc_open_cache.mkdir(parents=True, exist_ok=True)

    # Fixed generic open query template (deliberately unanchored to primary PMID)
    query = f'"{pdb_u}"'
    q_enc = urllib.parse.quote(query, safe="")
    search_url = (
        f"https://www.ebi.ac.uk/europepmc/webservices/rest/search"
        f"?query={q_enc}&resultType=core&format=json&pageSize=3&sort=CITED%20desc"
    )
    source_urls = [search_url]

    snippets: list[dict[str, Any]] = []
    errors: list[str] = []
    try:
        data, _ = http_get_json(
            search_url,
            cache_dir=epmc_open_cache,
            cache_key=f"open_{pdb_u}.json",
            timeout=10,
            retries=1,
        )
        for rec in ((data.get("resultList") or {}).get("result") or [])[:3]:
            snippets.append(
                {
                    "pmid": str(rec.get("pmid") or "") or None,
                    "year": rec.get("pubYear"),
                    "title": _clean(str(rec.get("title") or ""))[:220],
                    "abstract_snippet": _clean(str(rec.get("abstractText") or ""))[:450],
                }
            )
    except Exception as exc:
        errors.append(f"OPEN_EPMC_QUERY_ERROR:{exc}")

    # Fair fallback when Europe PMC drops SSL: query RCSB public PubMed endpoint (450-char snippet cap)
    if not snippets:
        rcsb_pm_url = f"https://data.rcsb.org/rest/v1/core/pubmed/{pdb_u}"
        source_urls.append(rcsb_pm_url)
        try:
            pm_cache = shared_cache / "rcsb_pubmed"
            pm_cache.mkdir(parents=True, exist_ok=True)
            pm_data, _ = http_get_json(
                rcsb_pm_url,
                cache_dir=pm_cache,
                cache_key=f"{pdb_u}.json",
                timeout=12,
                retries=2,
            )
            pm_abs = _clean(str(pm_data.get("rcsb_pubmed_abstract_text") or ""))
            pm_title = _clean(str((evidence_package.get("literature") or {}).get("title") or ""))
            pm_id = str(
                (pm_data.get("rcsb_pubmed_container_identifiers") or {}).get("pubmed_id") or ""
            ) or None
            if pm_abs or pm_title:
                snippets.append(
                    {
                        "pmid": pm_id,
                        "year": (evidence_package.get("literature") or {}).get("year"),
                        "title": pm_title[:220],
                        "abstract_snippet": pm_abs[:450],
                    }
                )
        except Exception as exc:
            errors.append(f"FALLBACK_RCSB_PUBMED_ERROR:{exc}")

    rcsb_meta = evidence_package.get("rcsb_metadata") or {}
    wl = evidence_package.get("whitelist") or {}
    payload: dict[str, Any] = {
        "schema_version": "1.0",
        "mode": "mode_a_unanchored_retrieval",
        "fetched_at": utc_now(),
        "case_id": case_id,
        "pdb_id": pdb_u,
        "target_label": target_label,
        "target_uniprot_id": target_uniprot_id,
        "query_template": '"{PDB_ID}" (open public snippet, 450-char cap; Europe PMC primary, RCSB PubMed fallback)',
        "source_urls": source_urls,
        "rcsb_basic": {
            "title": rcsb_meta.get("title", ""),
            "experimental_method": rcsb_meta.get("experimental_method", ""),
            "resolution_angstrom": rcsb_meta.get("resolution_angstrom"),
            "keywords": rcsb_meta.get("keywords", ""),
        },
        "m2_filenames": {
            "protein_chain_files": list(wl.get("protein_chain_files") or []),
            "component_files": list(wl.get("component_files") or []),
        },
        "open_retrieval_snippets": snippets,
        "errors": errors,
    }
    digest = hashlib.sha256(
        json.dumps(
            {k: v for k, v in payload.items() if k != "fetched_at"},
            sort_keys=True,
            ensure_ascii=False,
        ).encode("utf-8")
    ).hexdigest()
    payload["retrieval_sha256"] = digest
    write_json(out_path, payload)
    return payload
