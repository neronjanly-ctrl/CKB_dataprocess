"""Deterministic Europe PMC primary-literature fetcher anchored by RCSB primary citation PMID/DOI.

Guarantees:
- Uses ONLY exact PMID/DOI from cached `rcsb/{pdb_id}.json` (`rcsb_primary_citation`).
- Explicitly classifies text availability as `OPEN_FULLTEXT`, `ABSTRACT_ONLY`, or `NO_FULLTEXT`.
- Never fabricates passages or citations; all API payloads are cached under external `cache_dir`.
"""

from __future__ import annotations

import gzip
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from common.io_utils import ensure_external_path, http_get_json, utc_now

_WS_RE = re.compile(r"\s+")
_DOMAIN_KEYWORDS = (
    "binding",
    "pocket",
    "active site",
    "orthosteric",
    "allosteric",
    "inhibitor",
    "ligand",
    "cofactor",
    "covalent",
    "mutant",
    "mutation",
    "heterodimer",
    "groove",
    "peptide",
    "allele",
    "phosphate",
    "catalytic",
    "fusion",
    "bril",
    "lysozyme",
    "nadph",
    "fad",
    "heme",
    "sam",
    "gdp",
    "atp",
)


def _clean_text(text: str) -> str:
    return _WS_RE.sub(" ", text).strip()


def _extract_paragraphs_from_pmc_xml(xml_bytes: bytes) -> list[dict[str, str]]:
    """Extract clean section-tagged paragraphs from Europe PMC JATS XML."""
    paragraphs: list[dict[str, str]] = []
    try:
        root = ET.fromstring(xml_bytes)
    except ET.ParseError:
        return paragraphs

    sec_idx = 0
    for elem in root.iter():
        tag = elem.tag.split("}")[-1].lower()
        if tag == "sec":
            title_el = elem.find("title")
            sec_title = _clean_text("".join(title_el.itertext())) if title_el is not None else "Section"
            sec_idx += 1
            p_idx = 0
            for child in elem:
                ctag = child.tag.split("}")[-1].lower()
                if ctag == "p":
                    txt = _clean_text("".join(child.itertext()))
                    if len(txt) >= 60:
                        p_idx += 1
                        paragraphs.append(
                            {
                                "passage_id": f"SEC{sec_idx}_P{p_idx}",
                                "section": sec_title[:80],
                                "text": txt,
                            }
                        )
    # Fallback if article has <p> outside <sec>
    if not paragraphs:
        for idx, elem in enumerate(root.iter(), start=1):
            if elem.tag.split("}")[-1].lower() == "p":
                txt = _clean_text("".join(elem.itertext()))
                if len(txt) >= 60:
                    paragraphs.append({"passage_id": f"P{idx}", "section": "Body", "text": txt})
    return paragraphs


def _select_relevant_passages(
    paragraphs: list[dict[str, str]],
    *,
    extra_keywords: list[str],
    max_passages: int = 6,
    max_chars_per_passage: int = 900,
) -> list[dict[str, Any]]:
    terms = [t.lower() for t in extra_keywords if t and len(t) >= 2] + list(_DOMAIN_KEYWORDS)
    scored: list[tuple[int, int, dict[str, str]]] = []
    for idx, para in enumerate(paragraphs):
        low = para["text"].lower()
        sec_low = para["section"].lower()
        score = 0
        matched: list[str] = []
        for term in terms:
            if term in low:
                weight = 3 if term in [k.lower() for k in extra_keywords] else 1
                score += weight
                if term not in matched:
                    matched.append(term)
        if any(s in sec_low for s in ("result", "structure", "binding", "active", "complex", "discussion")):
            score += 2
        if any(s in sec_low for s in ("method", "acknowledg", "reference", "funding")):
            score -= 1
        if score > 0:
            scored.append((score, -idx, {**para, "matched_terms": ", ".join(matched[:8])}))

    scored.sort(key=lambda x: (-x[0], -x[1]))
    selected: list[dict[str, Any]] = []
    for score, _, p in scored[:max_passages]:
        selected.append(
            {
                "passage_id": p["passage_id"],
                "section": p["section"],
                "relevance_score": score,
                "matched_terms": p["matched_terms"],
                "text": p["text"][:max_chars_per_passage],
            }
        )
    return selected


def fetch_primary_literature(
    *,
    pdb_id: str,
    rcsb_entry: dict[str, Any],
    cache_dir: Path,
    extra_keywords: list[str] | None = None,
    max_passages: int = 6,
) -> dict[str, Any]:
    """Fetch primary citation metadata, abstract, and open-access full-text passages via Europe PMC."""
    cache_dir = ensure_external_path(cache_dir, "literature_cache_dir")
    epmc_cache = cache_dir / "europepmc"
    epmc_cache.mkdir(parents=True, exist_ok=True)

    cit = rcsb_entry.get("rcsb_primary_citation") or {}
    pmid = cit.get("pdbx_database_id_PubMed")
    doi = cit.get("pdbx_database_id_DOI")
    rcsb_title = str(cit.get("title") or "").strip()
    year = cit.get("year")
    journal = str(cit.get("rcsb_journal_abbrev") or "").strip()

    pmid_str = str(pmid).strip() if pmid is not None else ""
    doi_str = str(doi).strip() if doi is not None else ""

    base_out: dict[str, Any] = {
        "pdb_id": pdb_id.upper(),
        "fetched_at": utc_now(),
        "pmid": pmid_str or None,
        "pmcid": None,
        "doi": doi_str or None,
        "journal": journal or None,
        "year": year,
        "title": rcsb_title or None,
        "text_availability": "NO_FULLTEXT",
        "abstract": None,
        "passages": [],
        "source_urls": [],
        "errors": [],
    }

    if not pmid_str and not doi_str:
        base_out["errors"].append("NO_PRIMARY_CITATION_PMID_OR_DOI_IN_RCSB")
        return base_out

    query = f"EXT_ID:{pmid_str} AND SRC:MED" if pmid_str else f'DOI:"{doi_str}"'
    q_enc = urllib.parse.quote(query, safe="")
    search_url = (
        f"https://www.ebi.ac.uk/europepmc/webservices/rest/search"
        f"?query={q_enc}&resultType=core&format=json&pageSize=1"
    )
    base_out["source_urls"].append(search_url)

    rec: dict[str, Any] | None = None
    try:
        search_key = f"search_{pdb_id.upper()}_{pmid_str or 'doi'}.json"
        data, _ = http_get_json(
            search_url, cache_dir=epmc_cache, cache_key=search_key, timeout=10, retries=1
        )
        results = ((data.get("resultList") or {}).get("result")) or []
        if results:
            rec = results[0]
    except Exception as exc:
        base_out["errors"].append(f"EPMC_SEARCH_ERROR:{exc}")

    if rec is not None:
        if rec.get("pmid"):
            base_out["pmid"] = str(rec["pmid"])
        if rec.get("pmcid"):
            base_out["pmcid"] = str(rec["pmcid"])
        if rec.get("doi"):
            base_out["doi"] = str(rec["doi"])
        if rec.get("title"):
            base_out["title"] = _clean_text(str(rec["title"]))

        raw_abs = str(rec.get("abstractText") or "").strip()
        if raw_abs:
            clean_abs = _clean_text(re.sub(r"<[^>]+>", " ", raw_abs))
            base_out["abstract"] = clean_abs
            base_out["text_availability"] = "ABSTRACT_ONLY"

        pmcid = base_out["pmcid"]
        is_oa = str(rec.get("isOpenAccess") or "").upper() == "Y"
        if pmcid and is_oa:
            ft_url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
            base_out["source_urls"].append(ft_url)
            xml_cache = epmc_cache / f"fulltext_{pmcid}.xml"
            try:
                if xml_cache.is_file() and xml_cache.stat().st_size > 0:
                    xml_bytes = xml_cache.read_bytes()
                else:
                    req = urllib.request.Request(
                        ft_url,
                        headers={
                            "User-Agent": "CKB-DataProcess/1.0 (Scientific Workload Pipeline)",
                            "Accept-Encoding": "gzip",
                        },
                    )
                    with urllib.request.urlopen(req, timeout=12) as resp:
                        raw_payload = resp.read()
                        if resp.headers.get("Content-Encoding", "").lower() == "gzip":
                            xml_bytes = gzip.decompress(raw_payload)
                        else:
                            xml_bytes = raw_payload
                    if xml_bytes:
                        xml_cache.write_bytes(xml_bytes)
                paragraphs = _extract_paragraphs_from_pmc_xml(xml_bytes)
                if paragraphs:
                    kws = [pdb_id.upper()] + list(extra_keywords or [])
                    passages = _select_relevant_passages(
                        paragraphs, extra_keywords=kws, max_passages=max_passages
                    )
                    if passages:
                        base_out["passages"] = passages
                        base_out["text_availability"] = "OPEN_FULLTEXT"
            except Exception as exc:
                base_out["errors"].append(f"EPMC_FULLTEXT_UNAVAILABLE:{exc}")

    # Deterministic fallback: RCSB PubMed Core API (fast, exact primary citation abstract)
    if not base_out["abstract"]:
        rcsb_pm_url = f"https://data.rcsb.org/rest/v1/core/pubmed/{pdb_id.upper()}"
        base_out["source_urls"].append(rcsb_pm_url)
        try:
            pm_cache = cache_dir / "rcsb_pubmed"
            pm_cache.mkdir(parents=True, exist_ok=True)
            pm_data, _ = http_get_json(
                rcsb_pm_url,
                cache_dir=pm_cache,
                cache_key=f"{pdb_id.upper()}.json",
                timeout=12,
                retries=2,
            )
            pm_abs = _clean_text(str(pm_data.get("rcsb_pubmed_abstract_text") or ""))
            if pm_abs:
                base_out["abstract"] = pm_abs
                base_out["text_availability"] = "ABSTRACT_ONLY"
            if not base_out["pmid"] and pm_data.get("rcsb_pubmed_container_identifiers", {}).get("pubmed_id"):
                base_out["pmid"] = str(pm_data["rcsb_pubmed_container_identifiers"]["pubmed_id"])
            if not base_out["doi"] and pm_data.get("rcsb_pubmed_doi"):
                base_out["doi"] = str(pm_data["rcsb_pubmed_doi"])
        except Exception as exc:
            base_out["errors"].append(f"RCSB_PUBMED_ERROR:{exc}")

    return base_out
