"""JSON Schema + deterministic scientific whitelist validator for `m4_decision.json`."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import jsonschema

from common.io_utils import project_root, read_json
from M4.evidence_collector import (
    CATALYTIC_OR_STRUCTURAL_METALS,
    GLYCAN_LIPID_IDS,
    INORGANIC_PROBE_IONS,
    ORGANIC_COFACTOR_IDS,
    SOLVENT_BUFFER_ADDITIVE_IDS,
)

DEFAULT_SCHEMA_PATH = project_root() / "benchmark" / "schemas" / "m4_decision.schema.json"


def load_decision_schema(schema_path: Path | None = None) -> dict[str, Any]:
    return read_json(schema_path or DEFAULT_SCHEMA_PATH)


def validate_m4_decision(
    decision: dict[str, Any],
    evidence_package: dict[str, Any],
    *,
    schema_path: Path | None = None,
) -> dict[str, Any]:
    """Validate `m4_decision.json` against JSON Schema v1.0 and strict structural whitelists.

    Returns:
        {
            "schema_valid": bool,
            "whitelist_valid": bool,
            "scientific_valid": bool,
            "overall_valid": bool,
            "effective_decision_status": "ACCEPT" | "NEEDS_REVIEW" | "REJECT",
            "schema_errors": list[str],
            "whitelist_errors": list[str],
            "scientific_errors": list[str],
            "warnings": list[str],
        }
    """
    schema = load_decision_schema(schema_path)
    validator = jsonschema.Draft202012Validator(schema)
    schema_errors = [
        f"{'/'.join(str(p) for p in err.path) or '<root>'}: {err.message}"
        for err in sorted(validator.iter_errors(decision), key=lambda e: list(e.path))
    ]

    whitelist_errors: list[str] = []
    scientific_errors: list[str] = []
    warnings: list[str] = []

    wl = evidence_package.get("whitelist") or {}
    valid_prot_files = set(wl.get("protein_chain_files") or [])
    valid_comp_files = set(wl.get("component_files") or [])
    comp_by_file: dict[str, str] = wl.get("component_by_file") or {}
    all_valid_files = valid_prot_files | valid_comp_files

    pdb_expected = str(evidence_package.get("pdb_id") or "").upper()
    if str(decision.get("pdb_id") or "").upper() != pdb_expected:
        whitelist_errors.append(
            f"PDB_ID_MISMATCH: decision={decision.get('pdb_id')!r} != expected={pdb_expected!r}"
        )

    # 1. Receptor & excluded chain filename whitelist checks
    rec_files = list(decision.get("receptor_chain_files") or [])
    excl_entries = list(decision.get("excluded_chain_files") or [])
    excl_files = [str(e.get("filename") or "") for e in excl_entries if isinstance(e, dict)]

    for fn in rec_files:
        if fn not in valid_prot_files:
            whitelist_errors.append(f"HALLUCINATED_RECEPTOR_CHAIN_FILE:{fn}")
    for fn in excl_files:
        if fn not in valid_prot_files:
            whitelist_errors.append(f"HALLUCINATED_EXCLUDED_CHAIN_FILE:{fn}")

    overlap_chains = set(rec_files) & set(excl_files)
    if overlap_chains:
        whitelist_errors.append(f"RECEPTOR_EXCLUDED_CHAIN_OVERLAP:{sorted(overlap_chains)}")

    # 2. Retained receptor component whitelist checks
    retained = list(decision.get("retain_in_receptor_components") or [])
    retained_files: set[str] = set()
    for item in retained:
        if not isinstance(item, dict):
            continue
        fn = str(item.get("filename") or "")
        cid = str(item.get("component_id") or "").upper()
        if fn not in valid_comp_files:
            whitelist_errors.append(f"HALLUCINATED_RETAINED_COMPONENT_FILE:{fn}")
        else:
            retained_files.add(fn)
            real_cid = str(comp_by_file.get(fn) or "").upper()
            if real_cid and cid != real_cid:
                whitelist_errors.append(
                    f"RETAINED_COMPONENT_CCD_MISMATCH:{fn}:decision={cid}!=actual={real_cid}"
                )

    # 3. Pharmacological ligand whitelist & scientific checks
    lig_obj = decision.get("ligand_component_file")
    lig_fn: str | None = None
    if isinstance(lig_obj, dict):
        lig_fn = str(lig_obj.get("filename") or "")
        lig_cid = str(lig_obj.get("component_id") or "").upper()
        if lig_fn not in valid_comp_files:
            whitelist_errors.append(f"HALLUCINATED_LIGAND_FILE:{lig_fn}")
        else:
            real_cid = str(comp_by_file.get(lig_fn) or "").upper()
            if real_cid and lig_cid != real_cid:
                whitelist_errors.append(
                    f"LIGAND_CCD_MISMATCH:{lig_fn}:decision={lig_cid}!=actual={real_cid}"
                )
        if lig_fn in retained_files:
            whitelist_errors.append(f"LIGAND_RETAINED_OVERLAP:{lig_fn}")

        # Scientific business guardrails (unless explicit HUMAN_OVERRIDE)
        is_human = decision.get("decision_source") == "HUMAN_OVERRIDE"
        if not is_human:
            if lig_cid in ORGANIC_COFACTOR_IDS:
                scientific_errors.append(
                    f"COFACTOR_MISCLASSIFIED_AS_DRUG_LIGAND:{lig_cid}({lig_fn})"
                )
            elif lig_cid in (SOLVENT_BUFFER_ADDITIVE_IDS | INORGANIC_PROBE_IONS | CATALYTIC_OR_STRUCTURAL_METALS | GLYCAN_LIPID_IDS):
                scientific_errors.append(
                    f"BUFFER_ION_OR_ADDITIVE_MISCLASSIFIED_AS_DRUG_LIGAND:{lig_cid}({lig_fn})"
                )

    # 4. Pocket evidence files whitelist check
    for pe in decision.get("pocket_evidence_files") or []:
        if not isinstance(pe, dict):
            continue
        fn = str(pe.get("filename") or "")
        if fn not in all_valid_files:
            whitelist_errors.append(f"HALLUCINATED_POCKET_EVIDENCE_FILE:{fn}")

    # 5. Target UniProt chain presence check (when ACCEPT)
    target_acc = evidence_package.get("target_uniprot_id")
    prot_meta = {
        c["filename"]: c for c in (evidence_package.get("protein_chain_files") or [])
    }
    dec_status = str(decision.get("decision_status") or "REJECT")
    if dec_status == "ACCEPT":
        if not rec_files:
            scientific_errors.append("ACCEPT_WITH_EMPTY_RECEPTOR_CHAIN_FILES")
        elif target_acc and any(prot_meta.get(fn, {}).get("maps_to_target_uniprot") for fn in valid_prot_files):
            if not any(prot_meta.get(fn, {}).get("maps_to_target_uniprot") for fn in rec_files):
                scientific_errors.append(
                    f"NO_TARGET_UNIPROT_CHAIN_IN_RECEPTOR:{target_acc}"
                )
        if bool(decision.get("needs_human_review")):
            warnings.append("NEEDS_HUMAN_REVIEW_TRUE_DOWNGRADED_TO_NEEDS_REVIEW")

    # 6. Check for hallucinated PMID in Mode B literature references
    lit = evidence_package.get("literature") or {}
    real_pmid = str(lit.get("pmid") or "").strip()
    if decision.get("decision_source") == "LLM_MODE_B" and real_pmid:
        for ref in decision.get("evidence_refs") or []:
            if not isinstance(ref, dict):
                continue
            if ref.get("source_type") == "PRIMARY_LITERATURE_PMID":
                cited = str(ref.get("ref_id") or "").replace("PMID:", "").strip()
                if cited and real_pmid not in cited:
                    whitelist_errors.append(
                        f"HALLUCINATED_PMID_REFERENCE:cited={cited!r}!=actual={real_pmid!r}"
                    )

    # 7. Check missing mutant warning on active-site mutant structures when obvious
    if not decision.get("evidence_refs"):
        warnings.append("EMPTY_EVIDENCE_REFS")

    schema_valid = len(schema_errors) == 0
    whitelist_valid = len(whitelist_errors) == 0
    scientific_valid = len(scientific_errors) == 0
    overall_valid = schema_valid and whitelist_valid and scientific_valid

    if not schema_valid or not whitelist_valid or not scientific_valid:
        effective_status = "REJECT" if not (schema_valid and whitelist_valid) else "NEEDS_REVIEW"
    elif dec_status == "REJECT":
        effective_status = "REJECT"
    elif dec_status == "NEEDS_REVIEW" or bool(decision.get("needs_human_review")):
        effective_status = "NEEDS_REVIEW"
    else:
        effective_status = "ACCEPT"

    return {
        "schema_valid": schema_valid,
        "whitelist_valid": whitelist_valid,
        "scientific_valid": scientific_valid,
        "overall_valid": overall_valid,
        "effective_decision_status": effective_status,
        "schema_errors": schema_errors,
        "whitelist_errors": whitelist_errors,
        "scientific_errors": scientific_errors,
        "warnings": warnings,
    }
