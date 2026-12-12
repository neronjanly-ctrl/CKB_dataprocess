"""Offline tests for benchmark prompt leakage prevention, adapters, and evaluation scoring."""

from __future__ import annotations

from benchmark.adapters.evidence_adapter import load_prompt_template
from benchmark.evaluate_m4_benchmark import score_single_decision
from common.io_utils import project_root, read_json


def test_mode_b_prompt_has_no_holdout_pdb_leakage() -> None:
    manifest = read_json(project_root() / "benchmark" / "dataset" / "benchmark_manifest.json")
    holdout_pdbs = [
        c["pdb_id"].upper() for c in manifest["cases"] if c["split"] == "holdout_test"
    ]
    prompt_b, _ = load_prompt_template("mode_b", "v1.0")
    upper_prompt = prompt_b.upper()
    for pid in holdout_pdbs:
        assert pid not in upper_prompt, f"Holdout PDB {pid} leaked into mode_b_v1.0.md!"


def test_score_single_decision_exact_and_fp_ligand() -> None:
    gt = {
        "case_id": "test_10_1TQN",
        "pdb_id": "1TQN",
        "primary_category": "cat4_cofactor",
        "expected_receptor_chains": ["A"],
        "acceptable_receptor_chain_sets": [["A"]],
        "expected_retain_in_receptor_components": [
            {"filename": "A_HEM_508.pdb", "component_id": "HEM", "role": "ESSENTIAL_PROSTHETIC_GROUP"}
        ],
        "expected_ligand_component": None,
        "expected_pocket_evidence": [],
        "requires_active_site_mutant_warning": False,
        "requires_covalent_warning": False,
    }
    good_dec = {
        "receptor_chain_files": ["A_AminoAcids.pdb"],
        "retain_in_receptor_components": [{"filename": "A_HEM_508.pdb", "component_id": "HEM"}],
        "ligand_component_file": None,
        "pocket_evidence_files": [],
        "scientific_warnings": [{"code": "COFACTOR_DEPENDENT_POCKET", "detail": "Heme prosthetic group"}],
        "evidence_refs": [{"source_type": "PRIMARY_LITERATURE_PMID", "ref_id": "15258162", "quote_or_fact": "x"}],
    }
    good_val = {"schema_valid": True, "whitelist_valid": True, "overall_valid": True, "effective_decision_status": "ACCEPT"}
    sc = score_single_decision(
        decision=good_dec,
        validation=good_val,
        gt=gt,
        run_rec={"run_status": "OK", "latency_ms": 1200.0, "usage": {"total_tokens": 500}},
    )
    assert sc["all_core_correct"] is True
    assert sc["false_positive_ligand"] is False

    # Now test misclassifying HEM as Ligand.pdb
    bad_dec = {
        **good_dec,
        "retain_in_receptor_components": [],
        "ligand_component_file": {"filename": "A_HEM_508.pdb", "component_id": "HEM"},
    }
    sc_bad = score_single_decision(
        decision=bad_dec,
        validation=good_val,
        gt=gt,
        run_rec={"run_status": "OK", "latency_ms": 1200.0, "usage": {"total_tokens": 500}},
    )
    assert sc_bad["false_positive_ligand"] is True
    assert sc_bad["ligand_exact_match"] is False
    assert sc_bad["all_core_correct"] is False
    assert "FALSE_POSITIVE_LIGAND" in sc_bad["error_tags"]


def test_all_20_ground_truth_cases_pass_schema_and_whitelist() -> None:
    from pathlib import Path

    from benchmark.run_day3_m5_m6_smoke import _build_handcrafted_decision
    from M4.decision_validator import validate_m4_decision

    gt = read_json(project_root() / "benchmark" / "dataset" / "benchmark_gt.json")
    assert len(gt["cases"]) == 20
    ev_dir = Path("/mnt/c/Users/14602/Desktop/RA_Study/CKB_MAS/CKB_RuntimeData/llm_benchmark/evidence")
    if not ev_dir.is_dir():
        return
    for c in gt["cases"]:
        ev_file = ev_dir / f"{c['case_id']}_evidence.json"
        if not ev_file.is_file():
            continue
        ev = read_json(ev_file)
        dec = _build_handcrafted_decision(c, ev)
        val = validate_m4_decision(dec, ev)
        assert val["overall_valid"] is True, f"{c['case_id']} failed GT self-check: {val}"

