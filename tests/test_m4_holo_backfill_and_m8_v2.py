"""TDD tests for CKB_process_v2 M4 sequential Holo-only backfill and M8 v2 clean assembly.

Tests exercise public seams only:
- M4.holo_selector.is_valid_accepted_holo_decision
- M4.holo_selector.select_accepted_holo_models_for_target
- M8.workload_assembler.assemble_gcp_workloads (holo_only_mode=True)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest
from common.io_utils import load_config, sha256_file, write_json
from M4.holo_selector import (
    select_accepted_holo_models_for_target,
)
from M8.workload_assembler import assemble_gcp_workloads


def _write_fake_m4_outputs(
    struct_dir: Path,
    pdb_id: str,
    *,
    effective_status: str = "ACCEPT",
    with_ligand: bool = True,
    needs_review: bool = False,
    ligand_ccd: str = "DRG",
) -> dict[str, Any]:
    dec_dir = struct_dir / "decisions"
    out_dir = struct_dir / "output"
    dec_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    aa = out_dir / "AminoAcids.pdb"
    aa.write_text("ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\nEND\n", encoding="utf-8")
    write_json(dec_dir / "evidence_package.json", {"pdb_id": pdb_id, "target_uniprot_id": "P99999"})
    write_json(dec_dir / "m4_decision.json", {"pdb_id": pdb_id, "decision_status": effective_status})
    write_json(dec_dir / "validation_report.json", {"overall_valid": effective_status == "ACCEPT"})

    lig_meta = None
    if with_ligand:
        lig = out_dir / "Ligand.pdb"
        lig.write_text(f"HETATM    1  C1  {ligand_ccd:>3s} A 301      12.000  12.000  12.000  1.00 20.00           C\nEND\n", encoding="utf-8")
        lig_meta = {
            "path": str(lig.resolve()),
            "sha256": sha256_file(lig),
            "size_bytes": lig.stat().st_size,
            "component_id": ligand_ccd,
            "ccd_name": f"DRUG {ligand_ccd}",
        }

    rec = {
        "pdb_id": pdb_id,
        "status": "COMPLETED",
        "curation_mode": "hybrid_llm_mode_b",
        "decision_source": "LLM_MODE_B",
        "effective_decision_status": effective_status,
        "needs_human_review": needs_review,
        "selected_chain_id": "A",
        "selected_chain_ids": ["A"],
        "ligand_status": "CONFIRMED" if with_ligand else "NO_CONFIRMED_COCRYSTAL_LIGAND",
        "site_evidence_tier": "TIER1_COCRYSTAL_DRUG_LIGAND" if with_ligand else "TIER4_TRUE_APO_BLIND_CAVITY",
        "structure_state": "HOLO" if with_ligand else "APO",
        "amino_acids_pdb": {
            "path": str(aa.resolve()),
            "sha256": sha256_file(aa),
            "size_bytes": aa.stat().st_size,
        },
        "ligand_pdb": lig_meta,
    }
    write_json(dec_dir / "structure_decision.json", rec)
    return rec


def test_holo_backfill_skips_m2_failed_reject_needs_review_and_apo_and_stops_at_3(tmp_path: Path) -> None:
    cfg = load_config()
    # 7 candidate Holos in M3 queue:
    # 1. 1M2F -> M2 download fails -> M2_FAILED (NOT M4 REJECT!), continues to #2
    # 2. 2REJ -> M4 REJECT -> continues to #3
    # 3. 3REV -> M4 NEEDS_REVIEW -> continues to #4
    # 4. 4APO -> M4 ACCEPT but NO_CONFIRMED_COCRYSTAL_LIGAND -> rejected for Holo, continues to #5
    # 5. 5OK1 -> M4 ACCEPT Holo #1
    # 6. 6OK2 -> M4 ACCEPT Holo #2
    # 7. 7OK3 -> M4 ACCEPT Holo #3 -> STOPS HERE!
    # 8. 8EXT -> MUST NOT be downloaded or run through M4 (quota of 3 reached!)
    queue = [
        {"pdb_id": pid, "holo_rank": i, "top10_rank": i, "coverage_tier": "HIGH", "resolution_angstrom": 1.5 + 0.1 * i, "experimental_method": "X-RAY", "mapped_residues": 300, "sifts_chains": []}
        for i, pid in enumerate(["1M2F", "2REJ", "3REV", "4APO", "5OK1", "6OK2", "7OK3", "8EXT"], start=1)
    ]
    m3_pool = {
        "target_label": "TGT",
        "uniprot_id": "P99999",
        "top10_count": 8,
        "candidate_holo_count": len(queue),
        "candidate_holo_queue": queue,
    }

    m2_called: list[str] = []
    m4_called: list[str] = []

    def fake_m2_runner(*, target_label: str, pdb_id: str, stage_dir: Path, config: dict[str, Any]) -> dict[str, Any]:
        m2_called.append(pdb_id)
        if pdb_id == "1M2F":
            return {"pdb_id": pdb_id, "status": "FAILED", "failure_reason": "PDBGET_404"}
        return {"pdb_id": pdb_id, "status": "COMPLETED", "m2_root": str(stage_dir), "original_pdb": {"filename": f"{pdb_id}.pdb"}}

    def fake_m4_runner(*, target_label: str, uniprot_id: str | None, selected_entry: dict[str, Any], struct_out_dir: Path, cache_dir: Path, config: dict[str, Any]) -> dict[str, Any]:
        pid = selected_entry["pdb_id"]
        m4_called.append(pid)
        if pid == "2REJ":
            return _write_fake_m4_outputs(struct_out_dir, pid, effective_status="REJECT", with_ligand=True)
        if pid == "3REV":
            return _write_fake_m4_outputs(struct_out_dir, pid, effective_status="NEEDS_REVIEW", with_ligand=True, needs_review=True)
        if pid == "4APO":
            return _write_fake_m4_outputs(struct_out_dir, pid, effective_status="ACCEPT", with_ligand=False)
        return _write_fake_m4_outputs(struct_out_dir, pid, effective_status="ACCEPT", with_ligand=True, ligand_ccd=f"L{pid[-2:]}")

    res = select_accepted_holo_models_for_target(
        target_label="TGT",
        uniprot_id="P99999",
        m3_pool=m3_pool,
        m2_stage_dir=tmp_path / "M2" / "TGT",
        m4_stage_dir=tmp_path / "M4" / "TGT",
        cache_dir=tmp_path / "cache",
        config=cfg,
        m2_runner=fake_m2_runner,
        m4_runner=fake_m4_runner,
    )

    assert res["target_holo_status"] == "HAS_HOLO_MODELS"
    assert res["accepted_holo_count"] == 3
    assert [s["pdb_id"] for s in res["structures"]] == ["5OK1", "6OK2", "7OK3"]
    assert [s["rank"] for s in res["structures"]] == [1, 2, 3]
    # 8EXT MUST NOT be touched once 3 ACCEPT Holos are found
    assert "8EXT" not in m2_called
    assert "8EXT" not in m4_called
    # 1M2F failed in M2 so M4 MUST NOT be called on it, and trace MUST record M2_FAILED (not M4 REJECT)
    assert "1M2F" not in m4_called
    traces = {t["pdb_id"]: t for t in res["candidate_traces"]}
    assert traces["1M2F"]["m2_status"] == "M2_FAILED"
    assert traces["1M2F"]["m4_status"] == "SKIPPED_DUE_TO_M2_FAILED"
    assert traces["2REJ"]["holo_rejection_reason"] == "M4_REJECT"
    assert traces["3REV"]["holo_rejection_reason"] == "M4_NEEDS_REVIEW"
    assert traces["4APO"]["holo_rejection_reason"] == "M4_NO_CONFIRMED_LIGAND_APO"
    assert traces["8EXT"]["m2_status"] == "SKIPPED_AFTER_QUOTA_REACHED"


def test_holo_backfill_allows_zero_holos_with_no_apo_backfill(tmp_path: Path) -> None:
    cfg = load_config()
    m3_pool = {
        "target_label": "ZERO",
        "uniprot_id": "P88888",
        "top10_count": 3,
        "candidate_holo_count": 0,
        "candidate_holo_queue": [],
    }
    res = select_accepted_holo_models_for_target(
        target_label="ZERO",
        uniprot_id="P88888",
        m3_pool=m3_pool,
        m2_stage_dir=tmp_path / "M2" / "ZERO",
        m4_stage_dir=tmp_path / "M4" / "ZERO",
        cache_dir=tmp_path / "cache",
        config=cfg,
        m2_runner=lambda **kw: (_ for _ in ()).throw(AssertionError("Must not call M2")),
        m4_runner=lambda **kw: (_ for _ in ()).throw(AssertionError("Must not call M4")),
    )
    assert res["accepted_holo_count"] == 0
    assert res["structures"] == []
    assert res["target_holo_status"] == "NO_HOLO_MODELS"
    assert res["zero_holo_reason"] == "NO_CANDIDATE_HOLO_IN_TOP10"


def test_m8_v2_holo_only_enforces_clean_dir_rejects_apo_and_reports_zero_holo(tmp_path: Path) -> None:
    cfg = load_config()
    # Prepare one valid Holo target payload and one 0-Holo target
    m6_payload = tmp_path / "m6_1ok1" / "payload"
    m6_payload.mkdir(parents=True)
    for fn, txt in {
        "AminoAcids.pdb": "ATOM      1  CA  ALA A   1      10.000  10.000  10.000\nEND\n",
        "AminoAcids_fixed.pdb": "ATOM      1  CA  ALA A   1      10.000  10.000  10.000\nEND\n",
        "AminoAcids.mol2": "@<TRIPOS>MOLECULE\n",
        "AminoAcids_fixed.pdbqt": "ATOM      1  CA  ALA A   1      10.000  10.000  10.000\n",
        "Ligand.pdb": "HETATM    1  C1  DRG A 301      12.000  12.000  12.000\nEND\n",
        "Ligand.pdbqt": "HETATM    1  C1  DRG A 301      12.000  12.000  12.000\n",
        "Pocket.mol2": "@<TRIPOS>MOLECULE\n",
        "Pocket.conf": "center_x = 12\ncenter_y = 12\ncenter_z = 12\nsize_x = 20\nsize_y = 20\nsize_z = 20\n",
        "Rendering.png": "PNG",
    }.items():
        (m6_payload / fn).write_text(txt, encoding="utf-8")

    target_results = [
        {
            "target_label": "GOOD",
            "uniprot_id": "P11111",
            "m4_manifest": {
                "target_holo_status": "HAS_HOLO_MODELS",
                "structures": [
                    {
                        "pdb_id": "1OK1",
                        "rank": 1,
                        "decision_source": "LLM_MODE_B",
                        "curation_mode": "hybrid_llm_mode_b",
                        "effective_decision_status": "ACCEPT",
                        "site_evidence_tier": "TIER1_COCRYSTAL_DRUG_LIGAND",
                        "structure_state": "HOLO",
                        "needs_human_review": False,
                        "selected_chain_id": "A",
                        "selected_chain_ids": ["A"],
                        "ligand_pdb": {"component_id": "DRG"},
                    }
                ],
            },
            "m6_manifest": {
                "structures": [
                    {"pdb_id": "1OK1", "rank": 1, "has_ligand": True, "status": "PAYLOAD_VALIDATED", "payload_dir": str(m6_payload)}
                ]
            },
            "m7_manifest": {"status": "NO_DATA", "properties": {"ProteinSymbol": "GOOD", "OrganismSymbol": "HUMAN", "UniProtId": "P11111"}},
        },
        {
            "target_label": "ZERO",
            "uniprot_id": "P22222",
            "m4_manifest": {
                "target_holo_status": "NO_HOLO_MODELS",
                "zero_holo_reason": "NO_CANDIDATE_HOLO_IN_TOP10",
                "structures": [],
            },
            "m6_manifest": {"structures": []},
            "m7_manifest": {"status": "NO_DATA", "properties": {"ProteinSymbol": "ZERO", "OrganismSymbol": "HUMAN", "UniProtId": "P22222"}},
        },
    ]

    # Non-empty output directory MUST be rejected when require_empty_output=True
    dirty_out = tmp_path / "dirty_workloads"
    dirty_out.mkdir()
    (dirty_out / "stale_v1.txt").write_text("stale", encoding="utf-8")
    with pytest.raises(ValueError):
        assemble_gcp_workloads(
            target_results=target_results,
            output_workloads_dir=dirty_out,
            config=cfg,
            holo_only_mode=True,
            require_empty_output=True,
        )

    # Clean empty output dir succeeds and reports 1 Holo target + 1 zero-Holo target
    clean_out = tmp_path / "clean_workloads"
    clean_out.mkdir()
    m8_res = assemble_gcp_workloads(
        target_results=target_results,
        output_workloads_dir=clean_out,
        config=cfg,
        holo_only_mode=True,
        require_empty_output=True,
    )
    man = m8_res["manifest"]
    assert man["holo_only_mode"] is True
    assert man["total_holo_models"] == 1
    assert man["targets_with_holo_count"] == 1
    assert man["zero_holo_target_count"] == 1
    assert man["zero_holo_targets"][0]["input_label"] == "ZERO"
    assert man["zero_holo_targets"][0]["zero_holo_reason"] == "NO_CANDIDATE_HOLO_IN_TOP10"
    assert man["m8_config_signature"]

    # An Apo or NEEDS_REVIEW model sneaking into holo_only_mode MUST raise ValueError!
    bad_results = [dict(target_results[0])]
    bad_results[0]["m6_manifest"] = {
        "structures": [
            {"pdb_id": "1OK1", "rank": 1, "has_ligand": False, "status": "PAYLOAD_VALIDATED", "payload_dir": str(m6_payload)}
        ]
    }
    bad_out = tmp_path / "bad_workloads"
    bad_out.mkdir()
    with pytest.raises(ValueError):
        assemble_gcp_workloads(
            target_results=bad_results,
            output_workloads_dir=bad_out,
            config=cfg,
            holo_only_mode=True,
            require_empty_output=True,
        )
