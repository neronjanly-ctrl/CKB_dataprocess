"""TDD tests for R1 (unified v1/v2 funnel metrics) and R2 (provenance-verified reuse audit).

Tests exercise public seams strictly:
- common.experiment_metrics.evaluate_pipeline_funnel
- common.reuse_audit.verify_v1_m2_structure / verify_v1_m4_structure / verify_v1_m5_m6_structure / audit_v2_reuse_plan
"""

from __future__ import annotations

import hashlib
import json
import shutil
import struct
from pathlib import Path
from typing import Any

from common.io_utils import load_config, project_root, sha256_file, write_json

# ---------------------------------------------------------------------------
# R1 Tests: Unified multi-layer funnel metrics (independent spec expectations)
# ---------------------------------------------------------------------------


def test_r1_funnel_separates_has_ligand_accept_needs_review_apo_and_shared_pdb() -> None:
    from common.experiment_metrics import evaluate_pipeline_funnel

    targets_64 = [f"T{i:02d}" for i in range(1, 65)]
    records = [
        # T01: 1 strict ACCEPT Holo that completes all layers including RMSD
        {
            "target_label": "T01", "pdb_id": "1ABC", "selected_chain_id": "A", "ligand_ccd_id": "DR1",
            "has_ligand_pdbqt": True, "m4_status": "COMPLETED", "effective_decision_status": "ACCEPT",
            "ligand_status": "CONFIRMED", "needs_human_review": False, "curation_mode": "hybrid_llm_mode_b",
            "m5_validated": True, "m6_validated": True, "m8_assembled": True,
            "redock_status": "ok", "top1_rmsd_a": 1.2, "min_rmsd_top5_a": 0.9,
        },
        # T01: 1 model with Ligand.pdbqt but NEEDS_REVIEW -> counted in has_ligand_file & needs_review, NOT strict ACCEPT!
        {
            "target_label": "T01", "pdb_id": "2REV", "selected_chain_id": "A", "ligand_ccd_id": "HEM",
            "has_ligand_pdbqt": True, "m4_status": "COMPLETED", "effective_decision_status": "NEEDS_REVIEW",
            "ligand_status": "CONFIRMED", "needs_human_review": True, "curation_mode": "hybrid_deterministic_fallback",
            "m5_validated": True, "m6_validated": True, "m8_assembled": True,
            "redock_status": "ok", "top1_rmsd_a": 3.5, "min_rmsd_top5_a": 2.1,
        },
        # T02: ACCEPT APO (no ligand) -> MUST NOT enter strict ACCEPT Holo!
        {
            "target_label": "T02", "pdb_id": "3APO", "selected_chain_id": "A", "ligand_ccd_id": "",
            "has_ligand_pdbqt": False, "m4_status": "COMPLETED", "effective_decision_status": "ACCEPT",
            "ligand_status": "NO_CONFIRMED_COCRYSTAL_LIGAND", "needs_human_review": False, "curation_mode": "hybrid_llm_mode_b",
            "m5_validated": True, "m6_validated": True, "m8_assembled": True,
            "redock_status": "", "top1_rmsd_a": None, "min_rmsd_top5_a": None,
        },
        # T03: Same PDB 1ABC as T01 (shared across different targets) -> counted as separate target/PDB model, deduplicated in unique_pdb_count!
        # Also redocking failed -> stops at M8 assembled, does NOT enter redock_completed!
        {
            "target_label": "T03", "pdb_id": "1ABC", "selected_chain_id": "B", "ligand_ccd_id": "DR1",
            "has_ligand_pdbqt": True, "m4_status": "COMPLETED", "effective_decision_status": "ACCEPT",
            "ligand_status": "CONFIRMED", "needs_human_review": False, "curation_mode": "hybrid_deterministic_fast_path",
            "m5_validated": True, "m6_validated": True, "m8_assembled": True,
            "redock_status": "failed", "top1_rmsd_a": None, "min_rmsd_top5_a": None,
        },
        # T03: strict ACCEPT Holo whose M6 failed -> enters m4_strict_accept_holo, drops before m5_m6_complete!
        {
            "target_label": "T03", "pdb_id": "4M6F", "selected_chain_id": "A", "ligand_ccd_id": "DR2",
            "has_ligand_pdbqt": False, "m4_status": "COMPLETED", "effective_decision_status": "ACCEPT",
            "ligand_status": "CONFIRMED", "needs_human_review": False, "curation_mode": "hybrid_llm_mode_b",
            "m5_validated": True, "m6_validated": False, "m8_assembled": False,
            "redock_status": "", "top1_rmsd_a": None, "min_rmsd_top5_a": None,
        },
    ]

    funnel = evaluate_pipeline_funnel(records=records, all_target_labels=targets_64)
    layers = funnel["layers"]

    assert layers["has_ligand_file"]["model_count"] == 3
    assert layers["has_ligand_file"]["unique_target_count"] == 2
    assert layers["has_ligand_file"]["target_denominator"] == 64

    # Strict ACCEPT Holo: T01/1ABC, T03/1ABC, T03/4M6F = 3 models, 2 targets, 2 unique PDBs (1ABC shared)
    assert layers["m4_strict_accept_holo"]["model_count"] == 3
    assert layers["m4_strict_accept_holo"]["unique_target_count"] == 2
    assert layers["m4_strict_accept_holo"]["unique_pdb_count"] == 2

    # NEEDS_REVIEW with ligand reported separately, never summed into strict ACCEPT
    assert funnel["has_ligand_but_needs_review"]["model_count"] == 1
    assert funnel["has_ligand_but_needs_review"]["models"][0]["pdb_id"] == "2REV"

    # M5/M6 complete: T01/1ABC, T03/1ABC (4M6F dropped)
    assert layers["m5_m6_complete_holo"]["model_count"] == 2
    assert layers["m8_assembled_holo"]["model_count"] == 2
    # Redock & RMSD: only T01/1ABC (T03/1ABC failed redock)
    assert layers["redock_completed"]["model_count"] == 1
    assert layers["rmsd_computed"]["model_count"] == 1
    assert len(funnel["target_status_rows"]) == 64


# ---------------------------------------------------------------------------
# R2 Tests: 6 independent provenance scenarios (Section 4)
# ---------------------------------------------------------------------------


def _build_synthetic_v1_bundle(
    root: Path,
    *,
    cfg: dict[str, Any],
    target: str = "TGT1",
    pdb_id: str = "1OKK",
    include_m5_logs: bool = True,
    include_m6_provenance: bool = True,
    include_llm_cache: bool = True,
    mode: str = "hybrid_llm_mode_b",
) -> tuple[Path, Path]:
    """Create a complete synthetic v1 workspace + runtime root with full historical logs & cache."""
    from benchmark.adapters.evidence_adapter import build_mode_b_messages
    from common.llm_router import load_models_config

    v1_ws = root / "v1_ws"
    v1_rt = root / "v1_rt"
    llm_cache_dir = v1_rt / "llm_benchmark" / "cache"
    llm_cache_dir.mkdir(parents=True, exist_ok=True)

    # M2 files
    m2_dir = v1_ws / "M2" / target
    pdb_dir = m2_dir / "downloaded_raw" / target / pdb_id
    pdb_dir.mkdir(parents=True, exist_ok=True)
    orig = pdb_dir / f"{pdb_id}.pdb"
    chain = pdb_dir / "A_AminoAcids.pdb"
    comp = pdb_dir / "A_DRG_301.pdb"
    orig.write_text("ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\nEND\n", encoding="utf-8")
    chain.write_text("ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\nEND\n", encoding="utf-8")
    comp.write_text("HETATM    1  C1  DRG A 301      12.000  12.000  12.000  1.00 20.00           C\nEND\n", encoding="utf-8")

    write_json(
        m2_dir / "environment_audit.json",
        {
            "status": "READY",
            "ready": True,
            "image": cfg["docker"]["mccs_image"],
            "image_id": "sha256:fake_mccs_image_id",
        },
    )
    m2_rec = {
        "pdb_id": pdb_id,
        "status": "COMPLETED",
        "original_pdb": {"filename": orig.name, "relative_path": orig.relative_to(m2_dir).as_posix(), "size_bytes": orig.stat().st_size, "sha256": sha256_file(orig)},
        "protein_chain_files": [{"filename": chain.name, "relative_path": chain.relative_to(m2_dir).as_posix(), "size_bytes": chain.stat().st_size, "sha256": sha256_file(chain)}],
        "component_files": [{"filename": comp.name, "relative_path": comp.relative_to(m2_dir).as_posix(), "size_bytes": comp.stat().st_size, "sha256": sha256_file(comp), "chain_id": "A", "component_id": "DRG"}],
    }
    write_json(m2_dir / "m2_manifest.json", {"stage": "M2", "target_label": target, "status": "COMPLETED", "structures": [m2_rec]})

    # M4 files
    m4_sdir = v1_ws / "M4" / target / "structures" / pdb_id
    dec_dir = m4_sdir / "decisions"
    out_dir = m4_sdir / "output"
    dec_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    aa_p = out_dir / "AminoAcids.pdb"
    lig_p = out_dir / "Ligand.pdb"
    aa_p.write_text(chain.read_text(encoding="utf-8"), encoding="utf-8")
    lig_p.write_text(comp.read_text(encoding="utf-8"), encoding="utf-8")

    ev_pkg: dict[str, Any] = {
        "schema_version": "1.0",
        "collected_at": "2026-12-09T00:00:00Z",
        "case_id": f"{target}_{pdb_id}",
        "pdb_id": pdb_id,
        "target_label": target,
        "target_uniprot_id": "P12345",
        "rcsb_metadata": {"title": "Test", "experimental_method": "X-RAY", "resolution_angstrom": 1.5},
        "biological_assemblies": [],
        "protein_chain_files": [
            {
                "filename": "A_AminoAcids.pdb",
                "chain_id": "A",
                "residue_count": 1,
                "heavy_atom_count": 1,
                "is_short_peptide": False,
                "maps_to_target_uniprot": True,
                "explicit_target_residue_count": 1,
                "detected_fusion_uniprot_ids": [],
                "other_uniprot_ids": [],
                "sifts_mappings": [],
                "entity_description": "Test",
            }
        ],
        "inter_chain_contacts": [],
        "component_files": [
            {
                "filename": "A_DRG_301.pdb",
                "chain_id": "A",
                "component_id": "DRG",
                "res_seq_hint": "301",
                "heavy_atom_count": 1,
                "carbon_count": 1,
                "preliminary_class": "DRUG_LIKE_OR_SMALL_MOLECULE",
                "ccd_name": "TEST DRUG",
                "contacts_by_chain": [],
                "max_contacted_residues_5A": 6,
                "covalent_links": [],
            }
        ],
        "covalent_links": [],
        "engineered_mutations": [],
        "literature": None,
        "complexity_signals": [],
        "is_simple_single_chain_holo": mode == "hybrid_deterministic_fast_path",
        "whitelist": {
            "protein_chain_files": ["A_AminoAcids.pdb"],
            "component_files": ["A_DRG_301.pdb"],
            "chain_ids": ["A"],
            "component_by_file": {"A_DRG_301.pdb": "DRG"},
        },
    }
    ev_pkg["evidence_sha256"] = hashlib.sha256(
        json.dumps({k: v for k, v in ev_pkg.items() if k != "collected_at"}, sort_keys=True, ensure_ascii=False).encode("utf-8")
    ).hexdigest()
    write_json(dec_dir / "evidence_package.json", ev_pkg)

    m4_cfg = cfg["m4_llm"]
    profile = m4_cfg["default_profile"]
    prompt_ver = m4_cfg["prompt_version"]
    max_tokens = int(m4_cfg["max_tokens"])
    models_cfg = load_models_config()
    model_id = str(models_cfg["models"][profile]["model_id"])

    case_stub = {"case_id": ev_pkg["case_id"], "pdb_id": pdb_id, "target_label": target, "target_uniprot_id": "P12345"}
    messages, _, prompt_sha = build_mode_b_messages(case=case_stub, evidence=ev_pkg, prompt_version=prompt_ver)

    m4_dec = {
        "pdb_id": pdb_id,
        "target_uniprot_id": "P12345",
        "decision_source": "LLM_MODE_B",
        "decision_status": "ACCEPT",
        "receptor_chain_files": ["A_AminoAcids.pdb"],
        "retain_in_receptor_components": [],
        "ligand_component_file": {"filename": "A_DRG_301.pdb", "component_id": "DRG"},
    }
    write_json(dec_dir / "m4_decision.json", m4_dec)
    write_json(dec_dir / "validation_report.json", {"overall_valid": True, "effective_decision_status": "ACCEPT"})
    write_json(dec_dir / "receptor_decision.json", {"pdb_id": pdb_id, "stripped_fusion_atom_count": 0})
    write_json(dec_dir / "ligand_decision.json", {"pdb_id": pdb_id, "status": "CONFIRMED", "selected_ligand": m4_dec["ligand_component_file"]})
    write_json(
        dec_dir / "structure_decision.json",
        {
            "pdb_id": pdb_id,
            "status": "COMPLETED",
            "curation_mode": mode,
            "decision_source": "LLM_MODE_B" if mode == "hybrid_llm_mode_b" else "RULE",
            "llm_profile": profile,
            "prompt_version": prompt_ver,
            "prompt_sha256": prompt_sha,
            "effective_decision_status": "ACCEPT",
            "needs_human_review": False,
            "selected_chain_id": "A",
            "ligand_status": "CONFIRMED",
            "amino_acids_pdb": {"path": str(aa_p), "sha256": sha256_file(aa_p), "size_bytes": aa_p.stat().st_size},
            "ligand_pdb": {"path": str(lig_p), "sha256": sha256_file(lig_p), "size_bytes": lig_p.stat().st_size, "component_id": "DRG"},
        },
    )

    if include_llm_cache and mode == "hybrid_llm_mode_b":
        fp = {
            "profile": profile,
            "model_id": model_id,
            "mode": "mode_b",
            "prompt_version": prompt_ver,
            "schema_version": "1.0",
            "case_id": pdb_id,
            "evidence_hash": "",
            "messages": messages,
            "temperature": 0.0,
            "max_tokens": max_tokens,
            "expect_json": True,
            "enable_search": False,
            "extra_body": {},
            "replicate_id": 1,
            "cache_tag": f"prod_mode_b_{prompt_ver}",
        }
        ck = hashlib.sha256(json.dumps(fp, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()
        write_json(
            llm_cache_dir / f"{profile}_mode_b_r1_{ck[:20]}.json",
            {
                "profile": profile,
                "provider": models_cfg["models"][profile]["provider"],
                "requested_model_id": model_id,
                "response_model_id": model_id,
                "model_id": model_id,
                "mode": "mode_b",
                "case_id": pdb_id,
                "prompt_version": prompt_ver,
                "schema_version": "1.0",
                "parsed_json": m4_dec,
            },
        )

    # M5 files + historical SPL/log
    m5_sdir = v1_ws / "M5" / target / "structures" / pdb_id
    (m5_sdir / "output").mkdir(parents=True, exist_ok=True)
    (m5_sdir / "workdir").mkdir(parents=True, exist_ok=True)
    (m5_sdir / "logs").mkdir(parents=True, exist_ok=True)
    poc_p = m5_sdir / "output" / "Pocket.mol2"
    poc_p.write_text("@<TRIPOS>MOLECULE\npocket\n", encoding="utf-8")
    shutil.copy2(aa_p, m5_sdir / "workdir" / "AminoAcids.pdb")
    shutil.copy2(lig_p, m5_sdir / "workdir" / "Ligand.pdb")
    if include_m5_logs:
        h_mode = cfg["sybyl"]["receptor_hydrogen_mode"]
        thresh = cfg["sybyl"]["protomol_threshold"]
        bloat = cfg["sybyl"]["protomol_bloat"]
        (m5_sdir / "workdir" / "prepare_inputs.spl").write_text(
            f'pdb in M1 "AminoAcids.pdb" center_view\nbiopolymer addh M1 {h_mode}\nmol out M1 "AminoAcids_H.mol2"\n',
            encoding="utf-8",
        )
        (m5_sdir / "logs" / "surflex_protomol.log").write_text(
            f"CMDLINE   =  surflex-dock.exe -proto_thresh {thresh:g} -proto_bloat {bloat} proto Ligand.mol2 AminoAcids_H.mol2 p_{pdb_id.lower()}\nSurflex-Dock v2.706.13294\n",
            encoding="utf-8",
        )
    write_json(
        m5_sdir / "m5_structure_manifest.json",
        {
            "pdb_id": pdb_id,
            "strategy": "LIGAND_GUIDED",
            "status": "POCKET_MOL2_VALIDATED",
            "pocket_mol2": {"path": str(poc_p), "sha256": sha256_file(poc_p), "size_bytes": poc_p.stat().st_size},
        },
    )

    # M6 files
    m6_sdir = v1_ws / "M6" / target / "structures" / pdb_id
    payload = m6_sdir / "payload"
    staging = m6_sdir / "staging"
    logs = m6_sdir / "logs"
    payload.mkdir(parents=True, exist_ok=True)
    staging.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)
    shutil.copy2(aa_p, staging / "AminoAcids.pdb")
    shutil.copy2(lig_p, staging / "Ligand.pdb")
    shutil.copy2(poc_p, staging / "Pocket.mol2")
    (logs / "m6_docker.log").write_text("Executing incompleteSideChains.py...\n1 molecule converted\nINFO: written to file '/work/AminoAcids_fixed.pdbqt'\nINFO: written to file '/work/Ligand.pdbqt'\n", encoding="utf-8")

    # Minimal valid PNG header with 2000x2000 dimensions
    png_bytes = b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR" + struct.pack(">II", int(cfg["pymol"]["ray_width"]), int(cfg["pymol"]["ray_height"])) + b"\x08\x02\x00\x00\x00"
    req_files: dict[str, bytes] = {
        "AminoAcids.pdb": aa_p.read_bytes(),
        "AminoAcids_fixed.pdb": aa_p.read_bytes(),
        "AminoAcids.mol2": b"@<TRIPOS>MOLECULE\n",
        "AminoAcids_fixed.pdbqt": b"ATOM      1  CA  ALA A   1      10.000  10.000  10.000\n",
        "Ligand.pdb": lig_p.read_bytes(),
        "Ligand.pdbqt": b"HETATM    1  C1  DRG A 301      12.000  12.000  12.000\n",
        "Pocket.mol2": poc_p.read_bytes(),
        "Pocket.conf": b"center_x = 12\ncenter_y = 12\ncenter_z = 12\nsize_x = 20\nsize_y = 20\nsize_z = 20\n",
        "Properties.txt": f"PdbId={pdb_id}\n".encode(),
        "Rendering.png": png_bytes,
    }
    files_meta = {}
    for fn, raw in req_files.items():
        fp = payload / fn
        fp.write_bytes(raw)
        files_meta[fn] = {"size_bytes": len(raw), "sha256": sha256_file(fp)}

    m6_man: dict[str, Any] = {
        "pdb_id": pdb_id,
        "has_ligand": True,
        "status": "PAYLOAD_VALIDATED",
        "payload_dir": str(payload),
        "files": files_meta,
    }
    if include_m6_provenance:
        from common.reuse_audit import compute_stage_signatures

        sigs = compute_stage_signatures(v1_code_root=project_root(), v2_code_root=project_root(), v2_config=cfg)
        m6_man["execution_provenance"] = {
            "docker_image": cfg["docker"]["mccs_image"],
            "docker_image_id": "sha256:fake_mccs_image_id",
            "m6_config_signature": sigs["m6_config_signature"],
        }
    write_json(m6_sdir / "m6_structure_manifest.json", m6_man)
    return v1_ws, v1_rt


def test_r2_six_provenance_scenarios(tmp_path: Path) -> None:
    from common.reuse_audit import (
        compute_stage_signatures,
        verify_v1_m2_structure,
        verify_v1_m4_structure,
        verify_v1_m5_m6_structure,
    )

    cfg = load_config()
    sigs = compute_stage_signatures(v1_code_root=project_root(), v2_code_root=project_root(), v2_config=cfg)

    # Scenario 1: Exact match -> M2, M4, M5, M6 all verified reusable
    ws1, rt1 = _build_synthetic_v1_bundle(tmp_path / "s1", cfg=cfg)
    m2 = verify_v1_m2_structure(v1_workspace_root=ws1, target_label="TGT1", pdb_id="1OKK", expected_docker_image=cfg["docker"]["mccs_image"])
    assert m2["reusable"] is True
    m4 = verify_v1_m4_structure(
        v1_workspace_root=ws1, target_label="TGT1", uniprot_id="P12345", pdb_id="1OKK",
        v2_config=cfg, signatures=sigs, m2_check=m2, v1_runtime_root=rt1,
    )
    assert m4["reusable"] is True
    m5, m6 = verify_v1_m5_m6_structure(
        v1_workspace_root=ws1, target_label="TGT1", pdb_id="1OKK",
        m4_check=m4, v2_config=cfg, signatures=sigs, expected_docker_image_id="sha256:fake_mccs_image_id",
    )
    assert m5["reusable"] is True
    assert m6["reusable"] is True

    # Scenario 2: Config-only change (e.g. max_tokens changed in M4, protomol_threshold changed in M5) -> MUST invalidate!
    cfg_m4_changed = json.loads(json.dumps(cfg))
    cfg_m4_changed["m4_llm"]["max_tokens"] = 4096
    sigs_m4_changed = compute_stage_signatures(v1_code_root=project_root(), v2_code_root=project_root(), v2_config=cfg_m4_changed)
    m4_bad_cfg = verify_v1_m4_structure(
        v1_workspace_root=ws1, target_label="TGT1", uniprot_id="P12345", pdb_id="1OKK",
        v2_config=cfg_m4_changed, signatures=sigs_m4_changed, m2_check=m2, v1_runtime_root=rt1,
    )
    assert m4_bad_cfg["reusable"] is False
    assert "PROVENANCE" in m4_bad_cfg["reason"] or "CACHE_KEY" in m4_bad_cfg["reason"]

    cfg_m5_changed = json.loads(json.dumps(cfg))
    cfg_m5_changed["sybyl"]["protomol_threshold"] = 0.7
    sigs_m5_changed = compute_stage_signatures(v1_code_root=project_root(), v2_code_root=project_root(), v2_config=cfg_m5_changed)
    m5_bad_cfg, m6_after_m5 = verify_v1_m5_m6_structure(
        v1_workspace_root=ws1, target_label="TGT1", pdb_id="1OKK",
        m4_check=m4, v2_config=cfg_m5_changed, signatures=sigs_m5_changed, expected_docker_image_id="sha256:fake_mccs_image_id",
    )
    assert m5_bad_cfg["reusable"] is False
    assert m6_after_m5["reusable"] is False

    # Scenario 3: Upstream M2 content changes (even if manifest updated) -> M2->M4 linkage check MUST invalidate M4!
    ws3, rt3 = _build_synthetic_v1_bundle(tmp_path / "s3", cfg=cfg)
    comp3 = ws3 / "M2" / "TGT1" / "downloaded_raw" / "TGT1" / "1OKK" / "A_DRG_301.pdb"
    comp3.write_text(
        "HETATM    1  C1  DRG A 301      12.000  12.000  12.000  1.00 20.00           C\n"
        "HETATM    2  C2  DRG A 301      13.000  12.000  12.000  1.00 20.00           C\nEND\n",
        encoding="utf-8",
    )
    # Update M2 manifest SHA so M2 itself is valid, simulating changed upstream M2 input
    m2_man_p = ws3 / "M2" / "TGT1" / "m2_manifest.json"
    m2_man = json.loads(m2_man_p.read_text(encoding="utf-8"))
    m2_man["structures"][0]["component_files"][0]["sha256"] = sha256_file(comp3)
    m2_man["structures"][0]["component_files"][0]["size_bytes"] = comp3.stat().st_size
    write_json(m2_man_p, m2_man)
    m2_3 = verify_v1_m2_structure(v1_workspace_root=ws3, target_label="TGT1", pdb_id="1OKK", expected_docker_image=cfg["docker"]["mccs_image"])
    assert m2_3["reusable"] is True
    m4_3 = verify_v1_m4_structure(
        v1_workspace_root=ws3, target_label="TGT1", uniprot_id="P12345", pdb_id="1OKK",
        v2_config=cfg, signatures=sigs, m2_check=m2_3, v1_runtime_root=rt3,
    )
    assert m4_3["reusable"] is False
    assert "M2_LINK" in m4_3["reason"] or "LIGAND_M2_BYTE_MISMATCH" in m4_3["reason"]

    # Scenario 4: Missing historical provenance logs (M5 logs missing, M6 provenance missing, LLM cache missing) -> MUST report REUSE_PROVENANCE_INSUFFICIENT!
    ws4, rt4 = _build_synthetic_v1_bundle(
        tmp_path / "s4", cfg=cfg, include_m5_logs=False, include_m6_provenance=False, include_llm_cache=False
    )
    m2_4 = verify_v1_m2_structure(v1_workspace_root=ws4, target_label="TGT1", pdb_id="1OKK", expected_docker_image=cfg["docker"]["mccs_image"])
    m4_4 = verify_v1_m4_structure(
        v1_workspace_root=ws4, target_label="TGT1", uniprot_id="P12345", pdb_id="1OKK",
        v2_config=cfg, signatures=sigs, m2_check=m2_4, v1_runtime_root=rt4,
    )
    assert m4_4["reusable"] is False
    assert m4_4["reason"].startswith("REUSE_PROVENANCE_INSUFFICIENT")

    # Even with valid M4, missing M5 logs and missing M6 provenance must each be rejected as REUSE_PROVENANCE_INSUFFICIENT
    m5_4, m6_4 = verify_v1_m5_m6_structure(
        v1_workspace_root=ws4, target_label="TGT1", pdb_id="1OKK",
        m4_check=m4, v2_config=cfg, signatures=sigs, expected_docker_image_id="sha256:fake_mccs_image_id",
    )
    assert m5_4["reusable"] is False
    assert m5_4["reason"].startswith("REUSE_PROVENANCE_INSUFFICIENT")
    assert m6_4["reusable"] is False

    # Scenario 5: Corrupted output file -> blocked immediately
    ws5, rt5 = _build_synthetic_v1_bundle(tmp_path / "s5", cfg=cfg)
    (ws5 / "M5" / "TGT1" / "structures" / "1OKK" / "output" / "Pocket.mol2").write_text("CORRUPTED", encoding="utf-8")
    m5_5, _ = verify_v1_m5_m6_structure(
        v1_workspace_root=ws5, target_label="TGT1", pdb_id="1OKK",
        m4_check=m4, v2_config=cfg, signatures=sigs, expected_docker_image_id="sha256:fake_mccs_image_id",
    )
    assert m5_5["reusable"] is False
    assert "SHA256_MISMATCH" in m5_5["reason"]

    # Scenario 6: Migrating root directory preserves reuse eligibility (absolute path changes do NOT break content signatures)
    moved_root = tmp_path / "relocated_root"
    shutil.copytree(tmp_path / "s1", moved_root)
    ws6, rt6 = moved_root / "v1_ws", moved_root / "v1_rt"
    m2_6 = verify_v1_m2_structure(v1_workspace_root=ws6, target_label="TGT1", pdb_id="1OKK", expected_docker_image=cfg["docker"]["mccs_image"])
    m4_6 = verify_v1_m4_structure(
        v1_workspace_root=ws6, target_label="TGT1", uniprot_id="P12345", pdb_id="1OKK",
        v2_config=cfg, signatures=sigs, m2_check=m2_6, v1_runtime_root=rt6,
    )
    m5_6, m6_6 = verify_v1_m5_m6_structure(
        v1_workspace_root=ws6, target_label="TGT1", pdb_id="1OKK",
        m4_check=m4_6, v2_config=cfg, signatures=sigs, expected_docker_image_id="sha256:fake_mccs_image_id",
    )
    assert m2_6["reusable"] is True
    assert m4_6["reusable"] is True
    assert m5_6["reusable"] is True
    assert m6_6["reusable"] is True
