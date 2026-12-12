"""Offline regression tests for Day 7 hybrid M4 curation, M8 scientific metadata, and incremental merge.

Runs 100% offline with zero LLM API calls and zero writes inside CKB_DataProcess.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

from common.io_utils import project_root, read_json, write_json
from M4.curator import curate_structure, run_m4_for_target
from M8.workload_assembler import assemble_gcp_workloads, evaluate_workload_integrity

RUNTIME_ROOT = project_root().parent / "CKB_RuntimeData"
M2_CACHE_ROOT = RUNTIME_ROOT / "llm_benchmark" / "m2_cache"
EVIDENCE_DIR = RUNTIME_ROOT / "llm_benchmark" / "evidence"
SHARED_CACHE_DIR = RUNTIME_ROOT / "shared_api_cache"


class _PoisonRouter:
    """Fails immediately if any LLM call is attempted (verifies zero-token paths)."""

    def chat(self, *args: Any, **kwargs: Any) -> dict[str, Any]:
        raise AssertionError("LLM router MUST NOT be called on zero-token paths!")


class _MockModeBRouter:
    """Deterministic stub returning a pre-scripted JSON decision or raising an error."""

    def __init__(self, decision: dict[str, Any] | None = None, exc: Exception | None = None) -> None:
        self._decision = decision
        self._exc = exc
        self.calls = 0

    def chat(self, *args: Any, **kwargs: Any) -> dict[str, Any]:
        self.calls += 1
        if self._exc is not None:
            raise self._exc
        return {
            "parsed_json": self._decision,
            "usage": {"prompt_tokens": 1200, "completion_tokens": 400, "total_tokens": 1600},
        }


def _m2_files_inventory(pdb_dir: Path, pdb_id: str) -> dict[str, Any]:
    prot_files = []
    comp_files = []
    for f in sorted(pdb_dir.iterdir()):
        if not f.is_file() or not f.name.endswith(".pdb") or f.name.upper() == f"{pdb_id.upper()}.PDB":
            continue
        if f.name.endswith("_AminoAcids.pdb"):
            prot_files.append({"filename": f.name, "relative_path": f.name})
        else:
            parts = f.stem.split("_")
            comp_files.append(
                {
                    "filename": f.name,
                    "relative_path": f.name,
                    "chain_id": parts[0] if len(parts) >= 2 else None,
                    "component_id": parts[1].upper() if len(parts) >= 2 else "",
                }
            )
    return {"protein_chain_files": prot_files, "component_files": comp_files}


def _make_valid_5ni9_decision(ev: dict[str, Any]) -> dict[str, Any]:
    pmid = (ev.get("literature") or {}).get("pmid")
    ref_id = f"PMID:{pmid}" if pmid else "5NI9"
    src_type = "PRIMARY_LITERATURE_PMID" if pmid else "RCSB_ENTRY_METADATA"
    return {
        "schema_version": "1.0",
        "case_id": ev["case_id"],
        "pdb_id": "5NI9",
        "target_uniprot_id": ev.get("target_uniprot_id"),
        "decision_source": "LLM_MODE_B",
        "decision_status": "ACCEPT",
        "site_evidence_tier": "TIER2_PEPTIDE_OR_PROBE_ANCHORED",
        "structure_state": "PSEUDO_APO_PEPTIDE_OR_PROBE",
        "assembly_id": "1",
        "receptor_chain_files": ["A_AminoAcids.pdb", "B_AminoAcids.pdb"],
        "excluded_chain_files": [
            {
                "filename": "C_AminoAcids.pdb",
                "role": "ANTIGEN_OR_SUBSTRATE_PEPTIDE",
                "reason": "Antigenic peptide occupying the HLA-DRB1*04:01 groove",
            }
        ],
        "retain_in_receptor_components": [],
        "ligand_component_file": None,
        "pocket_evidence_files": [
            {
                "filename": "C_AminoAcids.pdb",
                "evidence_type": "ANTIGEN_OR_SUBSTRATE_PEPTIDE",
                "reason": "Defines the HLA-DRA/DRB1 peptide-binding groove",
            }
        ],
        "scientific_warnings": [
            {
                "code": "HETEROMULTIMER_INTERFACE_POCKET",
                "detail": "Binding groove is formed jointly by HLA-DRA (A) and HLA-DRB1 (B).",
            }
        ],
        "evidence_refs": [
            {
                "source_type": src_type,
                "ref_id": ref_id,
                "quote_or_fact": "Biological assembly is heterodimer A+B with bound antigenic peptide C.",
            }
        ],
        "uncertainties": [],
        "needs_human_review": False,
        "rationale_summary": "Retain alpha/beta HLA heterodimer (A+B) and record peptide C as pocket evidence only.",
    }


def _make_valid_1u72_override(ev: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema_version": "1.0",
        "case_id": ev["case_id"],
        "pdb_id": "1U72",
        "target_uniprot_id": ev.get("target_uniprot_id"),
        "decision_source": "HUMAN_OVERRIDE",
        "decision_status": "ACCEPT",
        "site_evidence_tier": "TIER1_COCRYSTAL_DRUG_LIGAND",
        "structure_state": "HOLO",
        "assembly_id": "1",
        "receptor_chain_files": ["A_AminoAcids.pdb"],
        "excluded_chain_files": [],
        "retain_in_receptor_components": [
            {
                "filename": "A_NDP_187.pdb",
                "component_id": "NDP",
                "role": "ORGANIC_COFACTOR",
                "reason": "NADPH cofactor essential for DHFR ternary active site geometry",
            }
        ],
        "ligand_component_file": {
            "filename": "A_MTX_188.pdb",
            "component_id": "MTX",
            "binding_site_type": "ORTHOSTERIC",
            "is_covalent": False,
            "reason": "Methotrexate orthosteric inhibitor",
        },
        "pocket_evidence_files": [],
        "scientific_warnings": [],
        "evidence_refs": [
            {
                "source_type": "PRIMARY_LITERATURE_PMID",
                "ref_id": "PMID:15681865",
                "quote_or_fact": "Human DHFR ternary complex with NADPH cofactor and methotrexate inhibitor.",
            }
        ],
        "uncertainties": [],
        "needs_human_review": False,
        "rationale_summary": "Human curator override retaining NDP in receptor and selecting MTX as Ligand.pdb.",
    }


def test_hybrid_fast_path_skips_llm_on_clean_holo(tmp_path: Path, monkeypatch: Any) -> None:
    ev_path = EVIDENCE_DIR / "test_01_1M17_evidence.json"
    m2_dir = M2_CACHE_ROOT / "1M17"
    if not ev_path.is_file() or not m2_dir.is_dir():
        return
    ev = read_json(ev_path)
    monkeypatch.setattr("M4.evidence_collector.collect_evidence_package", lambda **kwargs: ev)

    entry = {
        "pdb_id": "1M17",
        "rank": 1,
        "resolution_angstrom": 2.6,
        "m2_root": str(m2_dir),
        "m2_files": _m2_files_inventory(m2_dir, "1M17"),
    }
    res = curate_structure(
        target_label="EGFR",
        uniprot_id="P00533",
        selected_entry=entry,
        struct_out_dir=tmp_path / "M4_1M17",
        cache_dir=SHARED_CACHE_DIR,
        curation_mode="hybrid",
        router=_PoisonRouter(),
    )
    assert res["status"] == "COMPLETED"
    assert res["curation_mode"] == "hybrid_deterministic_fast_path"
    assert res["decision_source"] == "RULE"
    assert res["effective_decision_status"] == "ACCEPT"
    assert res["site_evidence_tier"] == "TIER1_COCRYSTAL_DRUG_LIGAND"
    assert res["needs_human_review"] is False
    assert res["llm_tokens_used"] == 0
    assert res["ligand_pdb"]["component_id"] == "AQ4"


def test_hybrid_mode_b_synthesizes_multichain_and_falls_back_on_error(
    tmp_path: Path, monkeypatch: Any
) -> None:
    ev_path = EVIDENCE_DIR / "dev_01_5NI9_evidence.json"
    m2_dir = M2_CACHE_ROOT / "5NI9"
    if not ev_path.is_file() or not m2_dir.is_dir():
        return
    ev = read_json(ev_path)
    monkeypatch.setattr("M4.evidence_collector.collect_evidence_package", lambda **kwargs: ev)

    entry = {
        "pdb_id": "5NI9",
        "rank": 1,
        "resolution_angstrom": 2.1,
        "m2_root": str(m2_dir),
        "m2_files": _m2_files_inventory(m2_dir, "5NI9"),
    }

    # 1. Valid Mode B mock response -> multi-chain A+B synthesized cleanly
    ok_router = _MockModeBRouter(decision=_make_valid_5ni9_decision(ev))
    res_ok = curate_structure(
        target_label="DRB1",
        uniprot_id="P01911",
        selected_entry=entry,
        struct_out_dir=tmp_path / "M4_5NI9_ok",
        cache_dir=SHARED_CACHE_DIR,
        curation_mode="hybrid",
        llm_profile="qwen4_max",
        router=ok_router,
    )
    assert ok_router.calls == 1
    assert res_ok["status"] == "COMPLETED"
    assert res_ok["curation_mode"] == "hybrid_llm_mode_b"
    assert res_ok["selected_chain_ids"] == ["A", "B"]
    assert res_ok["effective_decision_status"] == "ACCEPT"
    assert res_ok["needs_human_review"] is False
    assert res_ok["ligand_pdb"] is None
    aa_text = Path(res_ok["amino_acids_pdb"]["path"]).read_text(encoding="utf-8")
    assert "\nTER " in aa_text

    # 2. Router failure -> fail-safe deterministic fallback explicitly flagged NEEDS_REVIEW
    fail_router = _MockModeBRouter(exc=RuntimeError("simulated_timeout"))
    res_fb = curate_structure(
        target_label="DRB1",
        uniprot_id="P01911",
        selected_entry=entry,
        struct_out_dir=tmp_path / "M4_5NI9_fb",
        cache_dir=SHARED_CACHE_DIR,
        curation_mode="hybrid",
        llm_profile="qwen4_max",
        router=fail_router,
    )
    assert res_fb["status"] == "COMPLETED"
    assert res_fb["curation_mode"] == "hybrid_deterministic_fallback"
    assert res_fb["decision_source"] == "RULE"
    assert res_fb["effective_decision_status"] == "NEEDS_REVIEW"
    assert res_fb["needs_human_review"] is True
    assert any(
        isinstance(w, dict) and w.get("code") == "LLM_FALLBACK_REQUIRED"
        for w in res_fb["scientific_warnings"]
    )
    assert (tmp_path / "M4_5NI9_fb" / "decisions" / "llm_fallback_audit.json").is_file()


def test_human_override_zero_llm_tokens_via_run_m4_for_target(
    tmp_path: Path, monkeypatch: Any
) -> None:
    ev_path = EVIDENCE_DIR / "dev_03_1U72_evidence.json"
    m2_dir = M2_CACHE_ROOT / "1U72"
    if not ev_path.is_file() or not m2_dir.is_dir():
        return
    ev = read_json(ev_path)
    monkeypatch.setattr("M4.evidence_collector.collect_evidence_package", lambda **kwargs: ev)

    override_dir = tmp_path / "overrides"
    override_dir.mkdir()
    write_json(override_dir / "1U72_m4_decision.json", _make_valid_1u72_override(ev))

    m3_sel = {
        "selected_structures": [
            {
                "pdb_id": "1U72",
                "rank": 1,
                "resolution_angstrom": 1.9,
                "m2_root": str(m2_dir),
                "m2_files": _m2_files_inventory(m2_dir, "1U72"),
            }
        ]
    }
    man = run_m4_for_target(
        target_label="DHFR",
        uniprot_id="P00374",
        m3_selection=m3_sel,
        stage_dir=tmp_path / "M4_DHFR",
        cache_dir=SHARED_CACHE_DIR,
        curation_mode="hybrid",
        human_override_dir=override_dir,
        router=_PoisonRouter(),
    )
    assert man["status"] == "COMPLETED"
    s = man["structures"][0]
    assert s["curation_mode"] == "human_override"
    assert s["decision_source"] == "HUMAN_OVERRIDE"
    assert s["llm_tokens_used"] == 0
    assert s["ligand_pdb"]["component_id"] == "MTX"
    aa_text = Path(s["amino_acids_pdb"]["path"]).read_text(encoding="utf-8")
    assert "NDP" in aa_text


def _make_fake_m6_payload(payload_dir: Path, has_ligand: bool = True) -> None:
    payload_dir.mkdir(parents=True, exist_ok=True)
    for fn, txt in (
        ("AminoAcids.pdb", "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\nEND\n"),
        ("AminoAcids.mol2", "@<TRIPOS>MOLECULE\ntest\n"),
        ("AminoAcids_fixed.pdb", "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\nEND\n"),
        ("AminoAcids_fixed.pdbqt", "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00     0.000 N\n"),
        ("Pocket.mol2", "@<TRIPOS>MOLECULE\npocket\n"),
        ("Pocket.conf", "center_x=0\ncenter_y=0\ncenter_z=0\nsize_x=20\nsize_y=20\nsize_z=20\n"),
        ("Rendering.png", "PNG"),
    ):
        (payload_dir / fn).write_text(txt, encoding="utf-8")
    if has_ligand:
        (payload_dir / "Ligand.pdb").write_text("HETATM    1  C1  LIG A 500       1.000   1.000   1.000  1.00  0.00           C\nEND\n", encoding="utf-8")
        (payload_dir / "Ligand.pdbqt").write_text("HETATM    1  C1  LIG A 500       1.000   1.000   1.000  1.00  0.00     0.000 C\n", encoding="utf-8")
        (payload_dir / "Ligand.pka").write_text("pka=7.0\n", encoding="utf-8")


def test_m8_scientific_metadata_and_incremental_merge(tmp_path: Path) -> None:
    workloads_dir = tmp_path / "gcp_workloads"
    p1 = tmp_path / "payload_1M17"
    p2 = tmp_path / "payload_2DEW"
    _make_fake_m6_payload(p1, has_ligand=True)
    _make_fake_m6_payload(p2, has_ligand=False)

    # Initial assembly with Target 1 (EGFR_HUMAN, legacy-compatible ACCEPT)
    t1 = {
        "target_label": "EGFR",
        "uniprot_id": "P00533",
        "m4_manifest": {
            "structures": [
                {
                    "pdb_id": "1M17",
                    "decision_source": "DETERMINISTIC_FAST_PATH",
                    "curation_mode": "hybrid_deterministic_fast_path",
                    "effective_decision_status": "ACCEPT",
                    "site_evidence_tier": "TIER1_COCRYSTAL_LIGAND",
                    "structure_state": "HOLO_SMALL_MOLECULE",
                    "scientific_warnings": [],
                    "needs_human_review": False,
                    "selected_chain_id": "A",
                    "selected_chain_ids": ["A"],
                }
            ]
        },
        "m6_manifest": {
            "structures": [
                {"pdb_id": "1M17", "rank": 1, "status": "PAYLOAD_VALIDATED", "has_ligand": True, "payload_dir": str(p1)}
            ]
        },
        "m7_manifest": {
            "status": "NO_DATA",
            "properties": {"GeneSymbol": "EGFR", "ProteinSymbol": "EGFR", "OrganismSymbol": "HUMAN", "UniProtId": "P00533"},
        },
    }
    res1 = assemble_gcp_workloads(target_results=[t1], output_workloads_dir=workloads_dir, config={})
    assert res1["integrity"]["all_targets_ready_for_docking"] is True
    assert (workloads_dir / "EGFR_HUMAN" / "orthosteric" / "model_1" / "curation_metadata.json").is_file()

    # Incremental single-target merge with Target 2 (PADI4_HUMAN, NEEDS_REVIEW warning)
    t2 = {
        "target_label": "PADI4",
        "uniprot_id": "Q9UM07",
        "m4_manifest": {
            "structures": [
                {
                    "pdb_id": "2DEW",
                    "decision_source": "LLM_MODE_B:qwen4_max",
                    "curation_mode": "hybrid_llm_mode_b",
                    "effective_decision_status": "NEEDS_REVIEW",
                    "site_evidence_tier": "TIER2_PEPTIDE_SUBSTRATE",
                    "structure_state": "PSEUDO_APO_PEPTIDE",
                    "scientific_warnings": ["CATALYTIC_MUTANT_C645A"],
                    "needs_human_review": True,
                    "selected_chain_id": "X",
                    "selected_chain_ids": ["X"],
                }
            ]
        },
        "m6_manifest": {
            "structures": [
                {"pdb_id": "2DEW", "rank": 1, "status": "PAYLOAD_VALIDATED", "has_ligand": False, "payload_dir": str(p2)}
            ]
        },
        "m7_manifest": {
            "status": "NO_DATA",
            "properties": {"GeneSymbol": "PADI4", "ProteinSymbol": "PADI4", "OrganismSymbol": "HUMAN", "UniProtId": "Q9UM07"},
        },
    }
    res2 = assemble_gcp_workloads(
        target_results=[t2],
        output_workloads_dir=workloads_dir,
        config={},
        incremental_merge=True,
    )
    # Existing sibling EGFR_HUMAN must remain intact
    assert (workloads_dir / "EGFR_HUMAN" / "orthosteric" / "model_1" / "AminoAcids_fixed.pdbqt").is_file()
    assert (workloads_dir / "PADI4_HUMAN" / "orthosteric" / "model_1" / "curation_metadata.json").is_file()

    # Proteins.csv must contain both EGFR and PADI4 without wiping EGFR
    with (workloads_dir / "Proteins.csv").open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    syms = {r["ProteinSymbol"] for r in rows}
    assert syms == {"EGFR", "PADI4"}

    # Legacy GCP booleans stay True while scientific review flag surfaces non-destructively
    integ = evaluate_workload_integrity(workloads_dir)
    assert integ["target_count"] == 2
    assert integ["all_targets_ready_for_docking"] is True
    by_folder = {t["target_folder"]: t for t in integ["targets"]}
    assert by_folder["EGFR_HUMAN"]["has_models_needing_review"] is False
    assert by_folder["PADI4_HUMAN"]["has_models_needing_review"] is True
    m_padi4 = by_folder["PADI4_HUMAN"]["Cavities"][0]["Structures"][0]
    assert m_padi4["IsReadyForComputation"] is True
    assert m_padi4["effective_decision_status"] == "NEEDS_REVIEW"
    assert m_padi4["site_evidence_tier"] == "TIER2_PEPTIDE_SUBSTRATE"
    assert "CATALYTIC_MUTANT_C645A" in m_padi4["scientific_warnings"]
    assert res2["manifest"]["targets"][0]["has_models_needing_review"] is True


def test_zero_internal_artifacts_in_ckb_dataprocess() -> None:
    root = project_root()
    forbidden_names = {"__pycache__", ".pytest_cache", ".ruff_cache", "gcp_workloads"}
    strays: list[str] = []
    for p in root.rglob("*"):
        if ".venv" in p.parts:
            continue
        if p.name in forbidden_names or "secret" in p.name.lower():
            strays.append(str(p.relative_to(root)))
    assert strays == [], f"Forbidden internal artifacts found inside CKB_DataProcess: {strays}"

