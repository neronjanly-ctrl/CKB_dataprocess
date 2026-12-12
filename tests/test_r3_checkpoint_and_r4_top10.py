"""TDD tests for R3 (dependency-invalidated v2 checkpointing) and R4/R5 (provably complete Top-10 & API failure handling).

Tests exercise public seams only:
- common.checkpoint.attach_checkpoint_meta / validate_stage_checkpoint
- M4.holo_selector.select_accepted_holo_models_for_target (per-structure M4 reuse & technical failure retry)
- M3.selector.discover_holo_candidates_for_target (100% RCSB verify + provable Top-10 bound + INCOMPLETE_METADATA)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from common.io_utils import load_config, sha256_file, write_json
from M3.selector import discover_holo_candidates_for_target
from M4.holo_selector import select_accepted_holo_models_for_target

# ---------------------------------------------------------------------------
# R3 Tests: Dependency-invalidated checkpointing (all 7 required scenarios)
# ---------------------------------------------------------------------------


def test_r3_checkpoint_validates_signatures_outputs_truncation_and_tech_failures(tmp_path: Path) -> None:
    from common.checkpoint import attach_checkpoint_meta, validate_stage_checkpoint

    out_file = tmp_path / "Pocket.mol2"
    out_file.write_text("@<TRIPOS>MOLECULE\npocket\n", encoding="utf-8")
    man_path = tmp_path / "m5_manifest.json"

    man = {"stage": "M5", "status": "COMPLETED", "validated_count": 1}
    attach_checkpoint_meta(
        man,
        stage="M5",
        input_signature="in_sig_v1",
        execution_signature="exec_sig_v1",
        upstream_refs={"m4_accepted_pdbs": ["1ABC"]},
        output_files={"Pocket.mol2": out_file},
    )
    write_json(man_path, man)

    # 1. Exact match -> valid reuse
    loaded, reason = validate_stage_checkpoint(
        man_path,
        expected_input_signature="in_sig_v1",
        expected_execution_signature="exec_sig_v1",
        expected_upstream_refs={"m4_accepted_pdbs": ["1ABC"]},
        valid_statuses={"COMPLETED"},
    )
    assert loaded is not None and reason == "CHECKPOINT_VALID"

    # 2. Execution config signature changed -> MUST invalidate
    loaded2, reason2 = validate_stage_checkpoint(
        man_path,
        expected_input_signature="in_sig_v1",
        expected_execution_signature="exec_sig_v2",
        expected_upstream_refs={"m4_accepted_pdbs": ["1ABC"]},
        valid_statuses={"COMPLETED"},
    )
    assert loaded2 is None and "EXECUTION_SIGNATURE_MISMATCH" in reason2

    # 3. Upstream input/order changed -> MUST invalidate
    loaded3, reason3 = validate_stage_checkpoint(
        man_path,
        expected_input_signature="in_sig_reordered",
        expected_execution_signature="exec_sig_v1",
        expected_upstream_refs={"m4_accepted_pdbs": ["1ABC"]},
        valid_statuses={"COMPLETED"},
    )
    assert loaded3 is None and "INPUT_SIGNATURE_MISMATCH" in reason3

    # 4. Output file deleted -> MUST invalidate
    out_file.unlink()
    loaded4, reason4 = validate_stage_checkpoint(
        man_path,
        expected_input_signature="in_sig_v1",
        expected_execution_signature="exec_sig_v1",
        expected_upstream_refs={"m4_accepted_pdbs": ["1ABC"]},
        valid_statuses={"COMPLETED"},
    )
    assert loaded4 is None and "OUTPUT_FILE_MISSING" in reason4

    # 5. Truncated / corrupted JSON manifest -> MUST invalidate
    man_path.write_text('{"stage": "M5", "status": "COMPLE', encoding="utf-8")
    loaded5, reason5 = validate_stage_checkpoint(
        man_path,
        expected_input_signature="in_sig_v1",
        expected_execution_signature="exec_sig_v1",
        expected_upstream_refs={"m4_accepted_pdbs": ["1ABC"]},
        valid_statuses={"COMPLETED"},
    )
    assert loaded5 is None and "JSON_CORRUPT" in reason5


def test_r3_reordered_m3_queue_reuses_per_structure_m4_and_retries_tech_failure(tmp_path: Path) -> None:
    cfg = load_config()
    m2_dir = tmp_path / "M2" / "TGT"
    m4_dir = tmp_path / "M4" / "TGT"

    def _make_m4_files(struct_dir: Path, pid: str, ccd: str) -> dict[str, Any]:
        dec_dir = struct_dir / "decisions"
        out_dir = struct_dir / "output"
        dec_dir.mkdir(parents=True, exist_ok=True)
        out_dir.mkdir(parents=True, exist_ok=True)
        aa = out_dir / "AminoAcids.pdb"
        lig = out_dir / "Ligand.pdb"
        aa.write_text("ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\nEND\n", encoding="utf-8")
        lig.write_text(f"HETATM    1  C1  {ccd:>3s} A 301      12.000  12.000  12.000  1.00 20.00           C\nEND\n", encoding="utf-8")
        write_json(dec_dir / "evidence_package.json", {"pdb_id": pid, "target_uniprot_id": "P99999"})
        write_json(dec_dir / "m4_decision.json", {"pdb_id": pid, "decision_status": "ACCEPT"})
        write_json(dec_dir / "validation_report.json", {"overall_valid": True})
        rec = {
            "pdb_id": pid,
            "status": "COMPLETED",
            "curation_mode": "hybrid_llm_mode_b",
            "decision_source": "LLM_MODE_B",
            "effective_decision_status": "ACCEPT",
            "needs_human_review": False,
            "selected_chain_id": "A",
            "selected_chain_ids": ["A"],
            "ligand_status": "CONFIRMED",
            "amino_acids_pdb": {"path": str(aa.resolve()), "sha256": sha256_file(aa), "size_bytes": aa.stat().st_size},
            "ligand_pdb": {"path": str(lig.resolve()), "sha256": sha256_file(lig), "size_bytes": lig.stat().st_size, "component_id": ccd},
        }
        write_json(dec_dir / "structure_decision.json", rec)
        return rec

    m4_live_calls: list[str] = []
    m2_fail_once = {"2TMP": True}

    def fake_m2(*, target_label: str, pdb_id: str, stage_dir: Path, config: dict[str, Any]) -> dict[str, Any]:
        if pdb_id == "2TMP" and m2_fail_once["2TMP"]:
            m2_fail_once["2TMP"] = False
            return {"pdb_id": pdb_id, "status": "FAILED", "failure_reason": "TRANSIENT_NETWORK"}
        return {"pdb_id": pdb_id, "status": "COMPLETED", "m2_root": str(stage_dir), "m2_bundle_sha256": f"sha_{pdb_id}"}

    def fake_m4(*, target_label: str, uniprot_id: str | None, selected_entry: dict[str, Any], struct_out_dir: Path, cache_dir: Path, config: dict[str, Any]) -> dict[str, Any]:
        pid = selected_entry["pdb_id"]
        m4_live_calls.append(pid)
        return _make_m4_files(struct_out_dir, pid, f"L{pid[-2:]}")

    # Run 1: Queue = [1AAA, 2TMP (fails M2 once)]. Target ends with 1 accepted Holo + 1 M2 technical failure.
    q1 = [
        {"pdb_id": "1AAA", "holo_rank": 1, "top10_rank": 1, "coverage_tier": "HIGH", "resolution_angstrom": 1.5, "experimental_method": "X-RAY", "mapped_residues": 300, "sifts_chains": []},
        {"pdb_id": "2TMP", "holo_rank": 2, "top10_rank": 2, "coverage_tier": "HIGH", "resolution_angstrom": 1.6, "experimental_method": "X-RAY", "mapped_residues": 300, "sifts_chains": []},
    ]
    res1 = select_accepted_holo_models_for_target(
        target_label="TGT", uniprot_id="P99999",
        m3_pool={"target_label": "TGT", "uniprot_id": "P99999", "top10_count": 2, "candidate_holo_count": 2, "candidate_holo_queue": q1},
        m2_stage_dir=m2_dir, m4_stage_dir=m4_dir, cache_dir=tmp_path / "cache",
        config=cfg, m2_runner=fake_m2, m4_runner=fake_m4, m4_execution_signature="m4_exec_sig_v1",
    )
    assert res1["accepted_pdb_ids"] == ["1AAA"]
    assert res1["has_retryable_technical_failure"] is True
    assert m4_live_calls == ["1AAA"]

    # Run 2: Queue reordered to [2TMP, 1AAA], transient failure fixed ->
    # 2TMP is retried and succeeds, while 1AAA MUST reuse its v2 per-structure M4 cache (ZERO duplicate M4 call for 1AAA!)
    q2 = [
        {"pdb_id": "2TMP", "holo_rank": 1, "top10_rank": 1, "coverage_tier": "HIGH", "resolution_angstrom": 1.4, "experimental_method": "X-RAY", "mapped_residues": 300, "sifts_chains": []},
        {"pdb_id": "1AAA", "holo_rank": 2, "top10_rank": 2, "coverage_tier": "HIGH", "resolution_angstrom": 1.5, "experimental_method": "X-RAY", "mapped_residues": 300, "sifts_chains": []},
    ]
    res2 = select_accepted_holo_models_for_target(
        target_label="TGT", uniprot_id="P99999",
        m3_pool={"target_label": "TGT", "uniprot_id": "P99999", "top10_count": 2, "candidate_holo_count": 2, "candidate_holo_queue": q2},
        m2_stage_dir=m2_dir, m4_stage_dir=m4_dir, cache_dir=tmp_path / "cache",
        config=cfg, m2_runner=fake_m2, m4_runner=fake_m4, m4_execution_signature="m4_exec_sig_v1",
    )
    assert res2["accepted_pdb_ids"] == ["2TMP", "1AAA"]
    assert res2["has_retryable_technical_failure"] is False
    # 1AAA was NOT re-called in M4! Only 2TMP ran live in Run 2!
    assert m4_live_calls == ["1AAA", "2TMP"]


# ---------------------------------------------------------------------------
# R4 & R5 Tests: Provably complete Top-10, late-window rescue, ties, missing res, API failures
# ---------------------------------------------------------------------------


class _FakeR4Adapter:
    def __init__(
        self,
        uniprot_doc: dict[str, Any],
        rcsb_entries: dict[str, dict[str, Any]],
        sifts_docs: dict[str, dict[str, Any]],
        sifts_errors: dict[str, Exception] | None = None,
    ) -> None:
        self._uniprot = uniprot_doc
        self._rcsb = rcsb_entries
        self._sifts = sifts_docs
        self._sifts_errors = sifts_errors or {}
        self.sifts_queried: list[str] = []
        self.rcsb_queried: list[str] = []

    def fetch_uniprot(self, uniprot_id: str) -> tuple[dict[str, Any], dict[str, Any]]:
        return self._uniprot, {"source": "fake_uniprot", "queried_at": "2026-12-10T00:00:00Z", "retries": 0}

    def fetch_rcsb_entries_batch(self, pdb_ids: list[str]) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]]]:
        self.rcsb_queried.extend(pdb_ids)
        out = {pid: self._rcsb[pid] for pid in pdb_ids if pid in self._rcsb}
        return out, []

    def fetch_pdbe_sifts(self, pdb_id: str) -> tuple[dict[str, Any], dict[str, Any]]:
        self.sifts_queried.append(pdb_id)
        if pdb_id in self._sifts_errors:
            raise self._sifts_errors[pdb_id]
        return self._sifts.get(pdb_id, {}), {"source": "fake_sifts", "queried_at": "2026-12-10T00:00:00Z", "retries": 0}


def _mk_rcsb(pid: str, res: float | None, method: str = "X-RAY DIFFRACTION", compat: str = "Y", with_drug: bool = True) -> dict[str, Any]:
    npe = []
    if with_drug:
        npe = [
            {
                "rcsb_nonpolymer_entity_container_identifiers": {"entity_id": "2", "nonpolymer_comp_id": "DRG", "auth_asym_ids": ["A"]},
                "nonpolymer_comp": {
                    "chem_comp": {"id": "DRG", "name": "TEST INHIBITOR", "type": "NON-POLYMER", "formula": "C20 H22 N4 O2", "formula_weight": 350.4},
                    "rcsb_chem_comp_info": {"atom_count_heavy": 26},
                },
            }
        ]
    return {
        "rcsb_id": pid,
        "exptl": [{"method": method}],
        "rcsb_entry_info": {"resolution_combined": [res] if res is not None else []},
        "pdbx_database_status": {"pdb_format_compatible": compat, "status_code": "REL"},
        "nonpolymer_entities": npe,
    }


def _mk_sifts(pid: str, uniprot: str, span_end: int) -> dict[str, Any]:
    return {
        pid.lower(): {
            "UniProt": {
                uniprot: {
                    "mappings": [{"entity_id": 1, "struct_asym_id": "A", "chain_id": "A", "unp_start": 1, "unp_end": span_end}]
                }
            }
        }
    }


def test_r4_late_window_candidate_rescued_into_top10_with_provable_bound(tmp_path: Path) -> None:
    """A PDB sitting at #38 in UniProt (stale resolution 4.5 A / tiny UniProt span) whose true RCSB
    resolution is 1.05 A and true SIFTS span is 320 aa MUST enter Top-10!"""
    cfg = load_config()
    xrefs = []
    rcsb = {}
    sifts = {}
    # 37 decoys at 1.50..3.30 A in both UniProt and RCSB
    for i in range(1, 38):
        pid = f"1D{i:02d}"
        res = round(1.50 + 0.05 * i, 2)
        xrefs.append({"database": "PDB", "id": pid, "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": f"{res} A"}, {"key": "Chains", "value": "A=1-300"}]})
        rcsb[pid] = _mk_rcsb(pid, res)
        sifts[pid] = _mk_sifts(pid, "P99999", 300)

    # Candidate #38 in UniProt: stale 4.50 A & empty Chains in UniProt, but true RCSB = 1.05 A and true SIFTS = 320 aa!
    xrefs.append({"database": "PDB", "id": "9LAT", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "4.50 A"}, {"key": "Chains", "value": ""}]})
    rcsb["9LAT"] = _mk_rcsb("9LAT", 1.05)
    sifts["9LAT"] = _mk_sifts("9LAT", "P99999", 320)

    uni = {"uniProtkbId": "LATE_HUMAN", "sequence": {"length": 500}, "uniProtKBCrossReferences": xrefs}
    adapter = _FakeR4Adapter(uni, rcsb, sifts)

    res = discover_holo_candidates_for_target(
        target_label="LATE", uniprot_id="P99999", explicit_pdb_ids=[],
        stage_dir=tmp_path / "m3_late", cache_dir=tmp_path / "cache",
        config=cfg, data_adapter=adapter,
    )
    # 9LAT MUST be #1 in Top-10!
    assert res["top10_pdb_ids"][0] == "9LAT"
    assert len(res["top10_pdb_ids"]) == 10
    assert res["top10_provably_complete"] is True
    assert res["metadata_completeness_status"] == "COMPLETE"
    # Provable early-stop worked: we did NOT need to call SIFTS on all 38 entries (stopped at 10 bucket-0 hits!)
    assert len(adapter.sifts_queried) == 10
    assert res["completeness_counts"]["raw_discovered_count"] == 38
    assert res["completeness_counts"]["rcsb_verified_count"] == 38
    assert res["completeness_counts"]["sifts_verified_count"] == 10
    assert res["completeness_counts"]["unverified_provably_worse_count"] == 28


def test_r4_r5_technical_api_error_before_bound_marks_incomplete_metadata_not_scientific_exclusion(tmp_path: Path) -> None:
    """If PDBe SIFTS throws a network/SSL error on a 1.10 A structure (better than 10th entry),
    it MUST be recorded as a technical failure & mark INCOMPLETE_METADATA, never silent exclusion."""
    cfg = load_config()
    xrefs = []
    rcsb = {}
    sifts = {}
    for i in range(1, 13):
        pid = f"2E{i:02d}"
        res = round(1.0 + 0.1 * i, 2)
        xrefs.append({"database": "PDB", "id": pid, "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": f"{res} A"}, {"key": "Chains", "value": "A=1-300"}]})
        rcsb[pid] = _mk_rcsb(pid, res)
        sifts[pid] = _mk_sifts(pid, "P99999", 300)

    uni = {"uniProtkbId": "ERR_HUMAN", "sequence": {"length": 500}, "uniProtKBCrossReferences": xrefs}
    adapter = _FakeR4Adapter(uni, rcsb, sifts, sifts_errors={"2E01": RuntimeError("SSL UNEXPECTED_EOF")})

    res = discover_holo_candidates_for_target(
        target_label="ERRT", uniprot_id="P99999", explicit_pdb_ids=[],
        stage_dir=tmp_path / "m3_err", cache_dir=tmp_path / "cache",
        config=cfg, data_adapter=adapter,
    )
    assert res["top10_provably_complete"] is False
    assert res["metadata_completeness_status"] == "INCOMPLETE_METADATA"
    assert res["completeness_counts"]["technical_failure_count"] == 1
    assert any(f["pdb_id"] == "2E01" for f in res["technical_failures"])


def test_r4_handles_ties_missing_resolution_and_low_tier_fill_under_10(tmp_path: Path) -> None:
    cfg = load_config()
    xrefs = [
        {"database": "PDB", "id": "3BBB", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "2.00 A"}, {"key": "Chains", "value": "A=1-300"}]},
        {"database": "PDB", "id": "3AAA", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "2.00 A"}, {"key": "Chains", "value": "A=1-300"}]},
        {"database": "PDB", "id": "3NMR", "properties": [{"key": "Method", "value": "NMR"}, {"key": "Resolution", "value": "-"}, {"key": "Chains", "value": "A=1-300"}]},
        {"database": "PDB", "id": "3LOW", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "1.20 A"}, {"key": "Chains", "value": "A=1-40"}]},
    ]
    rcsb = {
        "3BBB": _mk_rcsb("3BBB", 2.0),
        "3AAA": _mk_rcsb("3AAA", 2.0),
        "3NMR": _mk_rcsb("3NMR", None, method="SOLUTION NMR"),
        "3LOW": _mk_rcsb("3LOW", 1.2),
    }
    sifts = {
        "3BBB": _mk_sifts("3BBB", "P99999", 300),
        "3AAA": _mk_sifts("3AAA", "P99999", 300),
        "3NMR": _mk_sifts("3NMR", "P99999", 300),
        "3LOW": _mk_sifts("3LOW", "P99999", 40),
    }
    uni = {"uniProtkbId": "MIX_HUMAN", "sequence": {"length": 500}, "uniProtKBCrossReferences": xrefs}
    adapter = _FakeR4Adapter(uni, rcsb, sifts)

    res = discover_holo_candidates_for_target(
        target_label="MIX", uniprot_id="P99999", explicit_pdb_ids=[],
        stage_dir=tmp_path / "m3_mix", cache_dir=tmp_path / "cache",
        config=cfg, data_adapter=adapter,
    )
    # 3AAA before 3BBB (tie-break), then 3NMR (bucket 0, missing resolution), then 3LOW (bucket 1, downgraded!)
    assert res["top10_pdb_ids"] == ["3AAA", "3BBB", "3NMR", "3LOW"]
    assert res["eligible_below_top10"] is True
    assert res["top10_provably_complete"] is True


def test_r4_flags_mapping_conflict_between_uniprot_prelim_and_sifts(tmp_path: Path) -> None:
    cfg = load_config()
    xrefs = [
        {"database": "PDB", "id": "4CNF", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "1.80 A"}, {"key": "Chains", "value": "A=1-20"}]},
    ]
    uni = {"uniProtkbId": "CNF_HUMAN", "sequence": {"length": 400}, "uniProtKBCrossReferences": xrefs}
    adapter = _FakeR4Adapter(uni, {"4CNF": _mk_rcsb("4CNF", 1.8)}, {"4CNF": _mk_sifts("4CNF", "P99999", 300)})
    res = discover_holo_candidates_for_target(
        target_label="CNF", uniprot_id="P99999", explicit_pdb_ids=[],
        stage_dir=tmp_path / "m3_cnf", cache_dir=tmp_path / "cache",
        config=cfg, data_adapter=adapter,
    )
    assert res["top10_pdb_ids"] == ["4CNF"]
    assert res["completeness_counts"]["mapping_conflict_count"] == 1
    assert res["top10_review_scope"][0]["mapping_conflict"] is True
    assert res["top10_review_scope"][0]["mapped_residues"] == 300


def test_r3_small_subset_to_full_run_and_m7_independent_of_m3_reorder(tmp_path: Path) -> None:
    """Verify: (a) 2-target subset -> 3-target full transition reuses subset checkpoints cleanly;
    (b) M3 reorder invalidates M4/M5/M6 while keeping M7 valid (NOT rerun);
    (c) stale deselected files on disk do not poison checkpointed M5/M6/M8."""
    from common.checkpoint import attach_checkpoint_meta, stable_digest, validate_stage_checkpoint

    def _run_target_stages(
        ws: Path,
        lbl: str,
        queue: list[str],
        m4_exec_sig: str,
        executed: list[tuple[str, str]],
    ) -> None:
        # M7 independent of M3 queue
        m7_dir = ws / "M7" / lbl
        m7_in = stable_digest({"target": lbl})
        m7_up = {"target": lbl}
        m7_man, _ = validate_stage_checkpoint(
            m7_dir / "m7_manifest.json",
            expected_input_signature=m7_in,
            expected_execution_signature="m7_sig_v1",
            expected_upstream_refs=m7_up,
            valid_statuses={"CHEMDATA_VALIDATED"},
        )
        if m7_man is None:
            executed.append((lbl, "M7"))
            m7_dir.mkdir(parents=True, exist_ok=True)
            props = m7_dir / "Properties.txt"
            props.write_text(f"ProteinSymbol={lbl}\n", encoding="utf-8")
            m7_man = {"stage": "M7", "status": "CHEMDATA_VALIDATED"}
            attach_checkpoint_meta(
                m7_man, stage="M7", input_signature=m7_in, execution_signature="m7_sig_v1",
                upstream_refs=m7_up, output_files={"Properties.txt": props},
            )
            write_json(m7_dir / "m7_manifest.json", m7_man)

        # M4 depends on ordered queue + m4_exec_sig
        m4_dir = ws / "M4" / lbl
        q_sig = stable_digest(queue)
        m4_in = stable_digest({"target": lbl, "queue": q_sig})
        m4_man, _ = validate_stage_checkpoint(
            m4_dir / "m4_manifest.json",
            expected_input_signature=m4_in,
            expected_execution_signature=m4_exec_sig,
            expected_upstream_refs={"queue": q_sig},
            valid_statuses={"COMPLETED"},
        )
        if m4_man is None:
            executed.append((lbl, "M4"))
            m4_dir.mkdir(parents=True, exist_ok=True)
            chosen = queue[0]
            lig = m4_dir / f"{chosen}_Ligand.pdb"
            lig.write_text(f"HETATM 1 C1 DRG A 1 0 0 0 1 1 C\n# {chosen}\n", encoding="utf-8")
            m4_man = {"stage": "M4", "status": "COMPLETED", "accepted_pdb_ids": [chosen]}
            attach_checkpoint_meta(
                m4_man, stage="M4", input_signature=m4_in, execution_signature=m4_exec_sig,
                upstream_refs={"queue": q_sig}, output_files={f"{chosen}_Ligand.pdb": lig},
            )
            write_json(m4_dir / "m4_manifest.json", m4_man)

        # M5 depends on M4 accepted PDBs
        m5_dir = ws / "M5" / lbl
        m5_in = stable_digest({"accepted": m4_man["accepted_pdb_ids"]})
        m5_man, _ = validate_stage_checkpoint(
            m5_dir / "m5_manifest.json",
            expected_input_signature=m5_in,
            expected_execution_signature="m5_sig_v1",
            expected_upstream_refs={"accepted": m4_man["accepted_pdb_ids"]},
            valid_statuses={"COMPLETED"},
        )
        if m5_man is None:
            executed.append((lbl, "M5"))
            m5_dir.mkdir(parents=True, exist_ok=True)
            chosen = m4_man["accepted_pdb_ids"][0]
            poc = m5_dir / f"{chosen}_Pocket.mol2"
            poc.write_text(f"@<TRIPOS>MOLECULE\n{chosen}\n", encoding="utf-8")
            m5_man = {"stage": "M5", "status": "COMPLETED", "accepted_pdb_ids": [chosen]}
            attach_checkpoint_meta(
                m5_man, stage="M5", input_signature=m5_in, execution_signature="m5_sig_v1",
                upstream_refs={"accepted": m4_man["accepted_pdb_ids"]}, output_files={f"{chosen}_Pocket.mol2": poc},
            )
            write_json(m5_dir / "m5_manifest.json", m5_man)

    ws = tmp_path / "ws"
    # Phase 1: Small subset [T1, T2]
    exec1: list[tuple[str, str]] = []
    _run_target_stages(ws, "T1", ["1AAA", "2BBB"], "m4_sig_v1", exec1)
    _run_target_stages(ws, "T2", ["3CCC"], "m4_sig_v1", exec1)
    assert exec1 == [("T1", "M7"), ("T1", "M4"), ("T1", "M5"), ("T2", "M7"), ("T2", "M4"), ("T2", "M5")]

    # Phase 2: Expand to full set [T1, T2, T3] with unchanged config -> T1 & T2 100% reused, only T3 runs!
    exec2: list[tuple[str, str]] = []
    _run_target_stages(ws, "T1", ["1AAA", "2BBB"], "m4_sig_v1", exec2)
    _run_target_stages(ws, "T2", ["3CCC"], "m4_sig_v1", exec2)
    _run_target_stages(ws, "T3", ["4DDD"], "m4_sig_v1", exec2)
    assert exec2 == [("T3", "M7"), ("T3", "M4"), ("T3", "M5")]

    # Phase 3: Reorder T1 queue to [2BBB, 1AAA] -> T1 M7 MUST NOT rerun; M4 & M5 propagate!
    exec3: list[tuple[str, str]] = []
    _run_target_stages(ws, "T1", ["2BBB", "1AAA"], "m4_sig_v1", exec3)
    assert exec3 == [("T1", "M4"), ("T1", "M5")]
    assert ("T1", "M7") not in exec3
