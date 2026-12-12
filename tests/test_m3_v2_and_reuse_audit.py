"""TDD tests for CKB_process_v2 M3 Holo-priority prescreening, ranking, and pre-download reuse audit.

Tests exercise public seams only:
- M3.selector.classify_ccd_component
- M3.selector.classify_coverage_tier
- M3.selector.discover_holo_candidates_for_target (via pluggable data_adapter)
- common.reuse_audit.audit_v2_reuse_plan
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from common.io_utils import load_config
from M3.selector import (
    classify_ccd_component,
    classify_coverage_tier,
    discover_holo_candidates_for_target,
)


def _m3_cfg() -> dict[str, Any]:
    return load_config()["m3_v2"]


# --- Slice 1: Per-CCD classification & tiered coverage rules ---


def test_classify_ccd_separates_cofactors_buffers_organics_and_uncertain() -> None:
    cfg = _m3_cfg()

    hem = classify_ccd_component(
        {"ccd_id": "HEM", "name": "PROTOPORPHYRIN IX CONTAINING FE", "type": "NON-POLYMER", "formula": "C34 H32 Fe N4 O4", "formula_weight": 616.49, "heavy_atom_count": 43},
        cfg,
    )
    assert hem["category"] == "EXCLUDED"
    assert "COFACTOR" in hem["rule_reason"]
    assert hem["rules_version"] == cfg["ccd_rules_version"]

    gol = classify_ccd_component(
        {"ccd_id": "GOL", "name": "GLYCEROL", "type": "NON-POLYMER", "formula": "C3 H8 O3", "formula_weight": 92.09, "heavy_atom_count": 6},
        cfg,
    )
    assert gol["category"] == "EXCLUDED"

    zn = classify_ccd_component(
        {"ccd_id": "ZN", "name": "ZINC ION", "type": "NON-POLYMER", "formula": "Zn", "formula_weight": 65.38, "heavy_atom_count": 1},
        cfg,
    )
    assert zn["category"] == "EXCLUDED"

    drug = classify_ccd_component(
        {"ccd_id": "KEJ", "name": "UPADACITINIB", "type": "NON-POLYMER", "formula": "C17 H19 F3 N6 O", "formula_weight": 380.37, "heavy_atom_count": 27},
        cfg,
    )
    assert drug["category"] == "CANDIDATE_ORGANIC_SMALL_MOLECULE"
    assert drug["carbon_atom_count"] == 17
    assert drug["heavy_atom_count"] == 27

    # Diarylurea inhibitor containing 'urea' in IUPAC name MUST NOT be falsely excluded as buffer urea!
    diarylurea = classify_ccd_component(
        {"ccd_id": "BAX", "name": "4-{4-[({[4-CHLORO-3-(TRIFLUOROMETHYL)PHENYL]AMINO}CARBONYL)AMINO]PHENOXY}-N-METHYLPYRIDINE-2-CARBOXAMIDE UREA", "type": "NON-POLYMER", "formula": "C21 H16 Cl F3 N4 O3", "formula_weight": 464.82, "heavy_atom_count": 32},
        cfg,
    )
    assert diarylurea["category"] == "CANDIDATE_ORGANIC_SMALL_MOLECULE"

    peg_detergent = classify_ccd_component(
        {"ccd_id": "Z9P", "name": "OCTAETHYLENE GLYCOL MONODODECYL ETHER POLYETHYLENE GLYCOL", "type": "NON-POLYMER", "formula": "C28 H58 O9", "formula_weight": 538.75, "heavy_atom_count": 37},
        cfg,
    )
    assert peg_detergent["category"] == "EXCLUDED"

    # Missing metadata or failed CCD lookup MUST become UNCERTAIN, never silently dropped or promoted
    missing = classify_ccd_component(
        {"ccd_id": "X99", "name": "", "type": "", "formula": "", "formula_weight": None, "heavy_atom_count": None},
        cfg,
    )
    assert missing["category"] == "UNCERTAIN"
    assert "MISSING" in missing["rule_reason"]

    api_fail = classify_ccd_component(
        {"ccd_id": "Y88", "query_failed": True, "query_error": "HTTP 503"},
        cfg,
    )
    assert api_fail["category"] == "UNCERTAIN"
    assert "QUERY_FAILED" in api_fail["rule_reason"]


def test_classify_coverage_tier_handles_high_medium_low_and_excludes_microfragments() -> None:
    cfg = _m3_cfg()

    # Full kinase domain (280 aa) on a 1154-aa protein -> HIGH despite 24% ratio
    kinase = classify_coverage_tier(mapped_residues=280, uniprot_seq_length=1154, cfg=cfg)
    assert kinase["coverage_tier"] == "HIGH"
    assert kinase["domain_bucket"] == 0
    assert kinase["low_coverage_review_flag"] is False

    # Small protein (130 aa) covering 90% of a 145-aa cytokine -> HIGH
    cytokine = classify_coverage_tier(mapped_residues=130, uniprot_seq_length=145, cfg=cfg)
    assert cytokine["coverage_tier"] == "HIGH"
    assert cytokine["domain_bucket"] == 0

    # 120-aa PH domain on a 480-aa kinase -> MEDIUM (25%)
    ph_domain = classify_coverage_tier(mapped_residues=120, uniprot_seq_length=480, cfg=cfg)
    assert ph_domain["coverage_tier"] == "MEDIUM"
    assert ph_domain["domain_bucket"] == 0

    # 45-aa small domain on a 600-aa protein -> LOW (downgraded & flagged, NOT silently dropped)
    small_dom = classify_coverage_tier(mapped_residues=45, uniprot_seq_length=600, cfg=cfg)
    assert small_dom["coverage_tier"] == "LOW"
    assert small_dom["domain_bucket"] == 1
    assert small_dom["low_coverage_review_flag"] is True

    # 12-aa epitope peptide on a 600-aa protein -> EXCLUDED_FRAGMENT
    peptide = classify_coverage_tier(mapped_residues=12, uniprot_seq_length=600, cfg=cfg)
    assert peptide["coverage_tier"] == "EXCLUDED_FRAGMENT"


class _FakeM3Adapter:
    """In-memory adapter satisfying M3 data-fetch contract for deterministic offline testing."""

    def __init__(
        self,
        uniprot_doc: dict[str, Any],
        rcsb_entries: dict[str, dict[str, Any]],
        sifts_docs: dict[str, dict[str, Any]],
        rcsb_errors: dict[str, str] | None = None,
    ) -> None:
        self._uniprot = uniprot_doc
        self._rcsb = rcsb_entries
        self._sifts = sifts_docs
        self._rcsb_errors = rcsb_errors or {}

    def fetch_uniprot(self, uniprot_id: str) -> tuple[dict[str, Any], dict[str, Any]]:
        return self._uniprot, {"source": "fake_uniprot", "queried_at": "2026-12-10T00:00:00Z", "retries": 0}

    def fetch_rcsb_entries_batch(self, pdb_ids: list[str]) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]]]:
        out: dict[str, dict[str, Any]] = {}
        errs: list[dict[str, Any]] = []
        for pid in pdb_ids:
            if pid in self._rcsb_errors:
                errs.append({"pdb_id": pid, "endpoint": "fake_graphql", "error": self._rcsb_errors[pid], "retries": 3})
            elif pid in self._rcsb:
                out[pid] = self._rcsb[pid]
        return out, errs

    def fetch_pdbe_sifts(self, pdb_id: str) -> tuple[dict[str, Any], dict[str, Any]]:
        return self._sifts.get(pdb_id, {}), {"source": "fake_sifts", "queried_at": "2026-12-10T00:00:00Z", "retries": 0}


def test_discover_holo_candidates_ranks_by_coverage_confidence_resolution_and_never_backfills_apo(tmp_path: Path) -> None:
    cfg = load_config()
    # Target has 5 PDBs:
    # - 1APO (1.2 A, HIGH): only GOL buffer -> NOT in candidate_holo_queue (no Apo backfill!)
    # - 2COF (1.5 A, HIGH): HEM cofactor + real drug ITU -> MUST be candidate Holo (cofactor doesn't kill PDB!)
    # - 3MED (1.1 A, MEDIUM): real drug DRG -> lower priority than HIGH 2COF despite better resolution!
    # - 4UNC (1.4 A, HIGH): unknown CCD UNK -> enters queue AFTER confident organic 2COF (confidence rank 2)
    # - 5LOW (3.8 A, HIGH): >3.0 A resolution MUST NOT be hard-excluded! Contains drug DR2
    # - 6CIF (1.0 A, HIGH): pdb_format_compatible=N -> excluded explicitly
    uniprot_doc = {
        "uniProtkbId": "TEST_HUMAN",
        "sequence": {"length": 500},
        "uniProtKBCrossReferences": [
            {"database": "PDB", "id": "6CIF", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "1.00 A"}, {"key": "Chains", "value": "A=1-400"}]},
            {"database": "PDB", "id": "3MED", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "1.10 A"}, {"key": "Chains", "value": "A=1-120"}]},
            {"database": "PDB", "id": "1APO", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "1.20 A"}, {"key": "Chains", "value": "A=1-400"}]},
            {"database": "PDB", "id": "4UNC", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "1.40 A"}, {"key": "Chains", "value": "A=1-400"}]},
            {"database": "PDB", "id": "2COF", "properties": [{"key": "Method", "value": "X-ray"}, {"key": "Resolution", "value": "1.50 A"}, {"key": "Chains", "value": "A=1-400"}]},
            {"database": "PDB", "id": "5LOW", "properties": [{"key": "Method", "value": "EM"}, {"key": "Resolution", "value": "3.80 A"}, {"key": "Chains", "value": "A=1-400"}]},
        ],
    }

    def _entry(pid: str, res: float, method: str, compat: str, ccds: list[dict[str, Any]]) -> dict[str, Any]:
        return {
            "rcsb_id": pid,
            "exptl": [{"method": method}],
            "rcsb_entry_info": {"resolution_combined": [res]},
            "pdbx_database_status": {"pdb_format_compatible": compat},
            "nonpolymer_entities": [{"nonpolymer_comp": c} for c in ccds],
        }

    def _ccd(cid: str, name: str, ctype: str, formula: str, fw: float | None, heavy: int | None) -> dict[str, Any]:
        return {
            "chem_comp": {"id": cid, "name": name, "type": ctype, "formula": formula, "formula_weight": fw},
            "rcsb_chem_comp_info": {"atom_count_heavy": heavy},
        }

    rcsb_entries = {
        "6CIF": _entry("6CIF", 1.0, "X-RAY DIFFRACTION", "N", []),
        "3MED": _entry("3MED", 1.1, "X-RAY DIFFRACTION", "Y", [_ccd("DRG", "TEST DRUG 1", "NON-POLYMER", "C20 H22 N4 O2", 350.4, 26)]),
        "1APO": _entry("1APO", 1.2, "X-RAY DIFFRACTION", "Y", [_ccd("GOL", "GLYCEROL", "NON-POLYMER", "C3 H8 O3", 92.1, 6)]),
        "4UNC": _entry("4UNC", 1.4, "X-RAY DIFFRACTION", "Y", [_ccd("UNK", "", "", "", None, None)]),
        "2COF": _entry("2COF", 1.5, "X-RAY DIFFRACTION", "Y", [
            _ccd("HEM", "HEME", "NON-POLYMER", "C34 H32 Fe N4 O4", 616.5, 43),
            _ccd("ITU", "ETHYLISOTHIOUREA DRUG", "NON-POLYMER", "C14 H16 N2 O2 S", 276.4, 19),
        ]),
        "5LOW": _entry("5LOW", 3.8, "ELECTRON MICROSCOPY", "Y", [_ccd("DR2", "CRYOEM INHIBITOR", "NON-POLYMER", "C22 H25 F N4 O3", 412.5, 30)]),
    }

    def _sifts(pid: str, u_end: int) -> dict[str, Any]:
        return {
            pid.lower(): {
                "UniProt": {
                    "P99999": {
                        "mappings": [
                            {"entity_id": 1, "struct_asym_id": "A", "chain_id": "A", "unp_start": 1, "unp_end": u_end}
                        ]
                    }
                }
            }
        }

    sifts_docs = {
        "6CIF": _sifts("6CIF", 400),
        "3MED": _sifts("3MED", 120),
        "1APO": _sifts("1APO", 400),
        "4UNC": _sifts("4UNC", 400),
        "2COF": _sifts("2COF", 400),
        "5LOW": _sifts("5LOW", 400),
    }

    adapter = _FakeM3Adapter(uniprot_doc, rcsb_entries, sifts_docs)
    res = discover_holo_candidates_for_target(
        target_label="TEST",
        uniprot_id="P99999",
        explicit_pdb_ids=[],
        stage_dir=tmp_path / "m3_test",
        cache_dir=tmp_path / "cache",
        config=cfg,
        data_adapter=adapter,
    )

    # 5 eligible entries (< 10 -> explicitly flagged eligible_below_top10)
    assert res["eligible_count"] == 5
    assert res["eligible_below_top10"] is True
    assert any(s["pdb_id"] == "6CIF" and "MMCIF_ONLY" in s["reason"] for s in res["excluded"])

    # Candidate Holo queue MUST exclude 1APO (no Apo backfill) and preserve exact ranking:
    # 1) 2COF (HIGH, CONFIDENT, 1.5 A)
    # 2) 5LOW (HIGH, CONFIDENT, 3.8 A) — NOT excluded by any 3.0 A cutoff!
    # 3) 4UNC (HIGH, UNCERTAIN, 1.4 A) — ranked after HIGH CONFIDENT!
    # 4) 3MED (MEDIUM, CONFIDENT, 1.1 A) — coverage tier priority over resolution!
    holo_ids = [h["pdb_id"] for h in res["candidate_holo_queue"]]
    assert holo_ids == ["2COF", "5LOW", "4UNC", "3MED"]
    assert "1APO" not in holo_ids
    # Per-CCD classification preserved on 2COF (both HEM excluded and ITU candidate)
    cof_entry = res["candidate_holo_queue"][0]
    ccd_cats = {c["ccd_id"]: c["category"] for c in cof_entry["ccd_classifications"]}
    assert ccd_cats == {"HEM": "EXCLUDED", "ITU": "CANDIDATE_ORGANIC_SMALL_MOLECULE"}


# --- Slice 2: Pre-download reuse audit (SHA-256 & signature verified, never trusting status alone) ---


def test_v2_writable_path_guard_blocks_v1_and_package_roots() -> None:
    import pytest
    from common.io_utils import ensure_v2_writable_path, project_root

    pkg = project_root()
    mas = pkg.parent
    for forbidden in (
        pkg / "leak.txt",
        mas / "CKB_DataProcess" / "leak.txt",
        mas / "ExpA" / "leak.txt",
        mas / "CKB_RuntimeData" / "leak.txt",
    ):
        with pytest.raises(ValueError):
            ensure_v2_writable_path(forbidden, "test_out")

    ok = ensure_v2_writable_path(mas / "ExpA_v2" / "pipeline_workspace" / "ok.txt", "test_out")
    assert "ExpA_v2" in str(ok)


def test_reuse_audit_verifies_hashes_and_signatures_strictly(tmp_path: Path) -> None:
    import hashlib
    import json

    from common.io_utils import project_root, sha256_file, write_json
    from common.reuse_audit import VALID_REUSE_ACTIONS, audit_v2_reuse_plan

    cfg = load_config()
    v1_ws = tmp_path / "v1_ws"
    v2_code = project_root()
    v1_code = v2_code  # identical M4/M5/M6 code hashes

    def _make_m2(target: str, pdb_id: str, corrupt_file: bool = False) -> Path:
        m2_dir = v1_ws / "M2" / target
        pdb_dir = m2_dir / "downloaded_raw" / target / pdb_id
        pdb_dir.mkdir(parents=True, exist_ok=True)
        orig = pdb_dir / f"{pdb_id}.pdb"
        chain = pdb_dir / "A_AminoAcids.pdb"
        comp = pdb_dir / "A_DRG_301.pdb"
        orig.write_text("ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\nEND\n", encoding="utf-8")
        chain.write_text("ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\nEND\n", encoding="utf-8")
        comp.write_text("HETATM    1  C1  DRG A 301      12.000  12.000  12.000  1.00 20.00           C\nEND\n", encoding="utf-8")
        write_json(m2_dir / "environment_audit.json", {"status": "READY", "ready": True, "image": cfg["docker"]["mccs_image"], "image_id": "sha256:test_img"})
        rec = {
            "pdb_id": pdb_id,
            "status": "COMPLETED",
            "original_pdb": {"filename": orig.name, "relative_path": orig.relative_to(m2_dir).as_posix(), "size_bytes": orig.stat().st_size, "sha256": sha256_file(orig)},
            "protein_chain_files": [{"filename": chain.name, "relative_path": chain.relative_to(m2_dir).as_posix(), "size_bytes": chain.stat().st_size, "sha256": sha256_file(chain)}],
            "component_files": [{"filename": comp.name, "relative_path": comp.relative_to(m2_dir).as_posix(), "size_bytes": comp.stat().st_size, "sha256": sha256_file(comp), "chain_id": "A", "component_id": "DRG"}],
        }
        if corrupt_file:
            chain.write_text("CORRUPTED_BYTES\n", encoding="utf-8")
        man_path = m2_dir / "m2_manifest.json"
        if man_path.is_file():
            man = json.loads(man_path.read_text(encoding="utf-8"))
            man["structures"].append(rec)
        else:
            man = {"stage": "M2", "target_label": target, "status": "COMPLETED", "structures": [rec]}
        write_json(man_path, man)
        return m2_dir

    # PDB 1OKK: valid M2 + valid M4 (fast-path ACCEPT Holo) + valid M5 + valid M6 -> REUSE_M2_AND_DOWNSTREAM
    _make_m2("TGT1", "1OKK")
    m4_sdir = v1_ws / "M4" / "TGT1" / "structures" / "1OKK"
    (m4_sdir / "decisions").mkdir(parents=True, exist_ok=True)
    (m4_sdir / "output").mkdir(parents=True, exist_ok=True)
    aa_p = m4_sdir / "output" / "AminoAcids.pdb"
    lig_p = m4_sdir / "output" / "Ligand.pdb"
    aa_p.write_text("ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 20.00           C\nEND\n", encoding="utf-8")
    lig_p.write_text("HETATM    1  C1  DRG A 301      12.000  12.000  12.000  1.00 20.00           C\nEND\n", encoding="utf-8")
    write_json(m4_sdir / "output" / "ligand_metadata.json", {"filename": "A_DRG_301.pdb", "component_id": "DRG"})
    write_json(m4_sdir / "decisions" / "receptor_decision.json", {"pdb_id": "1OKK", "status": "CONFIRMED"})
    write_json(m4_sdir / "decisions" / "ligand_decision.json", {"pdb_id": "1OKK", "status": "CONFIRMED"})
    ev_pkg = {
        "schema_version": "1.0",
        "collected_at": "2026-12-09T00:00:00Z",
        "pdb_id": "1OKK",
        "target_label": "TGT1",
        "target_uniprot_id": "P12345",
        "is_simple_single_chain_holo": True,
        "protein_chain_files": [{"filename": "A_AminoAcids.pdb", "chain_id": "A", "residue_count": 1, "heavy_atom_count": 1}],
        "component_files": [{"filename": "A_DRG_301.pdb", "chain_id": "A", "component_id": "DRG", "heavy_atom_count": 1, "carbon_count": 1}],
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
    write_json(m4_sdir / "decisions" / "evidence_package.json", ev_pkg)
    write_json(
        m4_sdir / "decisions" / "structure_decision.json",
        {
            "pdb_id": "1OKK",
            "status": "COMPLETED",
            "curation_mode": "hybrid_deterministic_fast_path",
            "decision_source": "RULE",
            "effective_decision_status": "ACCEPT",
            "selected_chain_id": "A",
            "ligand_status": "CONFIRMED",
            "amino_acids_pdb": {"path": str(aa_p), "sha256": sha256_file(aa_p), "size_bytes": aa_p.stat().st_size},
            "ligand_pdb": {"path": str(lig_p), "sha256": sha256_file(lig_p), "size_bytes": lig_p.stat().st_size, "component_id": "DRG"},
        },
    )
    m5_sdir = v1_ws / "M5" / "TGT1" / "structures" / "1OKK"
    (m5_sdir / "output").mkdir(parents=True, exist_ok=True)
    (m5_sdir / "workdir").mkdir(parents=True, exist_ok=True)
    (m5_sdir / "logs").mkdir(parents=True, exist_ok=True)
    poc_p = m5_sdir / "output" / "Pocket.mol2"
    poc_p.write_text("@<TRIPOS>MOLECULE\npocket\n", encoding="utf-8")
    (m5_sdir / "workdir" / "AminoAcids.pdb").write_text(aa_p.read_text(encoding="utf-8"), encoding="utf-8")
    (m5_sdir / "workdir" / "Ligand.pdb").write_text(lig_p.read_text(encoding="utf-8"), encoding="utf-8")
    (m5_sdir / "workdir" / "prepare_inputs.spl").write_text("biopolymer addh M1 ALL\n", encoding="utf-8")
    (m5_sdir / "logs" / "surflex_protomol.log").write_text(
        "CMDLINE = surflex-dock.exe -proto_thresh 0.5 -proto_bloat 0 proto Ligand.mol2 AminoAcids_H.mol2 p_1okk\nSurflex-Dock v2.706.13294\n",
        encoding="utf-8",
    )
    write_json(
        m5_sdir / "m5_structure_manifest.json",
        {
            "pdb_id": "1OKK",
            "strategy": "LIGAND_GUIDED",
            "status": "POCKET_MOL2_VALIDATED",
            "pocket_mol2": {"path": str(poc_p), "sha256": sha256_file(poc_p), "size_bytes": poc_p.stat().st_size},
        },
    )
    m6_sdir = v1_ws / "M6" / "TGT1" / "structures" / "1OKK"
    payload = m6_sdir / "payload"
    payload.mkdir(parents=True, exist_ok=True)
    import struct

    from common.reuse_audit import compute_stage_signatures
    png_hdr = b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR" + struct.pack(">II", 2000, 2000) + b"\x08\x02\x00\x00\x00"
    req_contents = {
        "AminoAcids.pdb": aa_p.read_bytes(),
        "AminoAcids_fixed.pdb": aa_p.read_bytes(),
        "AminoAcids.mol2": b"@<TRIPOS>MOLECULE\n",
        "AminoAcids_fixed.pdbqt": b"ATOM      1  CA  ALA A   1      10.000  10.000  10.000\n",
        "Ligand.pdb": lig_p.read_bytes(),
        "Ligand.pdbqt": b"HETATM    1  C1  DRG A 301      12.000  12.000  12.000\n",
        "Pocket.mol2": poc_p.read_bytes(),
        "Pocket.conf": b"center_x = 12\ncenter_y = 12\ncenter_z = 12\nsize_x = 20\nsize_y = 20\nsize_z = 20\n",
        "Properties.txt": b"PdbId=1OKK\n",
        "Rendering.png": png_hdr,
    }
    files_meta = {}
    for fn, content in req_contents.items():
        fp = payload / fn
        fp.write_bytes(content)
        files_meta[fn] = {"size_bytes": fp.stat().st_size, "sha256": sha256_file(fp)}
    sigs_tmp = compute_stage_signatures(v1_code_root=v1_code, v2_code_root=v2_code, v2_config=cfg)
    write_json(
        m6_sdir / "m6_structure_manifest.json",
        {
            "pdb_id": "1OKK",
            "has_ligand": True,
            "status": "PAYLOAD_VALIDATED",
            "payload_dir": str(payload),
            "files": files_meta,
            "execution_provenance": {
                "docker_image": cfg["docker"]["mccs_image"],
                "docker_image_id": "sha256:test_img",
                "m6_config_signature": sigs_tmp["m6_config_signature"],
            },
        },
    )

    # PDB 2M2O: valid M2 only (no M4 in v1, e.g. was rank 4-6 in v1) -> REUSE_M2_RERUN_M4_M5_M6
    _make_m2("TGT1", "2M2O")

    # PDB 3BAD: M2 file corrupted (SHA-256 mismatch!) -> MUST NOT reuse M2 -> DOWNLOAD_AND_PROCESS
    _make_m2("TGT1", "3BAD", corrupt_file=True)

    # PDB 4NEW: not in v1 at all -> DOWNLOAD_AND_PROCESS
    # PDB 5APO: in Top-10, no candidate Holo -> SKIP_NO_CANDIDATE_HOLO
    # PDB 6OUT: eligible rank 11 (> Top-10) -> SKIP_NOT_IN_TOP10
    # PDB 7CIF: excluded mmCIF-only -> BLOCKED_MISSING_OR_INVALID_METADATA
    dryrun_target = {
        "target_label": "TGT1",
        "uniprot_id": "P12345",
        "eligible_pool": [
            {"pdb_id": "1OKK", "in_top10_review_scope": True, "top10_rank": 1, "enters_candidate_holo_queue": True, "coverage_tier": "HIGH", "resolution_angstrom": 1.5, "candidate_organic_ccd_ids": ["DRG"], "uncertain_ccd_ids": []},
            {"pdb_id": "2M2O", "in_top10_review_scope": True, "top10_rank": 2, "enters_candidate_holo_queue": True, "coverage_tier": "HIGH", "resolution_angstrom": 1.6, "candidate_organic_ccd_ids": ["DR2"], "uncertain_ccd_ids": []},
            {"pdb_id": "3BAD", "in_top10_review_scope": True, "top10_rank": 3, "enters_candidate_holo_queue": True, "coverage_tier": "HIGH", "resolution_angstrom": 1.7, "candidate_organic_ccd_ids": ["DR3"], "uncertain_ccd_ids": []},
            {"pdb_id": "4NEW", "in_top10_review_scope": True, "top10_rank": 4, "enters_candidate_holo_queue": True, "coverage_tier": "HIGH", "resolution_angstrom": 1.8, "candidate_organic_ccd_ids": ["DR4"], "uncertain_ccd_ids": []},
            {"pdb_id": "5APO", "in_top10_review_scope": True, "top10_rank": 5, "enters_candidate_holo_queue": False, "coverage_tier": "HIGH", "resolution_angstrom": 1.9, "candidate_organic_ccd_ids": [], "uncertain_ccd_ids": []},
            {"pdb_id": "6OUT", "in_top10_review_scope": False, "top10_rank": None, "enters_candidate_holo_queue": False, "coverage_tier": "HIGH", "resolution_angstrom": 2.5, "candidate_organic_ccd_ids": ["DR6"], "uncertain_ccd_ids": []},
        ],
        "candidate_holo_queue": [
            {"pdb_id": "1OKK", "holo_rank": 1},
            {"pdb_id": "2M2O", "holo_rank": 2},
            {"pdb_id": "3BAD", "holo_rank": 3},
            {"pdb_id": "4NEW", "holo_rank": 4},
        ],
        "excluded": [
            {"pdb_id": "7CIF", "stage": "RCSB_PDB_COMPATIBILITY", "reason": "MMCIF_ONLY_NOT_PDB_COMPATIBLE"},
        ],
    }

    audit = audit_v2_reuse_plan(
        target_dryrun_results=[dryrun_target],
        v1_workspace_root=v1_ws,
        v1_code_root=v1_code,
        v2_code_root=v2_code,
        v2_config=cfg,
    )
    by_pdb = {r["pdb_id"]: r for r in audit["candidate_rows"]}
    for r in audit["candidate_rows"]:
        assert r["reuse_action"] in VALID_REUSE_ACTIONS

    assert by_pdb["1OKK"]["reuse_action"] == "REUSE_M2_AND_DOWNSTREAM"
    assert by_pdb["1OKK"]["m2_reusable"] is True
    assert by_pdb["1OKK"]["m4_reusable"] is True
    assert by_pdb["1OKK"]["m5_reusable"] is True
    assert by_pdb["1OKK"]["m6_reusable"] is True

    assert by_pdb["2M2O"]["reuse_action"] == "REUSE_M2_RERUN_M4_M5_M6"
    assert by_pdb["2M2O"]["m2_reusable"] is True
    assert by_pdb["2M2O"]["m4_reusable"] is False

    # Corrupted M2 file MUST NOT be reused!
    assert by_pdb["3BAD"]["reuse_action"] == "DOWNLOAD_AND_PROCESS"
    assert by_pdb["3BAD"]["m2_reusable"] is False
    assert "HASH_MISMATCH" in by_pdb["3BAD"]["m2_audit_reason"]

    assert by_pdb["4NEW"]["reuse_action"] == "DOWNLOAD_AND_PROCESS"
    assert by_pdb["5APO"]["reuse_action"] == "SKIP_NO_CANDIDATE_HOLO"
    assert by_pdb["6OUT"]["reuse_action"] == "SKIP_NOT_IN_TOP10"
    assert by_pdb["7CIF"]["reuse_action"] == "BLOCKED_MISSING_OR_INVALID_METADATA"

