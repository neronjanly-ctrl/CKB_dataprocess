"""Day 3 Gate G3 real downstream compatibility smoke test: M4 synthesizer -> M5 (SYBYL/Surflex) -> M6 (Docker MCCS).

Tests:
1. 5NI9 (heterodimer dual-chain A+B with inter-chain TER, peptide C in pocket_evidence)
2. 3BRH (pseudo-Apo single-chain A with active-site mutant warning, peptide C + PO4 in pocket_evidence)
3. 1U72_with_hetatm (DHFR chain A + NDP organic cofactor retained inside AminoAcids.pdb + MTX in Ligand.pdb)
4. 1U72_protein_only (DHFR chain A protein-only AminoAcids.pdb + MTX in Ligand.pdb — control comparison if HETATM fails in SYBYL/Vega)
5. 4IAR (chimeric 5-HT1B-BRIL fusion stripped via SIFTS + ERM in Ligand.pdb)
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from common.io_utils import (
    default_external_runtime_root,
    ensure_external_path,
    load_config,
    project_root,
    read_json,
    utc_now,
    write_json,
)
from M4.structure_synthesizer import synthesize_from_decision
from M5.protomol import run_m5_for_target
from M6.payload_prep import run_m6_for_target


def _build_handcrafted_decision(
    gt_case: dict[str, Any], evidence: dict[str, Any]
) -> dict[str, Any]:
    """Construct a clean, schema-valid HUMAN_OVERRIDE `m4_decision.json` directly from verified Ground Truth."""
    pdb_id = gt_case["pdb_id"]
    rec_files = list(gt_case["expected_receptor_chain_files"])
    all_prot = evidence["whitelist"]["protein_chain_files"]
    excl_map = {e["filename"]: e for e in gt_case.get("expected_excluded_chains", [])}

    excluded_chain_files = []
    for fn in all_prot:
        if fn in rec_files:
            continue
        if fn in excl_map:
            excluded_chain_files.append(excl_map[fn])
        else:
            excluded_chain_files.append(
                {
                    "filename": fn,
                    "role": "ASYMMETRIC_UNIT_DUPLICATE",
                    "reason": "Excluded non-selected polymer chain",
                }
            )

    lig_gt = gt_case.get("expected_ligand_component")
    lig_obj = None
    if lig_gt is not None:
        lig_obj = {
            "filename": lig_gt["filename"],
            "component_id": lig_gt["component_id"],
            "binding_site_type": lig_gt.get("binding_site_type", "ORTHOSTERIC"),
            "is_covalent": bool(lig_gt.get("is_covalent", False)),
            "reason": lig_gt.get("reason", "Ground truth pharmacological ligand"),
        }

    return {
        "schema_version": "1.0",
        "case_id": gt_case["case_id"],
        "pdb_id": pdb_id,
        "target_uniprot_id": gt_case["target_uniprot_id"],
        "decision_source": "HUMAN_OVERRIDE",
        "decision_status": "ACCEPT",
        "site_evidence_tier": gt_case["expected_site_evidence_tier"],
        "structure_state": gt_case["structure_state"],
        "assembly_id": str(gt_case.get("expected_assembly_id", "1")),
        "receptor_chain_files": rec_files,
        "excluded_chain_files": excluded_chain_files,
        "retain_in_receptor_components": list(
            gt_case.get("expected_retain_in_receptor_components", [])
        ),
        "ligand_component_file": lig_obj,
        "pocket_evidence_files": list(gt_case.get("expected_pocket_evidence", [])),
        "scientific_warnings": list(gt_case.get("expected_scientific_warnings", [])),
        "evidence_refs": [
            {
                "source_type": "RCSB_METADATA",
                "ref_id": f"PDB:{pdb_id}",
                "quote_or_fact": gt_case.get("allele_or_variant_note") or gt_case["case_id"],
            }
        ],
        "uncertainties": [],
        "needs_human_review": False,
        "rationale_summary": f"Day 3 hand-crafted G3 smoke decision for {pdb_id}.",
    }


def run_day3_smoke(*, runtime_root: Path, gt_path: Path) -> dict[str, Any]:
    runtime_root = ensure_external_path(runtime_root, "runtime_root")
    bench_root = runtime_root / "llm_benchmark"
    m2_cache_root = bench_root / "m2_cache"
    evidence_dir = bench_root / "evidence"
    shared_cache = runtime_root / "shared_api_cache"
    smoke_root = bench_root / "runs" / "day3_m5_m6_smoke"
    smoke_root.mkdir(parents=True, exist_ok=True)

    cfg = load_config()
    gt_doc = read_json(gt_path)
    gt_by_id = {c["case_id"]: c for c in gt_doc["cases"]}

    scenarios = [
        ("5NI9_multichain_AB", "dev_01_5NI9", True),
        ("3BRH_probe_separated", "dev_02_3BRH", True),
        ("1U72_cofactor_in_receptor", "dev_03_1U72", True),
        ("1U72_cofactor_control_protein_only", "dev_03_1U72", False),
        ("4IAR_gpcr_fusion_stripped", "dev_04_4IAR", True),
    ]

    report_rows: list[dict[str, Any]] = []
    for scenario_name, case_id, include_hetatm in scenarios:
        gt_case = gt_by_id[case_id]
        pdb_id = gt_case["pdb_id"].upper()
        ev = read_json(evidence_dir / f"{case_id}_evidence.json")
        dec = _build_handcrafted_decision(gt_case, ev)

        sc_dir = smoke_root / scenario_name
        m4_struct = synthesize_from_decision(
            decision=dec,
            evidence_package=ev,
            m2_pdb_dir=m2_cache_root / pdb_id,
            struct_out_dir=sc_dir / "M4" / pdb_id,
            cache_dir=shared_cache,
            rank=1,
            include_retained_hetatm_in_pdb=include_hetatm,
            strip_chimeric_fusion_tags=True,
        )
        m4_manifest = {
            "stage": "M4",
            "target_label": gt_case["target_label"],
            "uniprot_id": gt_case["target_uniprot_id"],
            "status": "COMPLETED" if m4_struct.get("status") == "COMPLETED" else "FAILED",
            "completed_count": 1 if m4_struct.get("status") == "COMPLETED" else 0,
            "structures": [m4_struct],
        }
        write_json(sc_dir / "M4" / "m4_manifest.json", m4_manifest)

        m5_man = run_m5_for_target(
            target_label=gt_case["target_label"],
            uniprot_id=gt_case["target_uniprot_id"],
            m4_manifest=m4_manifest,
            stage_dir=sc_dir / "M5",
            config=cfg,
        )
        m6_man = run_m6_for_target(
            target_label=gt_case["target_label"],
            uniprot_id=gt_case["target_uniprot_id"],
            protein_symbol=gt_case["target_label"],
            organism_symbol="HUMAN",
            binding_cavity="orthosteric",
            m4_manifest=m4_manifest,
            m5_manifest=m5_man,
            stage_dir=sc_dir / "M6",
            config=cfg,
        )

        m5_s = (m5_man.get("structures") or [{}])[0]
        m6_s = (m6_man.get("structures") or [{}])[0]
        row = {
            "scenario": scenario_name,
            "case_id": case_id,
            "pdb_id": pdb_id,
            "include_retained_hetatm_in_pdb": include_hetatm,
            "m4_status": m4_struct.get("status"),
            "m4_chains": m4_struct.get("selected_chain_ids"),
            "m4_ligand": (m4_struct.get("ligand_pdb") or {}).get("component_id"),
            "m5_status": m5_s.get("status"),
            "m5_strategy": m5_s.get("strategy"),
            "m5_pocket_atoms": (m5_s.get("pocket_mol2") or {}).get("atom_count"),
            "m6_status": m6_s.get("status"),
            "m6_has_ligand": m6_s.get("has_ligand"),
            "m6_pymol_status": (m6_s.get("pymol_rendering") or {}).get("status"),
            "m6_files": sorted((m6_s.get("files") or {}).keys()),
            "scenario_dir": str(sc_dir.resolve()),
        }
        report_rows.append(row)

    summary = {
        "executed_at": utc_now(),
        "scenarios": report_rows,
    }
    write_json(smoke_root / "day3_smoke_summary.json", summary)
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m benchmark.run_day3_m5_m6_smoke")
    ap.add_argument(
        "--gt",
        type=Path,
        default=project_root() / "benchmark" / "dataset" / "benchmark_gt.json",
    )
    ap.add_argument("--runtime-root", type=Path, default=None)
    args = ap.parse_args(argv)
    rt = args.runtime_root or default_external_runtime_root()
    summary = run_day3_smoke(runtime_root=rt, gt_path=args.gt)
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
