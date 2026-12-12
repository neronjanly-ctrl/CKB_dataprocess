"""Day 6 real downstream M5 (SYBYL/Surflex) & M6 (Docker MCCS + PyMOL2) compatibility verification
for LLM Mode B validated decisions on the Holdout Test Set.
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


def verify_mode_b_downstream(
    *,
    run_dir: Path,
    profile: str,
    runtime_root: Path,
    case_ids: list[str] | None = None,
    gt_path: Path | None = None,
) -> dict[str, Any]:
    runtime_root = ensure_external_path(runtime_root, "runtime_root")
    bench_root = runtime_root / "llm_benchmark"
    m2_cache_root = bench_root / "m2_cache"
    evidence_dir = bench_root / "evidence"
    shared_cache = runtime_root / "shared_api_cache"
    out_root = bench_root / "runs" / f"downstream_verify_{profile}"
    out_root.mkdir(parents=True, exist_ok=True)

    cfg = load_config()
    gt_doc = read_json(gt_path or (project_root() / "benchmark" / "dataset" / "benchmark_gt.json"))
    gt_by_id = {c["case_id"]: c for c in gt_doc["cases"]}

    # Load Mode B r1 decisions for the selected profile
    jpath = run_dir / "results.jsonl"
    recs: list[dict[str, Any]] = []
    for line in jpath.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        r = json.loads(line)
        if (
            r.get("profile") == profile
            and r.get("mode") == "mode_b"
            and int(r.get("replicate_id") or 1) == 1
        ):
            if case_ids and r.get("case_id") not in case_ids:
                continue
            recs.append(r)

    rows: list[dict[str, Any]] = []
    for rec in recs:
        cid = str(rec["case_id"])
        gt = gt_by_id[cid]
        pdb_id = gt["pdb_id"].upper()
        dec_file = rec.get("decision_file")
        if not dec_file or not Path(dec_file).is_file():
            rows.append({"case_id": cid, "pdb_id": pdb_id, "status": "NO_DECISION_FILE"})
            continue

        decision = read_json(Path(dec_file))
        ev = read_json(evidence_dir / f"{cid}_evidence.json")
        sc_dir = out_root / cid
        m4_struct = synthesize_from_decision(
            decision=decision,
            evidence_package=ev,
            m2_pdb_dir=m2_cache_root / pdb_id,
            struct_out_dir=sc_dir / "M4" / pdb_id,
            cache_dir=shared_cache,
            rank=1,
            include_retained_hetatm_in_pdb=True,
            strip_chimeric_fusion_tags=True,
            allow_needs_review_synthesis=True,
        )
        if m4_struct.get("status") != "COMPLETED":
            rows.append(
                {
                    "case_id": cid,
                    "pdb_id": pdb_id,
                    "m4_status": m4_struct.get("status"),
                    "m5_status": "SKIPPED_M4_BLOCKED",
                    "m6_status": "SKIPPED_M4_BLOCKED",
                    "end_to_end_pass": False,
                }
            )
            continue

        m4_manifest = {
            "stage": "M4",
            "target_label": gt["target_label"],
            "uniprot_id": gt["target_uniprot_id"],
            "status": "COMPLETED",
            "completed_count": 1,
            "structures": [m4_struct],
        }
        write_json(sc_dir / "M4" / "m4_manifest.json", m4_manifest)

        m5_man = run_m5_for_target(
            target_label=gt["target_label"],
            uniprot_id=gt["target_uniprot_id"],
            m4_manifest=m4_manifest,
            stage_dir=sc_dir / "M5",
            config=cfg,
        )
        m6_man = run_m6_for_target(
            target_label=gt["target_label"],
            uniprot_id=gt["target_uniprot_id"],
            protein_symbol=gt["target_label"],
            organism_symbol="HUMAN",
            binding_cavity="orthosteric",
            m4_manifest=m4_manifest,
            m5_manifest=m5_man,
            stage_dir=sc_dir / "M6",
            config=cfg,
        )
        m5_s = (m5_man.get("structures") or [{}])[0]
        m6_s = (m6_man.get("structures") or [{}])[0]
        e2e_ok = (
            m4_struct.get("status") == "COMPLETED"
            and m5_s.get("status") == "POCKET_MOL2_VALIDATED"
            and m6_s.get("status") == "PAYLOAD_VALIDATED"
        )
        row = {
            "case_id": cid,
            "pdb_id": pdb_id,
            "primary_category": gt["primary_category"],
            "m4_status": m4_struct.get("status"),
            "m4_chains": m4_struct.get("selected_chain_ids"),
            "m4_ligand": (m4_struct.get("ligand_pdb") or {}).get("component_id"),
            "m5_status": m5_s.get("status"),
            "m5_strategy": m5_s.get("strategy"),
            "m5_pocket_atoms": (m5_s.get("pocket_mol2") or {}).get("atom_count"),
            "m6_status": m6_s.get("status"),
            "m6_pymol_status": (m6_s.get("pymol_rendering") or {}).get("status"),
            "end_to_end_pass": e2e_ok,
        }
        rows.append(row)
        print(
            f"[E2E] {cid} ({pdb_id}) chains={row['m4_chains']} lig={row['m4_ligand']} "
            f"M5={row['m5_status']} M6={row['m6_status']} pass={e2e_ok}",
            flush=True,
        )

    n = len(rows)
    passed = sum(1 for r in rows if r.get("end_to_end_pass"))
    summary = {
        "verified_at": utc_now(),
        "profile": profile,
        "run_dir": str(run_dir.resolve()),
        "total_cases": n,
        "end_to_end_passed": passed,
        "end_to_end_execution_rate": round(passed / n, 4) if n else 0.0,
        "cases": rows,
    }
    write_json(out_root / "downstream_verification_summary.json", summary)
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m benchmark.verify_downstream_m5_m6")
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--profile", required=True)
    ap.add_argument("--case-ids", nargs="*", default=None)
    ap.add_argument("--runtime-root", type=Path, default=None)
    args = ap.parse_args(argv)
    rt = args.runtime_root or default_external_runtime_root()
    rep = verify_mode_b_downstream(
        run_dir=args.run_dir,
        profile=args.profile,
        runtime_root=rt,
        case_ids=args.case_ids,
    )
    print(json.dumps(rep, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
