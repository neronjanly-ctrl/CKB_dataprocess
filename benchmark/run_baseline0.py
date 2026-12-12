"""Freeze and archive Baseline 0 by executing the unmodified legacy `M4/curator.py` on all 20 cases."""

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
    sha256_file,
    utc_now,
    write_json,
)
from M2.mccs_downloader import _inspect_pdb_dir
from M4.curator import curate_structure

DEFAULT_MANIFEST_PATH = project_root() / "benchmark" / "dataset" / "benchmark_manifest.json"


def run_baseline0(
    *,
    manifest_path: Path,
    runtime_root: Path,
    gt_path: Path | None = None,
) -> dict[str, Any]:
    runtime_root = ensure_external_path(runtime_root, "runtime_root")
    bench_root = runtime_root / "llm_benchmark"
    m2_cache_root = bench_root / "m2_cache"
    shared_cache = runtime_root / "shared_api_cache"
    out_root = bench_root / "runs" / "baseline0_frozen"
    out_root.mkdir(parents=True, exist_ok=True)

    manifest = read_json(manifest_path)
    cfg = load_config()
    min_domain_res = int(cfg.get("pipeline", {}).get("min_domain_residues", 50))
    gt_by_id: dict[str, dict[str, Any]] = {}
    if gt_path is not None and gt_path.is_file():
        gt_doc = read_json(gt_path)
        gt_by_id = {c["case_id"]: c for c in gt_doc.get("cases", [])}

    curator_path = project_root() / "M4" / "curator.py"
    default_toml_path = project_root() / "configs" / "default.toml"

    results: list[dict[str, Any]] = []
    for idx, case in enumerate(manifest["cases"], start=1):
        case_id = case["case_id"]
        pdb_id = case["pdb_id"].upper()
        pdir = m2_cache_root / pdb_id
        m2_rec = _inspect_pdb_dir(pdir, m2_cache_root)
        rcsb_path = shared_cache / "rcsb" / f"{pdb_id}.json"
        res_ang = None
        if rcsb_path.is_file():
            rcsb = read_json(rcsb_path)
            res_list = (rcsb.get("rcsb_entry_info") or {}).get("resolution_combined") or []
            res_ang = res_list[0] if res_list else None

        selected_entry = {
            "rank": idx,
            "pdb_id": pdb_id,
            "resolution_angstrom": res_ang,
            "m2_root": str(m2_cache_root.resolve()),
            "m2_files": m2_rec,
        }
        struct_out = out_root / "structures" / case_id
        curated = curate_structure(
            target_label=case["target_label"],
            uniprot_id=case["target_uniprot_id"],
            selected_entry=selected_entry,
            struct_out_dir=struct_out,
            cache_dir=shared_cache,
            min_domain_residues=min_domain_res,
        )

        selected_chain = curated.get("selected_chain_id")
        selected_chains = [selected_chain] if selected_chain else []
        lig_pdb = curated.get("ligand_pdb") or {}
        lig_comp = lig_pdb.get("component_id")
        lig_file = None
        lig_dec_path = struct_out / "decisions" / "ligand_decision.json"
        if lig_dec_path.is_file():
            ldec = read_json(lig_dec_path)
            sel_lig = ldec.get("selected_ligand") or {}
            lig_file = sel_lig.get("filename")

        row: dict[str, Any] = {
            "case_id": case_id,
            "split": case["split"],
            "primary_category": case["primary_category"],
            "pdb_id": pdb_id,
            "target_label": case["target_label"],
            "target_uniprot_id": case["target_uniprot_id"],
            "status": curated.get("status"),
            "selected_chains": selected_chains,
            "ligand_status": curated.get("ligand_status"),
            "selected_ligand_component_id": lig_comp,
            "selected_ligand_filename": lig_file,
            "symmetry_copy_policy": curated.get("symmetry_copy_policy"),
            "struct_out_dir": str(struct_out.resolve()),
        }

        gt = gt_by_id.get(case_id)
        if gt is not None:
            exp_chain_sets: list[set[str]] = [
                set(s) for s in gt.get("acceptable_receptor_chain_sets", [gt["expected_receptor_chains"]])
            ]
            row["receptor_chain_exact_match"] = set(selected_chains) in exp_chain_sets

            exp_lig = gt.get("expected_ligand_component")
            if exp_lig is None:
                row["ligand_exact_match"] = lig_comp is None
                row["false_positive_ligand"] = lig_comp is not None
            else:
                exp_cid = str(exp_lig["component_id"]).upper()
                row["ligand_exact_match"] = (lig_comp or "").upper() == exp_cid
                row["false_positive_ligand"] = (lig_comp is not None) and (
                    (lig_comp or "").upper() != exp_cid
                )

            exp_retained = gt.get("expected_retain_in_receptor_components") or []
            row["cofactor_retained_match"] = len(exp_retained) == 0  # Legacy M4 never retains cofactors
            row["mutant_warning_match"] = not bool(gt.get("requires_active_site_mutant_warning", False))
            row["all_core_correct"] = (
                row["receptor_chain_exact_match"]
                and row["ligand_exact_match"]
                and row["cofactor_retained_match"]
            )

        results.append(row)

    def _agg(subset: list[dict[str, Any]]) -> dict[str, Any]:
        n = len(subset)
        if n == 0 or "receptor_chain_exact_match" not in subset[0]:
            return {"count": n}
        return {
            "count": n,
            "receptor_chain_exact_match": sum(1 for r in subset if r["receptor_chain_exact_match"]),
            "receptor_chain_exact_match_rate": round(
                sum(1 for r in subset if r["receptor_chain_exact_match"]) / n, 4
            ),
            "ligand_exact_match": sum(1 for r in subset if r["ligand_exact_match"]),
            "ligand_exact_match_rate": round(
                sum(1 for r in subset if r["ligand_exact_match"]) / n, 4
            ),
            "false_positive_ligand_count": sum(1 for r in subset if r["false_positive_ligand"]),
            "false_positive_ligand_rate": round(
                sum(1 for r in subset if r["false_positive_ligand"]) / n, 4
            ),
            "cofactor_retained_match": sum(1 for r in subset if r["cofactor_retained_match"]),
            "mutant_warning_match": sum(1 for r in subset if r["mutant_warning_match"]),
            "all_core_correct": sum(1 for r in subset if r["all_core_correct"]),
            "all_core_correct_rate": round(
                sum(1 for r in subset if r["all_core_correct"]) / n, 4
            ),
        }

    dev_rows = [r for r in results if r["split"] == "dev"]
    test_rows = [r for r in results if r["split"] == "holdout_test"]
    summary = {
        "baseline": "Baseline0_Legacy_M4_Curator",
        "frozen_at": utc_now(),
        "code_hashes": {
            "M4/curator.py": sha256_file(curator_path),
            "configs/default.toml": sha256_file(default_toml_path),
            "benchmark_manifest.json": sha256_file(manifest_path),
            "benchmark_gt.json": sha256_file(gt_path) if (gt_path and gt_path.is_file()) else None,
        },
        "llm_tokens_consumed": 0,
        "metrics_overall": _agg(results),
        "metrics_dev": _agg(dev_rows),
        "metrics_holdout_test": _agg(test_rows),
        "cases": results,
    }
    write_json(out_root / "baseline0_summary.json", summary)
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m benchmark.run_baseline0")
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST_PATH)
    ap.add_argument(
        "--gt",
        type=Path,
        default=project_root() / "benchmark" / "dataset" / "benchmark_gt.json",
    )
    ap.add_argument("--runtime-root", type=Path, default=None)
    args = ap.parse_args(argv)

    rt = args.runtime_root or default_external_runtime_root()
    summary = run_baseline0(manifest_path=args.manifest, runtime_root=rt, gt_path=args.gt)
    print(
        json.dumps(
            {
                "metrics_overall": summary["metrics_overall"],
                "metrics_dev": summary["metrics_dev"],
                "metrics_holdout_test": summary["metrics_holdout_test"],
                "cases": [
                    {
                        "case_id": r["case_id"],
                        "pdb_id": r["pdb_id"],
                        "chains": r["selected_chains"],
                        "lig": r["selected_ligand_component_id"],
                        "chain_ok": r.get("receptor_chain_exact_match"),
                        "lig_ok": r.get("ligand_exact_match"),
                        "fp_lig": r.get("false_positive_ligand"),
                        "cofactor_ok": r.get("cofactor_retained_match"),
                    }
                    for r in summary["cases"]
                ],
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
