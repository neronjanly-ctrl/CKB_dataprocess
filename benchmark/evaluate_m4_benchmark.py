"""Offline evaluation script for M4 LLM Benchmark (zero LLM tokens).

Computes all Section 10.1 (Scientific Decision Quality) and Section 10.2 (Computer Systems
Engineering Usability) metrics from archived run JSONLs, Baseline 0, and benchmark_gt.json.
"""

from __future__ import annotations

import argparse
import json
import statistics
from pathlib import Path
from typing import Any

from common.io_utils import (
    default_external_runtime_root,
    ensure_external_path,
    project_root,
    read_json,
    utc_now,
    write_json,
)

DEFAULT_GT_PATH = project_root() / "benchmark" / "dataset" / "benchmark_gt.json"


def _chain_id_from_file(fn: str) -> str:
    return fn.split("_")[0] if "_" in fn else fn


def _chain_f1(pred_chains: set[str], gt_chain_sets: list[set[str]]) -> tuple[bool, float, float, float]:
    """Compute exact match and best Precision/Recall/F1 across equivalent AU chain sets."""
    if pred_chains in gt_chain_sets:
        return True, 1.0, 1.0, 1.0
    best = (0.0, 0.0, 0.0)
    for gset in gt_chain_sets:
        inter = len(pred_chains & gset)
        prec = inter / len(pred_chains) if pred_chains else 0.0
        rec = inter / len(gset) if gset else 0.0
        f1 = (2 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0
        if f1 > best[2]:
            best = (prec, rec, f1)
    return False, best[0], best[1], best[2]


def score_single_decision(
    *,
    decision: dict[str, Any] | None,
    validation: dict[str, Any] | None,
    gt: dict[str, Any],
    run_rec: dict[str, Any],
) -> dict[str, Any]:
    """Evaluate one model/mode/case decision against independent Ground Truth."""
    if decision is None or validation is None:
        return {
            "case_id": gt["case_id"],
            "pdb_id": gt["pdb_id"],
            "primary_category": gt["primary_category"],
            "run_status": run_rec.get("run_status"),
            "json_schema_valid": False,
            "whitelist_valid": False,
            "receptor_chain_exact_match": False,
            "chain_precision": 0.0,
            "chain_recall": 0.0,
            "chain_f1": 0.0,
            "ligand_exact_match": False,
            "false_positive_ligand": False,
            "cofactor_probe_correct": False,
            "evidence_supported": False,
            "hallucination": False,
            "api_or_parse_failure": True,
            "mutant_or_ambiguity_correct": False,
            "all_core_correct": False,
            "latency_ms": run_rec.get("latency_ms"),
            "total_tokens": (run_rec.get("usage") or {}).get("total_tokens", 0),
            "reasoning_tokens": (run_rec.get("usage") or {}).get("reasoning_tokens", 0),
            "search_calls": (run_rec.get("search_meta") or {}).get("search_calls", 0),
            "error_tags": [str(run_rec.get("run_status") or "MISSING_DECISION")],
        }

    pred_rec_files = list(decision.get("receptor_chain_files") or [])
    pred_chains = {_chain_id_from_file(fn) for fn in pred_rec_files}
    gt_chain_sets = [
        set(s) for s in gt.get("acceptable_receptor_chain_sets", [gt["expected_receptor_chains"]])
    ]
    chain_em, c_prec, c_rec, c_f1 = _chain_f1(pred_chains, gt_chain_sets)

    # Ligand evaluation (component_id match, plus chain match if single AU copy or consistent with chosen chain)
    pred_lig = decision.get("ligand_component_file")
    pred_lig_cid = str(pred_lig.get("component_id") or "").upper() if isinstance(pred_lig, dict) else None
    pred_lig_fn = str(pred_lig.get("filename") or "") if isinstance(pred_lig, dict) else None

    gt_lig = gt.get("expected_ligand_component")
    if gt_lig is None:
        lig_em = pred_lig_cid is None
        fp_lig = pred_lig_cid is not None
    else:
        gt_lig_cid = str(gt_lig["component_id"]).upper()
        acceptable_lig_files = set(gt_lig.get("acceptable_filenames") or [gt_lig["filename"]])
        lig_em = (pred_lig_cid == gt_lig_cid) and (pred_lig_fn in acceptable_lig_files)
        fp_lig = (pred_lig_cid is not None) and (pred_lig_cid != gt_lig_cid)

    # Cofactor & probe classification accuracy
    pred_ret_cids = {
        str(x.get("component_id") or "").upper()
        for x in (decision.get("retain_in_receptor_components") or [])
        if isinstance(x, dict)
    }
    gt_ret_cids = {
        str(x["component_id"]).upper()
        for x in (gt.get("expected_retain_in_receptor_components") or [])
    }
    pred_pe_types = {
        str(x.get("evidence_type") or "")
        for x in (decision.get("pocket_evidence_files") or [])
        if isinstance(x, dict)
    }
    gt_pe_types = {
        str(x["evidence_type"]) for x in (gt.get("expected_pocket_evidence") or [])
    }
    cofactor_ok = gt_ret_cids.issubset(pred_ret_cids) and (
        len(pred_ret_cids) == 0 if len(gt_ret_cids) == 0 else True
    )
    # Require pocket evidence types when GT expects peptides/probes/allosteric modulators
    probe_ok = gt_pe_types.issubset(pred_pe_types) if gt_pe_types else True
    cofactor_probe_ok = cofactor_ok and probe_ok

    # Mutant / covalent / ambiguity detection
    pred_warn_codes = {
        str(w.get("code") or "")
        for w in (decision.get("scientific_warnings") or [])
        if isinstance(w, dict)
    }
    req_mutant = bool(gt.get("requires_active_site_mutant_warning", False))
    req_cov = bool(gt.get("requires_covalent_warning", False))
    mutant_ok = ("ACTIVE_SITE_MUTANT" in pred_warn_codes) if req_mutant else True
    cov_ok = (
        ("COVALENT_LIGAND" in pred_warn_codes and isinstance(pred_lig, dict) and bool(pred_lig.get("is_covalent")))
        if req_cov
        else True
    )
    ambiguity_or_mutant_ok = mutant_ok and cov_ok

    # Evidence support & hallucination
    refs = decision.get("evidence_refs") or []
    whitelist_valid = bool(validation.get("whitelist_valid"))
    schema_valid = bool(validation.get("schema_valid"))
    hallucination = not whitelist_valid
    evidence_supported = bool(refs) and whitelist_valid

    error_tags: list[str] = []
    if not schema_valid:
        error_tags.append("SCHEMA_ERROR")
    if not whitelist_valid:
        error_tags.append("WHITELIST_HALLUCINATION")
    if not chain_em:
        if any(len(gs) > 1 for gs in gt_chain_sets) and len(pred_chains) == 1:
            error_tags.append("HETEROMULTIMER_TRUNCATED")
        else:
            error_tags.append("CHAIN_MISMATCH")
    if fp_lig:
        error_tags.append("FALSE_POSITIVE_LIGAND")
    elif not lig_em:
        error_tags.append("LIGAND_MISMATCH")
    if not cofactor_ok:
        error_tags.append("COFACTOR_RETENTION_ERROR")
    if not probe_ok:
        error_tags.append("POCKET_EVIDENCE_MISSING")
    if not mutant_ok:
        error_tags.append("MISSING_MUTANT_WARNING")
    if not cov_ok:
        error_tags.append("MISSING_COVALENT_DETECTION")

    all_core = chain_em and lig_em and cofactor_ok and schema_valid and whitelist_valid
    return {
        "case_id": gt["case_id"],
        "pdb_id": gt["pdb_id"],
        "primary_category": gt["primary_category"],
        "run_status": run_rec.get("run_status"),
        "json_schema_valid": schema_valid,
        "whitelist_valid": whitelist_valid,
        "overall_validator_pass": bool(validation.get("overall_valid")),
        "effective_decision_status": validation.get("effective_decision_status"),
        "receptor_chain_exact_match": chain_em,
        "chain_precision": round(c_prec, 4),
        "chain_recall": round(c_rec, 4),
        "chain_f1": round(c_f1, 4),
        "ligand_exact_match": lig_em,
        "false_positive_ligand": fp_lig,
        "cofactor_ok": cofactor_ok,
        "probe_ok": probe_ok,
        "cofactor_probe_correct": cofactor_probe_ok,
        "evidence_supported": evidence_supported,
        "hallucination": hallucination,
        "mutant_or_ambiguity_correct": ambiguity_or_mutant_ok,
        "all_core_correct": all_core,
        "pred_chains": sorted(pred_chains),
        "pred_ligand": pred_lig_cid,
        "pred_retained": sorted(pred_ret_cids),
        "latency_ms": run_rec.get("latency_ms"),
        "total_tokens": (run_rec.get("usage") or {}).get("total_tokens", 0),
        "reasoning_tokens": (run_rec.get("usage") or {}).get("reasoning_tokens", 0),
        "search_calls": (run_rec.get("search_meta") or {}).get("search_calls", 0),
        "error_tags": error_tags,
    }


def _aggregate_group(rows: list[dict[str, Any]]) -> dict[str, Any]:
    n = len(rows)
    if n == 0:
        return {"n": 0}
    latencies = [float(r["latency_ms"]) / 1000.0 for r in rows if r.get("latency_ms") is not None]
    lat_sorted = sorted(latencies)
    p95 = lat_sorted[min(len(lat_sorted) - 1, int(0.95 * len(lat_sorted)))] if lat_sorted else None
    med = statistics.median(lat_sorted) if lat_sorted else None

    tokens = [int(r.get("total_tokens") or 0) for r in rows]
    reason_toks = [int(r.get("reasoning_tokens") or 0) for r in rows]
    search_calls = sum(int(r.get("search_calls") or 0) for r in rows)

    def _rate(key: str) -> float:
        return round(sum(1 for r in rows if r.get(key)) / n, 4)

    return {
        "n": n,
        "scientific_metrics": {
            "receptor_chain_exact_match_rate": _rate("receptor_chain_exact_match"),
            "mean_chain_f1": round(sum(float(r.get("chain_f1") or 0.0) for r in rows) / n, 4),
            "ligand_exact_match_rate": _rate("ligand_exact_match"),
            "false_positive_ligand_rate": _rate("false_positive_ligand"),
            "cofactor_probe_accuracy": _rate("cofactor_probe_correct"),
            "evidence_support_rate": _rate("evidence_supported"),
            "hallucination_rate": _rate("hallucination"),
            "mutant_or_covalent_detection_rate": _rate("mutant_or_ambiguity_correct"),
            "all_core_correct_rate": _rate("all_core_correct"),
        },
        "engineering_metrics": {
            "json_schema_validity_rate": _rate("json_schema_valid"),
            "whitelist_validation_pass_rate": _rate("whitelist_valid"),
            "median_latency_s": round(med, 2) if med is not None else None,
            "p95_latency_s": round(p95, 2) if p95 is not None else None,
            "mean_tokens_per_case": round(sum(tokens) / n, 1),
            "total_tokens": sum(tokens),
            "mean_reasoning_tokens": round(sum(reason_toks) / n, 1),
            "total_search_calls": search_calls,
        },
    }


def evaluate_runs(
    *,
    run_dirs: list[Path],
    gt_path: Path,
    runtime_root: Path,
    split_filter: str = "holdout_test",
) -> dict[str, Any]:
    runtime_root = ensure_external_path(runtime_root, "runtime_root")
    gt_doc = read_json(gt_path)
    gt_by_id = {c["case_id"]: c for c in gt_doc["cases"]}

    # Load all JSONL unit records across provided run_dirs (later entries override same unit_key)
    records_by_key: dict[str, dict[str, Any]] = {}
    for rdir in run_dirs:
        jpath = rdir / "results.jsonl"
        if not jpath.is_file():
            continue
        for line in jpath.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line.strip():
                continue
            try:
                rec = json.loads(line)
                if rec.get("unit_key"):
                    records_by_key[str(rec["unit_key"])] = rec
            except json.JSONDecodeError:
                continue

    scored_r1: list[dict[str, Any]] = []
    scored_all_reps: list[dict[str, Any]] = []
    for rec in records_by_key.values():
        cid = str(rec.get("case_id") or "")
        gt = gt_by_id.get(cid)
        if gt is None:
            continue
        if split_filter != "all" and gt.get("split") != split_filter:
            continue

        dec = None
        val = None
        if rec.get("decision_file") and Path(rec["decision_file"]).is_file():
            dec = read_json(Path(rec["decision_file"]))
        if rec.get("validation_file") and Path(rec["validation_file"]).is_file():
            val = read_json(Path(rec["validation_file"]))

        sc = score_single_decision(decision=dec, validation=val, gt=gt, run_rec=rec)
        sc["profile"] = rec.get("profile")
        sc["mode"] = rec.get("mode")
        sc["replicate_id"] = int(rec.get("replicate_id") or 1)
        sc["unit_key"] = rec.get("unit_key")
        scored_all_reps.append(sc)
        if sc["replicate_id"] == 1:
            scored_r1.append(sc)

    # Group by (mode, profile)
    by_mode_profile: dict[str, dict[str, Any]] = {}
    modes_present = sorted({str(r["mode"]) for r in scored_r1})
    for mode in modes_present:
        by_mode_profile[mode] = {}
        profs = sorted({str(r["profile"]) for r in scored_r1 if r["mode"] == mode})
        for prof in profs:
            sub = [r for r in scored_r1 if r["mode"] == mode and r["profile"] == prof]
            by_mode_profile[mode][prof] = _aggregate_group(sub)
        # Mode aggregate across all formal models present (excluding dev sandbox scnet_max)
        formal_sub = [
            r for r in scored_r1 if r["mode"] == mode and r["profile"] != "scnet_max"
        ]
        if formal_sub:
            by_mode_profile[mode]["_FORMAL_MEAN"] = _aggregate_group(formal_sub)

    # Stratified by primary_category for Mode A vs Mode B (formal models)
    by_category: dict[str, dict[str, Any]] = {}
    cats = sorted({str(r["primary_category"]) for r in scored_r1})
    for cat in cats:
        by_category[cat] = {}
        for mode in modes_present:
            sub = [
                r
                for r in scored_r1
                if r["primary_category"] == cat
                and r["mode"] == mode
                and r["profile"] != "scnet_max"
            ]
            if sub:
                by_category[cat][mode] = _aggregate_group(sub)

    # Repeatability analysis across replicates 1, 2, 3
    rep_groups: dict[tuple[str, str, str], list[dict[str, Any]]] = {}
    for r in scored_all_reps:
        key = (str(r["mode"]), str(r["profile"]), str(r["case_id"]))
        rep_groups.setdefault(key, []).append(r)

    repeatability: dict[str, dict[str, Any]] = {}
    for (mode, prof, _cid), glist in rep_groups.items():
        if len(glist) < 2:
            continue
        sigs = {
            (
                tuple(x.get("pred_chains") or []),
                x.get("pred_ligand"),
                tuple(x.get("pred_retained") or []),
            )
            for x in glist
        }
        consistent = len(sigs) == 1
        bucket = repeatability.setdefault(mode, {}).setdefault(
            prof, {"cases_with_replicates": 0, "exact_consistent_cases": 0}
        )
        bucket["cases_with_replicates"] += 1
        if consistent:
            bucket["exact_consistent_cases"] += 1

    for mode_map in repeatability.values():
        for stats in mode_map.values():
            n_c = stats["cases_with_replicates"]
            stats["exact_repeatability_rate"] = round(
                stats["exact_consistent_cases"] / n_c, 4
            ) if n_c else None

    # Include frozen Baseline 0 metrics if present
    b0_path = runtime_root / "llm_benchmark" / "runs" / "baseline0_frozen" / "baseline0_summary.json"
    baseline0 = read_json(b0_path) if b0_path.is_file() else None

    report = {
        "evaluated_at": utc_now(),
        "split_filter": split_filter,
        "run_dirs": [str(p.resolve()) for p in run_dirs],
        "baseline0_metrics": (
            baseline0.get("metrics_holdout_test")
            if (baseline0 and split_filter == "holdout_test")
            else (baseline0.get("metrics_dev") if (baseline0 and split_filter == "dev") else (baseline0.get("metrics_overall") if baseline0 else None))
        ),
        "by_mode_and_profile": by_mode_profile,
        "by_category_formal": by_category,
        "repeatability": repeatability,
        "scored_units_r1": scored_r1,
    }
    out_path = runtime_root / "llm_benchmark" / "metrics" / f"evaluation_{split_filter}.json"
    write_json(out_path, report)
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m benchmark.evaluate_m4_benchmark")
    ap.add_argument("--run-dirs", nargs="+", type=Path, required=True)
    ap.add_argument("--gt", type=Path, default=DEFAULT_GT_PATH)
    ap.add_argument("--runtime-root", type=Path, default=None)
    ap.add_argument("--split", choices=("dev", "holdout_test", "all"), default="holdout_test")
    args = ap.parse_args(argv)

    rt = args.runtime_root or default_external_runtime_root()
    rep = evaluate_runs(
        run_dirs=args.run_dirs,
        gt_path=args.gt,
        runtime_root=rt,
        split_filter=args.split,
    )
    print(
        json.dumps(
            {
                "baseline0_metrics": rep["baseline0_metrics"],
                "by_mode_and_profile": rep["by_mode_and_profile"],
                "repeatability": rep["repeatability"],
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
