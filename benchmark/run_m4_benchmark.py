"""Serial, budget-guarded, resumable M4 LLM Benchmark Runner (Mode A, Mode B, Mode A-Native).

Strictly enforces CKB_DataProcess_LLM v0.3 controls:
- Serial execution (no concurrent budget races).
- Identical temperature=0.0, max_tokens=4096, JSON Schema v1.0, and deterministic whitelist validator.
- Never auto-switches profiles on budget exhaustion or policy exclusion.
- Persists complete run manifest (code/prompt/schema hashes), per-unit decisions, validation reports,
  and append-only results.jsonl under `<runtime_root>/llm_benchmark/runs/<run_id>/`.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from benchmark.adapters.evidence_adapter import (
    build_mode_a_messages,
    build_mode_a_native_messages,
    build_mode_b_messages,
)
from benchmark.adapters.retrieval_adapter import fetch_mode_a_open_retrieval
from common.io_utils import (
    compact_ts,
    default_external_runtime_root,
    ensure_external_path,
    project_root,
    read_json,
    sha256_file,
    utc_now,
    write_json,
)
from common.llm_router import (
    AmbiguousBillingError,
    BudgetExceededError,
    LedgerWriteError,
    LLMHTTPError,
    LLMRouter,
    MissingUsageError,
    PolicyExcludedError,
    ResponseParseError,
    UnsupportedCapabilityError,
)
from M4.decision_validator import DEFAULT_SCHEMA_PATH, validate_m4_decision

DEFAULT_MANIFEST_PATH = project_root() / "benchmark" / "dataset" / "benchmark_manifest.json"
DEFAULT_GT_PATH = project_root() / "benchmark" / "dataset" / "benchmark_gt.json"


def _load_completed_unit_keys(results_jsonl: Path) -> set[str]:
    done: set[str] = set()
    if not results_jsonl.is_file():
        return done
    for line in results_jsonl.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        try:
            rec = json.loads(line)
            if rec.get("unit_key") and rec.get("run_status") not in {"TRANSIENT_ERROR"}:
                done.add(str(rec["unit_key"]))
        except json.JSONDecodeError:
            continue
    return done


def _append_jsonl(path: Path, rec: dict[str, Any]) -> None:
    with path.open("a", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
        fh.flush()


def run_benchmark(
    *,
    runtime_root: Path,
    secrets_file: Path | None,
    manifest_path: Path,
    split: str,
    subset: str,
    modes: list[str],
    profiles: list[str],
    replicates: list[int],
    prompt_version: str = "v1.0",
    max_tokens: int = 4096,
    use_cache: bool = True,
    run_id: str | None = None,
) -> dict[str, Any]:
    runtime_root = ensure_external_path(runtime_root, "runtime_root")
    bench_root = runtime_root / "llm_benchmark"
    evidence_dir = bench_root / "evidence"

    router = LLMRouter(runtime_root=runtime_root, secrets_file=secrets_file)
    manifest = read_json(manifest_path)

    # Filter cases by split and subset
    all_cases: list[dict[str, Any]] = manifest["cases"]
    if split != "all":
        selected_cases = [c for c in all_cases if c["split"] == split]
    else:
        selected_cases = list(all_cases)

    if subset == "repeatability":
        rep_ids = set(manifest.get("repeatability_subset_case_ids") or [])
        selected_cases = [c for c in selected_cases if c["case_id"] in rep_ids]
    elif subset == "mode_a_native":
        nat_ids = set(manifest.get("mode_a_native_subset_case_ids") or [])
        selected_cases = [c for c in selected_cases if c["case_id"] in nat_ids]

    rid = run_id or f"run_{split}_{compact_ts()}"
    run_dir = bench_root / "runs" / rid
    decisions_dir = run_dir / "decisions"
    validations_dir = run_dir / "validations"
    run_dir.mkdir(parents=True, exist_ok=True)
    decisions_dir.mkdir(parents=True, exist_ok=True)
    validations_dir.mkdir(parents=True, exist_ok=True)

    results_jsonl = run_dir / "results.jsonl"
    completed_keys = _load_completed_unit_keys(results_jsonl)

    # Record protocol & code hashes for reproducibility
    pkg_root = project_root()
    prompt_hashes = {}
    for m in modes:
        pfile = pkg_root / "benchmark" / "prompts" / f"{m}_{prompt_version}.md"
        if pfile.is_file():
            prompt_hashes[pfile.name] = sha256_file(pfile)

    run_manifest = {
        "run_id": rid,
        "started_at": utc_now(),
        "split": split,
        "subset": subset,
        "modes": modes,
        "profiles": profiles,
        "replicates": replicates,
        "prompt_version": prompt_version,
        "schema_version": "1.0",
        "temperature": 0.0,
        "max_tokens": max_tokens,
        "use_cache": use_cache,
        "case_ids": [c["case_id"] for c in selected_cases],
        "code_and_protocol_hashes": {
            "models.toml": sha256_file(pkg_root / "configs" / "models.toml"),
            "llm_router.py": sha256_file(pkg_root / "common" / "llm_router.py"),
            "decision_validator.py": sha256_file(pkg_root / "M4" / "decision_validator.py"),
            "m4_decision.schema.json": sha256_file(DEFAULT_SCHEMA_PATH),
            "benchmark_manifest.json": sha256_file(manifest_path),
            "benchmark_gt.json": sha256_file(DEFAULT_GT_PATH) if DEFAULT_GT_PATH.is_file() else None,
            "prompts": prompt_hashes,
        },
    }
    write_json(run_dir / "run_manifest.json", run_manifest)

    # Pre-load Evidence Packages and Mode A uniform retrievals (deterministic, zero LLM tokens)
    ev_by_id: dict[str, dict[str, Any]] = {}
    ret_a_by_id: dict[str, dict[str, Any]] = {}
    for case in selected_cases:
        cid = case["case_id"]
        ev_path = evidence_dir / f"{cid}_evidence.json"
        if not ev_path.is_file():
            raise FileNotFoundError(f"Missing Evidence Package for {cid}: {ev_path}")
        ev = read_json(ev_path)
        ev_by_id[cid] = ev
        if "mode_a" in modes:
            ret_a_by_id[cid] = fetch_mode_a_open_retrieval(
                case_id=cid,
                pdb_id=case["pdb_id"],
                target_label=case["target_label"],
                target_uniprot_id=case["target_uniprot_id"],
                evidence_package=ev,
                runtime_root=runtime_root,
            )

    halted_profiles: set[str] = set()
    total_units = len(profiles) * len(modes) * len(selected_cases) * len(replicates)
    executed_now = 0
    skipped_existing = 0

    for prof in profiles:
        for mode in modes:
            enable_search = mode == "mode_a_native"
            for rep_id in replicates:
                for case in selected_cases:
                    cid = case["case_id"]
                    pdb_id = case["pdb_id"]
                    unit_key = f"{prof}__{mode}__{cid}__r{rep_id}"
                    if unit_key in completed_keys:
                        skipped_existing += 1
                        continue
                    if prof in halted_profiles:
                        _append_jsonl(
                            results_jsonl,
                            {
                                "timestamp": utc_now(),
                                "unit_key": unit_key,
                                "profile": prof,
                                "mode": mode,
                                "case_id": cid,
                                "pdb_id": pdb_id,
                                "split": case["split"],
                                "replicate_id": rep_id,
                                "run_status": "SKIPPED_PROFILE_HALTED",
                            },
                        )
                        continue

                    ev = ev_by_id[cid]
                    if mode == "mode_a":
                        messages, msg_hash, prompt_sha = build_mode_a_messages(
                            case=case,
                            mode_a_retrieval=ret_a_by_id[cid],
                            prompt_version=prompt_version,
                        )
                    elif mode == "mode_b":
                        messages, msg_hash, prompt_sha = build_mode_b_messages(
                            case=case,
                            evidence=ev,
                            prompt_version=prompt_version,
                        )
                    elif mode == "mode_a_native":
                        messages, msg_hash, prompt_sha = build_mode_a_native_messages(
                            case=case,
                            evidence=ev,
                            prompt_version=prompt_version,
                        )
                    else:
                        raise ValueError(f"Unsupported mode: {mode}")

                    # For replicate_id > 1, always disable cache reads to guarantee independent runs
                    effective_use_cache = use_cache and (rep_id == 1)
                    rec: dict[str, Any] = {
                        "timestamp": utc_now(),
                        "unit_key": unit_key,
                        "run_id": rid,
                        "profile": prof,
                        "mode": mode,
                        "case_id": cid,
                        "pdb_id": pdb_id,
                        "split": case["split"],
                        "primary_category": case["primary_category"],
                        "replicate_id": rep_id,
                        "prompt_version": prompt_version,
                        "prompt_sha256": prompt_sha,
                        "input_sha256": msg_hash,
                    }

                    try:
                        res = router.chat(
                            profile=prof,
                            messages=messages,
                            temperature=0.0,
                            max_tokens=max_tokens,
                            expect_json=True,
                            enable_search=enable_search,
                            use_cache=effective_use_cache,
                            cache_tag=f"{mode}_{prompt_version}",
                            mode=mode,
                            prompt_version=prompt_version,
                            schema_version="1.0",
                            case_id=cid,
                            evidence_hash=msg_hash[:16],
                            replicate_id=rep_id,
                            retries=2,
                        )
                        decision = res["parsed_json"]
                        val = validate_m4_decision(decision, ev)

                        dec_path = decisions_dir / f"{unit_key}.json"
                        val_path = validations_dir / f"{unit_key}.json"
                        write_json(dec_path, decision)
                        write_json(val_path, val)

                        rec.update(
                            {
                                "run_status": "OK",
                                "requested_model_id": res["requested_model_id"],
                                "response_model_id": res["response_model_id"],
                                "latency_ms": res["latency_ms"],
                                "usage": res["usage"],
                                "search_meta": res["search_meta"],
                                "json_mode_fallback": res["json_mode_fallback"],
                                "finish_reason": res["finish_reason"],
                                "cached": res["cached"],
                                "raw_response_file": res["raw_response_file"],
                                "decision_file": str(dec_path.resolve()),
                                "validation_file": str(val_path.resolve()),
                                "schema_valid": val["schema_valid"],
                                "whitelist_valid": val["whitelist_valid"],
                                "scientific_valid": val["scientific_valid"],
                                "overall_valid": val["overall_valid"],
                                "effective_decision_status": val["effective_decision_status"],
                            }
                        )
                    except (BudgetExceededError, PolicyExcludedError, LedgerWriteError) as exc:
                        halted_profiles.add(prof)
                        rec.update({"run_status": "HALTED", "error_type": type(exc).__name__, "error": str(exc)[:400]})
                    except UnsupportedCapabilityError as exc:
                        rec.update({"run_status": "UNSUPPORTED", "error_type": type(exc).__name__, "error": str(exc)[:400]})
                    except ResponseParseError as exc:
                        rec.update(
                            {
                                "run_status": "PARSE_ERROR",
                                "error_type": "ResponseParseError",
                                "error": str(exc)[:400],
                                "usage": exc.usage,
                                "raw_response_file": exc.raw_response_path,
                                "schema_valid": False,
                                "whitelist_valid": False,
                                "overall_valid": False,
                            }
                        )
                    except AmbiguousBillingError as exc:
                        rec.update({"run_status": "AMBIGUOUS_BILLING", "error_type": "AmbiguousBillingError", "error": str(exc)[:400]})
                    except (LLMHTTPError, MissingUsageError) as exc:
                        rec.update({"run_status": "API_ERROR", "error_type": type(exc).__name__, "error": str(exc)[:400]})
                    except Exception as exc:
                        rec.update({"run_status": "UNEXPECTED_ERROR", "error_type": type(exc).__name__, "error": str(exc)[:400]})

                    _append_jsonl(results_jsonl, rec)
                    executed_now += 1
                    print(
                        f"[{executed_now + skipped_existing}/{total_units}] {unit_key} -> "
                        f"{rec['run_status']} valid={rec.get('overall_valid')} "
                        f"eff={rec.get('effective_decision_status')} "
                        f"tok={(rec.get('usage') or {}).get('total_tokens')} "
                        f"ms={rec.get('latency_ms')}",
                        flush=True,
                    )

    summary = {
        "run_id": rid,
        "completed_at": utc_now(),
        "run_dir": str(run_dir.resolve()),
        "total_units": total_units,
        "executed_now": executed_now,
        "skipped_existing": skipped_existing,
        "halted_profiles": sorted(halted_profiles),
        "ledger_summary": router.summarize_ledger(),
    }
    write_json(run_dir / "run_summary.json", summary)
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m benchmark.run_m4_benchmark")
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST_PATH)
    ap.add_argument("--runtime-root", type=Path, default=None)
    ap.add_argument("--secrets-file", type=Path, default=None)
    ap.add_argument("--split", choices=("dev", "holdout_test", "all"), default="dev")
    ap.add_argument("--subset", choices=("all", "repeatability", "mode_a_native"), default="all")
    ap.add_argument("--modes", nargs="+", choices=("mode_a", "mode_b", "mode_a_native"), default=["mode_a", "mode_b"])
    ap.add_argument("--profiles", nargs="+", required=True)
    ap.add_argument("--replicates", nargs="+", type=int, default=[1])
    ap.add_argument("--prompt-version", default="v1.0")
    ap.add_argument("--max-tokens", type=int, default=8192)
    ap.add_argument("--no-cache", action="store_true")
    ap.add_argument("--run-id", default=None)
    args = ap.parse_args(argv)

    rt = args.runtime_root or default_external_runtime_root()
    summary = run_benchmark(
        runtime_root=rt,
        secrets_file=args.secrets_file,
        manifest_path=args.manifest,
        split=args.split,
        subset=args.subset,
        modes=args.modes,
        profiles=args.profiles,
        replicates=args.replicates,
        prompt_version=args.prompt_version,
        max_tokens=args.max_tokens,
        use_cache=not args.no_cache,
        run_id=args.run_id,
    )
    print(json.dumps({"run_id": summary["run_id"], "executed_now": summary["executed_now"], "halted_profiles": summary["halted_profiles"]}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
