#!/usr/bin/env python3
"""End-to-End Orchestrator for CKB_process_v2 (M1 -> M3 v2 Holo-priority -> M2/M4 sequential backfill -> M5 -> M6 + M7 -> M8 v2).

Encapsulation contract:
- CKB_process_v2 is a read-only functional implementation package.
- Output gcp_workloads, intermediate M1-M7 workspaces, API caches, and .NET host builds
  MUST reside in caller-specified or external runtime directories outside CKB_process_v2 and v1 roots.
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from collections.abc import Callable
from datetime import datetime
from pathlib import Path
from typing import Any

# Prevent CLI execution from polluting CKB_DataProcess with __pycache__/*.pyc artifacts
sys.dont_write_bytecode = True

from common.io_utils import (  # noqa: E402
    compact_ts,
    default_external_runtime_root,
    ensure_v2_writable_path,
    load_config,
    utc_now,
    write_json,
)
from M1.parser import run_m1  # noqa: E402
from M3.selector import discover_holo_candidates_for_target  # noqa: E402
from M4.holo_selector import (  # noqa: E402
    make_live_m4_runner,
    run_single_pdb_m2_with_retry,
    select_accepted_holo_models_for_target,
)
from M5.protomol import run_m5_for_target  # noqa: E402
from M6.payload_prep import run_m6_for_target  # noqa: E402
from M7.wf_runner import ensure_host_built, run_m7_for_target  # noqa: E402
from M8.workload_assembler import assemble_gcp_workloads  # noqa: E402

EventCallback = Callable[[dict[str, Any]], None]


def _log(msg: str) -> None:
    print(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}", flush=True)


def _emit(on_event: EventCallback | None, payload: dict[str, Any]) -> None:
    if on_event is not None:
        on_event({"timestamp": utc_now(), **payload})


def run_pipeline(
    *,
    input_txt: Path,
    output_workloads_dir: Path,
    workspace_dir: Path | None = None,
    cache_dir: Path | None = None,
    clean_run_workspace: bool = False,
    config_path: Path | None = None,
    on_event: EventCallback | None = None,
    m4_curation_mode: str | None = None,
    m4_llm_profile: str | None = None,
    secrets_file: Path | None = None,
    human_override_dir: Path | None = None,
    incremental_merge: bool = False,
) -> dict[str, Any]:
    t_start = time.monotonic()
    cfg = load_config(config_path)
    pipe_cfg = cfg.get("pipeline", {})
    cavity = str(pipe_cfg.get("default_binding_cavity", "orthosteric"))
    m4_cfg = cfg.get("m4_llm", {})
    eff_m4_mode = m4_curation_mode or str(m4_cfg.get("curation_mode", "hybrid"))
    eff_m4_profile = m4_llm_profile or str(m4_cfg.get("default_profile", "scnet_max"))

    resolved_output = ensure_v2_writable_path(output_workloads_dir, "output_workloads_dir")
    ext_runtime = default_external_runtime_root()
    resolved_workspace = ensure_v2_writable_path(
        workspace_dir if workspace_dir is not None else (ext_runtime / "workspace"),
        "workspace_dir",
    )
    resolved_cache = ensure_v2_writable_path(
        cache_dir if cache_dir is not None else (ext_runtime / "shared_api_cache"),
        "cache_dir",
    )

    run_id = f"run_{compact_ts()}"
    run_root = resolved_workspace / run_id
    run_root.mkdir(parents=True, exist_ok=True)
    resolved_cache.mkdir(parents=True, exist_ok=True)

    _emit(
        on_event,
        {
            "event": "PIPELINE_STARTED",
            "run_id": run_id,
            "input_file": str(input_txt.resolve()),
            "output_workloads_dir": str(resolved_output),
        },
    )

    # Pre-build .NET WF host once in external runtime root
    _log("Pre-checking M7 .NET CkbWfHost (external build cache)...")
    ensure_host_built(cfg, runtime_root=ext_runtime)

    # --- M1: Parse & Normalize Input TXT ---
    _log(f"[M1] Parsing input file: {input_txt}")
    m1_res = run_m1(input_txt, run_root / "M1")
    if m1_res["status"] != "PASS":
        raise RuntimeError(f"M1 input parsing failed: {m1_res}")
    target_labels = [t["target_label"] for t in m1_res["targets"]]
    _log(f"[M1] Parsed {m1_res['target_count']} targets: {target_labels}")
    _emit(
        on_event,
        {
            "event": "STAGE_COMPLETED",
            "stage": "M1",
            "target_count": m1_res["target_count"],
            "targets": target_labels,
        },
    )

    target_results: list[dict[str, Any]] = []
    for t in m1_res["targets"]:
        label = t["target_label"]
        uniprot_id = t["uniprot_id"]
        explicit_pdbs = list(t["explicit_pdb_ids"])
        _log(f"=== Processing Target {label} (UniProt={uniprot_id}) ===")

        # --- M7: Run WF0-WF5 first so authoritative ProteinSymbol & OrganismSymbol are known ---
        _log(f"[{label}][M7] Running WF0 -> WF5 (UniProt/HGNC metadata + live ChEMBL + FP2)...")
        m7_dir = run_root / "M7" / label
        m7_man = run_m7_for_target(
            target_label=label,
            uniprot_id=uniprot_id or "",
            stage_dir=m7_dir,
            config=cfg,
            runtime_root=ext_runtime,
        )
        props = m7_man.get("properties", {})
        protein_sym = props.get("ProteinSymbol") or label
        org_sym = props.get("OrganismSymbol") or "HUMAN"
        _log(
            f"[{label}][M7] Status={m7_man['status']} Folder={protein_sym}_{org_sym} "
            f"ChEMBL={props.get('ChemblId')} Counts={m7_man.get('counts') or m7_man.get('no_data_reason')}"
        )
        _emit(
            on_event,
            {
                "event": "STAGE_COMPLETED",
                "stage": "M7",
                "target_label": label,
                "status": m7_man["status"],
                "workload_folder": f"{protein_sym}_{org_sym}",
            },
        )

        # --- M3 v2: Holo-priority candidate pool, Top-10 CCD prescreen & ranking ---
        _log(f"[{label}][M3 v2] Discovering eligible pool & CCD-prescreening Top-10...")
        m3_dir = run_root / "M3" / label
        m3_pool = discover_holo_candidates_for_target(
            target_label=label,
            uniprot_id=uniprot_id,
            explicit_pdb_ids=explicit_pdbs,
            stage_dir=m3_dir,
            cache_dir=resolved_cache,
            config=cfg,
        )
        _log(
            f"[{label}][M3 v2] top10={m3_pool['top10_count']} candidate_holos={m3_pool['candidate_holo_count']} "
            f"queue={m3_pool['candidate_holo_pdb_ids']}"
        )
        _emit(
            on_event,
            {
                "event": "STAGE_COMPLETED",
                "stage": "M3",
                "target_label": label,
                "candidate_holo_pdb_ids": m3_pool["candidate_holo_pdb_ids"],
            },
        )

        # --- M2 + M4 v2: Sequential candidate Holo download/curation with backfill (max 3 ACCEPT Holo, 0 Apo backfill) ---
        _log(f"[{label}][M2/M4 v2] Sequentially curating candidate Holos with strict ACCEPT gate...")
        m2_dir = run_root / "M2" / label
        m4_dir = run_root / "M4" / label
        live_m4_runner = make_live_m4_runner(
            m4_mode=eff_m4_mode,
            m4_profile=eff_m4_profile,
            runtime_root=ext_runtime,
            secrets_file=secrets_file,
        )
        m4_man = select_accepted_holo_models_for_target(
            target_label=label,
            uniprot_id=uniprot_id,
            m3_pool=m3_pool,
            m2_stage_dir=m2_dir,
            m4_stage_dir=m4_dir,
            cache_dir=resolved_cache,
            config=cfg,
            m2_runner=run_single_pdb_m2_with_retry,
            m4_runner=live_m4_runner,
        )
        m2_man = {"stage": "M2_V2_SEQUENTIAL", "target_label": label}
        m3_sel = m3_pool
        _log(
            f"[{label}][M4 v2] status={m4_man['target_holo_status']} "
            f"accepted={m4_man['accepted_holo_count']} pdbs={m4_man['accepted_pdb_ids']}"
        )
        _emit(
            on_event,
            {
                "event": "STAGE_COMPLETED",
                "stage": "M4",
                "target_label": label,
                "status": m4_man["target_holo_status"],
            },
        )

        # --- M5: Headless SYBYL-X 2.1.1 Protomol Pocket.mol2 Generation (accepted Holos only) ---
        m5_dir = run_root / "M5" / label
        if m4_man["structures"]:
            _log(f"[{label}][M5] Generating Pocket.mol2 for {len(m4_man['structures'])} accepted Holos...")
            m5_man = run_m5_for_target(
                target_label=label,
                uniprot_id=uniprot_id,
                m4_manifest=m4_man,
                stage_dir=m5_dir,
                config=cfg,
            )
        else:
            m5_man = {"stage": "M5", "target_label": label, "status": "SKIPPED_NO_HOLO_MODELS", "validated_count": 0, "structures": []}
            write_json(m5_dir / "m5_manifest.json", m5_man)
        _emit(
            on_event,
            {
                "event": "STAGE_COMPLETED",
                "stage": "M5",
                "target_label": label,
                "status": m5_man["status"],
            },
        )

        # --- M6: Docker MCCS Payload Preparation (accepted Holos only) ---
        m6_dir = run_root / "M6" / label
        if m5_man["validated_count"] > 0:
            _log(f"[{label}][M6] Preparing computational payloads for {m5_man['validated_count']} Holos...")
            m6_man = run_m6_for_target(
                target_label=label,
                uniprot_id=uniprot_id or "",
                protein_symbol=protein_sym,
                organism_symbol=org_sym,
                binding_cavity=cavity,
                m4_manifest=m4_man,
                m5_manifest=m5_man,
                stage_dir=m6_dir,
                config=cfg,
            )
        else:
            m6_man = {"stage": "M6", "target_label": label, "status": "SKIPPED_NO_HOLO_MODELS", "validated_count": 0, "structures": []}
            write_json(m6_dir / "m6_manifest.json", m6_man)
        _emit(
            on_event,
            {
                "event": "STAGE_COMPLETED",
                "stage": "M6",
                "target_label": label,
                "status": m6_man["status"],
            },
        )

        target_results.append(
            {
                "target_label": label,
                "uniprot_id": uniprot_id,
                "m2_manifest": m2_man,
                "m3_manifest": m3_sel,
                "m4_manifest": m4_man,
                "m5_manifest": m5_man,
                "m6_manifest": m6_man,
                "m7_manifest": m7_man,
            }
        )

    # --- M8 v2: Assemble Final Holo-Only gcp_workloads & Validate TargetIntegrity ---
    _log(f"[M8 v2] Assembling final Holo-only gcp_workloads into {resolved_output}...")
    m8_res = assemble_gcp_workloads(
        target_results=target_results,
        output_workloads_dir=resolved_output,
        config=cfg,
        binding_cavity=cavity,
        runtime_root=ext_runtime,
        incremental_merge=incremental_merge,
        holo_only_mode=True,
        require_empty_output=not incremental_merge,
    )
    summary = {
        "pipeline_run_id": run_id,
        "completed_at": utc_now(),
        "total_elapsed_seconds": round(time.monotonic() - t_start, 2),
        "input_file": str(input_txt.resolve()),
        "run_workspace": None if clean_run_workspace else str(run_root.resolve()),
        "output_workloads_dir": str(resolved_output),
        "all_targets_ready_for_docking": m8_res["integrity"]["all_targets_ready_for_docking"],
        "m8_manifest": m8_res["manifest"],
        "integrity_summary": m8_res["integrity"],
    }
    if clean_run_workspace:
        shutil.rmtree(run_root, ignore_errors=True)
    else:
        write_json(run_root / "pipeline_summary.json", summary)

    _emit(
        on_event,
        {
            "event": "PIPELINE_COMPLETED",
            "run_id": run_id,
            "all_targets_ready_for_docking": summary["all_targets_ready_for_docking"],
            "output_workloads_dir": str(resolved_output),
        },
    )
    _log(
        f"[DONE] Pipeline {run_id} completed in {summary['total_elapsed_seconds']}s | "
        f"all_targets_ready_for_docking={summary['all_targets_ready_for_docking']}"
    )
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="ckb-process-v2",
        description="Encapsulated CKB_process_v2 M1-M8 Holo-priority pipeline. All output & runtime paths must reside outside CKB_process_v2 and v1 dirs.",
    )
    ap.add_argument("--input", type=Path, required=True, help="Input TXT file (e.g., test_CKB.txt)")
    ap.add_argument(
        "--output-workloads",
        type=Path,
        required=True,
        help="External target directory for generated gcp_workloads (required; must be outside CKB_DataProcess)",
    )
    ap.add_argument(
        "--workspace",
        type=Path,
        default=None,
        help="Optional external directory for intermediate M1-M7 run artifacts (defaults to system temp runtime dir)",
    )
    ap.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Optional external directory for shared UniProt/RCSB/PDBe/mmCIF/CCD API cache",
    )
    ap.add_argument(
        "--clean-workspace",
        action="store_true",
        help="Delete per-run M1-M7 intermediate workspace after M8 finishes",
    )
    ap.add_argument("--config", type=Path, default=None)
    ap.add_argument(
        "--m4-mode",
        choices=("deterministic", "hybrid"),
        default=None,
        help="M4 curation mode (default from configs/default.toml: deterministic; pass 'hybrid' for Mode B LLM gating)",
    )
    ap.add_argument(
        "--m4-profile",
        default=None,
        help="Formal LLM profile for hybrid M4 mode (default: qwen4_max)",
    )
    ap.add_argument(
        "--secrets-file",
        type=Path,
        default=None,
        help="Isolated external secrets.env path (outside CKB_DataProcess)",
    )
    ap.add_argument(
        "--human-override-dir",
        type=Path,
        default=None,
        help="Optional directory of validated HUMAN_OVERRIDE <PDB>_m4_decision.json files",
    )
    ap.add_argument(
        "--incremental-merge",
        action="store_true",
        help="Non-destructively update only target folders in --output-workloads without wiping sibling targets",
    )
    args = ap.parse_args(argv)

    summary = run_pipeline(
        input_txt=args.input,
        output_workloads_dir=args.output_workloads,
        workspace_dir=args.workspace,
        cache_dir=args.cache_dir,
        clean_run_workspace=args.clean_workspace,
        config_path=args.config,
        m4_curation_mode=args.m4_mode,
        m4_llm_profile=args.m4_profile,
        secrets_file=args.secrets_file,
        human_override_dir=args.human_override_dir,
        incremental_merge=args.incremental_merge,
    )
    print(
        json.dumps(
            {
                "run_id": summary["pipeline_run_id"],
                "all_targets_ready_for_docking": summary["all_targets_ready_for_docking"],
                "output_workloads_dir": summary["output_workloads_dir"],
            },
            ensure_ascii=False,
            indent=2,
        )
    )
    return 0 if summary["all_targets_ready_for_docking"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
