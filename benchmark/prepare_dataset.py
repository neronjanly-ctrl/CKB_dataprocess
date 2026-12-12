"""Prepare M2 split files and deterministic Evidence Packages for the 20-case M4 benchmark."""

from __future__ import annotations

import argparse
import json
import shutil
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
from M2.mccs_downloader import _inspect_pdb_dir, download_and_split_target
from M4.evidence_collector import collect_evidence_package

DEFAULT_MANIFEST_PATH = project_root() / "benchmark" / "dataset" / "benchmark_manifest.json"


def _copy_if_cached_in_mvp(pdb_id: str, dest_pdb_dir: Path, mvp_m1m2_root: Path | None) -> bool:
    if mvp_m1m2_root is None or not mvp_m1m2_root.is_dir():
        return False
    for cand in mvp_m1m2_root.glob(f"*/downloaded_raw/*/{pdb_id}"):
        if cand.is_dir() and (cand / f"{pdb_id}.pdb").is_file():
            if dest_pdb_dir.exists():
                shutil.rmtree(dest_pdb_dir)
            shutil.copytree(cand, dest_pdb_dir)
            return True
    return False


def prepare_benchmark_data(
    *,
    manifest_path: Path,
    runtime_root: Path,
    mvp_m1m2_root: Path | None = None,
    collect_evidence: bool = True,
    resume_existing_evidence: bool = False,
) -> dict[str, Any]:
    runtime_root = ensure_external_path(runtime_root, "runtime_root")
    bench_root = runtime_root / "llm_benchmark"
    m2_cache_root = bench_root / "m2_cache"
    evidence_dir = bench_root / "evidence"
    shared_cache = runtime_root / "shared_api_cache"

    m2_cache_root.mkdir(parents=True, exist_ok=True)
    evidence_dir.mkdir(parents=True, exist_ok=True)
    shared_cache.mkdir(parents=True, exist_ok=True)

    manifest = read_json(manifest_path)
    cases: list[dict[str, Any]] = manifest["cases"]
    cfg = load_config()
    docker_cfg = cfg.get("docker", {})

    missing_pdbs: list[str] = []
    for c in cases:
        pid = c["pdb_id"].upper()
        pdir = m2_cache_root / pid
        if pdir.is_dir() and (pdir / f"{pid}.pdb").is_file() and list(pdir.glob("*_AminoAcids.pdb")):
            continue
        if _copy_if_cached_in_mvp(pid, pdir, mvp_m1m2_root):
            continue
        missing_pdbs.append(pid)

    if missing_pdbs:
        for attempt in range(1, 3):
            still_missing = [
                pid
                for pid in missing_pdbs
                if not (
                    (m2_cache_root / pid).is_dir()
                    and (m2_cache_root / pid / f"{pid}.pdb").is_file()
                    and list((m2_cache_root / pid).glob("*_AminoAcids.pdb"))
                )
            ]
            if not still_missing:
                break
            print(f"[M2] Attempt {attempt} downloading/splitting {len(still_missing)} PDBs: {still_missing}", flush=True)
            batch_run_dir = bench_root / "m2_batch_staging"
            m2_res = download_and_split_target(
                target_label="BENCH20",
                pdb_ids_or_uniprot=still_missing,
                run_dir=batch_run_dir,
                docker_exe=str(docker_cfg.get("executable", "docker")),
                image=str(docker_cfg.get("mccs_image", "stcmz/mccs")),
                auto_start_docker=bool(docker_cfg.get("auto_start", True)),
                timeout_seconds=int(docker_cfg.get("command_timeout_seconds", 900)),
            )
            dl_root = batch_run_dir / "downloaded_raw" / "BENCH20"
            for pid in still_missing:
                src = dl_root / pid
                dst = m2_cache_root / pid
                if src.is_dir() and (src / f"{pid}.pdb").is_file() and list(src.glob("*_AminoAcids.pdb")):
                    if dst.exists():
                        shutil.rmtree(dst)
                    shutil.copytree(src, dst)
            write_json(bench_root / "m2_batch_last_manifest.json", m2_res)

    case_reports: list[dict[str, Any]] = []
    for c in cases:
        case_id = c["case_id"]
        pid = c["pdb_id"].upper()
        pdir = m2_cache_root / pid
        m2_info = _inspect_pdb_dir(pdir, m2_cache_root)
        entry_rep: dict[str, Any] = {
            "case_id": case_id,
            "pdb_id": pid,
            "split": c["split"],
            "m2_status": m2_info["status"],
            "protein_chain_files": [x["filename"] for x in m2_info["protein_chain_files"]],
            "component_files": [x["filename"] for x in m2_info["component_files"]],
            "original_pdb_sha256": (m2_info.get("original_pdb") or {}).get("sha256"),
        }

        if collect_evidence and m2_info["status"] == "COMPLETED":
            ev_path = evidence_dir / f"{case_id}_evidence.json"
            if resume_existing_evidence and ev_path.is_file() and ev_path.stat().st_size > 0:
                ev = read_json(ev_path)
                tag = "EV-CACHED"
            else:
                ev = collect_evidence_package(
                    case_id=case_id,
                    pdb_id=pid,
                    target_label=c["target_label"],
                    target_uniprot_id=c["target_uniprot_id"],
                    m2_pdb_dir=pdir,
                    cache_dir=shared_cache,
                    include_literature=True,
                )
                write_json(ev_path, ev)
                tag = "EV"
            entry_rep["evidence_file"] = str(ev_path.resolve())
            entry_rep["evidence_sha256"] = ev["evidence_sha256"]
            entry_rep["literature_availability"] = (ev.get("literature") or {}).get(
                "text_availability"
            )
            entry_rep["pmid"] = (ev.get("literature") or {}).get("pmid")
            entry_rep["complexity_signals"] = ev["complexity_signals"]
            entry_rep["is_simple_single_chain_holo"] = ev["is_simple_single_chain_holo"]
            print(
                f"[{tag}] {case_id} ({pid}) lit={entry_rep['literature_availability']} "
                f"simple_holo={entry_rep['is_simple_single_chain_holo']} "
                f"signals={entry_rep['complexity_signals']}",
                flush=True,
            )

        case_reports.append(entry_rep)

    summary = {
        "prepared_at": utc_now(),
        "manifest_path": str(manifest_path.resolve()),
        "manifest_sha256": sha256_file(manifest_path),
        "m2_cache_root": str(m2_cache_root.resolve()),
        "total_cases": len(case_reports),
        "completed_m2_cases": sum(1 for r in case_reports if r["m2_status"] == "COMPLETED"),
        "cases": case_reports,
    }
    write_json(bench_root / "dataset_preparation_report.json", summary)
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m benchmark.prepare_dataset")
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST_PATH)
    ap.add_argument("--runtime-root", type=Path, default=None)
    ap.add_argument("--mvp-m1m2-root", type=Path, default=None)
    ap.add_argument("--skip-evidence", action="store_true")
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args(argv)

    rt = args.runtime_root or default_external_runtime_root()
    rep = prepare_benchmark_data(
        manifest_path=args.manifest,
        runtime_root=rt,
        mvp_m1m2_root=args.mvp_m1m2_root,
        collect_evidence=not args.skip_evidence,
        resume_existing_evidence=args.resume,
    )
    print(json.dumps(rep, ensure_ascii=False, indent=2))
    return 0 if rep["completed_m2_cases"] == rep["total_cases"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
