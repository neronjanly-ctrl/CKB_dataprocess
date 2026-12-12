"""M2 MCCS pdbget adapter with targeted PDB list support and graceful PARTIAL_SUCCESS handling."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path
from typing import Any

from common.docker_engine import ensure_docker_ready
from common.io_utils import (
    atomic_write_text,
    sha256_file,
    to_docker_mount_source,
    utc_now,
    write_json,
)

_CHAIN_FILE_RE = re.compile(r"^[A-Za-z0-9]+_AminoAcids\.pdb$")


def _inspect_pdb_dir(pdb_dir: Path, run_dir: Path) -> dict[str, Any]:
    pdb_id = pdb_dir.name.upper()
    orig_pdb = pdb_dir / f"{pdb_id}.pdb"
    orig_valid = orig_pdb.is_file() and orig_pdb.stat().st_size > 0
    chain_files: list[dict[str, Any]] = []
    comp_files: list[dict[str, Any]] = []

    if pdb_dir.is_dir():
        for f in sorted(pdb_dir.iterdir()):
            if not f.is_file() or f.name.upper() == f"{pdb_id}.PDB":
                continue
            if not f.name.lower().endswith(".pdb") or f.stat().st_size == 0:
                continue
            rec = {
                "filename": f.name,
                "relative_path": f.relative_to(run_dir).as_posix(),
                "size_bytes": f.stat().st_size,
                "sha256": sha256_file(f),
            }
            if _CHAIN_FILE_RE.match(f.name):
                chain_files.append(rec)
            else:
                parts = f.stem.split("_")
                rec["chain_id"] = parts[0] if len(parts) >= 2 else None
                rec["component_id"] = parts[1] if len(parts) >= 2 else None
                comp_files.append(rec)

    status = "COMPLETED" if (orig_valid and len(chain_files) > 0) else "FAILED"
    return {
        "pdb_id": pdb_id,
        "status": status,
        "original_pdb": (
            {
                "filename": orig_pdb.name,
                "relative_path": orig_pdb.relative_to(run_dir).as_posix(),
                "size_bytes": orig_pdb.stat().st_size,
                "sha256": sha256_file(orig_pdb),
            }
            if orig_valid
            else None
        ),
        "protein_chain_files": chain_files,
        "component_files": comp_files,
    }


def download_and_split_target(
    *,
    target_label: str,
    pdb_ids_or_uniprot: list[str],
    run_dir: Path,
    docker_exe: str = "docker",
    image: str = "stcmz/mccs",
    auto_start_docker: bool = True,
    timeout_seconds: int = 900,
) -> dict[str, Any]:
    """Run MCCS `pdbget -s -f -l /data/input/download_list.txt -o /data/downloaded_raw -O inplace`."""
    run_dir.mkdir(parents=True, exist_ok=True)
    env_state = ensure_docker_ready(
        docker_exe=docker_exe,
        image=image,
        auto_start=auto_start_docker,
    )
    write_json(run_dir / "environment_audit.json", env_state)
    if not env_state["ready"]:
        manifest = {
            "stage": "M2",
            "target_label": target_label,
            "status": "BLOCKED_ENVIRONMENT",
            "environment": env_state,
            "structures": [],
        }
        write_json(run_dir / "m2_manifest.json", manifest)
        return manifest

    in_dir = run_dir / "input"
    dl_dir = run_dir / "downloaded_raw"
    logs_dir = run_dir / "logs"
    in_dir.mkdir(parents=True, exist_ok=True)
    dl_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    dl_line = f"{target_label}: {' '.join(pdb_ids_or_uniprot)}\n"
    atomic_write_text(in_dir / "download_list.txt", dl_line)

    mount_src = to_docker_mount_source(run_dir)
    cmd = [
        docker_exe,
        "run",
        "--rm",
        "--mount",
        f"type=bind,source={mount_src},target=/data",
        "--workdir",
        "/data",
        "--entrypoint",
        "pdbget",
        image,
        "-s",
        "-f",
        "-l",
        "/data/input/download_list.txt",
        "-o",
        "/data/downloaded_raw",
        "-O",
        "inplace",
    ]
    started_at = utc_now()
    proc = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout_seconds,
        check=False,
    )
    atomic_write_text(logs_dir / "pdbget.stdout.log", proc.stdout or "")
    atomic_write_text(logs_dir / "pdbget.stderr.log", proc.stderr or "")

    target_dl_root = dl_dir / target_label
    structures: list[dict[str, Any]] = []
    if target_dl_root.is_dir():
        for child in sorted(p for p in target_dl_root.iterdir() if p.is_dir()):
            structures.append(_inspect_pdb_dir(child, run_dir))

    completed = [s for s in structures if s["status"] == "COMPLETED"]
    failed = [s for s in structures if s["status"] != "COMPLETED"]
    if completed and not failed:
        status = "COMPLETED"
    elif completed:
        # Unlike MVP_Version which blocked M3/M4 on PARTIAL_SUCCESS when mmCIF-only 9xxx PDBs existed,
        # M2 marks COMPLETED_WITH_SKIPPED_ENTRIES and passes all valid structures downstream cleanly.
        status = "COMPLETED_WITH_SKIPPED_ENTRIES"
    else:
        status = "FAILED"

    manifest = {
        "stage": "M2",
        "target_label": target_label,
        "requested_identifiers": pdb_ids_or_uniprot,
        "started_at": started_at,
        "finished_at": utc_now(),
        "returncode": proc.returncode,
        "status": status,
        "completed_count": len(completed),
        "failed_count": len(failed),
        "completed_pdb_ids": [s["pdb_id"] for s in completed],
        "failed_pdb_ids": [s["pdb_id"] for s in failed],
        "structures": structures,
    }
    write_json(run_dir / "m2_manifest.json", manifest)
    return manifest


def run_m2_for_target(
    *,
    target_label: str,
    identifiers: list[str],
    stage_dir: Path,
    config: dict[str, Any],
) -> dict[str, Any]:
    docker_cfg = config.get("docker", {})
    return download_and_split_target(
        target_label=target_label,
        pdb_ids_or_uniprot=identifiers,
        run_dir=stage_dir,
        docker_exe=str(docker_cfg.get("executable", "docker")),
        image=str(docker_cfg.get("mccs_image", "stcmz/mccs")),
        auto_start_docker=bool(docker_cfg.get("auto_start", True)),
        timeout_seconds=int(docker_cfg.get("command_timeout_seconds", 900)),
    )
