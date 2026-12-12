"""M7 runner invoking live WF0 -> WF1 -> WF2 -> WF3 -> WF4 -> WF5 via .NET 7 CkbWfHost."""

from __future__ import annotations

import csv
import hashlib
import subprocess
import time
from pathlib import Path
from typing import Any

from common.io_utils import (
    atomic_copy,
    default_external_runtime_root,
    ensure_external_path,
    is_wsl,
    project_root,
    sha256_file,
    to_host_path,
    to_windows_path,
    utc_now,
    write_json,
)

STAGE_REL_ASSEMBLIES = {
    "wf0": "FetchProteinData/bin/Debug/net7.0/FetchProteinData.dll",
    "wf1": "FetchProteinData/bin/Debug/net7.0/ChemicalFunctions.dll",
    "wf2": "ProcessChemblActivityData/bin/Debug/net7.0/ProcessChemblActivityData.dll",
    "wf3": "ProvisionLigandsForDocking/bin/Debug/net7.0/ProvisionCompoundsForDocking.dll",
    "wf4": "BuildFingerprintDatabase/bin/Debug/net7.0/BuildFingerprintDatabase.dll",
    "wf5": "PrecomputeFingerprints/bin/Debug/net7.0/PrecomputeFingerprints.dll",
}


def parse_properties_file(path: Path) -> dict[str, str]:
    props: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            props[k.strip()] = v.strip()
    return props


def ensure_host_built(
    config: dict[str, Any],
    runtime_root: Path | None = None,
) -> Path:
    wf_cfg = config.get("dotnet_wf", {})
    dotnet_exe = to_host_path(
        wf_cfg.get("dotnet_exe_windows", "C:/Program Files/dotnet/dotnet.exe")
    )
    explicit_dll = str(wf_cfg.get("host_dll_path", "")).strip()
    if explicit_dll:
        dll_path = ensure_external_path(to_host_path(explicit_dll), "host_dll_path")
        if dll_path.is_file():
            return dll_path

    csproj_src = project_root() / str(
        wf_cfg.get("host_csproj_relpath", "M7/dotnet_host/CkbWfHost/CkbWfHost.csproj")
    )
    prog_src = csproj_src.parent / "Program.cs"
    src_hash = hashlib.sha256(
        csproj_src.read_bytes() + b"\0" + prog_src.read_bytes()
    ).hexdigest()[:12]

    ext_root = ensure_external_path(
        runtime_root if runtime_root is not None else default_external_runtime_root(),
        "dotnet_host_runtime_root",
    )
    host_root = ext_root / "dotnet_host" / f"CkbWfHost_{src_hash}"
    src_dir = host_root / "src"
    bin_dir = host_root / "bin"
    host_dll = bin_dir / "CkbWfHost.dll"
    if host_dll.is_file():
        return host_dll

    src_dir.mkdir(parents=True, exist_ok=True)
    bin_dir.mkdir(parents=True, exist_ok=True)
    atomic_copy(csproj_src, src_dir / "CkbWfHost.csproj")
    atomic_copy(prog_src, src_dir / "Program.cs")

    proc = subprocess.run(
        [
            str(dotnet_exe),
            "build",
            to_windows_path(src_dir / "CkbWfHost.csproj"),
            "-c",
            "Release",
            "-o",
            to_windows_path(bin_dir),
        ],
        cwd="/tmp" if is_wsl() else None,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=180,
        check=False,
    )
    if proc.returncode != 0 or not host_dll.is_file():
        raise RuntimeError(f"Failed to build CkbWfHost: {proc.stdout}\n{proc.stderr}")
    return host_dll


def _invoke_dotnet_stage(
    *,
    stage: str,
    workdir: Path,
    dbdir: Path,
    host_dll: Path,
    config: dict[str, Any],
) -> dict[str, Any]:
    wf_cfg = config.get("dotnet_wf", {})
    dotnet_exe = to_host_path(
        wf_cfg.get("dotnet_exe_windows", "C:/Program Files/dotnet/dotnet.exe")
    )
    wf_root = to_host_path(wf_cfg.get("wf_root_windows", "C:/RA-KDP/GenericComputationPlatform"))
    timeout = int(wf_cfg.get("timeout_seconds", 600))

    asm_path = wf_root / STAGE_REL_ASSEMBLIES[stage]
    cmd = [
        str(dotnet_exe),
        to_windows_path(host_dll),
        "--stage",
        stage,
        "--assembly",
        to_windows_path(asm_path),
        "--workdir",
        to_windows_path(workdir),
        "--dbdir",
        to_windows_path(dbdir),
    ]
    t0 = time.monotonic()
    proc = subprocess.run(
        cmd,
        cwd="/tmp" if is_wsl() else None,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
        check=False,
    )
    return {
        "stage": stage,
        "returncode": proc.returncode,
        "elapsed_seconds": round(time.monotonic() - t0, 3),
        "stdout": (proc.stdout or "").strip(),
        "stderr": (proc.stderr or "").strip(),
        "status": "PASS" if proc.returncode == 0 else "FAILED",
    }


def _csv_data_rows(path: Path, delimiter: str = ",") -> int:
    if not path.is_file() or path.stat().st_size == 0:
        return 0
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter=delimiter)
        next(reader, None)
        return sum(1 for row in reader if any(cell.strip() for cell in row))


def run_m7_for_target(
    *,
    target_label: str,
    uniprot_id: str,
    stage_dir: Path,
    config: dict[str, Any],
    runtime_root: Path | None = None,
) -> dict[str, Any]:
    stage_dir = ensure_external_path(stage_dir, "m7_stage_dir")
    stage_dir.mkdir(parents=True, exist_ok=True)
    host_dll = ensure_host_built(config, runtime_root=runtime_root)

    wf_workdir = stage_dir / "wf_workdir"
    fpdb_dir = stage_dir / "fpdb"
    seed_dir = wf_workdir / uniprot_id
    seed_dir.mkdir(parents=True, exist_ok=True)
    fpdb_dir.mkdir(parents=True, exist_ok=True)

    stage_logs: list[dict[str, Any]] = []

    # 1. WF0: FetchProteinData (creates <ProteinSymbol>_<OrganismSymbol>/Properties.txt & Proteins.csv)
    r_wf0 = _invoke_dotnet_stage(
        stage="wf0",
        workdir=wf_workdir,
        dbdir=fpdb_dir,
        host_dll=host_dll,
        config=config,
    )
    stage_logs.append(r_wf0)
    target_dirs = [
        p for p in wf_workdir.iterdir() if p.is_dir() and (p / "Properties.txt").is_file()
    ]
    if r_wf0["status"] != "PASS" or not target_dirs:
        manifest = {
            "stage": "M7",
            "target_label": target_label,
            "uniprot_id": uniprot_id,
            "status": "FAILED_WF0",
            "stages": stage_logs,
        }
        write_json(stage_dir / "m7_manifest.json", manifest)
        return manifest

    t_dir = target_dirs[0]
    t_name = t_dir.name
    props = parse_properties_file(t_dir / "Properties.txt")
    chembl_id = props.get("ChemblId", "").strip()

    if not chembl_id:
        manifest = {
            "stage": "M7",
            "created_at": utc_now(),
            "target_label": target_label,
            "uniprot_id": uniprot_id,
            "target_folder_name": t_name,
            "properties": props,
            "status": "NO_DATA",
            "no_data_reason": "NO_CHEMBL_ID",
            "target_dir": str(t_dir.resolve()),
            "stages": stage_logs,
        }
        write_json(stage_dir / "m7_manifest.json", manifest)
        return manifest

    # 2. WF1: Live ChEMBL bioactivity download via ChemicalFunctions.Chembl
    r_wf1 = _invoke_dotnet_stage(
        stage="wf1",
        workdir=wf_workdir,
        dbdir=fpdb_dir,
        host_dll=host_dll,
        config=config,
    )
    stage_logs.append(r_wf1)
    bio_txt = t_dir / f"{t_name}_Bioactivities.txt"
    raw_rows = _csv_data_rows(bio_txt, delimiter=";")
    if not bio_txt.is_file() or raw_rows == 0:
        manifest = {
            "stage": "M7",
            "created_at": utc_now(),
            "target_label": target_label,
            "uniprot_id": uniprot_id,
            "target_folder_name": t_name,
            "properties": props,
            "status": "NO_DATA",
            "no_data_reason": "NO_CHEMBL_BIOACTIVITY_RECORDS",
            "target_dir": str(t_dir.resolve()),
            "stages": stage_logs,
        }
        write_json(stage_dir / "m7_manifest.json", manifest)
        return manifest

    # 3. WF2: ProcessChemblActivityData
    r_wf2 = _invoke_dotnet_stage(
        stage="wf2",
        workdir=wf_workdir,
        dbdir=fpdb_dir,
        host_dll=host_dll,
        config=config,
    )
    stage_logs.append(r_wf2)
    bio_csv = t_dir / f"{t_name}_Bioactivities.csv"
    clean_rows = _csv_data_rows(bio_csv, delimiter=",")
    if r_wf2["status"] != "PASS" or clean_rows == 0:
        manifest = {
            "stage": "M7",
            "created_at": utc_now(),
            "target_label": target_label,
            "uniprot_id": uniprot_id,
            "target_folder_name": t_name,
            "properties": props,
            "status": "NO_DATA" if r_wf2["status"] == "PASS" else "FAILED_WF2",
            "no_data_reason": "NO_QUALIFYING_ACTIVITY_AFTER_WF2"
            if r_wf2["status"] == "PASS"
            else None,
            "counts": {"raw_bioactivities": raw_rows, "cleaned_bioactivities": clean_rows},
            "target_dir": str(t_dir.resolve()),
            "stages": stage_logs,
        }
        write_json(stage_dir / "m7_manifest.json", manifest)
        return manifest

    # 4. WF3: ProvisionCompoundsForDocking
    r_wf3 = _invoke_dotnet_stage(
        stage="wf3",
        workdir=wf_workdir,
        dbdir=fpdb_dir,
        host_dll=host_dll,
        config=config,
    )
    stage_logs.append(r_wf3)
    prov_csv = t_dir / f"{t_name}_ProvisionedCompounds.csv"
    prov_rows = _csv_data_rows(prov_csv, delimiter=",")
    if r_wf3["status"] != "PASS" or prov_rows == 0:
        manifest = {
            "stage": "M7",
            "created_at": utc_now(),
            "target_label": target_label,
            "uniprot_id": uniprot_id,
            "target_folder_name": t_name,
            "properties": props,
            "status": "NO_DATA" if r_wf3["status"] == "PASS" else "FAILED_WF3",
            "no_data_reason": "NO_PROVISIONED_COMPOUNDS_AFTER_WF3"
            if r_wf3["status"] == "PASS"
            else None,
            "counts": {
                "raw_bioactivities": raw_rows,
                "cleaned_bioactivities": clean_rows,
                "provisioned_compounds": prov_rows,
            },
            "target_dir": str(t_dir.resolve()),
            "stages": stage_logs,
        }
        write_json(stage_dir / "m7_manifest.json", manifest)
        return manifest

    # 5. WF4 + WF5: BuildFingerprintDatabase & PrecomputeFingerprints
    for st in ("wf4", "wf5"):
        r_st = _invoke_dotnet_stage(
            stage=st,
            workdir=wf_workdir,
            dbdir=fpdb_dir,
            host_dll=host_dll,
            config=config,
        )
        stage_logs.append(r_st)
        if r_st["status"] != "PASS":
            manifest = {
                "stage": "M7",
                "target_label": target_label,
                "uniprot_id": uniprot_id,
                "target_folder_name": t_name,
                "properties": props,
                "status": f"FAILED_{st.upper()}",
                "target_dir": str(t_dir.resolve()),
                "stages": stage_logs,
            }
            write_json(stage_dir / "m7_manifest.json", manifest)
            return manifest

    fp2_path = t_dir / f"{t_name}_ChemblCompounds.fp2"
    files_meta = {
        f.name: {"size_bytes": f.stat().st_size, "sha256": sha256_file(f)}
        for f in sorted(t_dir.iterdir())
        if f.is_file()
    }
    manifest = {
        "stage": "M7",
        "created_at": utc_now(),
        "target_label": target_label,
        "uniprot_id": uniprot_id,
        "target_folder_name": t_name,
        "properties": props,
        "status": "CHEMDATA_VALIDATED"
        if (fp2_path.is_file() and fp2_path.stat().st_size > 0)
        else "NO_DATA",
        "counts": {
            "raw_bioactivities": raw_rows,
            "cleaned_bioactivities": clean_rows,
            "provisioned_compounds": prov_rows,
            "fp2_size_bytes": fp2_path.stat().st_size if fp2_path.is_file() else 0,
        },
        "target_dir": str(t_dir.resolve()),
        "fpdb_dir": str(fpdb_dir.resolve()),
        "files": files_meta,
        "stages": stage_logs,
    }
    write_json(stage_dir / "m7_manifest.json", manifest)
    return manifest


def run_wf4_global(
    *,
    workloads_dir: Path,
    config: dict[str, Any],
    runtime_root: Path | None = None,
) -> dict[str, Any]:
    """Build unified global CompoundFPDB_fp2.{data,idx} and refresh per-target .fp2 in gcp_workloads."""
    workloads_dir = ensure_external_path(workloads_dir, "workloads_dir")
    host_dll = ensure_host_built(config, runtime_root=runtime_root)
    r4 = _invoke_dotnet_stage(
        stage="wf4",
        workdir=workloads_dir,
        dbdir=workloads_dir,
        host_dll=host_dll,
        config=config,
    )
    r5 = _invoke_dotnet_stage(
        stage="wf5",
        workdir=workloads_dir,
        dbdir=workloads_dir,
        host_dll=host_dll,
        config=config,
    )
    return {"wf4": r4, "wf5": r5}
