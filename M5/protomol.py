"""M5 SYBYL-X 2.1.1 Surflex-Dock Protomol generation supporting both Ligand-Guided and Automatic modes."""

from __future__ import annotations

import math
import subprocess
import time
from pathlib import Path
from typing import Any

from common.io_utils import (
    atomic_copy,
    atomic_write_text,
    is_wsl,
    sha256_file,
    to_host_path,
    to_windows_path,
    utc_now,
    write_json,
)


def _cmd_exe() -> str:
    if is_wsl():
        return "/mnt/c/Windows/System32/cmd.exe"
    return "cmd.exe"


def _validate_tripos_mol2(mol2_path: Path) -> dict[str, Any]:
    text = mol2_path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    has_mol = any(line.strip().startswith("@<TRIPOS>MOLECULE") for line in lines)
    has_atom = any(line.strip().startswith("@<TRIPOS>ATOM") for line in lines)
    has_bond = any(line.strip().startswith("@<TRIPOS>BOND") for line in lines)
    if not (has_mol and has_atom and has_bond):
        raise ValueError(f"Invalid Tripos MOL2 structure in {mol2_path}")

    in_atoms = False
    atom_coords: list[tuple[float, float, float]] = []
    for line in lines:
        s = line.strip()
        if s.startswith("@<TRIPOS>"):
            in_atoms = s.startswith("@<TRIPOS>ATOM")
            continue
        if in_atoms and s:
            parts = s.split()
            if len(parts) >= 5:
                x, y, z = float(parts[2]), float(parts[3]), float(parts[4])
                if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                    raise ValueError(f"Non-finite coordinate in {mol2_path}")
                atom_coords.append((x, y, z))

    if not atom_coords:
        raise ValueError(f"Zero atoms in {mol2_path}")

    xs = [c[0] for c in atom_coords]
    ys = [c[1] for c in atom_coords]
    zs = [c[2] for c in atom_coords]
    return {
        "status": "PASS",
        "atom_count": len(atom_coords),
        "centroid": [
            round(sum(xs) / len(xs), 3),
            round(sum(ys) / len(ys), 3),
            round(sum(zs) / len(zs), 3),
        ],
    }


def generate_pocket_mol2(
    *,
    pdb_id: str,
    rank: int,
    amino_acids_pdb: Path,
    ligand_pdb: Path | None,
    struct_out_dir: Path,
    sybyl_cfg: dict[str, Any],
) -> dict[str, Any]:
    """Run headless SYBYL-X 2.1.1 SPL + Surflex-Dock (`proto Ligand.mol2` or `proto none`)."""
    workdir = struct_out_dir / "workdir"
    output_dir = struct_out_dir / "output"
    logs_dir = struct_out_dir / "logs"
    workdir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    sybyl_root = to_host_path(sybyl_cfg["sybyl_root_windows"])
    sybyl_bat_win = to_windows_path(sybyl_root / "sybyl_win.bat")
    threshold = float(sybyl_cfg.get("protomol_threshold", 0.5))
    bloat = int(sybyl_cfg.get("protomol_bloat", 0))
    h_mode = str(sybyl_cfg.get("receptor_hydrogen_mode", "ALL"))
    timeout = int(sybyl_cfg.get("timeout_seconds", 300))

    atomic_copy(amino_acids_pdb, workdir / "AminoAcids.pdb")
    has_ligand = ligand_pdb is not None and ligand_pdb.is_file()
    if has_ligand and ligand_pdb is not None:
        atomic_copy(ligand_pdb, workdir / "Ligand.pdb")
        strategy = "LIGAND_GUIDED"
        proto_source_arg = "Ligand.mol2"
        spl_lines = [
            'pdb in M1 "AminoAcids.pdb" center_view',
            f"biopolymer addh M1 {h_mode}",
            'mol out M1 "AminoAcids_H.mol2"',
            'pdb in M2 "Ligand.pdb" center_view',
            'mol out M2 "Ligand.mol2"',
            "quit yes",
        ]
    else:
        strategy = "AUTOMATIC_CAVITY_DETECTION"
        proto_source_arg = "none"
        spl_lines = [
            'pdb in M1 "AminoAcids.pdb" center_view',
            f"biopolymer addh M1 {h_mode}",
            'mol out M1 "AminoAcids_H.mol2"',
            "quit yes",
        ]

    spl_text = "\n".join(spl_lines) + "\n"
    atomic_write_text(workdir / "prepare_inputs.spl", spl_text)

    prefix = f"p_{pdb_id.lower()}"
    cmd_bin = _cmd_exe()
    t0 = time.monotonic()

    # Step 1: SYBYL SPL PDB -> MOL2 preparation
    prep_cmd = [cmd_bin, "/c", sybyl_bat_win, "-nopause", "-cmd", "sybyl.exe"]
    prep_proc = subprocess.run(
        prep_cmd,
        input=spl_text,
        cwd=str(workdir),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
        check=False,
    )
    atomic_write_text(
        logs_dir / "sybyl_prepare.log", (prep_proc.stdout or "") + "\n" + (prep_proc.stderr or "")
    )
    rec_mol2 = workdir / "AminoAcids_H.mol2"
    if prep_proc.returncode != 0 or not rec_mol2.is_file() or rec_mol2.stat().st_size == 0:
        return {
            "pdb_id": pdb_id,
            "rank": rank,
            "strategy": strategy,
            "status": "FAILED_SYBYL_PREP",
            "returncode": prep_proc.returncode,
        }

    # Step 2: Surflex-Dock Protomol generation
    proto_cmd = [
        cmd_bin,
        "/c",
        sybyl_bat_win,
        "-nopause",
        "-cmd",
        "surflex-dock.exe",
        "-proto_thresh",
        f"{threshold:g}",
        "-proto_bloat",
        str(bloat),
        "proto",
        proto_source_arg,
        "AminoAcids_H.mol2",
        prefix,
    ]
    proto_proc = subprocess.run(
        proto_cmd,
        cwd=str(workdir),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
        check=False,
    )
    atomic_write_text(
        logs_dir / "surflex_protomol.log",
        (proto_proc.stdout or "") + "\n" + (proto_proc.stderr or ""),
    )
    raw_proto = workdir / f"{prefix}-protomol.mol2"
    if proto_proc.returncode != 0 or not raw_proto.is_file() or raw_proto.stat().st_size == 0:
        return {
            "pdb_id": pdb_id,
            "rank": rank,
            "strategy": strategy,
            "status": "FAILED_SURFLEX_PROTOMOL",
            "returncode": proto_proc.returncode,
        }

    pocket_mol2 = output_dir / "Pocket.mol2"
    raw_lines = raw_proto.read_text(encoding="utf-8", errors="replace").splitlines()
    atomic_write_text(pocket_mol2, "\n".join(raw_lines) + "\n")
    val = _validate_tripos_mol2(pocket_mol2)

    rec = {
        "pdb_id": pdb_id,
        "rank": rank,
        "strategy": strategy,
        "proto_source": proto_source_arg,
        "status": "POCKET_MOL2_VALIDATED",
        "elapsed_seconds": round(time.monotonic() - t0, 3),
        "pocket_mol2": {
            "path": str(pocket_mol2.resolve()),
            "sha256": sha256_file(pocket_mol2),
            "size_bytes": pocket_mol2.stat().st_size,
            **val,
        },
    }
    write_json(struct_out_dir / "m5_structure_manifest.json", rec)
    return rec


def run_m5_for_target(
    *,
    target_label: str,
    uniprot_id: str | None,
    m4_manifest: dict[str, Any],
    stage_dir: Path,
    config: dict[str, Any],
) -> dict[str, Any]:
    stage_dir.mkdir(parents=True, exist_ok=True)
    sybyl_cfg = config.get("sybyl", {})
    results: list[dict[str, Any]] = []

    for s in m4_manifest.get("structures", []):
        if s.get("status") != "COMPLETED":
            continue
        pdb_id = s["pdb_id"]
        aa_path = Path(s["amino_acids_pdb"]["path"])
        lig_path = Path(s["ligand_pdb"]["path"]) if s.get("ligand_pdb") else None
        res = generate_pocket_mol2(
            pdb_id=pdb_id,
            rank=int(s["rank"]),
            amino_acids_pdb=aa_path,
            ligand_pdb=lig_path,
            struct_out_dir=stage_dir / "structures" / pdb_id,
            sybyl_cfg=sybyl_cfg,
        )
        results.append(res)

    validated = [r for r in results if r.get("status") == "POCKET_MOL2_VALIDATED"]
    manifest = {
        "stage": "M5",
        "created_at": utc_now(),
        "target_label": target_label,
        "uniprot_id": uniprot_id,
        "status": "COMPLETED" if validated else "FAILED",
        "validated_count": len(validated),
        "structures": results,
    }
    write_json(stage_dir / "m5_manifest.json", manifest)
    return manifest
