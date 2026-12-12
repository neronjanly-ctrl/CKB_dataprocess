"""Headless PyMOL rendering for receptor + Pocket.mol2 (+ optional Ligand.pdb) -> Rendering.png."""

from __future__ import annotations

import subprocess
import time
from pathlib import Path
from typing import Any

from common.io_utils import atomic_write_text, is_wsl, sha256_file, to_host_path, to_windows_path


def render_structure_png(
    *,
    amino_acids_pdb: Path,
    pocket_mol2: Path,
    output_png: Path,
    pymol_cfg: dict[str, Any],
    ligand_pdb: Path | None = None,
) -> dict[str, Any]:
    """Invoke headless Schrodinger/Open-Source PyMOL (-cq) via Python API to ray-trace Rendering.png."""
    exe_str = str(
        pymol_cfg.get(
            "pymol_exe_windows",
            "C:/Users/14602/AppData/Local/Schrodinger/PyMOL2/Scripts/pymol.exe",
        )
    )
    pymol_exe = to_host_path(exe_str)
    if not pymol_exe.is_file():
        return {"status": "SKIPPED_PYMOL_NOT_FOUND", "executable": str(pymol_exe)}

    width = int(pymol_cfg.get("ray_width", 2000))
    height = int(pymol_cfg.get("ray_height", 2000))
    timeout = int(pymol_cfg.get("timeout_seconds", 180))

    output_png.parent.mkdir(parents=True, exist_ok=True)
    script_path = output_png.parent / "_pymol_render_job.py"

    rec_win = to_windows_path(amino_acids_pdb)
    poc_win = to_windows_path(pocket_mol2)
    out_win = to_windows_path(output_png)
    lig_win = to_windows_path(ligand_pdb) if (ligand_pdb and ligand_pdb.is_file()) else None

    script_lines = [
        "from pymol import cmd, util",
        "cmd.bg_color('white')",
        "cmd.set('ray_opaque_background', 0)",
        "cmd.set('antialias', 2)",
        "cmd.set('orthoscopic', 1)",
        "cmd.set('depth_cue', 0)",
        f"cmd.load({rec_win!r}, 'receptor')",
        f"cmd.load({poc_win!r}, 'pocket')",
        "cmd.hide('everything', 'all')",
        "cmd.show('cartoon', 'receptor')",
        "cmd.spectrum('count', 'rainbow', 'receptor')",
        "cmd.show('surface', 'pocket')",
        "cmd.color('magenta', 'pocket')",
        "cmd.set('transparency', 0.15, 'pocket')",
    ]
    if lig_win is not None:
        script_lines.extend(
            [
                f"cmd.load({lig_win!r}, 'ligand')",
                "cmd.show('sticks', 'ligand')",
                "util.cbay('ligand')",
            ]
        )
    script_lines.extend(
        [
            "cmd.orient('receptor')",
            "cmd.zoom('receptor', 2)",
            f"cmd.png({out_win!r}, width={width}, height={height}, dpi=300, ray=1)",
            "cmd.quit()",
        ]
    )
    atomic_write_text(script_path, "\n".join(script_lines) + "\n")
    script_win = to_windows_path(script_path)

    t0 = time.monotonic()
    try:
        proc = subprocess.run(
            [str(pymol_exe), "-cq", script_win],
            cwd="/tmp" if is_wsl() else None,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
            check=False,
        )
    finally:
        script_path.unlink(missing_ok=True)

    if proc.returncode != 0 or not output_png.is_file() or output_png.stat().st_size == 0:
        return {
            "status": "FAILED_PYMOL_RENDER",
            "returncode": proc.returncode,
            "stderr": (proc.stderr or proc.stdout or "")[-400:],
        }

    return {
        "status": "RENDERED",
        "elapsed_seconds": round(time.monotonic() - t0, 3),
        "size_bytes": output_png.stat().st_size,
        "sha256": sha256_file(output_png),
    }
