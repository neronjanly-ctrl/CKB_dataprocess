"""M6 Docker MCCS computational payload preparation for receptor, conditional ligand, and pocket."""

from __future__ import annotations

import subprocess
import time
from pathlib import Path
from typing import Any

from common.docker_engine import ensure_docker_ready
from common.io_utils import (
    atomic_copy,
    atomic_write_text,
    project_root,
    sha256_file,
    to_docker_mount_source,
    utc_now,
    write_json,
)
from M5.pymol_renderer import render_structure_png


def _model_properties_text(
    *,
    pdb_id: str,
    uniprot_id: str,
    protein_symbol: str,
    organism_symbol: str,
    binding_cavity: str,
) -> str:
    return (
        f"PdbId={pdb_id}\n"
        f"UniProtId={uniprot_id}\n"
        f"ProteinSymbol={protein_symbol}\n"
        f"OrganismSymbol={organism_symbol}\n"
        f"BindingCavity={binding_cavity}\n"
    )


def _validate_pdbqt(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size == 0:
        return False
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    return any(line.startswith(("ATOM", "HETATM")) for line in lines)


def _validate_pocket_conf(path: Path) -> dict[str, float]:
    req_keys = ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z")
    kv: dict[str, float] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if "=" in line:
            k, v = [p.strip() for p in line.split("=", 1)]
            try:
                kv[k] = float(v)
            except ValueError:
                pass
    missing = [k for k in req_keys if k not in kv]
    if missing:
        raise ValueError(f"Pocket.conf missing keys: {missing}")
    if any(kv[k] <= 0 for k in ("size_x", "size_y", "size_z")):
        raise ValueError(f"Pocket.conf has non-positive box size: {kv}")
    return kv


def prepare_structure_payload(
    *,
    pdb_id: str,
    rank: int,
    uniprot_id: str,
    protein_symbol: str,
    organism_symbol: str,
    binding_cavity: str,
    amino_acids_pdb: Path,
    ligand_pdb: Path | None,
    pocket_mol2: Path,
    struct_out_dir: Path,
    docker_exe: str = "docker",
    image: str = "stcmz/mccs",
    scripts_dir: Path | None = None,
    pymol_cfg: dict[str, Any] | None = None,
    timeout_seconds: int = 600,
) -> dict[str, Any]:
    staging = struct_out_dir / "staging"
    payload = struct_out_dir / "payload"
    logs = struct_out_dir / "logs"
    staging.mkdir(parents=True, exist_ok=True)
    payload.mkdir(parents=True, exist_ok=True)
    logs.mkdir(parents=True, exist_ok=True)

    resolved_scripts = scripts_dir or (project_root() / "M6" / "scripts")
    inc_script = resolved_scripts / "incompleteSideChains.py"
    if not inc_script.is_file():
        raise FileNotFoundError(f"incompleteSideChains.py missing at {inc_script}")

    has_ligand = ligand_pdb is not None and ligand_pdb.is_file()
    for src in (amino_acids_pdb, pocket_mol2, ligand_pdb if has_ligand else None):
        if src is not None:
            atomic_copy(src, staging / src.name)
            atomic_copy(src, payload / src.name)

    atomic_write_text(
        payload / "Properties.txt",
        _model_properties_text(
            pdb_id=pdb_id,
            uniprot_id=uniprot_id,
            protein_symbol=protein_symbol,
            organism_symbol=organism_symbol,
            binding_cavity=binding_cavity,
        ),
    )

    shell_steps = [
        "set -eu",
        # 1. Chimera side-chain repair in writable /tmp/ckb_chimera
        "rm -rf /tmp/ckb_chimera && mkdir -p /tmp/ckb_chimera",
        "cp /work/AminoAcids.pdb /tmp/ckb_chimera/AminoAcids.pdb",
        "cp /scripts/incompleteSideChains.py /tmp/ckb_chimera/incompleteSideChains.py",
        "(cd /tmp/ckb_chimera && chimera --nogui AminoAcids.pdb incompleteSideChains.py && test -s fixed.pdb)",
        "cp /tmp/ckb_chimera/fixed.pdb /work/AminoAcids_fixed.pdb",
        # 2. Open Babel MOL2 conversion
        "obabel /work/AminoAcids.pdb -O /work/AminoAcids.mol2 && test -s /work/AminoAcids.mol2",
        # 3. Vega ZZ + MCCS pdbqtf receptor PDBQT
        "vega /work/AminoAcids_fixed.pdb -o /work/AminoAcids_fixed.raw.pdbqt -f VINA -c Gasteiger -p VINA -l GEN -r APOLAR -w && test -s /work/AminoAcids_fixed.raw.pdbqt",
        "pdbqtf /work/AminoAcids_fixed.raw.pdbqt -o /work/AminoAcids_fixed.pdbqt && test -s /work/AminoAcids_fixed.pdbqt",
        # 4. MCCS pdbm Pocket.conf
        "pdbm -CL -l15 /work/Pocket.mol2 > /work/Pocket.conf && test -s /work/Pocket.conf",
    ]
    if has_ligand:
        shell_steps.extend(
            [
                # 5. Conditional ligand PDBQT + PROPKA pKa
                "vega /work/Ligand.pdb -o /work/Ligand.raw.pdbqt -f VINA -c Gasteiger -p VINA -l GEN -r APOLAR -w -j FLEX && test -s /work/Ligand.raw.pdbqt",
                "pdbqtf /work/Ligand.raw.pdbqt -o /work/Ligand.pdbqt && test -s /work/Ligand.pdbqt",
                '(rm -rf /tmp/ckb_propka && mkdir -p /tmp/ckb_propka && cp /work/Ligand.pdb /tmp/ckb_propka/Ligand.pdb && cd /tmp/ckb_propka && "$(command -v propka31 || command -v propka3)" Ligand.pdb && test -s Ligand.pka && cp Ligand.pka /work/Ligand.pka) || echo "WARN: propka3 non-zero exit on Ligand.pdb" >&2',
            ]
        )

    mount_work = to_docker_mount_source(staging)
    mount_scripts = to_docker_mount_source(resolved_scripts)
    cmd = [
        docker_exe,
        "run",
        "--rm",
        "--mount",
        f"type=bind,source={mount_work},target=/work",
        "--mount",
        f"type=bind,source={mount_scripts},target=/scripts,readonly",
        "--workdir",
        "/work",
        "--entrypoint",
        "/bin/sh",
        image,
        "-c",
        "\n".join(shell_steps),
    ]

    t0 = time.monotonic()
    proc = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout_seconds,
        check=False,
    )
    combined_log = (proc.stdout or "") + "\n" + (proc.stderr or "")
    atomic_write_text(logs / "m6_docker.log", combined_log)

    if proc.returncode != 0 or "skipped failed file" in combined_log:
        return {
            "pdb_id": pdb_id,
            "rank": rank,
            "status": "FAILED_DOCKER_PAYLOAD_TOOLS",
            "returncode": proc.returncode,
        }

    # Collect generated outputs into payload/
    required_generated = [
        "AminoAcids_fixed.pdb",
        "AminoAcids.mol2",
        "AminoAcids_fixed.pdbqt",
        "Pocket.conf",
    ]
    if has_ligand:
        required_generated.append("Ligand.pdbqt")

    for fname in required_generated:
        src_f = staging / fname
        if not src_f.is_file() or src_f.stat().st_size == 0:
            return {
                "pdb_id": pdb_id,
                "rank": rank,
                "status": f"MISSING_OUTPUT:{fname}",
            }
        atomic_copy(src_f, payload / fname)

    if (
        has_ligand
        and (staging / "Ligand.pka").is_file()
        and (staging / "Ligand.pka").stat().st_size > 0
    ):
        atomic_copy(staging / "Ligand.pka", payload / "Ligand.pka")

    # Headless PyMOL Rendering.png generation (uses Schrodinger/Open-Source PyMOL when configured)
    render_res = render_structure_png(
        amino_acids_pdb=payload / "AminoAcids.pdb",
        pocket_mol2=payload / "Pocket.mol2",
        ligand_pdb=(payload / "Ligand.pdb") if has_ligand else None,
        output_png=payload / "Rendering.png",
        pymol_cfg=pymol_cfg or {},
    )

    # Validate key computational artifacts
    if not _validate_pdbqt(payload / "AminoAcids_fixed.pdbqt"):
        return {"pdb_id": pdb_id, "rank": rank, "status": "INVALID_RECEPTOR_PDBQT"}
    if has_ligand and not _validate_pdbqt(payload / "Ligand.pdbqt"):
        return {"pdb_id": pdb_id, "rank": rank, "status": "INVALID_LIGAND_PDBQT"}
    pocket_box = _validate_pocket_conf(payload / "Pocket.conf")

    files_meta = {
        f.name: {"size_bytes": f.stat().st_size, "sha256": sha256_file(f)}
        for f in sorted(payload.iterdir())
        if f.is_file()
    }
    rec = {
        "pdb_id": pdb_id,
        "rank": rank,
        "has_ligand": has_ligand,
        "status": "PAYLOAD_VALIDATED",
        "elapsed_seconds": round(time.monotonic() - t0, 3),
        "payload_dir": str(payload.resolve()),
        "pocket_box": pocket_box,
        "pymol_rendering": render_res,
        "files": files_meta,
    }
    write_json(struct_out_dir / "m6_structure_manifest.json", rec)
    return rec


def run_m6_for_target(
    *,
    target_label: str,
    uniprot_id: str,
    protein_symbol: str,
    organism_symbol: str,
    binding_cavity: str,
    m4_manifest: dict[str, Any],
    m5_manifest: dict[str, Any],
    stage_dir: Path,
    config: dict[str, Any],
) -> dict[str, Any]:
    stage_dir.mkdir(parents=True, exist_ok=True)
    docker_cfg = config.get("docker", {})
    env_state = ensure_docker_ready(
        docker_exe=str(docker_cfg.get("executable", "docker")),
        image=str(docker_cfg.get("mccs_image", "stcmz/mccs")),
        auto_start=bool(docker_cfg.get("auto_start", True)),
    )
    if not env_state["ready"]:
        manifest = {
            "stage": "M6",
            "target_label": target_label,
            "status": "BLOCKED_ENVIRONMENT",
            "environment": env_state,
            "structures": [],
        }
        write_json(stage_dir / "m6_manifest.json", manifest)
        return manifest

    m4_by_pdb = {
        s["pdb_id"]: s for s in m4_manifest.get("structures", []) if s.get("status") == "COMPLETED"
    }
    results: list[dict[str, Any]] = []
    for m5_s in m5_manifest.get("structures", []):
        if m5_s.get("status") != "POCKET_MOL2_VALIDATED":
            continue
        pdb_id = m5_s["pdb_id"]
        m4_s = m4_by_pdb.get(pdb_id)
        if not m4_s:
            continue
        aa_pdb = Path(m4_s["amino_acids_pdb"]["path"])
        lig_pdb = Path(m4_s["ligand_pdb"]["path"]) if m4_s.get("ligand_pdb") else None
        pocket_mol2 = Path(m5_s["pocket_mol2"]["path"])
        res = prepare_structure_payload(
            pdb_id=pdb_id,
            rank=int(m5_s["rank"]),
            uniprot_id=uniprot_id,
            protein_symbol=protein_symbol,
            organism_symbol=organism_symbol,
            binding_cavity=binding_cavity,
            amino_acids_pdb=aa_pdb,
            ligand_pdb=lig_pdb,
            pocket_mol2=pocket_mol2,
            struct_out_dir=stage_dir / "structures" / pdb_id,
            docker_exe=str(docker_cfg.get("executable", "docker")),
            image=str(docker_cfg.get("mccs_image", "stcmz/mccs")),
            pymol_cfg=config.get("pymol", {}),
            timeout_seconds=int(docker_cfg.get("command_timeout_seconds", 900)),
        )
        results.append(res)

    validated = [r for r in results if r.get("status") == "PAYLOAD_VALIDATED"]
    manifest = {
        "stage": "M6",
        "created_at": utc_now(),
        "target_label": target_label,
        "protein_symbol": protein_symbol,
        "organism_symbol": organism_symbol,
        "status": "COMPLETED" if validated else "FAILED",
        "validated_count": len(validated),
        "structures": results,
    }
    write_json(stage_dir / "m6_manifest.json", manifest)
    return manifest
