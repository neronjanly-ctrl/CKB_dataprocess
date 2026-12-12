"""M8 complete gcp_workloads assembly and TargetIntegrity / StructureIntegrity validation."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import shutil
from collections import Counter
from pathlib import Path
from typing import Any

from common.io_utils import (
    atomic_copy,
    atomic_write_text,
    ensure_external_path,
    ensure_v2_writable_path,
    read_json,
    sha256_file,
    utc_now,
    write_json,
)
from M7.wf_runner import parse_properties_file, run_wf4_global

PROTEINS_CSV_HEADERS = [
    "GeneSymbol",
    "ProteinSymbol",
    "OrganismSymbol",
    "ProteinName",
    "Organism",
    "Synonyms",
    "LocusType",
    "ChromosomalLocation",
    "GeneFamily",
    "HgncId",
    "UniProtId",
    "EnsemblId",
    "GenBankId",
    "NcbiId",
    "ChemblId",
]


def evaluate_structure_integrity(model_dir: Path) -> dict[str, Any]:
    """Mirror DockingDataModels.StructureIntegrity exact checks."""
    has_aa_pdb = (model_dir / "AminoAcids.pdb").is_file()
    has_aa_mol2 = (model_dir / "AminoAcids.mol2").is_file()
    has_aa_pdbqt = (model_dir / "AminoAcids_fixed.pdbqt").is_file() or (
        model_dir / "AminoAcids.pdbqt"
    ).is_file()
    has_fixed_pdb = (model_dir / "AminoAcids_fixed.pdb").is_file()
    has_lig_pdb = (model_dir / "Ligand.pdb").is_file()
    has_lig_pdbqt = (model_dir / "Ligand.pdbqt").is_file()
    has_lig_pka = (model_dir / "Ligand.pka").is_file()
    has_pocket_mol2 = (model_dir / "Pocket.mol2").is_file()
    has_pocket_conf = (model_dir / "Pocket.conf").is_file()
    has_rendering_png = (model_dir / "Rendering.png").is_file()
    has_props = (model_dir / "Properties.txt").is_file()

    ready_for_computation = has_aa_pdbqt and has_pocket_conf
    ready_for_visualization = has_aa_mol2 and has_pocket_mol2 and has_rendering_png

    curation_meta_path = model_dir / "curation_metadata.json"
    curation_meta: dict[str, Any] = {}
    if curation_meta_path.is_file():
        try:
            curation_meta = read_json(curation_meta_path)
        except Exception:
            curation_meta = {}

    return {
        "model_name": model_dir.name,
        "HasStructurePdb": has_aa_pdb,
        "HasStructureMol2": has_aa_mol2,
        "HasStructurePdbqt": has_aa_pdbqt,
        "HasFixedStructurePdb": has_fixed_pdb,
        "HasLigandPdb": has_lig_pdb,
        "HasLigandPdbqt": has_lig_pdbqt,
        "HasLigandPka": has_lig_pka,
        "HasPocketMol2": has_pocket_mol2,
        "HasPocketConf": has_pocket_conf,
        "HasRenderingPng": has_rendering_png,
        "HasPropertiesTxt": has_props,
        "IsReadyForComputation": ready_for_computation,
        "IsReadyForVisualization": ready_for_visualization,
        "effective_decision_status": curation_meta.get("effective_decision_status"),
        "site_evidence_tier": curation_meta.get("site_evidence_tier"),
        "scientific_warnings": curation_meta.get("scientific_warnings") or [],
        "needs_human_review": bool(curation_meta.get("needs_human_review", False)),
        "decision_source": curation_meta.get("decision_source"),
        "pending_non_blocking_gates": (
            [] if has_rendering_png else ["PYMOL_RENDERING_PNG_NOT_INSTALLED"]
        ),
    }


def evaluate_workload_integrity(workloads_dir: Path) -> dict[str, Any]:
    """Mirror DockingDataModels.TargetIntegrity across all assembled targets."""
    targets_report: list[dict[str, Any]] = []
    for t_dir in sorted(p for p in workloads_dir.iterdir() if p.is_dir()):
        t_name = t_dir.name
        props_path = t_dir / "Properties.txt"
        if not props_path.is_file():
            continue
        props = parse_properties_file(props_path)

        chem_integrity = {
            "HasChemblBioactivityTxt": (t_dir / f"{t_name}_Bioactivities.txt").is_file(),
            "HasChemblBioactivityCsv": (t_dir / f"{t_name}_Bioactivities.csv").is_file(),
            "HasProvisionedCompoundsCsv": (t_dir / f"{t_name}_ProvisionedCompounds.csv").is_file(),
            "HasFp2FingerprintDb": (t_dir / f"{t_name}_ChemblCompounds.fp2").is_file(),
        }
        chem_integrity["IsReadyForHunting"] = chem_integrity["HasFp2FingerprintDb"]

        cavities_report: list[dict[str, Any]] = []
        for cav_dir in sorted(p for p in t_dir.iterdir() if p.is_dir()):
            models = [
                evaluate_structure_integrity(m_dir)
                for m_dir in sorted(p for p in cav_dir.iterdir() if p.is_dir())
            ]
            cavities_report.append(
                {
                    "BindingSite": cav_dir.name,
                    "model_count": len(models),
                    "IsReadyForDocking": len(models) > 0
                    and all(m["IsReadyForComputation"] for m in models),
                    "IsReadyForVisualization": len(models) > 0
                    and all(m["IsReadyForVisualization"] for m in models),
                    "Structures": models,
                }
            )

        ready_docking = len(cavities_report) > 0 and all(
            c["IsReadyForDocking"] for c in cavities_report
        )
        ready_vis = len(cavities_report) > 0 and all(
            c["IsReadyForVisualization"] for c in cavities_report
        )
        has_models_needing_review = any(
            bool(m.get("needs_human_review"))
            for c in cavities_report
            for m in c.get("Structures", [])
        )
        targets_report.append(
            {
                "target_folder": t_name,
                "ProteinSymbol": props.get("ProteinSymbol"),
                "OrganismSymbol": props.get("OrganismSymbol"),
                "UniProtId": props.get("UniProtId"),
                "ChemblId": props.get("ChemblId"),
                "IsReadyForDocking": ready_docking,
                "IsReadyForVisualization": ready_vis,
                "IsReadyForHunting": chem_integrity["IsReadyForHunting"],
                "has_models_needing_review": has_models_needing_review,
                "ChemblCompounds": chem_integrity,
                "Cavities": cavities_report,
            }
        )

    has_proteins_csv = (workloads_dir / "Proteins.csv").is_file()
    has_fpdb_data = (workloads_dir / "CompoundFPDB_fp2.data").is_file()
    has_fpdb_idx = (workloads_dir / "CompoundFPDB_fp2.idx").is_file()

    return {
        "evaluated_at": utc_now(),
        "workloads_dir": str(workloads_dir.resolve()),
        "has_proteins_csv": has_proteins_csv,
        "has_global_fpdb_data": has_fpdb_data,
        "has_global_fpdb_idx": has_fpdb_idx,
        "target_count": len(targets_report),
        "all_targets_ready_for_docking": bool(targets_report)
        and all(t["IsReadyForDocking"] for t in targets_report),
        "all_targets_ready_for_visualization": bool(targets_report)
        and all(t["IsReadyForVisualization"] for t in targets_report),
        "targets": targets_report,
    }


def assemble_gcp_workloads(
    *,
    target_results: list[dict[str, Any]],
    output_workloads_dir: Path,
    config: dict[str, Any],
    binding_cavity: str = "orthosteric",
    runtime_root: Path | None = None,
    incremental_merge: bool = False,
    holo_only_mode: bool = False,
    require_empty_output: bool = False,
) -> dict[str, Any]:
    """Assemble M6 structure payloads + M7 chemical data into canonical gcp_workloads layout.

    When `holo_only_mode=True` (CKB_process_v2):
    - Enforces clean v2 writable path and (when `require_empty_output=True`) an empty output directory.
    - Accepts strictly 0-3 M4 ACCEPT Holo models per target with validated receptor/ligand artifacts.
    - Explicitly reports zero-Holo targets and reasons without Apo backfill.
    """
    if holo_only_mode:
        output_workloads_dir = ensure_v2_writable_path(output_workloads_dir, "output_workloads_dir")
        if require_empty_output and output_workloads_dir.exists() and any(output_workloads_dir.iterdir()):
            raise ValueError(
                f"M8 v2 requires a clean empty output directory, but {output_workloads_dir} is non-empty."
            )
    else:
        output_workloads_dir = ensure_external_path(output_workloads_dir, "output_workloads_dir")
    existing_protein_rows: dict[tuple[str, str], list[str]] = {}
    if incremental_merge and output_workloads_dir.is_dir():
        existing_csv = output_workloads_dir / "Proteins.csv"
        if existing_csv.is_file():
            with existing_csv.open("r", encoding="utf-8", errors="replace", newline="") as fh:
                reader = csv.DictReader(fh)
                for row_dict in reader:
                    key = (
                        str(row_dict.get("ProteinSymbol") or "").strip(),
                        str(row_dict.get("OrganismSymbol") or "").strip(),
                    )
                    if key[0]:
                        existing_protein_rows[key] = [
                            str(row_dict.get(col) or "") for col in PROTEINS_CSV_HEADERS
                        ]
    elif output_workloads_dir.exists() and not require_empty_output:
        shutil.rmtree(output_workloads_dir)
    output_workloads_dir.mkdir(parents=True, exist_ok=True)

    m8_config_signature = hashlib.sha256(
        json.dumps(
            {
                "holo_only_mode": holo_only_mode,
                "binding_cavity": binding_cavity,
                "m3_v2": config.get("m3_v2"),
                "m4_llm": config.get("m4_llm"),
                "sybyl": config.get("sybyl"),
                "docker": config.get("docker"),
            },
            sort_keys=True,
            ensure_ascii=False,
        ).encode("utf-8")
    ).hexdigest()

    protein_rows: list[list[str]] = []
    updated_row_keys: set[tuple[str, str]] = set()
    any_provisioned = False
    assembled_targets: list[dict[str, Any]] = []

    for item in target_results:
        m4_man = item.get("m4_manifest") or {}
        m4_by_pdb = {
            str(s.get("pdb_id") or "").upper(): s for s in (m4_man.get("structures") or [])
        }
        m6_man = item["m6_manifest"]
        m7_man = item["m7_manifest"]

        props = m7_man.get("properties", {})
        protein_sym = props.get("ProteinSymbol") or item["target_label"]
        org_sym = props.get("OrganismSymbol") or "HUMAN"
        folder_name = f"{protein_sym}_{org_sym}"

        target_out = output_workloads_dir / folder_name
        if incremental_merge and target_out.exists():
            shutil.rmtree(target_out)
        target_out.mkdir(parents=True, exist_ok=True)

        # 1. Copy M7 target-level files (Properties.txt + Bioactivities/Provisioned/FP2 if present)
        m7_tdir = Path(m7_man["target_dir"]) if m7_man.get("target_dir") else None
        if m7_tdir and m7_tdir.is_dir():
            for f in sorted(m7_tdir.iterdir()):
                if f.is_file():
                    atomic_copy(f, target_out / f.name)
            if (target_out / f"{folder_name}_ProvisionedCompounds.csv").is_file():
                any_provisioned = True
        else:
            # Fallback minimal Properties.txt if WF0 failed
            atomic_write_text(
                target_out / "Properties.txt",
                f"ProteinSymbol={protein_sym}\nOrganismSymbol={org_sym}\nUniProtId={item.get('uniprot_id', '')}\n",
            )

        if props:
            row_vals = [props.get(col, "") for col in PROTEINS_CSV_HEADERS]
            row_key = (str(props.get("ProteinSymbol") or "").strip(), str(props.get("OrganismSymbol") or "").strip())
            updated_row_keys.add(row_key)
            protein_rows.append(row_vals)

        # 2. Assemble orthosteric/model_1..N in accepted/M3 rank order
        valid_models = [
            s for s in m6_man.get("structures", []) if s.get("status") == "PAYLOAD_VALIDATED"
        ]
        valid_models.sort(key=lambda s: int(s["rank"]))

        if holo_only_mode and len(valid_models) > 3:
            raise ValueError(
                f"Target {item['target_label']} has {len(valid_models)} models (>3 max Holo cap)."
            )

        cav_dir = target_out / binding_cavity
        if valid_models or not holo_only_mode:
            cav_dir.mkdir(parents=True, exist_ok=True)

        model_records: list[dict[str, Any]] = []
        for idx, m6_s in enumerate(valid_models, start=1):
            m4_s = m4_by_pdb.get(str(m6_s["pdb_id"]).upper()) or {}
            src_payload = Path(m6_s["payload_dir"])
            if holo_only_mode:
                if not m6_s.get("has_ligand"):
                    raise ValueError(
                        f"M8 holo_only_mode forbids Apo/non-ligand model: {item['target_label']}/{m6_s['pdb_id']}"
                    )
                if m4_s.get("effective_decision_status") != "ACCEPT":
                    raise ValueError(
                        f"M8 holo_only_mode requires M4 ACCEPT, got {m4_s.get('effective_decision_status')} "
                        f"for {item['target_label']}/{m6_s['pdb_id']}"
                    )
                for req_f in ("AminoAcids_fixed.pdbqt", "Ligand.pdbqt", "Ligand.pdb", "Pocket.conf"):
                    rp = src_payload / req_f
                    if not rp.is_file() or rp.stat().st_size == 0:
                        raise ValueError(
                            f"M8 holo_only_mode missing required artifact {req_f} for {item['target_label']}/{m6_s['pdb_id']}"
                        )

            model_dir = cav_dir / f"model_{idx}"
            model_dir.mkdir(parents=True, exist_ok=True)
            copied_file_hashes: dict[str, str] = {}
            for f in sorted(src_payload.iterdir()):
                if f.is_file():
                    dst_f = model_dir / f.name
                    atomic_copy(f, dst_f)
                    copied_file_hashes[f.name] = sha256_file(dst_f)
            # Ensure model Properties.txt uses exact ProteinSymbol & OrganismSymbol from WF0
            atomic_write_text(
                model_dir / "Properties.txt",
                (
                    f"PdbId={m6_s['pdb_id']}\n"
                    f"UniProtId={props.get('UniProtId') or item.get('uniprot_id', '')}\n"
                    f"ProteinSymbol={protein_sym}\n"
                    f"OrganismSymbol={org_sym}\n"
                    f"BindingCavity={binding_cavity}\n"
                ),
            )
            copied_file_hashes["Properties.txt"] = sha256_file(model_dir / "Properties.txt")
            lig_meta = m4_s.get("ligand_pdb") or {}
            curation_meta = {
                "pdb_id": m6_s["pdb_id"],
                "decision_source": m4_s.get("decision_source"),
                "curation_mode": m4_s.get("curation_mode"),
                "effective_decision_status": m4_s.get("effective_decision_status"),
                "site_evidence_tier": m4_s.get("site_evidence_tier"),
                "structure_state": m4_s.get("structure_state"),
                "scientific_warnings": m4_s.get("scientific_warnings") or [],
                "needs_human_review": bool(m4_s.get("needs_human_review", False)),
                "selected_chain_id": m4_s.get("selected_chain_id"),
                "selected_chain_ids": m4_s.get("selected_chain_ids"),
                "ligand_ccd_id": lig_meta.get("component_id") if isinstance(lig_meta, dict) else None,
                "accepted_holo_index": m4_s.get("accepted_holo_index", idx),
                "m3_holo_rank": m4_s.get("m3_holo_rank"),
            }
            if any(
                curation_meta[k] is not None
                for k in ("effective_decision_status", "site_evidence_tier", "decision_source")
            ):
                write_json(model_dir / "curation_metadata.json", curation_meta)

            model_records.append(
                {
                    "model_index": idx,
                    "model_dir": f"{folder_name}/{binding_cavity}/model_{idx}",
                    "pdb_id": m6_s["pdb_id"],
                    "m3_rank": m6_s["rank"],
                    "m3_holo_rank": m4_s.get("m3_holo_rank"),
                    "has_ligand": m6_s["has_ligand"],
                    "ligand_ccd_id": curation_meta["ligand_ccd_id"],
                    "decision_source": curation_meta["decision_source"],
                    "effective_decision_status": curation_meta["effective_decision_status"],
                    "site_evidence_tier": curation_meta["site_evidence_tier"],
                    "scientific_warnings": curation_meta["scientific_warnings"],
                    "needs_human_review": curation_meta["needs_human_review"],
                    "file_count": len(copied_file_hashes),
                    "file_sha256": copied_file_hashes,
                }
            )

        zero_reason = (
            ""
            if model_records
            else (
                m4_man.get("zero_holo_reason")
                or ("M5_OR_M6_FAILED_FOR_ACCEPTED_HOLOS" if m4_man.get("accepted_holo_count", 0) > 0 else "NO_ACCEPTED_HOLO_MODELS")
            )
        )
        assembled_targets.append(
            {
                "input_label": item["target_label"],
                "uniprot_id": item.get("uniprot_id"),
                "workload_folder": folder_name,
                "m7_status": m7_man.get("status"),
                "m7_no_data_reason": m7_man.get("no_data_reason"),
                "m7_counts": m7_man.get("counts"),
                "holo_model_count": len(model_records),
                "readiness_status": "READY_HOLO" if model_records else "NO_HOLO_MODEL_AVAILABLE",
                "zero_holo_reason": zero_reason,
                "has_models_needing_review": any(m["needs_human_review"] for m in model_records),
                "models": model_records,
            }
        )

    # 3. Write root Proteins.csv matching FetchProteinData.Program format
    merged_rows: list[list[str]] = []
    if incremental_merge and existing_protein_rows:
        for key, old_row in existing_protein_rows.items():
            if key not in updated_row_keys:
                merged_rows.append(old_row)
    merged_rows.extend(protein_rows)
    if incremental_merge and not any_provisioned:
        any_provisioned = any(output_workloads_dir.glob("*/*_ProvisionedCompounds.csv"))

    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(PROTEINS_CSV_HEADERS)
    for row in merged_rows:
        writer.writerow(row)
    atomic_write_text(output_workloads_dir / "Proteins.csv", buf.getvalue())

    # 4. Build unified global CompoundFPDB_fp2.{data,idx} and refresh target .fp2 files
    global_fpdb_res: dict[str, Any] = {"status": "SKIPPED_NO_PROVISIONED_COMPOUNDS"}
    if any_provisioned:
        global_fpdb_res = run_wf4_global(
            workloads_dir=output_workloads_dir,
            config=config,
            runtime_root=runtime_root,
        )

    # 5. Evaluate TargetIntegrity & StructureIntegrity
    integrity = evaluate_workload_integrity(output_workloads_dir)
    write_json(output_workloads_dir / "integrity_report.json", integrity)

    global_files = {
        f.name: {"size_bytes": f.stat().st_size, "sha256": sha256_file(f)}
        for f in sorted(output_workloads_dir.iterdir())
        if f.is_file()
    }
    holo_dist = Counter(t["holo_model_count"] for t in assembled_targets)
    zero_holo_targets = [
        {
            "input_label": t["input_label"],
            "uniprot_id": t["uniprot_id"],
            "workload_folder": t["workload_folder"],
            "zero_holo_reason": t["zero_holo_reason"],
        }
        for t in assembled_targets
        if t["holo_model_count"] == 0
    ]
    total_holo_models = sum(t["holo_model_count"] for t in assembled_targets)
    manifest = {
        "stage": "M8_GCP_WORKLOADS",
        "holo_only_mode": holo_only_mode,
        "m8_config_signature": m8_config_signature,
        "assembled_at": utc_now(),
        "workloads_dir": str(output_workloads_dir.resolve()),
        "target_count": len(assembled_targets),
        "targets_with_holo_count": len(assembled_targets) - len(zero_holo_targets),
        "zero_holo_target_count": len(zero_holo_targets),
        "zero_holo_targets": zero_holo_targets,
        "total_holo_models": total_holo_models,
        "per_target_holo_distribution": {str(k): holo_dist.get(k, 0) for k in (0, 1, 2, 3)},
        "all_targets_ready_for_docking": integrity["all_targets_ready_for_docking"],
        "global_fpdb_build": global_fpdb_res,
        "root_files": global_files,
        "targets": assembled_targets,
    }
    write_json(output_workloads_dir / "workload_manifest.json", manifest)
    return {"manifest": manifest, "integrity": integrity}
