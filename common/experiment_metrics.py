"""Unified multi-layer funnel metrics for v1 (ExpA) and v2 (ExpA_v2) Holo evaluation (R1).

Guarantees identical strict statistical definitions across v1 and v2:
- Layer 1: `has_ligand_file` (Ligand.pdbqt present and non-empty in workload)
- Layer 2: `m4_strict_accept_holo` (M4 COMPLETED, effective_decision_status == ACCEPT,
  needs_human_review == False, curation_mode != hybrid_deterministic_fallback,
  ligand_status == CONFIRMED, valid Ligand.pdb & AminoAcids.pdb; APO ACCEPT excluded!)
- Layer 3: `m5_m6_complete_holo` (passes Layer 2 + M5 POCKET_MOL2_VALIDATED + M6 PAYLOAD_VALIDATED w/ ligand)
- Layer 4: `m8_assembled_holo` (passes Layer 3 + assembled into gcp_workloads with core receptor/ligand/pocket files)
- Layer 5: `redock_completed` (passes Layer 4 + JDock status == ok)
- Layer 6: `rmsd_computed` (passes Layer 5 + finite Top-1 & Top-5 obrms RMSD)
- Separately tracks `has_ligand_but_needs_review` (NEVER summed into strict ACCEPT!).
- Fixed denominator = 64 targets across all coverage metrics.
"""

from __future__ import annotations

import csv
import math
from collections import Counter
from pathlib import Path
from typing import Any

from common.io_utils import read_json, utc_now


def _is_finite_float(val: Any) -> bool:
    if val is None or val == "":
        return False
    try:
        return math.isfinite(float(val))
    except (TypeError, ValueError):
        return False


def is_strict_accept_holo_record(rec: dict[str, Any]) -> tuple[bool, str]:
    """Unified strict M4 ACCEPT Holo predicate used identically for v1 and v2."""
    if str(rec.get("m4_status") or "") != "COMPLETED":
        return False, f"M4_STATUS_NOT_COMPLETED:{rec.get('m4_status') or 'MISSING'}"
    if str(rec.get("curation_mode") or "") == "hybrid_deterministic_fallback":
        return False, "M4_FALLBACK_NOT_STRICT_ACCEPT"
    eff = str(rec.get("effective_decision_status") or "")
    if eff != "ACCEPT":
        return False, f"M4_EFFECTIVE_STATUS:{eff or 'MISSING'}"
    if bool(rec.get("needs_human_review", False)):
        return False, "M4_NEEDS_HUMAN_REVIEW_TRUE"
    if str(rec.get("ligand_status") or "") != "CONFIRMED" or not str(rec.get("ligand_ccd_id") or "").strip():
        return False, "M4_NO_CONFIRMED_LIGAND_APO"
    return True, "STRICT_ACCEPT_HOLO"


def _layer_summary(
    models: list[dict[str, Any]],
    target_denominator: int,
    dropped_from_prev: list[dict[str, Any]],
) -> dict[str, Any]:
    unique_targets = sorted({str(m["target_label"]) for m in models})
    unique_pdbs = sorted({str(m["pdb_id"]).upper() for m in models if m.get("pdb_id")})
    per_target_counts = Counter(str(m["target_label"]) for m in models)
    dist = Counter()
    for cnt in per_target_counts.values():
        dist[min(cnt, 3) if cnt <= 3 else cnt] += 1
    zero_count = target_denominator - len(unique_targets)
    dist_map = {
        "0": zero_count,
        "1": sum(1 for c in per_target_counts.values() if c == 1),
        "2": sum(1 for c in per_target_counts.values() if c == 2),
        "3": sum(1 for c in per_target_counts.values() if c == 3),
    }
    gt3 = sum(1 for c in per_target_counts.values() if c > 3)
    if gt3:
        dist_map[">3"] = gt3

    drop_reasons = Counter(d["drop_reason"] for d in dropped_from_prev)
    return {
        "model_count": len(models),
        "unique_target_count": len(unique_targets),
        "target_denominator": target_denominator,
        "target_coverage_ratio": f"{len(unique_targets)}/{target_denominator}",
        "target_coverage_pct": round(100.0 * len(unique_targets) / target_denominator, 2) if target_denominator else 0.0,
        "unique_pdb_count": len(unique_pdbs),
        "per_target_distribution": dist_map,
        "dropped_from_prev_count": len(dropped_from_prev),
        "dropped_reasons": dict(sorted(drop_reasons.items())),
        "models": [
            {
                "target_label": m["target_label"],
                "pdb_id": m["pdb_id"],
                "ligand_ccd_id": m.get("ligand_ccd_id", ""),
                "selected_chain_id": m.get("selected_chain_id", ""),
            }
            for m in models
        ],
    }


def evaluate_pipeline_funnel(
    *,
    records: list[dict[str, Any]],
    all_target_labels: list[str],
) -> dict[str, Any]:
    """Compute unified multi-layer funnel metrics over normalized per-(target, pdb) records."""
    denom = len(all_target_labels)

    # Check per-target duplicate PDB invariant (same target cannot count same PDB twice)
    seen_target_pdb: set[tuple[str, str]] = set()
    duplicate_within_target: list[tuple[str, str]] = []
    dedup_records: list[dict[str, Any]] = []
    for rec in records:
        key = (str(rec["target_label"]), str(rec.get("pdb_id") or "").upper())
        if key in seen_target_pdb:
            duplicate_within_target.append(key)
            continue
        seen_target_pdb.add(key)
        dedup_records.append(rec)

    # Layer 1: has_ligand_file
    l1_has_lig = [r for r in dedup_records if bool(r.get("has_ligand_pdbqt"))]

    # Separate tracking: has_ligand_file but NEEDS_REVIEW (never merged into strict ACCEPT)
    has_lig_needs_review = [
        r
        for r in l1_has_lig
        if str(r.get("effective_decision_status") or "") == "NEEDS_REVIEW"
        or bool(r.get("needs_human_review", False))
    ]
    has_lig_other_non_accept = [
        r
        for r in l1_has_lig
        if not is_strict_accept_holo_record(r)[0] and r not in has_lig_needs_review
    ]

    # Layer 2: m4_strict_accept_holo (evaluated across ALL records, not only those with Ligand.pdbqt)
    l2_accept_holo: list[dict[str, Any]] = []
    l1_to_l2_dropped: list[dict[str, Any]] = []
    for r in dedup_records:
        ok, reason = is_strict_accept_holo_record(r)
        if ok:
            l2_accept_holo.append(r)
        elif bool(r.get("has_ligand_pdbqt")):
            l1_to_l2_dropped.append(
                {"target_label": r["target_label"], "pdb_id": r["pdb_id"], "drop_reason": reason}
            )

    # Layer 3: m5_m6_complete_holo
    l3_m5m6: list[dict[str, Any]] = []
    l2_to_l3_dropped: list[dict[str, Any]] = []
    for r in l2_accept_holo:
        if bool(r.get("m5_validated")) and bool(r.get("m6_validated")):
            l3_m5m6.append(r)
        else:
            reason = "M5_NOT_VALIDATED" if not r.get("m5_validated") else "M6_NOT_VALIDATED"
            l2_to_l3_dropped.append({"target_label": r["target_label"], "pdb_id": r["pdb_id"], "drop_reason": reason})

    # Layer 4: m8_assembled_holo
    l4_m8: list[dict[str, Any]] = []
    l3_to_l4_dropped: list[dict[str, Any]] = []
    for r in l3_m5m6:
        if bool(r.get("m8_assembled")) and bool(r.get("has_ligand_pdbqt")):
            l4_m8.append(r)
        else:
            reason = "M8_NOT_ASSEMBLED" if not r.get("m8_assembled") else "M8_MISSING_LIGAND_PDBQT"
            l3_to_l4_dropped.append({"target_label": r["target_label"], "pdb_id": r["pdb_id"], "drop_reason": reason})

    # Layer 5: redock_completed
    l5_redock: list[dict[str, Any]] = []
    l4_to_l5_dropped: list[dict[str, Any]] = []
    for r in l4_m8:
        if str(r.get("redock_status") or "").lower() == "ok":
            l5_redock.append(r)
        else:
            st = str(r.get("redock_status") or "NOT_RUN")
            l4_to_l5_dropped.append({"target_label": r["target_label"], "pdb_id": r["pdb_id"], "drop_reason": f"REDOCK_STATUS:{st}"})

    # Layer 6: rmsd_computed
    l6_rmsd: list[dict[str, Any]] = []
    l5_to_l6_dropped: list[dict[str, Any]] = []
    for r in l5_redock:
        if _is_finite_float(r.get("top1_rmsd_a")) and _is_finite_float(r.get("min_rmsd_top5_a")):
            l6_rmsd.append(r)
        else:
            l5_to_l6_dropped.append({"target_label": r["target_label"], "pdb_id": r["pdb_id"], "drop_reason": "RMSD_MISSING_OR_NAN"})

    # Fixed 64-target status table
    by_target: dict[str, list[dict[str, Any]]] = {t: [] for t in all_target_labels}
    for r in dedup_records:
        by_target.setdefault(str(r["target_label"]), []).append(r)

    target_status_rows: list[dict[str, Any]] = []
    for t in all_target_labels:
        t_recs = by_target.get(t, [])
        t_l1 = [r for r in t_recs if bool(r.get("has_ligand_pdbqt"))]
        t_l2 = [r for r in t_recs if is_strict_accept_holo_record(r)[0]]
        t_nr = [
            r
            for r in t_l1
            if str(r.get("effective_decision_status") or "") == "NEEDS_REVIEW"
            or bool(r.get("needs_human_review", False))
        ]
        t_l4 = [r for r in t_l2 if bool(r.get("m5_validated")) and bool(r.get("m6_validated")) and bool(r.get("m8_assembled")) and bool(r.get("has_ligand_pdbqt"))]
        t_l6 = [r for r in t_l4 if str(r.get("redock_status") or "").lower() == "ok" and _is_finite_float(r.get("top1_rmsd_a"))]
        target_status_rows.append(
            {
                "target_label": t,
                "total_models": len(t_recs),
                "has_ligand_file_count": len(t_l1),
                "has_ligand_needs_review_count": len(t_nr),
                "m4_strict_accept_holo_count": len(t_l2),
                "m8_assembled_strict_holo_count": len(t_l4),
                "rmsd_computed_strict_holo_count": len(t_l6),
                "strict_accept_holo_pdbs": ";".join(str(r["pdb_id"]) for r in t_l2),
                "needs_review_ligand_pdbs": ";".join(str(r["pdb_id"]) for r in t_nr),
            }
        )

    return {
        "evaluated_at": utc_now(),
        "target_denominator": denom,
        "total_models_inspected": len(dedup_records),
        "duplicate_within_target_count": len(duplicate_within_target),
        "duplicate_within_target": duplicate_within_target,
        "has_ligand_but_needs_review": {
            "model_count": len(has_lig_needs_review),
            "unique_target_count": len({r["target_label"] for r in has_lig_needs_review}),
            "models": [
                {
                    "target_label": r["target_label"],
                    "pdb_id": r["pdb_id"],
                    "ligand_ccd_id": r.get("ligand_ccd_id", ""),
                    "curation_mode": r.get("curation_mode", ""),
                    "effective_decision_status": r.get("effective_decision_status", ""),
                    "needs_human_review": bool(r.get("needs_human_review", False)),
                }
                for r in has_lig_needs_review
            ],
        },
        "has_ligand_other_non_accept_count": len(has_lig_other_non_accept),
        "layers": {
            "has_ligand_file": _layer_summary(l1_has_lig, denom, []),
            "m4_strict_accept_holo": _layer_summary(l2_accept_holo, denom, l1_to_l2_dropped),
            "m5_m6_complete_holo": _layer_summary(l3_m5m6, denom, l2_to_l3_dropped),
            "m8_assembled_holo": _layer_summary(l4_m8, denom, l3_to_l4_dropped),
            "redock_completed": _layer_summary(l5_redock, denom, l4_to_l5_dropped),
            "rmsd_computed": _layer_summary(l6_rmsd, denom, l5_to_l6_dropped),
        },
        "target_status_rows": target_status_rows,
    }


def collect_workspace_records_for_funnel(
    *,
    targets: list[dict[str, Any]],
    workspace_root: Path,
    workloads_dir: Path,
    redocking_csv: Path | None = None,
) -> list[dict[str, Any]]:
    """Reconstruct normalized per-(target, pdb) records directly from M4/M5/M6/M8 + redocking files."""
    redock_by_key: dict[tuple[str, str], dict[str, Any]] = {}
    if redocking_csv is not None and redocking_csv.is_file():
        with redocking_csv.open("r", encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh):
                prot = str(row.get("protein_id") or "").removesuffix("_HUMAN").upper()
                mdir = str(row.get("model_id") or "")
                redock_by_key[(prot, mdir)] = row

    m8_manifest_path = workloads_dir / "workload_manifest.json"
    m8_by_target_pdb: dict[tuple[str, str], dict[str, Any]] = {}
    if m8_manifest_path.is_file():
        m8_man = read_json(m8_manifest_path)
        for t in m8_man.get("targets") or []:
            tlbl = str(t.get("input_label") or "").upper()
            for m in t.get("models") or []:
                pid = str(m.get("pdb_id") or "").upper()
                m8_by_target_pdb[(tlbl, pid)] = m

    records: list[dict[str, Any]] = []
    for t in targets:
        lbl = str(t["target_label"])
        lbl_u = lbl.upper()
        uid = str(t.get("uniprot_id") or "")

        m4_man_p = workspace_root / "M4" / lbl / "m4_manifest.json"
        m5_man_p = workspace_root / "M5" / lbl / "m5_manifest.json"
        m6_man_p = workspace_root / "M6" / lbl / "m6_manifest.json"
        m4_man = read_json(m4_man_p) if m4_man_p.is_file() else {}
        m5_man = read_json(m5_man_p) if m5_man_p.is_file() else {}
        m6_man = read_json(m6_man_p) if m6_man_p.is_file() else {}

        m5_by_pdb = {str(s.get("pdb_id") or "").upper(): s for s in (m5_man.get("structures") or [])}
        m6_by_pdb = {str(s.get("pdb_id") or "").upper(): s for s in (m6_man.get("structures") or [])}

        for m4_s in m4_man.get("structures") or []:
            pid = str(m4_s.get("pdb_id") or "").upper()
            sd_path = workspace_root / "M4" / lbl / "structures" / pid / "decisions" / "structure_decision.json"
            sd = read_json(sd_path) if sd_path.is_file() else m4_s
            dec_path = workspace_root / "M4" / lbl / "structures" / pid / "decisions" / "m4_decision.json"
            m4_dec = read_json(dec_path) if dec_path.is_file() else {}

            lig_meta = sd.get("ligand_pdb") if isinstance(sd.get("ligand_pdb"), dict) else None
            lig_ccd = str((lig_meta or {}).get("component_id") or "").upper()
            lig_inst = ""
            if isinstance(m4_dec.get("ligand_component_file"), dict):
                lig_inst = str(m4_dec["ligand_component_file"].get("filename") or "")
            elif lig_meta:
                lm_path = workspace_root / "M4" / lbl / "structures" / pid / "output" / "ligand_metadata.json"
                if lm_path.is_file():
                    lm = read_json(lm_path)
                    lig_inst = str(lm.get("filename") or "")

            m5_s = m5_by_pdb.get(pid) or {}
            m6_s = m6_by_pdb.get(pid) or {}
            m8_m = m8_by_target_pdb.get((lbl_u, pid))

            m8_model_dir = (workloads_dir / m8_m["model_dir"]) if m8_m and m8_m.get("model_dir") else None
            has_lig_pdbqt = bool(
                m8_model_dir is not None
                and (m8_model_dir / "Ligand.pdbqt").is_file()
                and (m8_model_dir / "Ligand.pdbqt").stat().st_size > 0
            )
            m8_core_ok = bool(
                m8_model_dir is not None
                and ((m8_model_dir / "AminoAcids_fixed.pdbqt").is_file() or (m8_model_dir / "AminoAcids.pdbqt").is_file())
                and (m8_model_dir / "Pocket.conf").is_file()
            )

            model_id = m8_model_dir.name if m8_model_dir is not None else ""
            rd = redock_by_key.get((lbl_u, model_id)) or {}

            strict_ok, strict_reason = is_strict_accept_holo_record(
                {
                    "m4_status": sd.get("status"),
                    "curation_mode": sd.get("curation_mode"),
                    "effective_decision_status": sd.get("effective_decision_status"),
                    "needs_human_review": sd.get("needs_human_review"),
                    "ligand_status": sd.get("ligand_status"),
                    "ligand_ccd_id": lig_ccd,
                }
            )
            records.append(
                {
                    "target_label": lbl,
                    "uniprot_id": uid,
                    "pdb_id": pid,
                    "model_dir": m8_m["model_dir"] if m8_m else "",
                    "selected_chain_id": str(sd.get("selected_chain_id") or ""),
                    "ligand_ccd_id": lig_ccd,
                    "ligand_instance_file": lig_inst,
                    "m4_status": str(sd.get("status") or ""),
                    "curation_mode": str(sd.get("curation_mode") or ""),
                    "decision_source": str(sd.get("decision_source") or ""),
                    "effective_decision_status": str(sd.get("effective_decision_status") or ""),
                    "ligand_status": str(sd.get("ligand_status") or ""),
                    "needs_human_review": bool(sd.get("needs_human_review", False)),
                    "site_evidence_tier": str(sd.get("site_evidence_tier") or ""),
                    "structure_state": str(sd.get("structure_state") or ""),
                    "strict_accept_holo": strict_ok,
                    "strict_accept_reason": strict_reason,
                    "m5_status": str(m5_s.get("status") or ""),
                    "m5_validated": m5_s.get("status") == "POCKET_MOL2_VALIDATED",
                    "m6_status": str(m6_s.get("status") or ""),
                    "m6_validated": m6_s.get("status") == "PAYLOAD_VALIDATED" and bool(m6_s.get("has_ligand")),
                    "m8_assembled": m8_core_ok,
                    "has_ligand_pdbqt": has_lig_pdbqt,
                    "redock_status": str(rd.get("status") or ""),
                    "top1_rmsd_a": rd.get("top1_rmsd_a"),
                    "min_rmsd_top5_a": rd.get("min_rmsd_top5_a"),
                    "evidence_path": str(sd_path),
                }
            )
    return records
