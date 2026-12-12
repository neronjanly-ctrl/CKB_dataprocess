"""M4 v2 sequential Holo-only selector with strict ACCEPT gate, M2/M4 backfill, and verified v1 reuse.

Rules enforced (CKB_process_v2 Execution Spec Sections 5 & 7):
- Iterates strictly through M3's ranked `candidate_holo_queue` (never Apo entries).
- On M2 failure: retries up to configured `m2_retries`, logs explicit `M2_FAILED` (never mislabeled as M4 REJECT),
  and proceeds to the next candidate Holo in queue.
- On M4 result: ONLY accepts into Holo library when `effective_decision_status == "ACCEPT"` AND confirmed
  pharmacological ligand instance + target receptor chain + validated PDB outputs & evidence exist.
- On M4 `REJECT`, `NEEDS_REVIEW`, missing/unconfirmed ligand (Apo), invalid output, or execution error:
  logs explicit status/reason and automatically backfills from the next candidate Holo in queue.
- Stops immediately once `max_accepted_holo_per_target` (default 3) ACCEPT Holos are collected, or when
  candidates are exhausted (actual count may be 0, 1, 2, or 3; ZERO Apo backfill).
"""

from __future__ import annotations

import shutil
import time
import urllib.error
from collections.abc import Callable
from pathlib import Path
from typing import Any

from common.io_utils import (
    atomic_copy,
    read_json,
    sha256_file,
    utc_now,
    write_json,
)
from M2.mccs_downloader import download_and_split_target

from M4.curator import curate_structure


def _pdb_has_atoms(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size == 0:
        return False
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            return True
    return False


def is_valid_accepted_holo_decision(
    m4_res: dict[str, Any],
    *,
    expected_uniprot_id: str | None = None,
) -> tuple[bool, str]:
    """Strict M4 Holo acceptance gate (Section 5.2)."""
    status = str(m4_res.get("status") or "")
    if status != "COMPLETED":
        return False, f"M4_NOT_COMPLETED:{status or 'UNKNOWN'}"

    eff = str(m4_res.get("effective_decision_status") or "")
    if eff == "REJECT":
        return False, "M4_REJECT"
    if eff == "NEEDS_REVIEW" or bool(m4_res.get("needs_human_review", False)):
        return False, "M4_NEEDS_REVIEW"
    if eff != "ACCEPT":
        return False, f"M4_UNEXPECTED_EFFECTIVE_STATUS:{eff or 'MISSING'}"

    if m4_res.get("curation_mode") == "hybrid_deterministic_fallback":
        return False, "M4_DETERMINISTIC_FALLBACK_NOT_ACCEPTED"

    if str(m4_res.get("ligand_status") or "") != "CONFIRMED":
        return False, "M4_NO_CONFIRMED_LIGAND_APO"

    lig_meta = m4_res.get("ligand_pdb")
    if not isinstance(lig_meta, dict) or not lig_meta.get("path") or not lig_meta.get("component_id"):
        return False, "M4_NO_CONFIRMED_LIGAND_APO"

    aa_meta = m4_res.get("amino_acids_pdb")
    if not isinstance(aa_meta, dict) or not aa_meta.get("path"):
        return False, "M4_MISSING_RECEPTOR_PDB_META"

    sel_chains = m4_res.get("selected_chain_ids") or (
        [m4_res["selected_chain_id"]] if m4_res.get("selected_chain_id") else []
    )
    if not sel_chains:
        return False, "M4_MISSING_RECEPTOR_CHAIN_EVIDENCE"

    aa_path = Path(str(aa_meta["path"]))
    lig_path = Path(str(lig_meta["path"]))
    if not _pdb_has_atoms(aa_path):
        return False, "M4_INVALID_OR_EMPTY_RECEPTOR_PDB"
    if not _pdb_has_atoms(lig_path):
        return False, "M4_INVALID_OR_EMPTY_LIGAND_PDB"

    if aa_meta.get("sha256") and sha256_file(aa_path) != str(aa_meta["sha256"]):
        return False, "M4_RECEPTOR_PDB_SHA256_MISMATCH"
    if lig_meta.get("sha256") and sha256_file(lig_path) != str(lig_meta["sha256"]):
        return False, "M4_LIGAND_PDB_SHA256_MISMATCH"

    # Check decision audit trail files exist alongside output/
    struct_dir = aa_path.parent.parent
    dec_dir = struct_dir / "decisions"
    ev_path = dec_dir / "evidence_package.json"
    if not ev_path.is_file() or not (dec_dir / "structure_decision.json").is_file():
        return False, "M4_MISSING_DECISION_EVIDENCE_FILES"
    if expected_uniprot_id:
        try:
            ev = read_json(ev_path)
            ev_uni = str(ev.get("target_uniprot_id") or "").upper()
            if ev_uni and ev_uni != expected_uniprot_id.upper():
                return False, f"M4_TARGET_UNIPROT_MISMATCH:{ev_uni}!={expected_uniprot_id.upper()}"
        except Exception:
            return False, "M4_CORRUPT_EVIDENCE_PACKAGE"

    if m4_res.get("curation_mode") == "hybrid_llm_mode_b":
        val_path = dec_dir / "validation_report.json"
        if not val_path.is_file() or not (dec_dir / "m4_decision.json").is_file():
            return False, "M4_MISSING_MODE_B_VALIDATION_REPORT"
        try:
            val = read_json(val_path)
            if not val.get("overall_valid"):
                return False, "M4_VALIDATION_REPORT_NOT_OVERALL_VALID"
        except Exception:
            return False, "M4_CORRUPT_VALIDATION_REPORT"

    return True, "ACCEPTED_HOLO"


def run_single_pdb_m2_with_retry(
    *,
    target_label: str,
    pdb_id: str,
    stage_dir: Path,
    config: dict[str, Any],
) -> dict[str, Any]:
    """Download and split a single candidate PDB into isolated `stage_dir/per_pdb/<pdb_id>` with retries."""
    pid = pdb_id.upper()
    docker_cfg = config.get("docker") or {}
    m3_cfg = config.get("m3_v2") or {}
    max_retries = max(1, int(m3_cfg.get("m2_retries", 2)))
    per_pdb_dir = stage_dir / "per_pdb" / pid

    last_reason = "UNKNOWN_M2_ERROR"
    last_man: dict[str, Any] | None = None
    for attempt in range(1, max_retries + 1):
        try:
            man = download_and_split_target(
                target_label=target_label,
                pdb_ids_or_uniprot=[pid],
                run_dir=per_pdb_dir,
                docker_exe=str(docker_cfg.get("executable", "docker")),
                image=str(docker_cfg.get("mccs_image", "stcmz/mccs")),
                auto_start_docker=bool(docker_cfg.get("auto_start", True)),
                timeout_seconds=int(docker_cfg.get("command_timeout_seconds", 900)),
            )
            last_man = man
            rec = next(
                (s for s in (man.get("structures") or []) if str(s.get("pdb_id") or "").upper() == pid),
                None,
            )
            if rec and rec.get("status") == "COMPLETED":
                return {
                    **rec,
                    "pdb_id": pid,
                    "status": "COMPLETED",
                    "m2_root": str(per_pdb_dir.resolve()),
                    "attempts": attempt,
                    "source": "LIVE_M2_DOWNLOAD",
                }
            last_reason = (
                f"M2_INCOMPLETE_SPLIT(rc={man.get('returncode')},status={man.get('status')})"
            )
        except Exception as exc:
            last_reason = f"M2_EXCEPTION:{type(exc).__name__}:{exc}"
        if attempt < max_retries:
            time.sleep(2.0 * attempt)

    return {
        "pdb_id": pid,
        "status": "FAILED",
        "failure_reason": last_reason,
        "attempts": max_retries,
        "last_manifest": last_man,
        "source": "LIVE_M2_DOWNLOAD",
    }


def reuse_v1_m2_structure_to_v2(
    *,
    v1_m2_dir: Path,
    v1_m2_record: dict[str, Any],
    target_label: str,
    pdb_id: str,
    v2_m2_stage_dir: Path,
) -> dict[str, Any]:
    """Copy a SHA-256 verified v1 M2 PDB directory into v2 workspace and re-verify hashes."""
    pid = pdb_id.upper()
    per_pdb_dir = v2_m2_stage_dir / "per_pdb" / pid
    dst_pdb_dir = per_pdb_dir / "downloaded_raw" / target_label / pid
    dst_pdb_dir.mkdir(parents=True, exist_ok=True)

    def _copy_and_check(entry: dict[str, Any]) -> dict[str, Any]:
        src = v1_m2_dir / entry["relative_path"]
        dst = per_pdb_dir / entry["relative_path"]
        atomic_copy(src, dst)
        actual = sha256_file(dst)
        if actual != entry["sha256"]:
            raise RuntimeError(f"Post-copy SHA-256 mismatch on reused M2 file {dst}")
        return dict(entry)

    orig = _copy_and_check(v1_m2_record["original_pdb"])
    chains = [_copy_and_check(cf) for cf in v1_m2_record.get("protein_chain_files") or []]
    comps = [_copy_and_check(cp) for cp in v1_m2_record.get("component_files") or []]

    rec = {
        "pdb_id": pid,
        "status": "COMPLETED",
        "original_pdb": orig,
        "protein_chain_files": chains,
        "component_files": comps,
        "m2_root": str(per_pdb_dir.resolve()),
        "source": "REUSED_V1_VERIFIED",
        "reused_from_v1_dir": str(v1_m2_dir),
        "attempts": 0,
    }
    write_json(
        per_pdb_dir / "m2_manifest.json",
        {
            "stage": "M2",
            "target_label": target_label,
            "requested_identifiers": [pid],
            "status": "COMPLETED",
            "source": "REUSED_V1_VERIFIED",
            "reused_from_v1_dir": str(v1_m2_dir),
            "reused_at": utc_now(),
            "completed_count": 1,
            "failed_count": 0,
            "completed_pdb_ids": [pid],
            "failed_pdb_ids": [],
            "structures": [rec],
        },
    )
    return rec


def reuse_v1_m4_structure_to_v2(
    *,
    v1_m4_struct_dir: Path,
    v2_m4_struct_dir: Path,
    rank: int,
) -> dict[str, Any]:
    """Copy a SHA-256 verified v1 M4 structure directory into v2 and rewrite paths cleanly to v2."""
    if v2_m4_struct_dir.exists():
        shutil.rmtree(v2_m4_struct_dir)
    shutil.copytree(v1_m4_struct_dir, v2_m4_struct_dir)

    dec_dir = v2_m4_struct_dir / "decisions"
    out_dir = v2_m4_struct_dir / "output"
    sd_path = dec_dir / "structure_decision.json"
    sd = read_json(sd_path)
    sd["rank"] = rank
    sd["reused_from_v1_dir"] = str(v1_m4_struct_dir)
    sd["reused_at"] = utc_now()
    sd["m4_execution_source"] = "REUSED_V1_VERIFIED"

    aa_path = out_dir / "AminoAcids.pdb"
    if isinstance(sd.get("amino_acids_pdb"), dict) and aa_path.is_file():
        actual_aa = sha256_file(aa_path)
        if actual_aa != str(sd["amino_acids_pdb"].get("sha256") or ""):
            raise RuntimeError(f"Post-copy SHA-256 mismatch on reused M4 AminoAcids.pdb: {aa_path}")
        sd["amino_acids_pdb"]["path"] = str(aa_path.resolve())

    lig_path = out_dir / "Ligand.pdb"
    if isinstance(sd.get("ligand_pdb"), dict) and lig_path.is_file():
        actual_lig = sha256_file(lig_path)
        if actual_lig != str(sd["ligand_pdb"].get("sha256") or ""):
            raise RuntimeError(f"Post-copy SHA-256 mismatch on reused M4 Ligand.pdb: {lig_path}")
        sd["ligand_pdb"]["path"] = str(lig_path.resolve())

    write_json(sd_path, sd)
    return sd


def make_live_m4_runner(
    *,
    m4_mode: str,
    m4_profile: str,
    runtime_root: Path,
    secrets_file: Path | None = None,
    router: Any | None = None,
) -> Callable[..., dict[str, Any]]:
    """Build a standard live M4 runner adapter wrapping unmodified `M4.curator.curate_structure`."""

    def _runner(
        *,
        target_label: str,
        uniprot_id: str | None,
        selected_entry: dict[str, Any],
        struct_out_dir: Path,
        cache_dir: Path,
        config: dict[str, Any],
    ) -> dict[str, Any]:
        m4_cfg = dict(config.get("m4_llm") or {})
        min_dom = int((config.get("pipeline") or {}).get("min_domain_residues", 50))
        last_exc: Exception | None = None
        res: dict[str, Any] = {}
        for attempt in range(1, 3):
            try:
                res = curate_structure(
                    target_label=target_label,
                    uniprot_id=uniprot_id,
                    selected_entry=selected_entry,
                    struct_out_dir=struct_out_dir,
                    cache_dir=cache_dir,
                    min_domain_residues=min_dom,
                    curation_mode=m4_mode,
                    llm_profile=m4_profile,
                    runtime_root=runtime_root,
                    secrets_file=secrets_file,
                    m4_llm_config=m4_cfg,
                    router=router,
                )
                last_exc = None
                break
            except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
                last_exc = exc
                if attempt < 2:
                    time.sleep(2.0 * attempt)
        if last_exc is not None:
            raise last_exc
        res["m4_execution_source"] = "LIVE_M4_RUN"
        write_json(struct_out_dir / "decisions" / "structure_decision.json", res)
        return res

    return _runner


def _try_reuse_v2_per_structure_m4(
    *,
    struct_out_dir: Path,
    expected_m2_bundle_sha256: str,
    expected_m4_execution_signature: str,
    expected_uniprot_id: str | None,
) -> dict[str, Any] | None:
    """Reuse an already-computed v2 per-structure M4 decision when M2 input & M4 execution signatures match."""
    if not expected_m4_execution_signature:
        return None
    sd_p = struct_out_dir / "decisions" / "structure_decision.json"
    if not sd_p.is_file():
        return None
    try:
        sd = read_json(sd_p)
    except Exception:
        return None
    cp = sd.get("v2_per_struct_checkpoint")
    if not isinstance(cp, dict):
        return None
    if str(cp.get("m4_execution_signature") or "") != expected_m4_execution_signature:
        return None
    if expected_m2_bundle_sha256 and str(cp.get("m2_bundle_sha256") or "") != expected_m2_bundle_sha256:
        return None
    # Never cache a transient fallback or execution error as a reusable decision
    if sd.get("status") != "COMPLETED" or sd.get("curation_mode") == "hybrid_deterministic_fallback":
        return None
    # Verify synthesized PDB outputs still exist and match recorded hashes
    aa_meta = sd.get("amino_acids_pdb")
    if not isinstance(aa_meta, dict) or not aa_meta.get("path"):
        return None
    aa_p = Path(str(aa_meta["path"]))
    if not aa_p.is_file() or sha256_file(aa_p) != str(aa_meta.get("sha256") or ""):
        return None
    lig_meta = sd.get("ligand_pdb")
    if isinstance(lig_meta, dict) and lig_meta.get("path"):
        lig_p = Path(str(lig_meta["path"]))
        if not lig_p.is_file() or sha256_file(lig_p) != str(lig_meta.get("sha256") or ""):
            return None
    if expected_uniprot_id:
        ev_p = struct_out_dir / "decisions" / "evidence_package.json"
        if not ev_p.is_file():
            return None
        ev = read_json(ev_p)
        if str(ev.get("target_uniprot_id") or "").upper() != expected_uniprot_id.upper():
            return None
    return sd


def select_accepted_holo_models_for_target(
    *,
    target_label: str,
    uniprot_id: str | None,
    m3_pool: dict[str, Any],
    m2_stage_dir: Path,
    m4_stage_dir: Path,
    cache_dir: Path,
    config: dict[str, Any],
    m2_runner: Callable[..., dict[str, Any]] = run_single_pdb_m2_with_retry,
    m4_runner: Callable[..., dict[str, Any]] | None = None,
    reuse_lookup: dict[str, dict[str, Any]] | None = None,
    m2_reuser: Callable[..., dict[str, Any]] | None = None,
    m4_reuser: Callable[..., dict[str, Any]] | None = None,
    m4_execution_signature: str = "",
) -> dict[str, Any]:
    """Sequentially process ranked candidate Holos with M2->M4 backfill until 3 ACCEPT Holos or exhaustion."""
    m2_stage_dir.mkdir(parents=True, exist_ok=True)
    m4_stage_dir.mkdir(parents=True, exist_ok=True)
    m3_cfg = dict(config.get("m3_v2") or {})
    max_holos = int(m3_cfg.get("max_accepted_holo_per_target", 3))
    queue = list(m3_pool.get("candidate_holo_queue") or [])
    reuse_map = reuse_lookup or {}

    accepted_holos: list[dict[str, Any]] = []
    candidate_traces: list[dict[str, Any]] = []
    m2_structures_log: list[dict[str, Any]] = []
    m2_failed_count = 0
    m4_rejected_or_non_holo_count = 0
    retryable_tech_failure_pdbs: list[str] = []

    for cand in queue:
        pid = str(cand["pdb_id"]).upper()
        holo_rank = int(cand.get("holo_rank") or 0)
        reuse_info = reuse_map.get(pid) or {}

        trace: dict[str, Any] = {
            "target_label": target_label,
            "uniprot_id": uniprot_id or "",
            "pdb_id": pid,
            "holo_rank": holo_rank,
            "top10_rank": cand.get("top10_rank"),
            "coverage_tier": cand.get("coverage_tier"),
            "coverage_ratio": cand.get("coverage_ratio"),
            "resolution_angstrom": cand.get("resolution_angstrom"),
            "prescreen_confidence": cand.get("prescreen_confidence"),
            "candidate_organic_ccds": list(cand.get("candidate_organic_ccd_ids") or []),
            "uncertain_ccds": list(cand.get("uncertain_ccd_ids") or []),
            "m2_status": "",
            "m2_source": "",
            "m2_failure_reason": "",
            "m2_attempts": 0,
            "m4_status": "",
            "m4_source": "",
            "m4_curation_mode": "",
            "effective_decision_status": "",
            "ligand_status": "",
            "accepted_ligand_ccd": "",
            "selected_chain_id": "",
            "llm_tokens_used": 0,
            "accepted_into_holo_library": False,
            "accepted_holo_index": None,
            "holo_rejection_reason": "",
            "stop_reason": "",
        }

        if len(accepted_holos) >= max_holos:
            trace["m2_status"] = "SKIPPED_AFTER_QUOTA_REACHED"
            trace["m4_status"] = "SKIPPED_AFTER_QUOTA_REACHED"
            trace["stop_reason"] = f"REACHED_MAX_{max_holos}_ACCEPT_HOLO"
            candidate_traces.append(trace)
            continue

        # --- Step 1: M2 (Verified Reuse OR Live Download/Split) ---
        m2_rec: dict[str, Any]
        if reuse_info.get("m2_reusable") and m2_reuser is not None:
            try:
                m2_rec = m2_reuser(
                    target_label=target_label,
                    pdb_id=pid,
                    v2_m2_stage_dir=m2_stage_dir,
                    reuse_info=reuse_info,
                )
            except Exception as exc:
                m2_rec = {
                    "pdb_id": pid,
                    "status": "FAILED",
                    "failure_reason": f"M2_REUSE_COPY_ERROR:{type(exc).__name__}:{exc}",
                    "source": "REUSE_FAILED",
                    "attempts": 0,
                }
        else:
            m2_rec = m2_runner(
                target_label=target_label,
                pdb_id=pid,
                stage_dir=m2_stage_dir,
                config=config,
            )

        m2_structures_log.append(m2_rec)
        trace["m2_source"] = str(m2_rec.get("source") or "LIVE_M2_DOWNLOAD")
        trace["m2_attempts"] = int(m2_rec.get("attempts") or 0)

        if m2_rec.get("status") != "COMPLETED":
            m2_failed_count += 1
            retryable_tech_failure_pdbs.append(pid)
            trace["m2_status"] = "M2_FAILED"
            trace["m2_failure_reason"] = str(m2_rec.get("failure_reason") or "M2_FAILED")
            trace["m4_status"] = "SKIPPED_DUE_TO_M2_FAILED"
            trace["holo_rejection_reason"] = "M2_FAILED"
            candidate_traces.append(trace)
            continue

        trace["m2_status"] = "COMPLETED"
        m2_bundle_sha = str(
            m2_rec.get("m2_bundle_sha256")
            or (reuse_info.get("m2_chk") or {}).get("m2_bundle_sha256")
            or (m2_rec.get("original_pdb") or {}).get("sha256")
            or ""
        )

        # --- Step 2: M4 (Verified v1 Reuse -> Verified v2 Per-Structure Cache -> Live Strict M4 Curation) ---
        struct_out_dir = m4_stage_dir / "structures" / pid
        selected_entry = {
            "rank": holo_rank,
            "pdb_id": pid,
            "resolution_angstrom": cand.get("resolution_angstrom"),
            "experimental_method": cand.get("experimental_method"),
            "uniprot_mapped_span": cand.get("mapped_residues", 0),
            "sifts_chains": cand.get("sifts_chains") or [],
            "m2_files": m2_rec,
            "m2_root": str(m2_rec.get("m2_root") or m2_stage_dir),
        }

        m4_res: dict[str, Any]
        v2_cached_m4 = _try_reuse_v2_per_structure_m4(
            struct_out_dir=struct_out_dir,
            expected_m2_bundle_sha256=m2_bundle_sha,
            expected_m4_execution_signature=m4_execution_signature,
            expected_uniprot_id=uniprot_id,
        )
        if v2_cached_m4 is not None:
            m4_res = dict(v2_cached_m4)
            m4_res["llm_tokens_used"] = 0
            trace["m4_source"] = "REUSED_V2_PER_STRUCTURE_CACHE"
        elif reuse_info.get("m4_reusable") and m4_reuser is not None:
            try:
                m4_res = m4_reuser(
                    target_label=target_label,
                    pdb_id=pid,
                    v2_m4_struct_dir=struct_out_dir,
                    rank=holo_rank,
                    reuse_info=reuse_info,
                )
                if m4_execution_signature:
                    m4_res["v2_per_struct_checkpoint"] = {
                        "m2_bundle_sha256": m2_bundle_sha,
                        "m4_execution_signature": m4_execution_signature,
                    }
                    sd_p_reuse = struct_out_dir / "decisions" / "structure_decision.json"
                    if sd_p_reuse.is_file():
                        write_json(sd_p_reuse, m4_res)
                trace["m4_source"] = "REUSED_V1_VERIFIED"
            except Exception as exc:
                m4_res = {
                    "pdb_id": pid,
                    "status": f"M4_REUSE_ERROR:{type(exc).__name__}:{exc}",
                }
                trace["m4_source"] = "REUSE_FAILED"
                retryable_tech_failure_pdbs.append(pid)
        else:
            if m4_runner is None:
                raise RuntimeError("m4_runner is required when M4 is not reused")
            try:
                m4_res = m4_runner(
                    target_label=target_label,
                    uniprot_id=uniprot_id,
                    selected_entry=selected_entry,
                    struct_out_dir=struct_out_dir,
                    cache_dir=cache_dir,
                    config=config,
                )
                if (
                    m4_execution_signature
                    and m4_res.get("status") == "COMPLETED"
                    and m4_res.get("curation_mode") != "hybrid_deterministic_fallback"
                ):
                    m4_res["v2_per_struct_checkpoint"] = {
                        "m2_bundle_sha256": m2_bundle_sha,
                        "m4_execution_signature": m4_execution_signature,
                    }
                    sd_p_live = struct_out_dir / "decisions" / "structure_decision.json"
                    if sd_p_live.is_file():
                        write_json(sd_p_live, m4_res)
                trace["m4_source"] = str(m4_res.get("m4_execution_source") or "LIVE_M4_RUN")
            except Exception as exc:
                m4_res = {
                    "pdb_id": pid,
                    "status": f"M4_EXECUTION_ERROR:{type(exc).__name__}:{exc}",
                }
                trace["m4_source"] = "LIVE_M4_ERROR"
                retryable_tech_failure_pdbs.append(pid)

        trace["m4_status"] = str(m4_res.get("status") or "")
        trace["m4_curation_mode"] = str(m4_res.get("curation_mode") or "")
        trace["effective_decision_status"] = str(m4_res.get("effective_decision_status") or "")
        trace["ligand_status"] = str(m4_res.get("ligand_status") or "")
        trace["selected_chain_id"] = str(m4_res.get("selected_chain_id") or "")
        trace["llm_tokens_used"] = int(m4_res.get("llm_tokens_used") or 0)
        lig_obj = m4_res.get("ligand_pdb") or {}
        trace["accepted_ligand_ccd"] = str(lig_obj.get("component_id") or "") if isinstance(lig_obj, dict) else ""

        # --- Step 3: Strict Holo Acceptance Gate ---
        ok_holo, gate_reason = is_valid_accepted_holo_decision(
            m4_res, expected_uniprot_id=uniprot_id
        )
        if ok_holo:
            accepted_idx = len(accepted_holos) + 1
            m4_res_accepted = dict(m4_res)
            m4_res_accepted["rank"] = accepted_idx
            m4_res_accepted["accepted_holo_index"] = accepted_idx
            m4_res_accepted["m3_holo_rank"] = holo_rank
            m4_res_accepted["m3_top10_rank"] = cand.get("top10_rank")
            m4_res_accepted["m3_coverage_tier"] = cand.get("coverage_tier")
            m4_res_accepted["m2_source"] = trace["m2_source"]
            m4_res_accepted["m4_source"] = trace["m4_source"]
            # Persist updated accepted rank in structure_decision.json
            sd_p = struct_out_dir / "decisions" / "structure_decision.json"
            if sd_p.is_file():
                write_json(sd_p, m4_res_accepted)
            accepted_holos.append(m4_res_accepted)
            trace["accepted_into_holo_library"] = True
            trace["accepted_holo_index"] = accepted_idx
            trace["holo_rejection_reason"] = ""
        else:
            m4_rejected_or_non_holo_count += 1
            if gate_reason in ("M4_DETERMINISTIC_FALLBACK_NOT_ACCEPTED",) or gate_reason.startswith("M4_NOT_COMPLETED:M4_EXECUTION_ERROR"):
                retryable_tech_failure_pdbs.append(pid)
            trace["accepted_into_holo_library"] = False
            trace["holo_rejection_reason"] = gate_reason

        candidate_traces.append(trace)

    # Determine explicit target-level Holo status & zero-Holo reason (NEVER Apo backfill!)
    if accepted_holos:
        target_holo_status = "HAS_HOLO_MODELS"
        zero_holo_reason = ""
    elif not queue:
        if int(m3_pool.get("top10_count") or 0) == 0:
            target_holo_status = "NO_HOLO_MODELS"
            zero_holo_reason = "NO_ELIGIBLE_STRUCTURES_IN_CANDIDATE_POOL"
        else:
            target_holo_status = "NO_HOLO_MODELS"
            zero_holo_reason = "NO_CANDIDATE_HOLO_IN_TOP10"
    elif m2_failed_count == len(queue):
        target_holo_status = "NO_HOLO_MODELS"
        zero_holo_reason = "ALL_CANDIDATE_HOLOS_M2_FAILED"
    else:
        target_holo_status = "NO_HOLO_MODELS"
        zero_holo_reason = (
            f"ALL_CANDIDATE_HOLOS_UNACCEPTED(candidates={len(queue)},"
            f"m2_failed={m2_failed_count},m4_unaccepted={m4_rejected_or_non_holo_count})"
        )

    # Write M2 target summary manifest
    m2_manifest = {
        "stage": "M2_V2_SEQUENTIAL",
        "created_at": utc_now(),
        "target_label": target_label,
        "attempted_pdb_ids": [s["pdb_id"] for s in m2_structures_log],
        "completed_pdb_ids": [s["pdb_id"] for s in m2_structures_log if s.get("status") == "COMPLETED"],
        "failed_pdb_ids": [s["pdb_id"] for s in m2_structures_log if s.get("status") != "COMPLETED"],
        "structures": m2_structures_log,
    }
    write_json(m2_stage_dir / "m2_v2_manifest.json", m2_manifest)

    m4_cfg = dict(config.get("m4_llm") or {})
    m4_manifest = {
        "stage": "M4_V2_HOLO_SELECTOR",
        "created_at": utc_now(),
        "target_label": target_label,
        "uniprot_id": uniprot_id,
        "curation_mode": str(m4_cfg.get("curation_mode", "hybrid")),
        "llm_profile": str(m4_cfg.get("default_profile", "scnet_max")),
        "max_accepted_holo_per_target": max_holos,
        "allow_apo_backfill": False,
        "status": "COMPLETED",
        "target_holo_status": target_holo_status,
        "zero_holo_reason": zero_holo_reason,
        "candidate_holo_queue_count": len(queue),
        "attempted_candidate_count": sum(
            1 for t in candidate_traces if t["m2_status"] != "SKIPPED_AFTER_QUOTA_REACHED"
        ),
        "m2_failed_count": m2_failed_count,
        "m4_unaccepted_count": m4_rejected_or_non_holo_count,
        "has_retryable_technical_failure": bool(retryable_tech_failure_pdbs),
        "retryable_technical_failure_pdbs": sorted(set(retryable_tech_failure_pdbs)),
        "accepted_holo_count": len(accepted_holos),
        "accepted_pdb_ids": [s["pdb_id"] for s in accepted_holos],
        "completed_count": len(accepted_holos),
        "needs_human_review_count": 0,
        # Strictly ONLY accepted Holo structures pass downstream to M5/M6!
        "structures": accepted_holos,
        "candidate_traces": candidate_traces,
    }
    write_json(m4_stage_dir / "m4_manifest.json", m4_manifest)
    return m4_manifest
