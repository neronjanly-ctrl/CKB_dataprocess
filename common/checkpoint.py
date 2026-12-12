"""Dependency-invalidated checkpointing for CKB_process_v2 (R3).

Every stage manifest persists:
- `input_signature`: SHA-256 of normalized upstream inputs & ordering
- `execution_signature`: SHA-256 of effective stage code + config + model/tool parameters
- `upstream_refs`: structured upstream identifiers (e.g. accepted PDB IDs, M3 queue hash)
- `output_hashes`: map of relative label -> {path, sha256, size_bytes} for all required outputs

Checkpoints are written atomically via `write_json` and validated before reuse:
any missing/corrupted JSON, signature change, missing/modified output file, or retryable
technical failure immediately invalidates the checkpoint.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from common.io_utils import read_json, sha256_file, utc_now


def stable_digest(obj: Any) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, ensure_ascii=False).encode("utf-8")
    ).hexdigest()


def attach_checkpoint_meta(
    manifest: dict[str, Any],
    *,
    stage: str,
    input_signature: str,
    execution_signature: str,
    upstream_refs: dict[str, Any],
    output_files: dict[str, Path],
) -> dict[str, Any]:
    """Attach cryptographic R3 `checkpoint_v2` metadata to a stage manifest in place."""
    out_hashes: dict[str, dict[str, Any]] = {}
    for label, fp in sorted(output_files.items()):
        p = Path(fp)
        out_hashes[label] = {
            "path": str(p.resolve()),
            "exists": p.is_file(),
            "size_bytes": p.stat().st_size if p.is_file() else 0,
            "sha256": sha256_file(p) if p.is_file() else "",
        }
    manifest["checkpoint_v2"] = {
        "schema": "checkpoint_v2.0",
        "stage": stage,
        "recorded_at": utc_now(),
        "input_signature": input_signature,
        "execution_signature": execution_signature,
        "upstream_refs": upstream_refs,
        "output_hashes": out_hashes,
    }
    return manifest


def validate_stage_checkpoint(
    manifest_path: Path,
    *,
    expected_input_signature: str,
    expected_execution_signature: str,
    expected_upstream_refs: dict[str, Any],
    valid_statuses: set[str],
    reject_retryable_tech_failure: bool = False,
) -> tuple[dict[str, Any] | None, str]:
    """Validate a stage manifest against input/execution signatures, upstream refs, and output file hashes."""
    if not manifest_path.is_file() or manifest_path.stat().st_size == 0:
        return None, "MANIFEST_MISSING_OR_EMPTY"
    try:
        data = read_json(manifest_path)
    except Exception as exc:
        return None, f"MANIFEST_JSON_CORRUPT:{type(exc).__name__}"

    if not isinstance(data, dict):
        return None, "MANIFEST_NOT_JSON_OBJECT"

    if str(data.get("status") or "") not in valid_statuses:
        return None, f"STATUS_NOT_VALID:{data.get('status')}"

    if reject_retryable_tech_failure and bool(data.get("has_retryable_technical_failure")):
        return None, "HAS_RETRYABLE_TECHNICAL_FAILURE"

    cp = data.get("checkpoint_v2")
    if not isinstance(cp, dict):
        return None, "CHECKPOINT_V2_META_MISSING"

    if str(cp.get("input_signature") or "") != expected_input_signature:
        return None, "INPUT_SIGNATURE_MISMATCH"
    if str(cp.get("execution_signature") or "") != expected_execution_signature:
        return None, "EXECUTION_SIGNATURE_MISMATCH"
    if stable_digest(cp.get("upstream_refs") or {}) != stable_digest(expected_upstream_refs):
        return None, "UPSTREAM_REFS_MISMATCH"

    out_hashes = cp.get("output_hashes") or {}
    for label, meta in out_hashes.items():
        if not isinstance(meta, dict):
            return None, f"OUTPUT_META_INVALID:{label}"
        p = Path(str(meta.get("path") or ""))
        if not p.is_file() or p.stat().st_size == 0:
            return None, f"OUTPUT_FILE_MISSING:{label}"
        exp_sha = str(meta.get("sha256") or "")
        if not exp_sha or sha256_file(p) != exp_sha:
            return None, f"OUTPUT_FILE_HASH_MISMATCH:{label}"

    return data, "CHECKPOINT_VALID"
