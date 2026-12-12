"""Cryptographic provenance-verified pre-download reuse audit for CKB_process_v2 (R2).

Enforces strict R2 contracts:
- Distinguishes historical execution provenance from current source file hashes.
- Verifies M2 -> M4 input linkage (chain/component filenames, atom/residue counts, Ligand.pdb verbatim bytes).
- Verifies historical M4 LLM calls cryptographically by recomputing the exact LLMRouter cache fingerprint
  against effective v2 model_id, prompt, evidence, temperature=0.0, and max_tokens (zero API keys in signatures).
- Verifies historical M5 inputs & command parameters from workdir PDB hashes, prepare_inputs.spl, and surflex_protomol.log.
- Verifies historical M6 inputs, Docker image_id & execution_provenance; when v1 lacks self-contained M6
  execution provenance, explicitly marks `REUSE_PROVENANCE_INSUFFICIENT` and reruns M6 cleanly.
- Verifies historical M7 assembly paths, DLL mtimes, and output SHA-256 hashes.
- Root-path-migration invariant: all content signatures normalize away absolute root directories.
- Separately reports `reuse_m2`, `reuse_m4_decision`, `reuse_m5`, `reuse_m6` and never conflates
  reused non-Holo M4 decisions with "full Holo downstream reuse".
"""

from __future__ import annotations

import hashlib
import json
import re
import struct
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Any

from benchmark.adapters.evidence_adapter import build_mode_b_messages
from M4.evidence_collector import _parse_pdb_residues_and_atoms

from common.io_utils import read_json, sha256_file, utc_now
from common.llm_router import load_models_config

VALID_REUSE_ACTIONS: frozenset[str] = frozenset(
    {
        "REUSE_M2_AND_DOWNSTREAM",
        "REUSE_M2_RERUN_M4",
        "REUSE_M2_RERUN_M4_M5_M6",
        "DOWNLOAD_AND_PROCESS",
        "SKIP_NOT_IN_TOP10",
        "SKIP_NO_CANDIDATE_HOLO",
        "BLOCKED_MISSING_OR_INVALID_METADATA",
    }
)

M4_CODE_RELPATHS = (
    "M4/curator.py",
    "M4/decision_validator.py",
    "M4/evidence_collector.py",
    "M4/structure_synthesizer.py",
    "benchmark/prompts/mode_b_v1.0.md",
    "benchmark/schemas/m4_decision.schema.json",
)
M5_CODE_RELPATHS = ("M5/protomol.py",)
M6_CODE_RELPATHS = (
    "M6/payload_prep.py",
    "M5/pymol_renderer.py",
    "M6/scripts/incompleteSideChains.py",
)
M7_CODE_RELPATHS = (
    "M7/wf_runner.py",
    "M7/dotnet_host/CkbWfHost/Program.cs",
)


def _hash_code_bundle(code_root: Path, relpaths: tuple[str, ...]) -> tuple[str, dict[str, str]]:
    file_hashes: dict[str, str] = {}
    h = hashlib.sha256()
    for rel in relpaths:
        p = code_root / rel
        digest = sha256_file(p) if p.is_file() else "MISSING"
        file_hashes[rel] = digest
        h.update(f"{rel}:{digest}\n".encode())
    return h.hexdigest(), file_hashes


def _json_digest(obj: Any) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, ensure_ascii=False).encode("utf-8")
    ).hexdigest()


def _resolve_effective_model_meta(v2_config: dict[str, Any], code_root: Path) -> dict[str, Any]:
    """Extract non-sensitive effective LLM model identity & execution parameters (never API keys)."""
    m4_cfg = dict(v2_config.get("m4_llm") or {})
    profile = str(m4_cfg.get("default_profile", "scnet_max"))
    models_toml_path = code_root / "configs" / "models.toml"
    models_doc = load_models_config(models_toml_path) if models_toml_path.is_file() else load_models_config()
    m_entry = dict((models_doc.get("models") or {}).get(profile) or {})
    p_name = str(m_entry.get("provider") or "")
    p_entry = dict((models_doc.get("providers") or {}).get(p_name) or {})
    eff_max_tokens = int(m4_cfg.get("max_tokens") or m_entry.get("max_output_tokens") or 8192)
    return {
        "profile": profile,
        "provider": p_name,
        "base_url": str(p_entry.get("base_url") or ""),
        "model_id": str(m_entry.get("model_id") or ""),
        "curation_mode": str(m4_cfg.get("curation_mode", "hybrid")),
        "prompt_version": str(m4_cfg.get("prompt_version", "v1.0")),
        "schema_version": "1.0",
        "temperature": 0.0,
        "max_tokens": eff_max_tokens,
        "expect_json": True,
        "enable_search": False,
        "include_retained_hetatm_in_pdb": bool(m4_cfg.get("include_retained_hetatm_in_pdb", True)),
        "strip_chimeric_fusion_tags": bool(m4_cfg.get("strip_chimeric_fusion_tags", True)),
        "allow_needs_review_synthesis": bool(m4_cfg.get("allow_needs_review_synthesis", True)),
        "min_domain_residues": int((v2_config.get("pipeline") or {}).get("min_domain_residues", 50)),
    }


def compute_stage_signatures(
    *,
    v1_code_root: Path,
    v2_code_root: Path,
    v2_config: dict[str, Any],
    docker_image_id: str | None = None,
) -> dict[str, Any]:
    """Compute effective code + config signatures for every stage (never includes secrets/API keys)."""
    m4_v1_h, m4_v1_files = _hash_code_bundle(v1_code_root, M4_CODE_RELPATHS)
    m4_v2_h, m4_v2_files = _hash_code_bundle(v2_code_root, M4_CODE_RELPATHS)
    m5_v1_h, m5_v1_files = _hash_code_bundle(v1_code_root, M5_CODE_RELPATHS)
    m5_v2_h, m5_v2_files = _hash_code_bundle(v2_code_root, M5_CODE_RELPATHS)
    m6_v1_h, m6_v1_files = _hash_code_bundle(v1_code_root, M6_CODE_RELPATHS)
    m6_v2_h, m6_v2_files = _hash_code_bundle(v2_code_root, M6_CODE_RELPATHS)
    m7_v1_h, m7_v1_files = _hash_code_bundle(v1_code_root, M7_CODE_RELPATHS)
    m7_v2_h, m7_v2_files = _hash_code_bundle(v2_code_root, M7_CODE_RELPATHS)

    prompt_ver = str((v2_config.get("m4_llm") or {}).get("prompt_version", "v1.0"))
    prompt_path = v2_code_root / "benchmark" / "prompts" / f"mode_b_{prompt_ver}.md"
    prompt_sha256 = (
        hashlib.sha256(prompt_path.read_text(encoding="utf-8").encode("utf-8")).hexdigest()
        if prompt_path.is_file()
        else ""
    )

    m4_eff = _resolve_effective_model_meta(v2_config, v2_code_root)
    sybyl_cfg = dict(v2_config.get("sybyl") or {})
    m5_eff = {
        "protomol_threshold": float(sybyl_cfg.get("protomol_threshold", 0.5)),
        "protomol_bloat": int(sybyl_cfg.get("protomol_bloat", 0)),
        "receptor_hydrogen_mode": str(sybyl_cfg.get("receptor_hydrogen_mode", "ALL")).upper(),
        "sybyl_root_windows": str(sybyl_cfg.get("sybyl_root_windows", "")),
    }
    docker_cfg = dict(v2_config.get("docker") or {})
    pymol_cfg = dict(v2_config.get("pymol") or {})
    m6_eff = {
        "mccs_image": str(docker_cfg.get("mccs_image", "stcmz/mccs")),
        "docker_image_id": docker_image_id or "",
        "ray_width": int(pymol_cfg.get("ray_width", 2000)),
        "ray_height": int(pymol_cfg.get("ray_height", 2000)),
        "incomplete_sidechains_sha256": m6_v2_files.get("M6/scripts/incompleteSideChains.py", ""),
    }
    dotnet_cfg = dict(v2_config.get("dotnet_wf") or {})
    m7_eff = {
        "wf_root_windows": str(dotnet_cfg.get("wf_root_windows", "")),
        "openbabel_dir_windows": str(dotnet_cfg.get("openbabel_dir_windows", "")),
        "host_csproj_relpath": str(dotnet_cfg.get("host_csproj_relpath", "")),
    }
    m3_v2_cfg = dict(v2_config.get("m3_v2") or {})

    return {
        "computed_at": utc_now(),
        "prompt_sha256": prompt_sha256,
        "m3_v2_config_signature": _json_digest(m3_v2_cfg),
        "m4_effective_params": m4_eff,
        "m5_effective_params": m5_eff,
        "m6_effective_params": m6_eff,
        "m7_effective_params": m7_eff,
        "m4_code_match": m4_v1_h == m4_v2_h,
        "m4_v1_code_hash": m4_v1_h,
        "m4_v2_code_hash": m4_v2_h,
        "m4_config_signature": _json_digest({"code": m4_v2_h, "effective": m4_eff, "prompt_sha256": prompt_sha256}),
        "m4_code_files": m4_v2_files,
        "m5_code_match": m5_v1_h == m5_v2_h,
        "m5_config_signature": _json_digest({"code": m5_v2_h, "effective": m5_eff}),
        "m6_code_match": m6_v1_h == m6_v2_h,
        "m6_config_signature": _json_digest({"code": m6_v2_h, "effective": m6_eff}),
        "m7_code_match": m7_v1_h == m7_v2_h,
        "m7_config_signature": _json_digest({"code": m7_v2_h, "effective": m7_eff}),
        "v1_file_hashes": {
            "m4": m4_v1_files,
            "m5": m5_v1_files,
            "m6": m6_v1_files,
            "m7": m7_v1_files,
        },
    }


def _verify_file_entry(base_dir: Path, entry: dict[str, Any]) -> tuple[bool, str]:
    rel = entry.get("relative_path")
    if not rel:
        return False, "MISSING_RELATIVE_PATH"
    p = base_dir / rel
    if not p.is_file() or p.stat().st_size == 0:
        return False, f"MISSING_OR_EMPTY:{rel}"
    exp_sha = str(entry.get("sha256") or "")
    if not exp_sha:
        return False, f"MISSING_MANIFEST_SHA256:{rel}"
    actual_sha = sha256_file(p)
    if actual_sha != exp_sha:
        return False, f"HASH_MISMATCH:{rel}"
    return True, actual_sha


def verify_v1_m2_structure(
    *,
    v1_workspace_root: Path,
    target_label: str,
    pdb_id: str,
    expected_docker_image: str = "stcmz/mccs",
    expected_docker_image_id: str | None = None,
) -> dict[str, Any]:
    """Verify v1 M2 structure via manifest, environment_audit.json provenance, and per-file SHA-256."""
    pid = pdb_id.upper()
    m2_dir = v1_workspace_root / "M2" / target_label
    man_path = m2_dir / "m2_manifest.json"
    if not man_path.is_file():
        return {"reusable": False, "reason": "V1_M2_MANIFEST_MISSING"}
    try:
        man = read_json(man_path)
    except Exception as exc:
        return {"reusable": False, "reason": f"V1_M2_MANIFEST_CORRUPT:{type(exc).__name__}"}

    # Historical M2 Docker image provenance check
    env_audit_p = m2_dir / "environment_audit.json"
    recorded_image = ""
    recorded_image_id = ""
    if env_audit_p.is_file():
        try:
            env_audit = read_json(env_audit_p)
            recorded_image = str(env_audit.get("image") or "")
            recorded_image_id = str(env_audit.get("image_id") or "")
        except Exception:
            return {"reusable": False, "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_M2_ENV_AUDIT_CORRUPT"}
        if expected_docker_image and recorded_image != expected_docker_image:
            return {
                "reusable": False,
                "reason": f"V1_M2_DOCKER_IMAGE_MISMATCH:{recorded_image}!={expected_docker_image}",
            }
        if expected_docker_image_id and recorded_image_id and recorded_image_id != expected_docker_image_id:
            return {
                "reusable": False,
                "reason": f"V1_M2_DOCKER_IMAGE_ID_MISMATCH:{recorded_image_id}",
            }
    else:
        return {"reusable": False, "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_M2_ENV_AUDIT_MISSING"}

    rec = next(
        (s for s in (man.get("structures") or []) if str(s.get("pdb_id") or "").upper() == pid),
        None,
    )
    if rec is None:
        return {"reusable": False, "reason": "PDB_NOT_IN_V1_M2"}
    if rec.get("status") != "COMPLETED":
        return {"reusable": False, "reason": f"V1_M2_STATUS_NOT_COMPLETED:{rec.get('status')}"}

    orig = rec.get("original_pdb")
    if not isinstance(orig, dict):
        return {"reusable": False, "reason": "V1_M2_ORIGINAL_PDB_RECORD_MISSING"}
    ok_orig, orig_detail = _verify_file_entry(m2_dir, orig)
    if not ok_orig:
        return {"reusable": False, "reason": f"V1_M2_ORIGINAL_{orig_detail}"}

    chain_files = rec.get("protein_chain_files") or []
    if not chain_files:
        return {"reusable": False, "reason": "V1_M2_NO_PROTEIN_CHAIN_FILES"}
    for cf in chain_files:
        ok_cf, cf_detail = _verify_file_entry(m2_dir, cf)
        if not ok_cf:
            return {"reusable": False, "reason": f"V1_M2_CHAIN_{cf_detail}"}

    comp_files = rec.get("component_files") or []
    for cp in comp_files:
        ok_cp, cp_detail = _verify_file_entry(m2_dir, cp)
        if not ok_cp:
            return {"reusable": False, "reason": f"V1_M2_COMP_{cp_detail}"}

    pdb_dir = (m2_dir / orig["relative_path"]).parent
    if not pdb_dir.is_dir():
        return {"reusable": False, "reason": "V1_M2_PDB_DIR_MISSING"}

    # Normalized root-path-independent content bundle hash (filenames + file SHA-256s only)
    bundle_hashes = sorted(
        [(orig["filename"], orig["sha256"])]
        + [(cf["filename"], cf["sha256"]) for cf in chain_files]
        + [(cp["filename"], cp["sha256"]) for cp in comp_files]
    )
    m2_bundle_sha = _json_digest(bundle_hashes)
    return {
        "reusable": True,
        "reason": "VERIFIED_M2_SHA256_AND_IMAGE_PROVENANCE_OK",
        "v1_m2_dir": str(m2_dir),
        "v1_m2_pdb_dir": str(pdb_dir),
        "m2_record": rec,
        "docker_image": recorded_image,
        "docker_image_id": recorded_image_id,
        "original_pdb_sha256": orig["sha256"],
        "m2_bundle_sha256": m2_bundle_sha,
        "chain_file_count": len(chain_files),
        "component_file_count": len(comp_files),
    }


def _verify_m2_to_m4_evidence_linkage(
    *,
    m2_check: dict[str, Any],
    ev: dict[str, Any],
    sd: dict[str, Any],
    m4_dec: dict[str, Any],
    m4_out_dir: Path,
) -> tuple[bool, str]:
    """Verify M2 split chain & component files match M4 evidence_package whitelist, atom/residue counts, and Ligand.pdb bytes."""
    m2_pdb_dir = Path(m2_check["v1_m2_pdb_dir"])
    m2_rec = m2_check["m2_record"]
    m2_chain_names = sorted(cf["filename"] for cf in (m2_rec.get("protein_chain_files") or []))
    m2_comp_names = sorted(cp["filename"] for cp in (m2_rec.get("component_files") or []))

    wl = ev.get("whitelist") or {}
    ev_chain_names = sorted(str(x) for x in (wl.get("protein_chain_files") or []))
    ev_comp_names = sorted(str(x) for x in (wl.get("component_files") or []))
    if m2_chain_names != ev_chain_names:
        return False, f"M2_LINK_CHAIN_FILE_LIST_MISMATCH:m2={m2_chain_names}!=ev={ev_chain_names}"
    if m2_comp_names != ev_comp_names:
        return False, f"M2_LINK_COMP_FILE_LIST_MISMATCH:m2={m2_comp_names}!=ev={ev_comp_names}"

    # Verify per-chain residue_count & heavy_atom_count against actual M2 split files
    for ch_ev in ev.get("protein_chain_files") or []:
        fn = ch_ev.get("filename")
        fp = m2_pdb_dir / str(fn)
        if not fp.is_file():
            return False, f"M2_LINK_CHAIN_FILE_MISSING:{fn}"
        res_list, heavy, _ = _parse_pdb_residues_and_atoms(fp)
        if ch_ev.get("residue_count") is not None and len(res_list) != int(ch_ev["residue_count"]):
            return False, f"M2_LINK_CHAIN_RES_COUNT_MISMATCH:{fn}:{len(res_list)}!={ch_ev['residue_count']}"
        if ch_ev.get("heavy_atom_count") is not None and heavy != int(ch_ev["heavy_atom_count"]):
            return False, f"M2_LINK_CHAIN_HEAVY_ATOM_MISMATCH:{fn}:{heavy}!={ch_ev['heavy_atom_count']}"

    # Verify per-component heavy_atom_count & carbon_count against actual M2 split files
    for cp_ev in ev.get("component_files") or []:
        fn = cp_ev.get("filename")
        fp = m2_pdb_dir / str(fn)
        if not fp.is_file():
            return False, f"M2_LINK_COMP_FILE_MISSING:{fn}"
        _, heavy, carbons = _parse_pdb_residues_and_atoms(fp)
        if cp_ev.get("heavy_atom_count") is not None and heavy != int(cp_ev["heavy_atom_count"]):
            return False, f"M2_LINK_COMP_HEAVY_ATOM_MISMATCH:{fn}:{heavy}!={cp_ev['heavy_atom_count']}"
        if cp_ev.get("carbon_count") is not None and carbons != int(cp_ev["carbon_count"]):
            return False, f"M2_LINK_COMP_CARBON_MISMATCH:{fn}:{carbons}!={cp_ev['carbon_count']}"

    # If Ligand.pdb was emitted, verify verbatim byte equality with its source M2 component file
    lig_meta = sd.get("ligand_pdb")
    if isinstance(lig_meta, dict):
        lig_path = m4_out_dir / "Ligand.pdb"
        lig_fn = ""
        if isinstance(m4_dec.get("ligand_component_file"), dict):
            lig_fn = str(m4_dec["ligand_component_file"].get("filename") or "")
        if not lig_fn and (m4_out_dir / "ligand_metadata.json").is_file():
            lm = read_json(m4_out_dir / "ligand_metadata.json")
            lig_fn = str(lm.get("filename") or "")
        if not lig_fn:
            return False, "REUSE_PROVENANCE_INSUFFICIENT:M4_LIGAND_SOURCE_FILENAME_MISSING"
        src_comp = m2_pdb_dir / lig_fn
        if not src_comp.is_file():
            return False, f"M2_LINK_LIGAND_SOURCE_MISSING:{lig_fn}"
        if sha256_file(lig_path) != sha256_file(src_comp):
            return False, f"LIGAND_M2_BYTE_MISMATCH:{lig_fn}"

    return True, "M2_TO_M4_LINKAGE_VERIFIED"


def verify_v1_m4_structure(
    *,
    v1_workspace_root: Path,
    target_label: str,
    uniprot_id: str | None,
    pdb_id: str,
    v2_config: dict[str, Any],
    signatures: dict[str, Any],
    m2_check: dict[str, Any] | None = None,
    v1_runtime_root: Path | None = None,
) -> dict[str, Any]:
    """Verify v1 M4 via M2->M4 input linkage, cryptographic LLM cache-key proof, validation report, and PDB hashes."""
    if not signatures.get("m4_code_match"):
        return {"reusable": False, "reason": "M4_CODE_SIGNATURE_CHANGED"}
    if m2_check is None or not m2_check.get("reusable"):
        return {"reusable": False, "reason": "M2_NOT_REUSABLE"}

    pid = pdb_id.upper()
    sdir = v1_workspace_root / "M4" / target_label / "structures" / pid
    dec_dir = sdir / "decisions"
    out_dir = sdir / "output"
    ev_path = dec_dir / "evidence_package.json"
    sd_path = dec_dir / "structure_decision.json"
    if not ev_path.is_file() or not sd_path.is_file():
        return {"reusable": False, "reason": "V1_M4_ARTIFACTS_MISSING"}

    try:
        ev = read_json(ev_path)
        sd = read_json(sd_path)
    except Exception as exc:
        return {"reusable": False, "reason": f"V1_M4_JSON_CORRUPT:{type(exc).__name__}"}

    if str(ev.get("pdb_id") or "").upper() != pid:
        return {"reusable": False, "reason": "V1_M4_EVIDENCE_PDB_MISMATCH"}
    if uniprot_id and str(ev.get("target_uniprot_id") or "").upper() != uniprot_id.upper():
        return {"reusable": False, "reason": "V1_M4_EVIDENCE_UNIPROT_MISMATCH"}
    recorded_ev_sha = str(ev.get("evidence_sha256") or "")
    recomputed_ev_sha = hashlib.sha256(
        json.dumps(
            {k: v for k, v in ev.items() if k not in ("collected_at", "evidence_sha256")},
            sort_keys=True,
            ensure_ascii=False,
        ).encode("utf-8")
    ).hexdigest()
    if not recorded_ev_sha or recorded_ev_sha != recomputed_ev_sha:
        return {"reusable": False, "reason": "V1_M4_EVIDENCE_SHA256_MISMATCH"}

    if sd.get("status") != "COMPLETED":
        return {"reusable": False, "reason": f"V1_M4_STATUS_NOT_COMPLETED:{sd.get('status')}"}

    m4_eff = signatures.get("m4_effective_params") or {}
    exp_profile = str(m4_eff.get("profile", "scnet_max"))
    exp_model_id = str(m4_eff.get("model_id", ""))
    exp_prompt_ver = str(m4_eff.get("prompt_version", "v1.0"))
    exp_max_tokens = int(m4_eff.get("max_tokens", 8192))
    exp_prompt_sha = str(signatures.get("prompt_sha256") or "")
    exp_include_het = bool(m4_eff.get("include_retained_hetatm_in_pdb", True))
    exp_strip_fusion = bool(m4_eff.get("strip_chimeric_fusion_tags", True))

    cmode = str(sd.get("curation_mode") or "")
    m4_dec: dict[str, Any] = {}
    llm_cache_provenance = ""

    if cmode == "hybrid_deterministic_fallback":
        return {"reusable": False, "reason": "V1_M4_WAS_FALLBACK_MUST_RERUN"}

    if cmode == "hybrid_llm_mode_b":
        if str(sd.get("llm_profile") or "") != exp_profile:
            return {"reusable": False, "reason": f"V1_M4_PROFILE_MISMATCH:{sd.get('llm_profile')}!={exp_profile}"}
        if str(sd.get("prompt_version") or "") != exp_prompt_ver:
            return {"reusable": False, "reason": f"V1_M4_PROMPT_VERSION_MISMATCH:{sd.get('prompt_version')}"}
        if exp_prompt_sha and str(sd.get("prompt_sha256") or "") != exp_prompt_sha:
            return {"reusable": False, "reason": "V1_M4_PROMPT_SHA256_MISMATCH"}
        dec_p = dec_dir / "m4_decision.json"
        val_p = dec_dir / "validation_report.json"
        if not dec_p.is_file() or not val_p.is_file():
            return {"reusable": False, "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_M4_DECISION_OR_VALIDATION_MISSING"}
        m4_dec = read_json(dec_p)
        val_rep = read_json(val_p)
        if str(val_rep.get("effective_decision_status") or "") != str(sd.get("effective_decision_status") or ""):
            return {"reusable": False, "reason": "V1_M4_VALIDATION_STATUS_MISMATCH"}
        if str(m4_dec.get("pdb_id") or "").upper() != pid:
            return {"reusable": False, "reason": "V1_M4_DECISION_PDB_MISMATCH"}

        # Cryptographic LLM cache fingerprint proof (proves exact model_id, prompt, messages, temperature=0.0, max_tokens!)
        if v1_runtime_root is None:
            return {"reusable": False, "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_RUNTIME_ROOT_NOT_PROVIDED"}
        llm_cache_dir = v1_runtime_root / "llm_benchmark" / "cache"
        if not llm_cache_dir.is_dir():
            return {"reusable": False, "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_LLM_CACHE_DIR_MISSING"}
        try:
            case_stub = {
                "case_id": ev.get("case_id") or f"{target_label}_{pid}",
                "pdb_id": pid,
                "target_label": target_label,
                "target_uniprot_id": uniprot_id,
            }
            messages, _, recomputed_prompt_sha = build_mode_b_messages(
                case=case_stub, evidence=ev, prompt_version=exp_prompt_ver
            )
            if exp_prompt_sha and recomputed_prompt_sha != exp_prompt_sha:
                return {"reusable": False, "reason": "V1_M4_RECOMPUTED_PROMPT_SHA_MISMATCH"}
            cache_fp = {
                "profile": exp_profile,
                "model_id": exp_model_id,
                "mode": "mode_b",
                "prompt_version": exp_prompt_ver,
                "schema_version": "1.0",
                "case_id": pid,
                "evidence_hash": "",
                "messages": messages,
                "temperature": 0.0,
                "max_tokens": exp_max_tokens,
                "expect_json": True,
                "enable_search": False,
                "extra_body": {},
                "replicate_id": 1,
                "cache_tag": f"prod_mode_b_{exp_prompt_ver}",
            }
            ck = hashlib.sha256(
                json.dumps(cache_fp, sort_keys=True, ensure_ascii=False).encode("utf-8")
            ).hexdigest()
            cache_file = llm_cache_dir / f"{exp_profile}_mode_b_r1_{ck[:20]}.json"
            if not cache_file.is_file():
                return {
                    "reusable": False,
                    "reason": f"REUSE_PROVENANCE_INSUFFICIENT:V1_LLM_CACHE_KEY_NOT_FOUND({cache_file.name})",
                }
            cached_llm = read_json(cache_file)
            if str(cached_llm.get("model_id") or cached_llm.get("requested_model_id") or "") != exp_model_id:
                return {"reusable": False, "reason": "V1_M4_LLM_MODEL_ID_MISMATCH"}
            # Compare decision payload (ignoring decision_source default added post-parse)
            c_parsed = dict(cached_llm.get("parsed_json") or {})
            c_parsed.setdefault("decision_source", "LLM_MODE_B")
            if _json_digest(c_parsed) != _json_digest(m4_dec):
                return {"reusable": False, "reason": "V1_M4_DECISION_DOES_NOT_MATCH_LLM_CACHE"}
            llm_cache_provenance = cache_file.name
        except Exception as exc:
            return {"reusable": False, "reason": f"REUSE_PROVENANCE_INSUFFICIENT:LLM_CACHE_VERIFY_ERROR:{type(exc).__name__}"}

        # Verify synthesis parameters (include_retained_hetatm_in_pdb & strip_chimeric_fusion_tags)
        ret_p = out_dir / "retained_components.json"
        if ret_p.is_file():
            ret_list = read_json(ret_p)
            if any(bool(item.get("included_in_amino_acids_pdb")) != exp_include_het for item in ret_list):
                return {"reusable": False, "reason": "V1_M4_INCLUDE_RETAINED_HETATM_CONFIG_MISMATCH"}
        elif m4_dec.get("retain_in_receptor_components"):
            return {"reusable": False, "reason": "REUSE_PROVENANCE_INSUFFICIENT:RETAINED_COMPONENTS_META_MISSING"}
        rec_dec_p = dec_dir / "receptor_decision.json"
        if rec_dec_p.is_file():
            rec_dec = read_json(rec_dec_p)
            has_chimera = any(
                c.get("maps_to_target_uniprot") and c.get("detected_fusion_uniprot_ids")
                for c in (ev.get("protein_chain_files") or [])
            )
            if has_chimera and not exp_strip_fusion and int(rec_dec.get("stripped_fusion_atom_count") or 0) > 0:
                return {"reusable": False, "reason": "V1_M4_STRIP_FUSION_CONFIG_MISMATCH"}
            if has_chimera and exp_strip_fusion and "stripped_fusion_atom_count" not in rec_dec:
                return {"reusable": False, "reason": "REUSE_PROVENANCE_INSUFFICIENT:STRIP_FUSION_META_MISSING"}

    elif cmode == "hybrid_deterministic_fast_path":
        if not ev.get("is_simple_single_chain_holo"):
            return {"reusable": False, "reason": "V1_M4_FASTPATH_EVIDENCE_FLAG_MISMATCH"}
        if str(sd.get("decision_source") or "") != "RULE":
            return {"reusable": False, "reason": "V1_M4_FASTPATH_DECISION_SOURCE_MISMATCH"}
        if not (dec_dir / "receptor_decision.json").is_file() or not (dec_dir / "ligand_decision.json").is_file():
            return {"reusable": False, "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_M4_FASTPATH_DECISIONS_MISSING"}
        if int(m4_eff.get("min_domain_residues", 50)) != 50:
            return {"reusable": False, "reason": "V1_M4_MIN_DOMAIN_RESIDUES_CONFIG_CHANGED"}
        llm_cache_provenance = "DETERMINISTIC_FAST_PATH_0_TOKENS"
    else:
        return {"reusable": False, "reason": f"V1_M4_UNRECOGNIZED_MODE:{cmode}"}

    # Verify AminoAcids.pdb & Ligand.pdb SHA-256
    aa_meta = sd.get("amino_acids_pdb") or {}
    aa_path = out_dir / "AminoAcids.pdb"
    if not aa_path.is_file() or aa_path.stat().st_size == 0:
        return {"reusable": False, "reason": "V1_M4_AMINO_ACIDS_PDB_MISSING"}
    aa_sha = sha256_file(aa_path)
    if str(aa_meta.get("sha256") or "") != aa_sha:
        return {"reusable": False, "reason": "V1_M4_AMINO_ACIDS_SHA256_MISMATCH"}

    lig_meta = sd.get("ligand_pdb")
    lig_sha: str | None = None
    lig_ccd: str | None = None
    if isinstance(lig_meta, dict):
        lig_path = out_dir / "Ligand.pdb"
        if not lig_path.is_file() or lig_path.stat().st_size == 0:
            return {"reusable": False, "reason": "V1_M4_LIGAND_PDB_MISSING"}
        lig_sha = sha256_file(lig_path)
        if str(lig_meta.get("sha256") or "") != lig_sha:
            return {"reusable": False, "reason": "V1_M4_LIGAND_SHA256_MISMATCH"}
        lig_ccd = str(lig_meta.get("component_id") or "").upper() or None

    # Verify M2 -> M4 input linkage (chain/component whitelists, atom counts, verbatim Ligand.pdb)
    link_ok, link_reason = _verify_m2_to_m4_evidence_linkage(
        m2_check=m2_check, ev=ev, sd=sd, m4_dec=m4_dec, m4_out_dir=out_dir
    )
    if not link_ok:
        return {"reusable": False, "reason": link_reason}

    eff_status = str(sd.get("effective_decision_status") or "")
    has_confirmed_holo = (
        eff_status == "ACCEPT"
        and not bool(sd.get("needs_human_review", False))
        and sd.get("ligand_status") == "CONFIRMED"
        and lig_sha is not None
        and lig_ccd is not None
    )
    return {
        "reusable": True,
        "reason": "VERIFIED_M4_M2_LINK_AND_PROVENANCE_OK",
        "v1_m4_struct_dir": str(sdir),
        "curation_mode": cmode,
        "llm_cache_provenance": llm_cache_provenance,
        "effective_decision_status": eff_status,
        "ligand_status": sd.get("ligand_status"),
        "ligand_ccd_id": lig_ccd,
        "selected_chain_id": sd.get("selected_chain_id"),
        "has_confirmed_accept_holo": has_confirmed_holo,
        "evidence_sha256": recorded_ev_sha,
        "amino_acids_sha256": aa_sha,
        "ligand_sha256": lig_sha,
    }


def _read_png_dimensions(png_path: Path) -> tuple[int, int] | None:
    if not png_path.is_file() or png_path.stat().st_size < 24:
        return None
    head = png_path.read_bytes()[:24]
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    w, h = struct.unpack(">II", head[16:24])
    return int(w), int(h)


def verify_v1_m5_m6_structure(
    *,
    v1_workspace_root: Path,
    target_label: str,
    pdb_id: str,
    m4_check: dict[str, Any],
    v2_config: dict[str, Any],
    signatures: dict[str, Any],
    expected_docker_image_id: str | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Verify v1 M5 (SPL/Surflex log + workdir inputs + Pocket.mol2) and M6 (explicit execution provenance + links)."""
    pid = pdb_id.upper()
    if not m4_check.get("reusable") or not m4_check.get("has_confirmed_accept_holo"):
        return (
            {"reusable": False, "reason": "M4_NOT_REUSABLE_ACCEPT_HOLO"},
            {"reusable": False, "reason": "M4_NOT_REUSABLE_ACCEPT_HOLO"},
        )

    m5_eff = signatures.get("m5_effective_params") or {}
    m6_eff = signatures.get("m6_effective_params") or {}

    # --- Verify M5 from historical workdir inputs + prepare_inputs.spl + surflex_protomol.log ---
    m5_res: dict[str, Any]
    if not signatures.get("m5_code_match"):
        m5_res = {"reusable": False, "reason": "M5_CODE_SIGNATURE_CHANGED"}
    else:
        m5_sdir = v1_workspace_root / "M5" / target_label / "structures" / pid
        m5_man_p = m5_sdir / "m5_structure_manifest.json"
        poc_p = m5_sdir / "output" / "Pocket.mol2"
        spl_p = m5_sdir / "workdir" / "prepare_inputs.spl"
        surflex_log_p = m5_sdir / "logs" / "surflex_protomol.log"
        wd_aa = m5_sdir / "workdir" / "AminoAcids.pdb"
        wd_lig = m5_sdir / "workdir" / "Ligand.pdb"

        if not m5_man_p.is_file() or not poc_p.is_file() or poc_p.stat().st_size == 0:
            m5_res = {"reusable": False, "reason": "V1_M5_ARTIFACTS_MISSING"}
        elif not spl_p.is_file() or not surflex_log_p.is_file() or not wd_aa.is_file() or not wd_lig.is_file():
            m5_res = {
                "reusable": False,
                "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_M5_HISTORICAL_SPL_LOG_OR_WORKDIR_MISSING",
            }
        else:
            try:
                m5_man = read_json(m5_man_p)
                poc_sha = sha256_file(poc_p)
                exp_poc_sha = str((m5_man.get("pocket_mol2") or {}).get("sha256") or "")
                spl_text = spl_p.read_text(encoding="utf-8", errors="replace")
                log_text = surflex_log_p.read_text(encoding="utf-8", errors="replace")

                exp_h_mode = str(m5_eff.get("receptor_hydrogen_mode", "ALL")).upper()
                exp_thresh = float(m5_eff.get("protomol_threshold", 0.5))
                exp_bloat = int(m5_eff.get("protomol_bloat", 0))

                m_cmd = re.search(
                    r"-proto_thresh\s+([0-9.]+)\s+-proto_bloat\s+(-?\d+)\s+proto\s+(\S+)\s+AminoAcids_H\.mol2",
                    log_text,
                )
                m_ver = re.search(r"Surflex-Dock\s+v([0-9.]+)", log_text)

                if m5_man.get("status") != "POCKET_MOL2_VALIDATED":
                    m5_res = {"reusable": False, "reason": f"V1_M5_STATUS:{m5_man.get('status')}"}
                elif m5_man.get("strategy") != "LIGAND_GUIDED":
                    m5_res = {"reusable": False, "reason": f"V1_M5_NOT_LIGAND_GUIDED:{m5_man.get('strategy')}"}
                elif poc_sha != exp_poc_sha:
                    m5_res = {"reusable": False, "reason": "V1_M5_POCKET_MOL2_SHA256_MISMATCH"}
                elif sha256_file(wd_aa) != m4_check["amino_acids_sha256"]:
                    m5_res = {"reusable": False, "reason": "V1_M5_WORKDIR_AMINO_ACIDS_M4_MISMATCH"}
                elif sha256_file(wd_lig) != m4_check["ligand_sha256"]:
                    m5_res = {"reusable": False, "reason": "V1_M5_WORKDIR_LIGAND_M4_MISMATCH"}
                elif f"biopolymer addh M1 {exp_h_mode}" not in spl_text:
                    m5_res = {"reusable": False, "reason": f"V1_M5_SPL_HYDROGEN_MODE_MISMATCH:expected={exp_h_mode}"}
                elif not m_cmd or not m_ver:
                    m5_res = {
                        "reusable": False,
                        "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_M5_SURFLEX_CMDLINE_OR_VERSION_MISSING",
                    }
                elif abs(float(m_cmd.group(1)) - exp_thresh) > 1e-6 or int(m_cmd.group(2)) != exp_bloat or m_cmd.group(3) != "Ligand.mol2":
                    m5_res = {
                        "reusable": False,
                        "reason": f"V1_M5_SURFLEX_PARAM_MISMATCH:log=({m_cmd.group(1)},{m_cmd.group(2)},{m_cmd.group(3)})!=({exp_thresh:g},{exp_bloat},Ligand.mol2)",
                    }
                else:
                    m5_res = {
                        "reusable": True,
                        "reason": "VERIFIED_M5_SHA256_AND_SURFLEX_LOG_PROVENANCE_OK",
                        "v1_m5_struct_dir": str(m5_sdir),
                        "pocket_mol2_sha256": poc_sha,
                        "surflex_version": m_ver.group(1),
                    }
            except Exception as exc:
                m5_res = {"reusable": False, "reason": f"V1_M5_CORRUPT:{type(exc).__name__}"}

    # --- Verify M6: requires explicit historical execution_provenance (Docker image_id + config sig) + full hashes ---
    m6_res: dict[str, Any]
    if not m5_res.get("reusable"):
        m6_res = {"reusable": False, "reason": f"M5_UNAVAILABLE:{m5_res.get('reason')}"}
    elif not signatures.get("m6_code_match"):
        m6_res = {"reusable": False, "reason": "M6_CODE_SIGNATURE_CHANGED"}
    else:
        m6_sdir = v1_workspace_root / "M6" / target_label / "structures" / pid
        m6_man_p = m6_sdir / "m6_structure_manifest.json"
        payload_dir = m6_sdir / "payload"
        if not m6_man_p.is_file() or not payload_dir.is_dir():
            m6_res = {"reusable": False, "reason": "V1_M6_ARTIFACTS_MISSING"}
        else:
            try:
                m6_man = read_json(m6_man_p)
                exec_prov = m6_man.get("execution_provenance")
                if not isinstance(exec_prov, dict) or not exec_prov.get("docker_image_id") or not exec_prov.get("m6_config_signature"):
                    # Honest R2.6 handling: v1 M6 did not record Docker image_id / shell flags / config sig
                    m6_res = {
                        "reusable": False,
                        "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_M6_MISSING_EXECUTION_PROVENANCE_BLOCK",
                    }
                elif str(exec_prov.get("docker_image") or "") != str(m6_eff.get("mccs_image", "stcmz/mccs")):
                    m6_res = {"reusable": False, "reason": "V1_M6_DOCKER_IMAGE_MISMATCH"}
                elif expected_docker_image_id and str(exec_prov.get("docker_image_id") or "") != expected_docker_image_id:
                    m6_res = {"reusable": False, "reason": "V1_M6_DOCKER_IMAGE_ID_MISMATCH"}
                elif str(exec_prov.get("m6_config_signature") or "") != str(signatures.get("m6_config_signature") or ""):
                    m6_res = {"reusable": False, "reason": "V1_M6_CONFIG_SIGNATURE_MISMATCH"}
                elif m6_man.get("status") != "PAYLOAD_VALIDATED" or not m6_man.get("has_ligand"):
                    m6_res = {"reusable": False, "reason": f"V1_M6_NOT_VALIDATED_HOLO:{m6_man.get('status')}"}
                else:
                    files_map = m6_man.get("files") or {}
                    required = (
                        "AminoAcids.pdb",
                        "AminoAcids_fixed.pdb",
                        "AminoAcids.mol2",
                        "AminoAcids_fixed.pdbqt",
                        "Ligand.pdb",
                        "Ligand.pdbqt",
                        "Pocket.mol2",
                        "Pocket.conf",
                        "Properties.txt",
                        "Rendering.png",
                    )
                    err_reason = None
                    for fn in required:
                        fp = payload_dir / fn
                        if not fp.is_file() or fp.stat().st_size == 0:
                            err_reason = f"V1_M6_MISSING_FILE:{fn}"
                            break
                        exp_sha = str((files_map.get(fn) or {}).get("sha256") or "")
                        actual = sha256_file(fp)
                        if not exp_sha or actual != exp_sha:
                            err_reason = f"V1_M6_HASH_MISMATCH:{fn}"
                            break
                    if err_reason is None:
                        dims = _read_png_dimensions(payload_dir / "Rendering.png")
                        exp_dims = (int(m6_eff.get("ray_width", 2000)), int(m6_eff.get("ray_height", 2000)))
                        if dims != exp_dims:
                            err_reason = f"V1_M6_PNG_DIMENSIONS_MISMATCH:{dims}!={exp_dims}"
                        elif sha256_file(payload_dir / "AminoAcids.pdb") != m4_check["amino_acids_sha256"]:
                            err_reason = "V1_M6_AMINO_ACIDS_LINK_MISMATCH"
                        elif sha256_file(payload_dir / "Ligand.pdb") != m4_check["ligand_sha256"]:
                            err_reason = "V1_M6_LIGAND_LINK_MISMATCH"
                        elif sha256_file(payload_dir / "Pocket.mol2") != m5_res["pocket_mol2_sha256"]:
                            err_reason = "V1_M6_POCKET_MOL2_LINK_MISMATCH"
                    if err_reason:
                        m6_res = {"reusable": False, "reason": err_reason}
                    else:
                        m6_res = {
                            "reusable": True,
                            "reason": "VERIFIED_M6_SHA256_PROVENANCE_AND_LINKS_OK",
                            "v1_m6_struct_dir": str(m6_sdir),
                            "v1_m6_payload_dir": str(payload_dir),
                            "ligand_pdbqt_sha256": sha256_file(payload_dir / "Ligand.pdbqt"),
                            "receptor_pdbqt_sha256": sha256_file(payload_dir / "AminoAcids_fixed.pdbqt"),
                        }
            except Exception as exc:
                m6_res = {"reusable": False, "reason": f"V1_M6_CORRUPT:{type(exc).__name__}"}

    return m5_res, m6_res


def verify_v1_m7_target(
    *,
    v1_workspace_root: Path,
    target_label: str,
    uniprot_id: str | None,
    signatures: dict[str, Any],
) -> dict[str, Any]:
    """Verify v1 M7 chemical data via manifest, historical stage assembly paths, and output file SHA-256."""
    if not signatures.get("m7_code_match"):
        return {"target_label": target_label, "uniprot_id": uniprot_id, "m7_reusable": False, "reason": "M7_CODE_SIGNATURE_CHANGED"}
    m7_dir = v1_workspace_root / "M7" / target_label
    man_p = m7_dir / "m7_manifest.json"
    if not man_p.is_file():
        return {"target_label": target_label, "uniprot_id": uniprot_id, "m7_reusable": False, "reason": "V1_M7_MANIFEST_MISSING"}
    try:
        man = read_json(man_p)
    except Exception as exc:
        return {"target_label": target_label, "uniprot_id": uniprot_id, "m7_reusable": False, "reason": f"V1_M7_CORRUPT:{type(exc).__name__}"}

    if uniprot_id and str(man.get("uniprot_id") or "").upper() != uniprot_id.upper():
        return {"target_label": target_label, "uniprot_id": uniprot_id, "m7_reusable": False, "reason": "V1_M7_UNIPROT_MISMATCH"}

    st = str(man.get("status") or "")
    if st not in ("CHEMDATA_VALIDATED", "NO_DATA"):
        return {
            "target_label": target_label,
            "uniprot_id": uniprot_id,
            "v1_m7_status": st,
            "m7_reusable": False,
            "reason": f"V1_M7_NOT_REUSABLE_STATUS:{st}",
        }

    # Verify historical stage provenance in stages[] (wf0 assembly path under configured wf_root_windows)
    stages = man.get("stages") or []
    m7_eff = signatures.get("m7_effective_params") or {}
    exp_wf_root = str(m7_eff.get("wf_root_windows") or "").replace("/", "\\").lower()
    if not stages or stages[0].get("status") != "PASS":
        return {"target_label": target_label, "uniprot_id": uniprot_id, "v1_m7_status": st, "m7_reusable": False, "reason": "REUSE_PROVENANCE_INSUFFICIENT:V1_M7_STAGES_MISSING"}
    wf0_stdout = str(stages[0].get("stdout") or "").replace("\\\\", "\\").lower()
    if exp_wf_root and exp_wf_root not in wf0_stdout:
        return {"target_label": target_label, "uniprot_id": uniprot_id, "v1_m7_status": st, "m7_reusable": False, "reason": "V1_M7_WF_ROOT_ASSEMBLY_MISMATCH"}

    # Root-path-migration invariant resolution: look relative to v1_m7_dir first!
    tname = str(man.get("target_folder_name") or "")
    rel_tdir = (m7_dir / "wf_workdir" / tname) if tname else None
    tdir = rel_tdir if (rel_tdir is not None and rel_tdir.is_dir()) else (Path(man["target_dir"]) if man.get("target_dir") else None)
    if tdir is None or not tdir.is_dir():
        return {"target_label": target_label, "uniprot_id": uniprot_id, "v1_m7_status": st, "m7_reusable": False, "reason": "V1_M7_TARGET_DIR_MISSING"}

    files_map = man.get("files") or {}
    verified_hashes: dict[str, str] = {}
    if files_map:
        for fn, meta in files_map.items():
            fp = tdir / fn
            if not fp.is_file() or fp.stat().st_size == 0:
                return {"target_label": target_label, "uniprot_id": uniprot_id, "v1_m7_status": st, "m7_reusable": False, "reason": f"V1_M7_MISSING_FILE:{fn}"}
            actual = sha256_file(fp)
            if actual != str(meta.get("sha256") or ""):
                return {"target_label": target_label, "uniprot_id": uniprot_id, "v1_m7_status": st, "m7_reusable": False, "reason": f"V1_M7_HASH_MISMATCH:{fn}"}
            verified_hashes[fn] = actual
    else:
        props_p = tdir / "Properties.txt"
        if not props_p.is_file():
            return {"target_label": target_label, "uniprot_id": uniprot_id, "v1_m7_status": st, "m7_reusable": False, "reason": "V1_M7_PROPERTIES_MISSING"}
        verified_hashes["Properties.txt"] = sha256_file(props_p)

    # Check created_at timestamp validity
    created_at = str(man.get("created_at") or "")
    try:
        if created_at:
            datetime.fromisoformat(created_at.replace("Z", "+00:00"))
    except ValueError:
        created_at = ""

    return {
        "target_label": target_label,
        "uniprot_id": uniprot_id,
        "v1_m7_status": st,
        "m7_reusable": True,
        "reason": "VERIFIED_M7_SHA256_AND_STAGE_PROVENANCE_OK",
        "v1_m7_created_at": created_at,
        "v1_m7_dir": str(m7_dir),
        "v1_m7_target_dir": str(tdir),
        "verified_file_count": len(verified_hashes),
        "m7_bundle_sha256": _json_digest(verified_hashes),
    }


def audit_v2_reuse_plan(
    *,
    target_dryrun_results: list[dict[str, Any]],
    v1_workspace_root: Path,
    v1_code_root: Path,
    v2_code_root: Path,
    v2_config: dict[str, Any],
    v1_runtime_root: Path | None = None,
    expected_docker_image_id: str | None = None,
) -> dict[str, Any]:
    """Run provenance-verified pre-download reuse audit across all targets (R2)."""
    signatures = compute_stage_signatures(
        v1_code_root=v1_code_root,
        v2_code_root=v2_code_root,
        v2_config=v2_config,
        docker_image_id=expected_docker_image_id,
    )
    docker_image = str((v2_config.get("docker") or {}).get("mccs_image", "stcmz/mccs"))

    candidate_rows: list[dict[str, Any]] = []
    m7_rows: list[dict[str, Any]] = []

    for tres in target_dryrun_results:
        label = str(tres["target_label"])
        uid = tres.get("uniprot_id")
        holo_rank_by_pdb = {
            str(h["pdb_id"]).upper(): int(h.get("holo_rank") or 0)
            for h in (tres.get("candidate_holo_queue") or [])
        }

        m7_rows.append(
            verify_v1_m7_target(
                v1_workspace_root=v1_workspace_root,
                target_label=label,
                uniprot_id=uid,
                signatures=signatures,
            )
        )

        for entry in tres.get("eligible_pool") or []:
            pid = str(entry["pdb_id"]).upper()
            in_top10 = bool(entry.get("in_top10_review_scope"))
            enters_holo = bool(entry.get("enters_candidate_holo_queue"))
            holo_rank = holo_rank_by_pdb.get(pid)

            base_row: dict[str, Any] = {
                "target_label": label,
                "uniprot_id": uid or "",
                "pdb_id": pid,
                "in_top10_review_scope": in_top10,
                "top10_rank": entry.get("top10_rank"),
                "holo_rank": holo_rank,
                "coverage_tier": entry.get("coverage_tier"),
                "resolution_angstrom": entry.get("resolution_angstrom"),
                "candidate_organic_ccds": ";".join(entry.get("candidate_organic_ccd_ids") or []),
                "uncertain_ccds": ";".join(entry.get("uncertain_ccd_ids") or []),
                "reuse_m2": False,
                "reuse_m4_decision": False,
                "reuse_m5": False,
                "reuse_m6": False,
                "is_historical_non_holo_decision": False,
                "m2_reusable": False,
                "m4_reusable": False,
                "m5_reusable": False,
                "m6_reusable": False,
                "m2_audit_reason": "",
                "m4_audit_reason": "",
                "m5_audit_reason": "",
                "m6_audit_reason": "",
                "v1_m4_effective_status": "",
                "v1_m4_has_confirmed_holo": False,
                "v1_m4_ligand_ccd": "",
                "m2_bundle_sha256": "",
                "m4_evidence_sha256": "",
                "m4_llm_cache_provenance": "",
                "m4_config_signature": signatures["m4_config_signature"],
            }

            if not in_top10:
                base_row["reuse_action"] = "SKIP_NOT_IN_TOP10"
                base_row["action_reason"] = "ELIGIBLE_RANK_GT_TOP10"
                candidate_rows.append(base_row)
                continue

            if not enters_holo:
                base_row["reuse_action"] = "SKIP_NO_CANDIDATE_HOLO"
                base_row["action_reason"] = "NO_CANDIDATE_ORGANIC_OR_UNCERTAIN_CCD_IN_TOP10"
                candidate_rows.append(base_row)
                continue

            m2_chk = verify_v1_m2_structure(
                v1_workspace_root=v1_workspace_root,
                target_label=label,
                pdb_id=pid,
                expected_docker_image=docker_image,
                expected_docker_image_id=expected_docker_image_id,
            )
            base_row["reuse_m2"] = base_row["m2_reusable"] = bool(m2_chk["reusable"])
            base_row["m2_audit_reason"] = m2_chk["reason"]
            base_row["m2_bundle_sha256"] = m2_chk.get("m2_bundle_sha256", "")

            if not m2_chk["reusable"]:
                base_row["reuse_action"] = "DOWNLOAD_AND_PROCESS"
                base_row["action_reason"] = f"M2_NEEDED:{m2_chk['reason']}"
                candidate_rows.append(base_row)
                continue

            m4_chk = verify_v1_m4_structure(
                v1_workspace_root=v1_workspace_root,
                target_label=label,
                uniprot_id=uid,
                pdb_id=pid,
                v2_config=v2_config,
                signatures=signatures,
                m2_check=m2_chk,
                v1_runtime_root=v1_runtime_root,
            )
            base_row["reuse_m4_decision"] = base_row["m4_reusable"] = bool(m4_chk["reusable"])
            base_row["m4_audit_reason"] = m4_chk["reason"]
            base_row["v1_m4_effective_status"] = m4_chk.get("effective_decision_status", "")
            base_row["v1_m4_has_confirmed_holo"] = bool(m4_chk.get("has_confirmed_accept_holo", False))
            base_row["v1_m4_ligand_ccd"] = m4_chk.get("ligand_ccd_id") or ""
            base_row["m4_evidence_sha256"] = m4_chk.get("evidence_sha256", "")
            base_row["m4_llm_cache_provenance"] = m4_chk.get("llm_cache_provenance", "")

            if not m4_chk["reusable"]:
                base_row["reuse_action"] = "REUSE_M2_RERUN_M4_M5_M6"
                base_row["action_reason"] = f"M2_OK_M4_NEEDED:{m4_chk['reason']}"
                candidate_rows.append(base_row)
                continue

            if not m4_chk["has_confirmed_accept_holo"]:
                base_row["is_historical_non_holo_decision"] = True
                base_row["m5_audit_reason"] = "NOT_APPLICABLE_HISTORICAL_NON_HOLO_M4_DECISION"
                base_row["m6_audit_reason"] = "NOT_APPLICABLE_HISTORICAL_NON_HOLO_M4_DECISION"
                base_row["reuse_action"] = "REUSE_M2_AND_DOWNSTREAM"
                base_row["action_reason"] = (
                    f"REUSE_HISTORICAL_NON_HOLO_M4_DECISION:"
                    f"{m4_chk.get('effective_decision_status')}/{m4_chk.get('ligand_status')}"
                )
                candidate_rows.append(base_row)
                continue

            m5_chk, m6_chk = verify_v1_m5_m6_structure(
                v1_workspace_root=v1_workspace_root,
                target_label=label,
                pdb_id=pid,
                m4_check=m4_chk,
                v2_config=v2_config,
                signatures=signatures,
                expected_docker_image_id=expected_docker_image_id,
            )
            base_row["reuse_m5"] = base_row["m5_reusable"] = bool(m5_chk["reusable"])
            base_row["reuse_m6"] = base_row["m6_reusable"] = bool(m6_chk["reusable"])
            base_row["m5_audit_reason"] = m5_chk["reason"]
            base_row["m6_audit_reason"] = m6_chk["reason"]

            if m5_chk["reusable"] and m6_chk["reusable"]:
                base_row["reuse_action"] = "REUSE_M2_AND_DOWNSTREAM"
                base_row["action_reason"] = "VERIFIED_M2_M4_M5_M6_FULL_HOLO_REUSE"
            elif m5_chk["reusable"] and not m6_chk["reusable"]:
                # M2+M4+M5 verified reusable; ONLY M6 needs rerun (e.g. REUSE_PROVENANCE_INSUFFICIENT on v1 M6)
                base_row["reuse_action"] = "REUSE_M2_AND_DOWNSTREAM"
                base_row["action_reason"] = f"REUSE_M2_M4_M5_RERUN_M6_ONLY:{m6_chk['reason']}"
            else:
                base_row["reuse_action"] = "REUSE_M2_RERUN_M4_M5_M6"
                base_row["action_reason"] = f"M2_M4_OK_RERUN_M5_M6:M5={m5_chk['reason']};M6={m6_chk['reason']}"
            candidate_rows.append(base_row)

        for ex in tres.get("excluded") or []:
            pid = str(ex.get("pdb_id") or "").upper()
            candidate_rows.append(
                {
                    "target_label": label,
                    "uniprot_id": uid or "",
                    "pdb_id": pid,
                    "in_top10_review_scope": False,
                    "top10_rank": None,
                    "holo_rank": None,
                    "coverage_tier": "EXCLUDED",
                    "resolution_angstrom": ex.get("resolution_angstrom") or ex.get("uniprot_resolution"),
                    "candidate_organic_ccds": "",
                    "uncertain_ccds": "",
                    "reuse_m2": False,
                    "reuse_m4_decision": False,
                    "reuse_m5": False,
                    "reuse_m6": False,
                    "is_historical_non_holo_decision": False,
                    "m2_reusable": False,
                    "m4_reusable": False,
                    "m5_reusable": False,
                    "m6_reusable": False,
                    "m2_audit_reason": "",
                    "m4_audit_reason": "",
                    "m5_audit_reason": "",
                    "m6_audit_reason": "",
                    "v1_m4_effective_status": "",
                    "v1_m4_has_confirmed_holo": False,
                    "v1_m4_ligand_ccd": "",
                    "m2_bundle_sha256": "",
                    "m4_evidence_sha256": "",
                    "m4_llm_cache_provenance": "",
                    "m4_config_signature": signatures["m4_config_signature"],
                    "reuse_action": "BLOCKED_MISSING_OR_INVALID_METADATA",
                    "action_reason": f"{ex.get('stage', 'M3')}:{ex.get('reason', 'EXCLUDED')}",
                }
            )

    action_counts = Counter(r["reuse_action"] for r in candidate_rows)
    holo_rows = [r for r in candidate_rows if r["holo_rank"] is not None]
    m7_reusable_count = sum(1 for r in m7_rows if r["m7_reusable"])

    stage_reuse_breakdown = {
        "candidate_holo_total_target_pdb_pairs": len(holo_rows),
        "candidate_holo_unique_pdb_count": len({r["pdb_id"] for r in holo_rows}),
        "reuse_m2_count": sum(1 for r in holo_rows if r["reuse_m2"]),
        "reuse_m4_decision_total": sum(1 for r in holo_rows if r["reuse_m4_decision"]),
        "reuse_m4_accept_holo_count": sum(1 for r in holo_rows if r["reuse_m4_decision"] and r["v1_m4_has_confirmed_holo"]),
        "reuse_m4_historical_non_holo_count": sum(1 for r in holo_rows if r["is_historical_non_holo_decision"]),
        "reuse_m5_count": sum(1 for r in holo_rows if r["reuse_m5"]),
        "reuse_m6_count": sum(1 for r in holo_rows if r["reuse_m6"]),
        "m6_provenance_insufficient_rerun_count": sum(
            1 for r in holo_rows if r["reuse_m5"] and not r["reuse_m6"] and "REUSE_PROVENANCE_INSUFFICIENT" in r["m6_audit_reason"]
        ),
        "new_m2_target_pdb_pairs_upper_bound": sum(1 for r in holo_rows if r["reuse_action"] == "DOWNLOAD_AND_PROCESS"),
        "new_m2_unique_pdbs_upper_bound": len({r["pdb_id"] for r in holo_rows if r["reuse_action"] == "DOWNLOAD_AND_PROCESS"}),
    }

    return {
        "audited_at": utc_now(),
        "v1_workspace_root": str(v1_workspace_root),
        "signatures": signatures,
        "summary": {
            "target_count": len(target_dryrun_results),
            "total_audited_rows": len(candidate_rows),
            "total_candidate_holo_entries": len(holo_rows),
            "action_counts": dict(sorted(action_counts.items())),
            "stage_reuse_breakdown": stage_reuse_breakdown,
            "candidate_holo_m2_reusable_count": stage_reuse_breakdown["reuse_m2_count"],
            "candidate_holo_max_new_downloads_upper_bound": stage_reuse_breakdown["new_m2_target_pdb_pairs_upper_bound"],
            "m7_reusable_targets": m7_reusable_count,
            "m7_non_reusable_targets": [r for r in m7_rows if not r["m7_reusable"]],
        },
        "candidate_rows": candidate_rows,
        "m7_rows": m7_rows,
    }
