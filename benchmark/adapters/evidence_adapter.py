"""Prompt message builders for Mode A (uniform open retrieval), Mode B (evidence-anchored),
and Mode A-Native (native web-search blind probe).

All three modes enforce the exact same `m4_decision.schema.json` v1.0 output contract.
"""

from __future__ import annotations

import hashlib
import json
from typing import Any

from common.io_utils import project_root

PROMPTS_DIR = project_root() / "benchmark" / "prompts"


def load_prompt_template(mode: str, version: str = "v1.0") -> tuple[str, str]:
    """Return (prompt_text, prompt_sha256) for mode in {'mode_a', 'mode_b', 'mode_a_native'}."""
    path = PROMPTS_DIR / f"{mode}_{version}.md"
    text = path.read_text(encoding="utf-8")
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    return text, digest


def _compact_mode_b_evidence(evidence: dict[str, Any]) -> dict[str, Any]:
    """Produce a compact, zero-coordinate JSON view of the deterministic Evidence Package."""
    lit = evidence.get("literature") or {}
    compact_lit = {
        "pmid": lit.get("pmid"),
        "pmcid": lit.get("pmcid"),
        "doi": lit.get("doi"),
        "journal": lit.get("journal"),
        "year": lit.get("year"),
        "title": lit.get("title"),
        "text_availability": lit.get("text_availability", "NO_FULLTEXT"),
        "abstract": (lit.get("abstract") or "")[:2000] if lit.get("abstract") else None,
        "passages": [
            {
                "passage_id": p.get("passage_id"),
                "section": p.get("section"),
                "text": (p.get("text") or "")[:750],
            }
            for p in (lit.get("passages") or [])[:5]
        ],
    }

    compact_chains = []
    for c in evidence.get("protein_chain_files") or []:
        compact_chains.append(
            {
                "filename": c["filename"],
                "chain_id": c["chain_id"],
                "residue_count": c["residue_count"],
                "is_short_peptide": c["is_short_peptide"],
                "maps_to_target_uniprot": c["maps_to_target_uniprot"],
                "explicit_target_residue_count": c["explicit_target_residue_count"],
                "detected_fusion_uniprot_ids": c["detected_fusion_uniprot_ids"],
                "other_uniprot_ids": c["other_uniprot_ids"],
                "entity_description": c["entity_description"],
                "sifts_uniprot_names": sorted(
                    {
                        f"{m.get('uniprot_id')}:{m.get('uniprot_name')}({m.get('unp_start')}-{m.get('unp_end')})"
                        for m in (c.get("sifts_mappings") or [])
                    }
                ),
            }
        )

    compact_comps = []
    for comp in evidence.get("component_files") or []:
        compact_comps.append(
            {
                "filename": comp["filename"],
                "chain_id": comp["chain_id"],
                "component_id": comp["component_id"],
                "res_seq_hint": comp["res_seq_hint"],
                "heavy_atom_count": comp["heavy_atom_count"],
                "carbon_count": comp["carbon_count"],
                "preliminary_class": comp["preliminary_class"],
                "ccd_name": comp.get("ccd_name", ""),
                "ccd_type": comp.get("ccd_type", ""),
                "formula_weight": comp.get("formula_weight"),
                "max_contacted_residues_5A": comp.get("max_contacted_residues_5A", 0),
                "min_distance_angstrom": comp.get("min_distance_angstrom"),
                "contacts_by_chain": [
                    {
                        "chain_id": cc["chain_id"],
                        "contacted_residue_count_5A": cc["contacted_residue_count_5A"],
                        "min_distance_angstrom": cc["min_distance_angstrom"],
                        "sample_contact_residues": cc["sample_contact_residues"][:8],
                    }
                    for cc in (comp.get("contacts_by_chain") or [])
                ],
                "covalent_links": comp.get("covalent_links") or [],
            }
        )

    return {
        "case_id": evidence["case_id"],
        "pdb_id": evidence["pdb_id"],
        "target_label": evidence["target_label"],
        "target_uniprot_id": evidence["target_uniprot_id"],
        "rcsb_metadata": evidence.get("rcsb_metadata") or {},
        "biological_assemblies": (evidence.get("biological_assemblies") or [])[:4],
        "protein_chain_files": compact_chains,
        "inter_chain_contacts": (evidence.get("inter_chain_contacts") or [])[:12],
        "component_files": compact_comps,
        "covalent_links": (evidence.get("covalent_links") or [])[:12],
        "engineered_mutations": (evidence.get("engineered_mutations") or [])[:20],
        "complexity_signals": evidence.get("complexity_signals") or [],
        "whitelist": evidence.get("whitelist") or {},
        "primary_literature": compact_lit,
    }


def _messages_hash(messages: list[dict[str, str]]) -> str:
    return hashlib.sha256(
        json.dumps(messages, sort_keys=True, ensure_ascii=False).encode("utf-8")
    ).hexdigest()


def build_mode_a_messages(
    *,
    case: dict[str, Any],
    mode_a_retrieval: dict[str, Any],
    prompt_version: str = "v1.0",
) -> tuple[list[dict[str, str]], str, str]:
    sys_prompt, prompt_sha = load_prompt_template("mode_a", prompt_version)
    user_payload = {
        "case_id": case["case_id"],
        "pdb_id": case["pdb_id"],
        "target_label": case["target_label"],
        "target_uniprot_id": case["target_uniprot_id"],
        "decision_source": "LLM_MODE_A",
        "rcsb_basic": mode_a_retrieval.get("rcsb_basic") or {},
        "m2_filenames": mode_a_retrieval.get("m2_filenames") or {},
        "open_retrieval_snippets": mode_a_retrieval.get("open_retrieval_snippets") or [],
    }
    messages = [
        {"role": "system", "content": sys_prompt},
        {
            "role": "user",
            "content": (
                "Produce the `m4_decision.json` object for the following structure using ONLY "
                "filenames present in `m2_filenames`.\n"
                + json.dumps(user_payload, ensure_ascii=False, separators=(",", ":"))
            ),
        },
    ]
    return messages, _messages_hash(messages), prompt_sha


def build_mode_b_messages(
    *,
    case: dict[str, Any],
    evidence: dict[str, Any],
    prompt_version: str = "v1.0",
) -> tuple[list[dict[str, str]], str, str]:
    sys_prompt, prompt_sha = load_prompt_template("mode_b", prompt_version)
    compact_ev = _compact_mode_b_evidence(evidence)
    compact_ev["decision_source"] = "LLM_MODE_B"
    messages = [
        {"role": "system", "content": sys_prompt},
        {
            "role": "user",
            "content": (
                "Analyze this verified zero-coordinate structural and primary-literature Evidence Package "
                "and emit a single strict `m4_decision.json` object.\n"
                + json.dumps(compact_ev, ensure_ascii=False, separators=(",", ":"))
            ),
        },
    ]
    return messages, _messages_hash(messages), prompt_sha


def build_mode_a_native_messages(
    *,
    case: dict[str, Any],
    evidence: dict[str, Any],
    prompt_version: str = "v1.0",
) -> tuple[list[dict[str, str]], str, str]:
    sys_prompt, prompt_sha = load_prompt_template("mode_a_native", prompt_version)
    wl = evidence.get("whitelist") or {}
    user_payload = {
        "case_id": case["case_id"],
        "pdb_id": case["pdb_id"],
        "target_label": case["target_label"],
        "target_uniprot_id": case["target_uniprot_id"],
        "decision_source": "LLM_MODE_A_NATIVE",
        "m2_filenames": {
            "protein_chain_files": list(wl.get("protein_chain_files") or []),
            "component_files": list(wl.get("component_files") or []),
        },
    }
    messages = [
        {"role": "system", "content": sys_prompt},
        {
            "role": "user",
            "content": (
                "Use web search to look up this PDB structure and emit the `m4_decision.json` object "
                "using ONLY filenames from `m2_filenames`.\n"
                + json.dumps(user_payload, ensure_ascii=False, separators=(",", ":"))
            ),
        },
    ]
    return messages, _messages_hash(messages), prompt_sha
