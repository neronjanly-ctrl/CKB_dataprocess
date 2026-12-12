"""Deterministic PDB Structure Synthesizer driven by validated `m4_decision.json`.

Guarantees (CKB_DataProcess_LLM v0.3 Section 0.2 & 8.4):
- Atomic coordinates come 100% verbatim from verified M2 split files / mmCIF — NEVER from an LLM.
- Supports multi-chain receptors (e.g., HLA-DRA + HLA-DRB1 heterodimer groove) with canonical
  inter-chain `TER` records, monotonic atom serial renumbering, and `chain_res_map.json`.
- Supports SIFTS-guided chimeric fusion tag stripping on target chains (e.g., GPCR-BRIL / T4L).
- Optionally merges retained essential cofactors / catalytic metals into `AminoAcids.pdb`.
- Outputs backward-compatible `decisions/` and `output/` files consumable by existing M5/M6/M8.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import gemmi

from common.io_utils import atomic_copy, atomic_write_text, sha256_file, utc_now, write_json
from M4.decision_validator import validate_m4_decision
from M4.evidence_collector import _extract_sifts_chain_summary


def _reformat_serial(line: str, serial: int) -> str:
    """Safely update PDB columns 7-11 (atom serial) without disturbing coordinates or fixed widths."""
    padded = line.ljust(80)
    serial_str = f"{serial % 100000:5d}"
    return (padded[:6] + serial_str + padded[11:]).rstrip()


def _parse_pdb_atom_lines(pdb_path: Path) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for raw in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        rec = raw[:6].strip()
        if rec not in ("ATOM", "HETATM") or len(raw) < 54:
            continue
        res_name = raw[17:20].strip()
        chain_id = raw[21:22].strip()
        res_seq_raw = raw[22:26].strip()
        icode = raw[26:27].strip()
        try:
            res_seq = int(res_seq_raw)
        except ValueError:
            res_seq = None
        records.append(
            {
                "line": raw,
                "rec": rec,
                "res_name": res_name,
                "chain_id": chain_id,
                "res_seq": res_seq,
                "res_seq_raw": res_seq_raw,
                "icode": icode,
            }
        )
    return records


def synthesize_from_decision(
    *,
    decision: dict[str, Any],
    evidence_package: dict[str, Any],
    m2_pdb_dir: Path,
    struct_out_dir: Path,
    cache_dir: Path,
    rank: int = 1,
    include_retained_hetatm_in_pdb: bool = True,
    strip_chimeric_fusion_tags: bool = True,
    allow_needs_review_synthesis: bool = True,
) -> dict[str, Any]:
    """Validate `m4_decision.json` and deterministically synthesize M4 outputs."""
    validation = validate_m4_decision(decision, evidence_package)
    struct_out_dir.mkdir(parents=True, exist_ok=True)
    decisions_dir = struct_out_dir / "decisions"
    output_dir = struct_out_dir / "output"
    decisions_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    write_json(decisions_dir / "m4_decision.json", decision)
    write_json(decisions_dir / "validation_report.json", validation)

    pdb_id = str(evidence_package["pdb_id"]).upper()
    target_acc = evidence_package.get("target_uniprot_id")
    eff_status = validation["effective_decision_status"]

    if eff_status == "REJECT" or (eff_status == "NEEDS_REVIEW" and not allow_needs_review_synthesis):
        fail_rec = {
            "pdb_id": pdb_id,
            "rank": rank,
            "status": f"BLOCKED_{eff_status}",
            "effective_decision_status": eff_status,
            "validation": validation,
        }
        write_json(decisions_dir / "structure_decision.json", fail_rec)
        return fail_rec

    # Load residue-level SIFTS map for fusion stripping on chimeric target chains
    res_uniprot_map: dict[tuple[str, int], set[str]] = {}
    if strip_chimeric_fusion_tags and target_acc:
        cif_path = cache_dir / "mmcif" / f"{pdb_id}.cif"
        pdbe_path = cache_dir / "pdbe" / f"{pdb_id}.json"
        if cif_path.is_file() and pdbe_path.is_file():
            import json

            doc = gemmi.cif.read_file(str(cif_path))
            pdbe_json = json.loads(pdbe_path.read_text(encoding="utf-8"))
            res_uniprot_map, _ = _extract_sifts_chain_summary(doc.sole_block(), pdbe_json, pdb_id)

    prot_meta_by_file = {
        c["filename"]: c for c in (evidence_package.get("protein_chain_files") or [])
    }

    # 1. Assemble deterministic multi-chain AminoAcids.pdb + chain_res_map.json
    out_lines: list[str] = []
    chain_res_map: list[dict[str, Any]] = []
    serial = 0
    selected_chains: list[str] = []
    stripped_fusion_count = 0

    for chain_file in decision.get("receptor_chain_files") or []:
        src_path = m2_pdb_dir / chain_file
        meta = prot_meta_by_file.get(chain_file) or {}
        chain_id = str(meta.get("chain_id") or chain_file.split("_")[0])
        is_chimeric_target = bool(
            meta.get("maps_to_target_uniprot") and meta.get("detected_fusion_uniprot_ids")
        )
        atoms = _parse_pdb_atom_lines(src_path)
        if not atoms:
            continue

        selected_chains.append(chain_id)
        seen_res_in_chain: set[tuple[str, Any, str]] = set()
        last_rec: dict[str, Any] | None = None

        for a in atoms:
            if is_chimeric_target and strip_chimeric_fusion_tags and target_acc and a["res_seq"] is not None:
                mapped = res_uniprot_map.get((a["chain_id"] or chain_id, a["res_seq"]), set())
                if mapped and target_acc not in mapped:
                    stripped_fusion_count += 1
                    continue
            serial += 1
            out_lines.append(_reformat_serial(a["line"], serial))
            last_rec = a
            rkey = (a["chain_id"] or chain_id, a["res_seq"], a["icode"])
            if rkey not in seen_res_in_chain:
                seen_res_in_chain.add(rkey)
                chain_res_map.append(
                    {
                        "source_file": chain_file,
                        "chain_id": rkey[0],
                        "res_seq": rkey[1],
                        "icode": rkey[2],
                        "res_name": a["res_name"],
                        "record_type": "POLYMER",
                    }
                )

        if last_rec is not None:
            serial += 1
            ter_line = (
                f"TER   {serial % 100000:5d}      {last_rec['res_name']:>3s} "
                f"{(last_rec['chain_id'] or chain_id):1s}{last_rec['res_seq_raw']:>4s}{last_rec['icode']:1s}"
            )
            out_lines.append(ter_line.rstrip())

    # 2. Optionally append retained essential cofactors / catalytic metals as HETATM
    retained_meta: list[dict[str, Any]] = []
    for item in decision.get("retain_in_receptor_components") or []:
        fn = str(item["filename"])
        src_comp = m2_pdb_dir / fn
        atoms = _parse_pdb_atom_lines(src_comp)
        retained_meta.append(
            {
                **item,
                "included_in_amino_acids_pdb": include_retained_hetatm_in_pdb,
                "atom_count": len(atoms),
            }
        )
        if not include_retained_hetatm_in_pdb or not atoms:
            continue
        seen_het: set[tuple[str, Any, str]] = set()
        for a in atoms:
            serial += 1
            out_lines.append(_reformat_serial(a["line"], serial))
            rkey = (a["chain_id"], a["res_seq"], a["icode"])
            if rkey not in seen_het:
                seen_het.add(rkey)
                chain_res_map.append(
                    {
                        "source_file": fn,
                        "chain_id": rkey[0],
                        "res_seq": rkey[1],
                        "icode": rkey[2],
                        "res_name": a["res_name"],
                        "record_type": "RETAINED_COMPONENT",
                    }
                )

    if serial == 0:
        fail_rec = {
            "pdb_id": pdb_id,
            "rank": rank,
            "status": "BLOCKED_EMPTY_RECEPTOR_ATOMS",
            "effective_decision_status": eff_status,
            "validation": validation,
        }
        write_json(decisions_dir / "structure_decision.json", fail_rec)
        return fail_rec

    out_lines.append("END")
    aa_pdb_path = output_dir / "AminoAcids.pdb"
    atomic_write_text(aa_pdb_path, "\n".join(out_lines) + "\n")
    write_json(output_dir / "chain_res_map.json", chain_res_map)
    if retained_meta:
        write_json(output_dir / "retained_components.json", retained_meta)

    # 3. Emit conditional Ligand.pdb (strictly copied verbatim from verified M2 split file)
    lig_obj = decision.get("ligand_component_file")
    lig_pdb_path: Path | None = None
    comp_meta_by_file = {
        c["filename"]: c for c in (evidence_package.get("component_files") or [])
    }
    if isinstance(lig_obj, dict) and lig_obj.get("filename"):
        lig_fn = str(lig_obj["filename"])
        lig_src = m2_pdb_dir / lig_fn
        lig_pdb_path = output_dir / "Ligand.pdb"
        atomic_copy(lig_src, lig_pdb_path)
        lig_status = "CONFIRMED"
        write_json(
            output_dir / "ligand_metadata.json",
            {**lig_obj, "evidence": comp_meta_by_file.get(lig_fn)},
        )
    else:
        lig_status = "NO_CONFIRMED_COCRYSTAL_LIGAND"

    # 4. Emit pocket_evidence.json (retains peptide/probe paths for M5 resproto evolution)
    pocket_evidence_records: list[dict[str, Any]] = []
    for pe in decision.get("pocket_evidence_files") or []:
        fn = str(pe["filename"])
        src_pe = m2_pdb_dir / fn
        pocket_evidence_records.append(
            {
                **pe,
                "source_path": str(src_pe.resolve()) if src_pe.is_file() else None,
                "evidence_summary": comp_meta_by_file.get(fn) or prot_meta_by_file.get(fn),
            }
        )
    write_json(
        output_dir / "pocket_evidence.json",
        {
            "pdb_id": pdb_id,
            "site_evidence_tier": decision.get("site_evidence_tier"),
            "structure_state": decision.get("structure_state"),
            "pocket_evidence_files": pocket_evidence_records,
        },
    )

    # 5. Emit backward-compatible M4 manifests consumable by existing M5 / M6 / M8
    receptor_decision = {
        "pdb_id": pdb_id,
        "target_uniprot_id": target_acc,
        "status": "CONFIRMED",
        "selected_chain_id": "+".join(selected_chains),
        "selected_chain_ids": selected_chains,
        "receptor_chain_files": decision.get("receptor_chain_files") or [],
        "retained_components": retained_meta,
        "stripped_fusion_atom_count": stripped_fusion_count,
        "decision_source": decision.get("decision_source"),
        "effective_decision_status": eff_status,
    }
    ligand_decision = {
        "pdb_id": pdb_id,
        "status": lig_status,
        "selected_ligand": lig_obj,
        "pocket_evidence_files": decision.get("pocket_evidence_files") or [],
    }
    structure_decision = {
        "pdb_id": pdb_id,
        "rank": rank,
        "resolution_angstrom": (evidence_package.get("rcsb_metadata") or {}).get(
            "resolution_angstrom"
        ),
        "status": "COMPLETED",
        "receptor_status": "CONFIRMED",
        "ligand_status": lig_status,
        "selected_chain_id": "+".join(selected_chains),
        "selected_chain_ids": selected_chains,
        "decision_source": decision.get("decision_source"),
        "effective_decision_status": eff_status,
        "site_evidence_tier": decision.get("site_evidence_tier"),
        "structure_state": decision.get("structure_state"),
        "scientific_warnings": decision.get("scientific_warnings") or [],
        "needs_human_review": eff_status == "NEEDS_REVIEW",
        "synthesized_at": utc_now(),
        "amino_acids_pdb": {
            "path": str(aa_pdb_path.resolve()),
            "sha256": sha256_file(aa_pdb_path),
            "size_bytes": aa_pdb_path.stat().st_size,
        },
        "ligand_pdb": (
            {
                "path": str(lig_pdb_path.resolve()),
                "sha256": sha256_file(lig_pdb_path),
                "size_bytes": lig_pdb_path.stat().st_size,
                "component_id": lig_obj["component_id"],
                "ccd_name": (comp_meta_by_file.get(lig_obj["filename"]) or {}).get("ccd_name"),
            }
            if lig_pdb_path is not None and isinstance(lig_obj, dict)
            else None
        ),
    }

    write_json(decisions_dir / "receptor_decision.json", receptor_decision)
    write_json(decisions_dir / "ligand_decision.json", ligand_decision)
    write_json(decisions_dir / "structure_decision.json", structure_decision)
    return structure_decision
