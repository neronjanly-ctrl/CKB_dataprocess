"""M4 receptor & co-crystal ligand curation with homooligomer symmetry resolution and fusion stripping."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import gemmi

from common.io_utils import (
    atomic_copy,
    atomic_write_text,
    http_get_bytes,
    http_get_json,
    read_json,
    sha256_file,
    utc_now,
    write_json,
)

EXCLUDED_COMP_IDS = {
    # Water & inorganic ions
    "HOH",
    "DOD",
    "WAT",
    "CL",
    "NA",
    "MG",
    "ZN",
    "CA",
    "K",
    "MN",
    "FE",
    "FE2",
    "NI",
    "CU",
    "CO",
    "IOD",
    "BR",
    "F",
    "LI",
    "RB",
    "CS",
    "SR",
    "BA",
    "CD",
    "HG",
    "SO4",
    "PO4",
    "NO3",
    "CO3",
    "AZI",
    "SCN",
    "CAC",
    "ARS",
    "SE4",
    "WO4",
    "VO4",
    "ALF",
    "BEF",
    # Crystallization buffers, solvents, cryoprotectants, PEGs
    "EDO",
    "GOL",
    "PEG",
    "PGE",
    "1PE",
    "P6G",
    "2PE",
    "PE4",
    "PG4",
    "TEG",
    "DMS",
    "ACT",
    "FMT",
    "TRS",
    "EPE",
    "MES",
    "CIT",
    "MPD",
    "BME",
    "DTT",
    "URE",
    "IPA",
    "EOH",
    "MOH",
    "ACN",
    "IMD",
    "BIS",
    "BIC",
    "TLA",
    "TAR",
    "SIN",
    "MLI",
    "MLT",
    "SUC",
    "B3P",
    "C8E",
    "PG0",
    # Glycans / post-translational sugars
    "NAG",
    "NDG",
    "BMA",
    "MAN",
    "FUC",
    "GAL",
    "GLC",
    "BGC",
    "SIA",
    "XYS",
    # Lipids / membrane detergents
    "CLR",
    "OLC",
    "OLA",
    "OLB",
    "PLM",
    "STE",
    "MYR",
    "BOG",
    "LMT",
    "DAO",
    "SDS",
    "LDA",
    "PCW",
}

BUFFER_LIPID_KEYWORDS = (
    "polyethylene glycol",
    "ethylene glycol",
    "glycerol",
    "cholester",
    "monoolein",
    "oleoyl",
    "palmitoyl",
    "maltoside",
    "glucoside",
    "hepes",
    "tris(",
    "sulfate",
    "phosphate",
    "acetate",
    "citrate",
    "tartrate",
    "formate",
    "malonate",
)


def _parse_pdb_atoms(pdb_path: Path) -> list[dict[str, Any]]:
    atoms: list[dict[str, Any]] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        if len(line) < 54:
            continue
        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue
        atom_name = line[12:16].strip()
        res_name = line[17:20].strip()
        chain_id = line[21:22].strip()
        res_seq_raw = line[22:26].strip()
        icode = line[26:27].strip()
        elem = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not elem:
            elem = "".join(ch for ch in atom_name if ch.isalpha())[:1].upper()
        try:
            res_seq = int(res_seq_raw)
        except ValueError:
            res_seq = None
        atoms.append(
            {
                "line": line,
                "rec": rec,
                "atom_name": atom_name,
                "res_name": res_name,
                "chain_id": chain_id,
                "res_seq": res_seq,
                "res_seq_raw": res_seq_raw,
                "icode": icode,
                "x": x,
                "y": y,
                "z": z,
                "element": elem,
            }
        )
    return atoms


def _sifts_residue_uniprot_map(
    cif_path: Path,
    pdbe_json: dict[str, Any],
    pdb_id: str,
) -> dict[tuple[str, int], set[str]]:
    """Build (auth_asym_id, auth_seq_id) -> set of UniProt accessions using mmCIF + PDBe SIFTS."""
    doc = gemmi.cif.read_file(str(cif_path))
    block = doc.sole_block()

    # Map (entity_id, label_asym_id, label_seq_id) -> (auth_asym_id, auth_seq_id)
    scheme_tbl = block.find(
        "_pdbx_poly_seq_scheme.",
        ["asym_id", "entity_id", "seq_id", "pdb_strand_id", "pdb_seq_num"],
    )
    label_to_auth: dict[tuple[str, int], tuple[str, int]] = {}
    for row in scheme_tbl:
        asym = gemmi.cif.as_string(row[0]).strip()
        seq_str = gemmi.cif.as_string(row[2]).strip()
        auth_ch = gemmi.cif.as_string(row[3]).strip()
        auth_num_str = gemmi.cif.as_string(row[4]).strip()
        if seq_str in ("", ".", "?") or auth_num_str in ("", ".", "?"):
            continue
        try:
            label_to_auth[(asym, int(seq_str))] = (auth_ch, int(auth_num_str))
        except ValueError:
            continue

    entry = pdbe_json.get(pdb_id.lower()) or pdbe_json.get(pdb_id.upper()) or {}
    uni_block = entry.get("UniProt") or {}
    auth_map: dict[tuple[str, int], set[str]] = {}
    for acc, info in uni_block.items():
        acc_u = acc.upper()
        for m in info.get("mappings", []):
            asym = str(m.get("struct_asym_id") or "").strip()
            auth_ch = str(m.get("chain_id") or "").strip()
            start = (m.get("start") or {}).get("residue_number")
            end = (m.get("end") or {}).get("residue_number")
            if isinstance(start, int) and isinstance(end, int) and asym:
                for lseq in range(min(start, end), max(start, end) + 1):
                    mapped_auth = label_to_auth.get((asym, lseq))
                    if mapped_auth:
                        auth_map.setdefault(mapped_auth, set()).add(acc_u)
            else:
                a_start = (m.get("start") or {}).get("author_residue_number")
                a_end = (m.get("end") or {}).get("author_residue_number")
                if isinstance(a_start, int) and isinstance(a_end, int) and auth_ch:
                    for aseq in range(min(a_start, a_end), max(a_start, a_end) + 1):
                        auth_map.setdefault((auth_ch, aseq), set()).add(acc_u)
    return auth_map


def _evaluate_ligand_candidate(
    comp_file: Path,
    comp_meta: dict[str, Any],
    receptor_atoms: list[dict[str, Any]],
    cache_dir: Path,
) -> dict[str, Any]:
    comp_id = str(comp_meta.get("component_id") or "").upper()
    lig_atoms = _parse_pdb_atoms(comp_file)
    heavy_atoms = [a for a in lig_atoms if a["element"] != "H"]
    carbon_count = sum(1 for a in heavy_atoms if a["element"] == "C")

    base = {
        "filename": comp_file.name,
        "component_id": comp_id,
        "chain_id": comp_meta.get("chain_id"),
        "heavy_atom_count": len(heavy_atoms),
        "carbon_count": carbon_count,
    }
    if comp_id in EXCLUDED_COMP_IDS:
        return {**base, "role": "EXCLUDED_SOLVENT_ION_BUFFER", "eligible": False}
    if len(heavy_atoms) < 10 or carbon_count == 0:
        return {**base, "role": "SMALL_ADDITIVE_OR_ION", "eligible": False}

    ccd_name = ""
    ccd_type = ""
    ccd_fw: float | None = None
    try:
        ccd_url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}"
        ccd_data, _ = http_get_json(
            ccd_url, cache_dir=cache_dir / "ccd", cache_key=f"{comp_id}.json"
        )
        chem_comp = ccd_data.get("chem_comp") or {}
        ccd_name = str(chem_comp.get("name") or "")
        ccd_type = str(chem_comp.get("type") or "")
        if chem_comp.get("formula_weight") is not None:
            ccd_fw = float(chem_comp["formula_weight"])
    except Exception:
        pass

    low_name = ccd_name.lower()
    if any(kw in low_name for kw in BUFFER_LIPID_KEYWORDS):
        return {**base, "ccd_name": ccd_name, "role": "BUFFER_OR_LIPID_BY_NAME", "eligible": False}
    if "peptide" in ccd_type.lower() or "saccharide" in ccd_type.lower():
        return {**base, "ccd_name": ccd_name, "role": "POLYMER_OR_SACCHARIDE", "eligible": False}

    # Compute spatial contacts to retained target receptor heavy atoms
    rec_heavy = [a for a in receptor_atoms if a["element"] != "H"]
    contacted_residues_4_5a: set[tuple[str, Any, str]] = set()
    min_dist = math.inf
    atom_pairs_4a = 0
    for la in heavy_atoms:
        lx, ly, lz = la["x"], la["y"], la["z"]
        for ra in rec_heavy:
            dx = lx - ra["x"]
            if abs(dx) > 4.5:
                continue
            dy = ly - ra["y"]
            if abs(dy) > 4.5:
                continue
            dz = lz - ra["z"]
            if abs(dz) > 4.5:
                continue
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            if d < min_dist:
                min_dist = d
            if d <= 4.5:
                contacted_residues_4_5a.add((ra["chain_id"], ra["res_seq"], ra["icode"]))
            if d <= 4.0:
                atom_pairs_4a += 1

    buried = len(contacted_residues_4_5a) >= 4 and min_dist <= 4.2
    return {
        **base,
        "ccd_name": ccd_name,
        "ccd_type": ccd_type,
        "formula_weight": ccd_fw,
        "role": "PHARMACOLOGICAL_LIGAND" if buried else "PERIPHERAL_NONPOLYMER",
        "contacted_receptor_residues_4_5A": len(contacted_residues_4_5a),
        "atom_pairs_4A": atom_pairs_4a,
        "min_distance_angstrom": round(min_dist, 3) if math.isfinite(min_dist) else None,
        "eligible": buried,
        "source_path": str(comp_file),
    }


def _curate_structure_deterministic(
    *,
    target_label: str,
    uniprot_id: str | None,
    selected_entry: dict[str, Any],
    struct_out_dir: Path,
    cache_dir: Path,
    min_domain_residues: int = 50,
) -> dict[str, Any]:
    pdb_id = selected_entry["pdb_id"]
    m2_root = Path(selected_entry["m2_root"])
    m2_files = selected_entry["m2_files"]
    struct_out_dir.mkdir(parents=True, exist_ok=True)
    decisions_dir = struct_out_dir / "decisions"
    output_dir = struct_out_dir / "output"
    decisions_dir.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Download & cache mmCIF + PDBe SIFTS for residue-level UniProt & fusion stripping
    cif_bytes, _ = http_get_bytes(
        f"https://files.rcsb.org/download/{pdb_id}.cif",
        cache_dir=cache_dir / "mmcif",
        cache_key=f"{pdb_id}.cif",
        timeout=60,
        retries=3,
    )
    cif_path = cache_dir / "mmcif" / f"{pdb_id}.cif"
    if not cif_path.is_file():
        cif_path.parent.mkdir(parents=True, exist_ok=True)
        cif_path.write_bytes(cif_bytes)

    pdbe_json: dict[str, Any] = {}
    if uniprot_id:
        pdbe_json, _ = http_get_json(
            f"https://www.ebi.ac.uk/pdbe/api/v2/mappings/uniprot/{pdb_id.lower()}",
            cache_dir=cache_dir / "pdbe",
            cache_key=f"{pdb_id}.json",
            timeout=30,
        )

    auth_uniprot_map = _sifts_residue_uniprot_map(cif_path, pdbe_json, pdb_id) if uniprot_id else {}
    target_acc = uniprot_id.upper() if uniprot_id else None

    # Evaluate each MCCS split protein chain candidate (<Chain>_AminoAcids.pdb)
    chain_candidates: list[dict[str, Any]] = []
    for cf in m2_files.get("protein_chain_files", []):
        cpath = m2_root / cf["relative_path"]
        chain_prefix = cf["filename"].split("_")[0]
        atoms = _parse_pdb_atoms(cpath)
        if not atoms:
            continue

        retained_atoms: list[dict[str, Any]] = []
        retained_residues: set[tuple[Any, str]] = set()
        excluded_fusion_residues: set[tuple[Any, str]] = set()
        fusion_accs: set[str] = set()

        for a in atoms:
            key = (a["chain_id"] or chain_prefix, a["res_seq"])
            mapped_accs = auth_uniprot_map.get(key, set())
            if target_acc:
                if mapped_accs and target_acc not in mapped_accs:
                    # Chimeric fusion partner residue (e.g., BRIL / T4L / Rubredoxin) -> strip!
                    excluded_fusion_residues.add((a["res_seq"], a["icode"]))
                    fusion_accs.update(mapped_accs)
                    continue
                if target_acc in mapped_accs or not auth_uniprot_map:
                    retained_atoms.append(a)
                    retained_residues.add((a["res_seq"], a["icode"]))
                else:
                    # Keep short terminal/engineered linker residues on a target chain unless non-target chain
                    retained_atoms.append(a)
                    retained_residues.add((a["res_seq"], a["icode"]))
            else:
                retained_atoms.append(a)
                retained_residues.add((a["res_seq"], a["icode"]))

        # Count explicitly target-mapped residues on this chain
        explicit_target_res = {
            (a["res_seq"], a["icode"])
            for a in atoms
            if target_acc
            and target_acc
            in auth_uniprot_map.get((a["chain_id"] or chain_prefix, a["res_seq"]), set())
        }
        if target_acc and len(explicit_target_res) == 0:
            continue

        # Evaluate pharmacological ligands against this receptor chain candidate
        lig_evals = [
            _evaluate_ligand_candidate(
                m2_root / comp["relative_path"],
                comp,
                retained_atoms,
                cache_dir,
            )
            for comp in m2_files.get("component_files", [])
        ]
        eligible_ligs = [le for le in lig_evals if le["eligible"]]
        eligible_ligs.sort(
            key=lambda x: (
                -x["contacted_receptor_residues_4_5A"],
                -x["atom_pairs_4A"],
                x["min_distance_angstrom"] or 99.0,
                x["filename"],
            )
        )

        chain_candidates.append(
            {
                "chain_id": chain_prefix,
                "source_file": cf["relative_path"],
                "explicit_target_residue_count": len(explicit_target_res),
                "retained_residue_count": len(retained_residues),
                "retained_atom_count": len(retained_atoms),
                "excluded_fusion_residue_count": len(excluded_fusion_residues),
                "detected_fusion_uniprot_ids": sorted(fusion_accs),
                "retained_atoms": retained_atoms,
                "ligand_evaluations": lig_evals,
                "best_ligand": eligible_ligs[0] if eligible_ligs else None,
            }
        )

    # Filter out short peptide chains if folded domain chains exist
    domain_chains = [
        c for c in chain_candidates if c["explicit_target_residue_count"] >= min_domain_residues
    ]
    pool_chains = domain_chains if domain_chains else chain_candidates
    if not pool_chains:
        failure = {
            "pdb_id": pdb_id,
            "status": "FAILED_NO_TARGET_RECEPTOR_CHAIN",
        }
        write_json(decisions_dir / "structure_decision.json", failure)
        return failure

    # Deterministic homooligomer / asymmetric-unit copy resolution:
    # Prefer chain copy bound to a confirmed pharmacological ligand, then highest target residue count, then chain ID
    pool_chains.sort(
        key=lambda c: (
            0 if c["best_ligand"] is not None else 1,
            -c["explicit_target_residue_count"],
            -c["retained_atom_count"],
            c["chain_id"],
        )
    )
    chosen = pool_chains[0]
    symmetry_policy = (
        "SINGLE_TARGET_CHAIN"
        if len(pool_chains) == 1
        else f"CANONICAL_MONOMER_FROM_{len(pool_chains)}_ASYMMETRIC_UNIT_COPIES"
    )

    # Emit clean AminoAcids.pdb
    aa_lines = [a["line"] for a in chosen["retained_atoms"]] + ["TER", "END"]
    aa_pdb_path = output_dir / "AminoAcids.pdb"
    atomic_write_text(aa_pdb_path, "\n".join(aa_lines) + "\n")

    # Emit conditional Ligand.pdb (strictly never fabricated for apo / peptide-only structures)
    best_lig = chosen["best_ligand"]
    lig_pdb_path: Path | None = None
    if best_lig is not None:
        lig_status = "CONFIRMED"
        lig_pdb_path = output_dir / "Ligand.pdb"
        atomic_copy(Path(best_lig["source_path"]), lig_pdb_path)
        write_json(output_dir / "ligand_metadata.json", best_lig)
    else:
        lig_status = "NO_CONFIRMED_COCRYSTAL_LIGAND"

    receptor_decision = {
        "pdb_id": pdb_id,
        "target_uniprot_id": target_acc,
        "status": "CONFIRMED",
        "selected_chain_id": chosen["chain_id"],
        "symmetry_copy_policy": symmetry_policy,
        "candidate_target_chains": [c["chain_id"] for c in pool_chains],
        "explicit_target_residue_count": chosen["explicit_target_residue_count"],
        "retained_residue_count": chosen["retained_residue_count"],
        "retained_atom_count": chosen["retained_atom_count"],
        "excluded_fusion_residue_count": chosen["excluded_fusion_residue_count"],
        "detected_fusion_uniprot_ids": chosen["detected_fusion_uniprot_ids"],
    }
    ligand_decision = {
        "pdb_id": pdb_id,
        "status": lig_status,
        "selected_ligand": (
            {k: v for k, v in best_lig.items() if k != "source_path"} if best_lig else None
        ),
        "evaluations": [
            {k: v for k, v in ev.items() if k != "source_path"}
            for ev in chosen["ligand_evaluations"]
        ],
    }
    structure_decision = {
        "pdb_id": pdb_id,
        "rank": selected_entry["rank"],
        "resolution_angstrom": selected_entry["resolution_angstrom"],
        "status": "COMPLETED",
        "receptor_status": "CONFIRMED",
        "ligand_status": lig_status,
        "selected_chain_id": chosen["chain_id"],
        "symmetry_copy_policy": symmetry_policy,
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
                "component_id": best_lig["component_id"],
                "ccd_name": best_lig.get("ccd_name"),
            }
            if lig_pdb_path and best_lig
            else None
        ),
    }
    write_json(decisions_dir / "receptor_decision.json", receptor_decision)
    write_json(decisions_dir / "ligand_decision.json", ligand_decision)
    write_json(decisions_dir / "structure_decision.json", structure_decision)
    return structure_decision


def _resolve_m2_pdb_dir(selected_entry: dict[str, Any]) -> Path:
    """Resolve the PDB-specific M2 directory from both production nested and flat test layouts."""
    m2_root = Path(selected_entry["m2_root"])
    m2_files = selected_entry.get("m2_files") or {}
    orig = m2_files.get("original_pdb")
    if isinstance(orig, dict) and orig.get("relative_path"):
        cand = (m2_root / orig["relative_path"]).parent
        if cand.is_dir():
            return cand
    for cf in m2_files.get("protein_chain_files") or []:
        rel = cf.get("relative_path")
        if rel:
            cand = (m2_root / rel).parent
            if cand.is_dir():
                return cand
    return m2_root


def _resolve_human_override_file(override_dir: Path | None, pdb_id: str) -> Path | None:
    if override_dir is None or not override_dir.is_dir():
        return None
    pdb_u = pdb_id.upper()
    for name in (
        f"{pdb_u}_m4_decision.json",
        f"{pdb_u.lower()}_m4_decision.json",
        f"{pdb_u}.json",
        f"{pdb_u.lower()}.json",
    ):
        cand = override_dir / name
        if cand.is_file():
            return cand
    return None


def curate_structure(
    *,
    target_label: str,
    uniprot_id: str | None,
    selected_entry: dict[str, Any],
    struct_out_dir: Path,
    cache_dir: Path,
    min_domain_residues: int = 50,
    curation_mode: str = "deterministic",
    llm_profile: str = "qwen4_max",
    runtime_root: Path | None = None,
    secrets_file: Path | None = None,
    human_override_decision: dict[str, Any] | Path | None = None,
    m4_llm_config: dict[str, Any] | None = None,
    router: Any | None = None,
) -> dict[str, Any]:
    """Curate one PDB structure with backward-compatible deterministic, hybrid Mode B, or HUMAN_OVERRIDE flow."""
    mode = (curation_mode or "deterministic").strip().lower()
    if mode not in {"deterministic", "hybrid"}:
        raise ValueError(f"Unsupported M4 curation_mode: {curation_mode!r}")

    # Pure legacy Baseline 0 path when deterministic and no explicit HUMAN_OVERRIDE
    if mode == "deterministic" and human_override_decision is None:
        return _curate_structure_deterministic(
            target_label=target_label,
            uniprot_id=uniprot_id,
            selected_entry=selected_entry,
            struct_out_dir=struct_out_dir,
            cache_dir=cache_dir,
            min_domain_residues=min_domain_residues,
        )

    from benchmark.adapters.evidence_adapter import build_mode_b_messages
    from common.llm_router import LLMRouter
    from M4.evidence_collector import collect_evidence_package
    from M4.structure_synthesizer import synthesize_from_decision

    cfg_llm = dict(m4_llm_config or {})
    prompt_version = str(cfg_llm.get("prompt_version", "v1.0"))
    max_tokens = int(cfg_llm.get("max_tokens", 8192))
    include_retained = bool(cfg_llm.get("include_retained_hetatm_in_pdb", True))
    strip_fusion = bool(cfg_llm.get("strip_chimeric_fusion_tags", True))
    allow_needs_review = bool(cfg_llm.get("allow_needs_review_synthesis", True))

    pdb_id = str(selected_entry["pdb_id"]).upper()
    rank = int(selected_entry.get("rank", 1))
    m2_pdb_dir = _resolve_m2_pdb_dir(selected_entry)
    decisions_dir = struct_out_dir / "decisions"
    decisions_dir.mkdir(parents=True, exist_ok=True)

    # 1. Collect deterministic zero-coordinate Evidence Package
    evidence = collect_evidence_package(
        case_id=f"{target_label}_{pdb_id}",
        pdb_id=pdb_id,
        target_label=target_label,
        target_uniprot_id=uniprot_id,
        m2_pdb_dir=m2_pdb_dir,
        cache_dir=cache_dir,
        include_literature=(human_override_decision is None),
    )
    write_json(decisions_dir / "evidence_package.json", evidence)

    # 2. Explicit HUMAN_OVERRIDE consumption (zero LLM tokens; compatible with future WebPlatform 3D UI)
    if human_override_decision is not None:
        override_doc = (
            read_json(human_override_decision)
            if isinstance(human_override_decision, Path)
            else dict(human_override_decision)
        )
        override_doc.setdefault("decision_source", "HUMAN_OVERRIDE")
        res = synthesize_from_decision(
            decision=override_doc,
            evidence_package=evidence,
            m2_pdb_dir=m2_pdb_dir,
            struct_out_dir=struct_out_dir,
            cache_dir=cache_dir,
            rank=rank,
            include_retained_hetatm_in_pdb=include_retained,
            strip_chimeric_fusion_tags=strip_fusion,
            allow_needs_review_synthesis=allow_needs_review,
        )
        res["curation_mode"] = "human_override"
        res["llm_tokens_used"] = 0
        write_json(decisions_dir / "structure_decision.json", res)
        return res

    # 3. Hybrid Gating: simple single-chain Holo fast-path (0 LLM tokens)
    if evidence.get("is_simple_single_chain_holo"):
        res = _curate_structure_deterministic(
            target_label=target_label,
            uniprot_id=uniprot_id,
            selected_entry=selected_entry,
            struct_out_dir=struct_out_dir,
            cache_dir=cache_dir,
            min_domain_residues=min_domain_residues,
        )
        if res.get("status") == "COMPLETED":
            res.update(
                {
                    "curation_mode": "hybrid_deterministic_fast_path",
                    "decision_source": "RULE",
                    "effective_decision_status": "ACCEPT",
                    "site_evidence_tier": (
                        "TIER1_COCRYSTAL_DRUG_LIGAND"
                        if res.get("ligand_pdb")
                        else "TIER4_TRUE_APO_BLIND_CAVITY"
                    ),
                    "structure_state": "HOLO" if res.get("ligand_pdb") else "APO",
                    "scientific_warnings": [],
                    "needs_human_review": False,
                    "complexity_signals": evidence.get("complexity_signals") or [],
                    "llm_tokens_used": 0,
                }
            )
            write_json(decisions_dir / "structure_decision.json", res)
        return res

    # 4. Complex / ambiguous structure -> Evidence-Anchored Mode B LLM + Whitelist Validator + Deterministic Synthesizer
    case_stub = {
        "case_id": evidence["case_id"],
        "pdb_id": pdb_id,
        "target_label": target_label,
        "target_uniprot_id": uniprot_id,
    }
    messages, _, prompt_sha = build_mode_b_messages(
        case=case_stub,
        evidence=evidence,
        prompt_version=prompt_version,
    )
    active_router = router or LLMRouter(runtime_root=runtime_root, secrets_file=secrets_file)

    fallback_reason: str | None = None
    llm_tokens = 0
    try:
        llm_res = active_router.chat(
            profile=llm_profile,
            messages=messages,
            temperature=0.0,
            max_tokens=max_tokens,
            expect_json=True,
            enable_search=False,
            use_cache=True,
            cache_tag=f"prod_mode_b_{prompt_version}",
            mode="mode_b",
            prompt_version=prompt_version,
            schema_version="1.0",
            case_id=pdb_id,
        )
        llm_tokens = int((llm_res.get("usage") or {}).get("total_tokens") or 0)
        decision_obj = llm_res.get("parsed_json")
        if not isinstance(decision_obj, dict):
            fallback_reason = "LLM_MISSING_JSON_OBJECT"
        else:
            decision_obj.setdefault("decision_source", "LLM_MODE_B")
            synth = synthesize_from_decision(
                decision=decision_obj,
                evidence_package=evidence,
                m2_pdb_dir=m2_pdb_dir,
                struct_out_dir=struct_out_dir,
                cache_dir=cache_dir,
                rank=rank,
                include_retained_hetatm_in_pdb=include_retained,
                strip_chimeric_fusion_tags=strip_fusion,
                allow_needs_review_synthesis=allow_needs_review,
            )
            if synth.get("status") == "COMPLETED":
                synth.update(
                    {
                        "curation_mode": "hybrid_llm_mode_b",
                        "llm_profile": llm_profile,
                        "prompt_version": prompt_version,
                        "prompt_sha256": prompt_sha,
                        "llm_tokens_used": llm_tokens,
                        "complexity_signals": evidence.get("complexity_signals") or [],
                    }
                )
                write_json(decisions_dir / "structure_decision.json", synth)
                return synth
            fallback_reason = str(synth.get("status") or "SYNTHESIS_BLOCKED")
    except Exception as exc:
        fallback_reason = f"{type(exc).__name__}:{exc}"

    # 5. Fail-safe deterministic degradation marked NEEDS_REVIEW (never fabricates coordinates or hides failure)
    write_json(
        decisions_dir / "llm_fallback_audit.json",
        {
            "pdb_id": pdb_id,
            "llm_profile": llm_profile,
            "fallback_reason": fallback_reason,
            "llm_tokens_used": llm_tokens,
            "recorded_at": utc_now(),
        },
    )
    fb = _curate_structure_deterministic(
        target_label=target_label,
        uniprot_id=uniprot_id,
        selected_entry=selected_entry,
        struct_out_dir=struct_out_dir,
        cache_dir=cache_dir,
        min_domain_residues=min_domain_residues,
    )
    fb.update(
        {
            "curation_mode": "hybrid_deterministic_fallback",
            "decision_source": "RULE",
            "effective_decision_status": "NEEDS_REVIEW",
            "site_evidence_tier": (
                "TIER1_COCRYSTAL_DRUG_LIGAND"
                if fb.get("ligand_pdb")
                else "TIER4_TRUE_APO_BLIND_CAVITY"
            ),
            "scientific_warnings": [
                {
                    "code": "LLM_FALLBACK_REQUIRED",
                    "detail": str(fallback_reason or "UNKNOWN"),
                }
            ],
            "needs_human_review": True,
            "llm_profile": llm_profile,
            "llm_tokens_used": llm_tokens,
            "complexity_signals": evidence.get("complexity_signals") or [],
        }
    )
    write_json(decisions_dir / "structure_decision.json", fb)
    return fb


def run_m4_for_target(
    *,
    target_label: str,
    uniprot_id: str | None,
    m3_selection: dict[str, Any],
    stage_dir: Path,
    cache_dir: Path,
    min_domain_residues: int = 50,
    config: dict[str, Any] | None = None,
    curation_mode: str | None = None,
    llm_profile: str | None = None,
    runtime_root: Path | None = None,
    secrets_file: Path | None = None,
    human_override_dir: Path | None = None,
    router: Any | None = None,
) -> dict[str, Any]:
    stage_dir.mkdir(parents=True, exist_ok=True)
    m4_llm_cfg = dict((config or {}).get("m4_llm") or {})
    eff_mode = curation_mode or str(m4_llm_cfg.get("curation_mode", "deterministic"))
    eff_profile = llm_profile or str(m4_llm_cfg.get("default_profile", "qwen4_max"))

    curated: list[dict[str, Any]] = []
    for entry in m3_selection.get("selected_structures", []):
        pdb_id = entry["pdb_id"]
        override_path = _resolve_human_override_file(human_override_dir, pdb_id)
        res = curate_structure(
            target_label=target_label,
            uniprot_id=uniprot_id,
            selected_entry=entry,
            struct_out_dir=stage_dir / "structures" / pdb_id,
            cache_dir=cache_dir,
            min_domain_residues=min_domain_residues,
            curation_mode=eff_mode,
            llm_profile=eff_profile,
            runtime_root=runtime_root,
            secrets_file=secrets_file,
            human_override_decision=override_path,
            m4_llm_config=m4_llm_cfg,
            router=router,
        )
        curated.append(res)

    completed = [c for c in curated if c.get("status") == "COMPLETED"]
    manifest = {
        "stage": "M4",
        "created_at": utc_now(),
        "target_label": target_label,
        "uniprot_id": uniprot_id,
        "curation_mode": eff_mode,
        "llm_profile": eff_profile if eff_mode == "hybrid" else None,
        "status": "COMPLETED" if completed else "FAILED",
        "completed_count": len(completed),
        "needs_human_review_count": sum(1 for c in completed if c.get("needs_human_review")),
        "structures": curated,
    }
    write_json(stage_dir / "m4_manifest.json", manifest)
    return manifest
