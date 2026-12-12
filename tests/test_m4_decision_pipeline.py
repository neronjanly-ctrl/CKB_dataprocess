"""Unit tests for M4 decision schema, scientific whitelist validator, and deterministic synthesizer."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from M4.decision_validator import validate_m4_decision
from M4.structure_synthesizer import synthesize_from_decision


def _sample_evidence(pdb_id: str = "5NI9", target_uniprot: str = "P01911") -> dict[str, Any]:
    return {
        "schema_version": "1.0",
        "case_id": f"case_{pdb_id}",
        "pdb_id": pdb_id,
        "target_label": "DRB1",
        "target_uniprot_id": target_uniprot,
        "rcsb_metadata": {"resolution_angstrom": 1.85},
        "protein_chain_files": [
            {
                "filename": "A_AminoAcids.pdb",
                "chain_id": "A",
                "residue_count": 182,
                "maps_to_target_uniprot": False,
                "detected_fusion_uniprot_ids": [],
            },
            {
                "filename": "B_AminoAcids.pdb",
                "chain_id": "B",
                "residue_count": 190,
                "maps_to_target_uniprot": True,
                "detected_fusion_uniprot_ids": [],
            },
            {
                "filename": "C_AminoAcids.pdb",
                "chain_id": "C",
                "residue_count": 15,
                "maps_to_target_uniprot": False,
                "detected_fusion_uniprot_ids": [],
            },
        ],
        "component_files": [
            {"filename": "A_NDP_301.pdb", "chain_id": "A", "component_id": "NDP", "ccd_name": "NADPH"},
            {"filename": "B_MTX_302.pdb", "chain_id": "B", "component_id": "MTX", "ccd_name": "METHOTREXATE"},
            {"filename": "B_PO4_400.pdb", "chain_id": "B", "component_id": "PO4", "ccd_name": "PHOSPHATE ION"},
        ],
        "literature": {"pmid": "28615376", "text_availability": "OPEN_FULLTEXT"},
        "whitelist": {
            "protein_chain_files": ["A_AminoAcids.pdb", "B_AminoAcids.pdb", "C_AminoAcids.pdb"],
            "component_files": ["A_NDP_301.pdb", "B_MTX_302.pdb", "B_PO4_400.pdb"],
            "chain_ids": ["A", "B", "C"],
            "component_by_file": {
                "A_NDP_301.pdb": "NDP",
                "B_MTX_302.pdb": "MTX",
                "B_PO4_400.pdb": "PO4",
            },
        },
    }


def _valid_decision() -> dict[str, Any]:
    return {
        "schema_version": "1.0",
        "case_id": "case_5NI9",
        "pdb_id": "5NI9",
        "target_uniprot_id": "P01911",
        "decision_source": "LLM_MODE_B",
        "decision_status": "ACCEPT",
        "site_evidence_tier": "TIER2_PEPTIDE_OR_PROBE_ANCHORED",
        "structure_state": "PSEUDO_APO_PEPTIDE_OR_PROBE",
        "assembly_id": "1",
        "receptor_chain_files": ["A_AminoAcids.pdb", "B_AminoAcids.pdb"],
        "excluded_chain_files": [
            {
                "filename": "C_AminoAcids.pdb",
                "role": "ANTIGEN_OR_SUBSTRATE_PEPTIDE",
                "reason": "Antigenic peptide occupying the MHC-II groove",
            }
        ],
        "retain_in_receptor_components": [],
        "ligand_component_file": None,
        "pocket_evidence_files": [
            {
                "filename": "C_AminoAcids.pdb",
                "evidence_type": "ANTIGEN_OR_SUBSTRATE_PEPTIDE",
                "reason": "Defines the HLA-DRA/DRB1 peptide-binding groove",
            }
        ],
        "scientific_warnings": [
            {
                "code": "HETEROMULTIMER_INTERFACE_POCKET",
                "detail": "Binding groove is formed jointly by HLA-DRA (A) and HLA-DRB1 (B).",
            }
        ],
        "evidence_refs": [
            {
                "source_type": "PRIMARY_LITERATURE_PMID",
                "ref_id": "PMID:28615376",
                "quote_or_fact": "Crystal structure of HLA-DRB1*04:01 bound to alpha-enolase peptide.",
            }
        ],
        "uncertainties": [],
        "needs_human_review": False,
        "rationale_summary": "Retain heterodimer A+B and record peptide C as pocket evidence.",
    }


def test_validator_accepts_valid_multichain_decision() -> None:
    res = validate_m4_decision(_valid_decision(), _sample_evidence())
    assert res["schema_valid"] is True
    assert res["whitelist_valid"] is True
    assert res["scientific_valid"] is True
    assert res["overall_valid"] is True
    assert res["effective_decision_status"] == "ACCEPT"


def test_validator_blocks_hallucinated_filename_and_pmid() -> None:
    dec = _valid_decision()
    dec["receptor_chain_files"].append("Z_AminoAcids.pdb")
    dec["evidence_refs"][0]["ref_id"] = "PMID:99999999"
    res = validate_m4_decision(dec, _sample_evidence())
    assert res["whitelist_valid"] is False
    assert res["effective_decision_status"] == "REJECT"
    assert any("HALLUCINATED_RECEPTOR_CHAIN_FILE:Z_AminoAcids.pdb" in e for e in res["whitelist_errors"])
    assert any("HALLUCINATED_PMID_REFERENCE" in e for e in res["whitelist_errors"])


def test_validator_blocks_cofactor_misclassified_as_drug_ligand() -> None:
    dec = _valid_decision()
    dec["ligand_component_file"] = {
        "filename": "A_NDP_301.pdb",
        "component_id": "NDP",
        "binding_site_type": "ORTHOSTERIC",
        "is_covalent": False,
        "reason": "Incorrectly picking NADPH cofactor as drug ligand",
    }
    res = validate_m4_decision(dec, _sample_evidence())
    assert res["scientific_valid"] is False
    assert res["effective_decision_status"] == "NEEDS_REVIEW"
    assert any("COFACTOR_MISCLASSIFIED_AS_DRUG_LIGAND:NDP" in e for e in res["scientific_errors"])


def test_synthesizer_merges_multichain_with_ter_and_cofactor(tmp_path: Path) -> None:
    m2_dir = tmp_path / "m2"
    m2_dir.mkdir()
    (m2_dir / "A_AminoAcids.pdb").write_text(
        "ATOM      1  N   ALA A   1      10.000  11.000  12.000  1.00 20.00           N\n"
        "ATOM      2  CA  ALA A   1      11.400  11.000  12.000  1.00 20.00           C\n",
        encoding="utf-8",
    )
    (m2_dir / "B_AminoAcids.pdb").write_text(
        "ATOM      1  N   GLY B   1      20.000  21.000  22.000  1.00 20.00           N\n"
        "ATOM      2  CA  GLY B   1      21.400  21.000  22.000  1.00 20.00           C\n",
        encoding="utf-8",
    )
    (m2_dir / "C_AminoAcids.pdb").write_text(
        "ATOM      1  N   VAL C   1      15.000  15.000  15.000  1.00 20.00           N\n",
        encoding="utf-8",
    )
    (m2_dir / "A_NDP_301.pdb").write_text(
        "HETATM    1  PA  NDP A 301      12.000  13.000  14.000  1.00 15.00           P\n",
        encoding="utf-8",
    )
    (m2_dir / "B_MTX_302.pdb").write_text(
        "HETATM    1  C1  MTX B 302      16.000  16.000  16.000  1.00 18.00           C\n",
        encoding="utf-8",
    )

    dec = _valid_decision()
    dec["retain_in_receptor_components"] = [
        {
            "filename": "A_NDP_301.pdb",
            "component_id": "NDP",
            "role": "ORGANIC_COFACTOR",
            "reason": "Essential NADPH cofactor retained in receptor.",
        }
    ]
    dec["ligand_component_file"] = {
        "filename": "B_MTX_302.pdb",
        "component_id": "MTX",
        "binding_site_type": "ORTHOSTERIC",
        "is_covalent": False,
        "reason": "Orthosteric inhibitor methotrexate.",
    }

    out_dir = tmp_path / "m4_out"
    res = synthesize_from_decision(
        decision=dec,
        evidence_package=_sample_evidence(),
        m2_pdb_dir=m2_dir,
        struct_out_dir=out_dir,
        cache_dir=tmp_path / "cache",
        strip_chimeric_fusion_tags=False,
    )
    assert res["status"] == "COMPLETED"
    assert res["selected_chain_ids"] == ["A", "B"]
    assert res["ligand_status"] == "CONFIRMED"

    aa_text = (out_dir / "output" / "AminoAcids.pdb").read_text(encoding="utf-8")
    lines = aa_text.splitlines()
    assert sum(1 for ln in lines if ln.startswith("TER")) == 2
    assert any(ln.startswith("HETATM") and "NDP" in ln for ln in lines)
    assert lines[-1] == "END"
    # Verify exact coordinates preserved verbatim
    assert "10.000  11.000  12.000" in aa_text
    assert "20.000  21.000  22.000" in aa_text
    assert (out_dir / "output" / "Ligand.pdb").is_file()
    assert (out_dir / "output" / "chain_res_map.json").is_file()
    assert (out_dir / "output" / "pocket_evidence.json").is_file()
