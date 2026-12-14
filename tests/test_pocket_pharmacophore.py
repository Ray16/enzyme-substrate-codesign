"""Unit tests for codesign.pocket_pharmacophore (protein + cofactors + metals + modality match)."""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pytest

from codesign.pocket_pharmacophore import (
    compute_modality_match,
    extract_pocket_pharmacophore,
    match_many_ensembles_parallel,
)


def _repo() -> Path:
    return Path(__file__).resolve().parents[1]


def test_enzyme_pharmacophore_fad_cofactor_and_interface():
    cif = _repo() / "cases/nylon_oligomer_cascade/results/step1_tetramer_dec8_and_probes/mol1_outputs/RePuO_B0F9F6__PA6_HHHH/RePuO_B0F9F6__PA6_HHHH/seed_42/predictions/RePuO_B0F9F6__PA6_HHHH_sample_0.cif"
    if not cif.exists():
        pytest.skip("Local RePuO fixture not present")

    ep = extract_pocket_pharmacophore(cif)
    assert "FAD" in ep.cofactor_names
    assert ep.n_cofactor_nodes >= 4
    assert ep.n_sidechain_nodes >= 10
    assert ep.n_backbone_nodes >= 5
    # Verify cofactor nodes are marked IMMUTABLE_CATALYTIC and include aromatic isoalloxazine ring with normal
    cof_nodes = [n for n in ep.nodes if n.source == "cofactor"]
    assert all(n.mutability == "IMMUTABLE_CATALYTIC" for n in cof_nodes)
    cof_arom = [n for n in cof_nodes if n.family == "Aromatic"]
    assert len(cof_arom) >= 1 and any(n.direction is not None for n in cof_arom)


def test_enzyme_pharmacophore_zn_mdr_metal_open_vector_and_nad():
    pdb_dir = _repo() / "cases/nylon_oligomer_cascade/results/batch10_true_pa55_cg"
    pdbs = sorted(pdb_dir.rglob("HtADH_W49R_V51Q*PA55_CGCG*_model_0.pdb"))
    if not pdbs:
        pytest.skip("Local HtADH fixture not present")

    ep = extract_pocket_pharmacophore(pdbs[0])
    assert "ZN" in ep.metal_names
    assert ep.n_metal_nodes >= 1
    assert ep.n_cofactor_nodes >= 3
    # Verify catalytic Zn2+ has a unit-normalized open-coordination vector
    metal_nodes = [n for n in ep.nodes if n.source == "metal"]
    assert all(n.mutability == "IMMUTABLE_CATALYTIC" for n in metal_nodes)
    assert any(n.direction is not None and abs(np.linalg.norm(n.direction) - 1.0) < 1e-2 for n in metal_nodes)
    # Metal-coordinating residues should be promoted to IMMUTABLE_CATALYTIC
    imm_sc = [n for n in ep.nodes if n.source == "sidechain" and n.mutability == "IMMUTABLE_CATALYTIC"]
    assert len(imm_sc) >= 1


def test_modality_match_trap_vs_productive():
    spuc_cif = _repo() / "cases/nylon_oligomer_cascade/results/step1_tetramer_expansion/mol1_outputs/SpuC_Q9I6J2__PA55_CGCG/SpuC_Q9I6J2__PA55_CGCG/seed_42/predictions/SpuC_Q9I6J2__PA55_CGCG_sample_0.cif"
    ht_pdbs = sorted((_repo() / "cases/nylon_oligomer_cascade/results/batch10_true_pa55_cg").rglob("HtADH_W49R_V51Q*PA55_CGCG*_model_0.pdb"))
    if not spuc_cif.exists() or not ht_pdbs:
        pytest.skip("Local fixtures not present")

    mm_trap = compute_modality_match(
        spuc_cif,
        template_smiles="NCCCCCNC(=O)CCCC(=O)NCCCCCNC(=O)CCCC(=O)[O-]",
        reaction_mode="step1_ta",
    )
    mm_prod = compute_modality_match(
        ht_pdbs[0],
        template_smiles="O=CCCCCNC(=O)CCCC(=O)NCCCCCNC(=O)CCCC(=O)[O-]",
        reaction_mode="step2_adh",
    )
    assert mm_trap.ligand_extraction_valid and mm_prod.ligand_extraction_valid
    assert mm_trap.zone12_trap_score >= 0.5
    assert mm_prod.zone12_trap_score == 0.0
    assert (mm_prod.nac_cf or 0.0) > (mm_trap.nac_cf or 0.0)
    # Metal coordination should contribute to HtADH match!
    assert mm_prod.matched_by_source["metal"] >= 1


def test_parallel_modality_match():
    cifs = sorted((_repo() / "cases/nylon_oligomer_cascade/results/step1_tetramer_expansion/mol1_outputs/SpuC_Q9I6J2__PA55_CGCG").rglob("*.cif"))
    if len(cifs) < 5:
        pytest.skip("Local SpuC fixture not present")

    out = match_many_ensembles_parallel(
        [{
            "label": "SpuC_M1",
            "structure_paths": [str(p) for p in cifs[:5]],
            "template_smiles": "NCCCCCNC(=O)CCCC(=O)NCCCCCNC(=O)CCCC(=O)[O-]",
            "reaction_mode": "step1_ta",
        }],
        max_workers=2,
    )
    assert len(out) == 1
    assert out[0]["mean_zone12_trap"] >= 0.8
    assert out[0]["mean_enzyme_nodes"]["cofactor"] >= 1.0
