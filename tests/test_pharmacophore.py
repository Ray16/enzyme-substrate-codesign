"""Unit tests for codesign.pharmacophore."""
from __future__ import annotations

from pathlib import Path
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from codesign.pharmacophore import (
    analyze_ensemble_pharmacophore,
    compute_gaussian_nac,
    extract_ligand_pharmacophore,
    profile_pose_pharmacophore,
)


def test_gaussian_nac_ideal_distance_and_angle():
    s = compute_gaussian_nac(3.2, 107.0, d_opt_A=3.3, theta_opt_deg=107.0, clash_free=True)
    assert s.d_score == 1.0
    assert s.angle_score == 1.0
    assert s.combined_raw == 1.0
    assert s.combined_clash_free == 1.0


def test_gaussian_nac_penalizes_bad_angle_and_clashes():
    good = compute_gaussian_nac(3.3, 107.0, d_opt_A=3.3, theta_opt_deg=107.0, clash_free=True)
    bad_angle = compute_gaussian_nac(3.3, 60.0, d_opt_A=3.3, theta_opt_deg=107.0, clash_free=True)
    clashed = compute_gaussian_nac(3.3, 107.0, d_opt_A=3.3, theta_opt_deg=107.0, clash_free=False, n_clashes=2)
    too_far = compute_gaussian_nac(5.2, 107.0, d_opt_A=3.3, d_cutoff_A=4.5, theta_opt_deg=107.0, clash_free=True)

    assert bad_angle.combined_clash_free < 0.10 < good.combined_clash_free
    assert clashed.combined_raw == 1.0
    assert clashed.combined_clash_free == 0.0
    assert too_far.combined_clash_free == 0.0


def test_extract_ligand_pharmacophore_nylon_oligomers():
    smiles_pa6_hhhh = "[NH3+]CCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)[O-]"
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles_pa6_hhhh))
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
    mol = Chem.RemoveHs(mol)

    feats = extract_ligand_pharmacophore(mol)
    groups = {f.group_label for f in feats}
    families = {f.family for f in feats}

    assert "terminal_amine" in groups
    assert "internal_amide_co" in groups
    assert "internal_amide_nh" in groups
    assert "distal_carboxylate" in groups
    assert {"Donor", "Acceptor", "PosIonizable", "NegIonizable", "Hydrophobe"}.issubset(families)

    # Polar single-atom features carry directional vectors
    amide_cos = [f for f in feats if f.group_label == "internal_amide_co" and f.family == "Acceptor"]
    assert len(amide_cos) == 3
    assert all(f.direction is not None for f in amide_cos)


def test_real_cofold_pdb_and_cif_profiling():
    repo = Path(__file__).resolve().parents[1]
    pdb_dir = repo / "cases/nylon_oligomer_cascade/results/step1_tetramer_dec8_and_probes/boltz_outputs/RePuO_B0F9F6__PA6_HHHH"
    cif_dir = repo / "cases/nylon_oligomer_cascade/results/step1_tetramer_expansion/mol1_outputs/MAO_N_D5__PA6_HHHH"
    if not pdb_dir.exists() or not cif_dir.exists():
        pytest.skip("Local nylon co-fold fixtures not present")

    pdbs = sorted(pdb_dir.rglob("*_model_*.pdb"))
    cifs = sorted(cif_dir.rglob("*.cif"))
    assert len(pdbs) >= 5 and len(cifs) >= 5

    smi = "NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)[O-]"
    rep_pdb = analyze_ensemble_pharmacophore(
        pdbs, label="RePuO_PA6_HHHH_B2", template_smiles=smi, reaction_mode="step1_fad"
    )
    assert rep_pdb.n_poses == 5
    assert rep_pdb.n_valid_extractions == 5, f"Extraction issues: {rep_pdb.extraction_issues}"
    assert rep_pdb.min_distance_A is not None and rep_pdb.min_distance_A < 4.5
    assert 0.0 <= rep_pdb.mean_polar_satisfaction <= 1.0
    assert len(rep_pdb.feature_occupancy) >= 8

    rep_cif = analyze_ensemble_pharmacophore(
        cifs, label="MAO_N_D5_PA6_HHHH_M1", template_smiles=smi, reaction_mode="step1_fad"
    )
    assert rep_cif.n_poses == 5
    assert rep_cif.n_valid_extractions == 5, f"Extraction issues: {rep_cif.extraction_issues}"
    # Should automatically detect TYR365 clash in MAO_N_D5 Mol-1 ensemble!
    clash_targets = [p.target_residue for p in rep_cif.proposals if p.mode == "DIRECT_CLASH"]
    assert any("TYR365" in t for t in clash_targets)
