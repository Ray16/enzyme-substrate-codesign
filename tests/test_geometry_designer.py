"""Unit & real-structure tests for the Geometry-Only (S_NAC-Only) Co-Design Baseline."""
from __future__ import annotations

import glob
from pathlib import Path

from codesign.geometry_designer import (
    propose_geometry_actions,
    recombine_geometry_proposals,
    score_geometry_readiness,
    verify_geometry_round,
)


def test_geometry_readiness():
    r_hit = score_geometry_readiness("ChnD_WT", [0.5, 0.6, 0.55, 0.48, 0.52], [True] * 5, [3.2, 3.3, 3.1, 3.4, 3.2])
    assert r_hit.verdict == "TIER1_READY"
    assert r_hit.readiness_score > 0.65

    r_near = score_geometry_readiness("RePuO_B0F9F6", [0.0] * 5, [True] * 5, [3.42, 4.1, 4.5, 4.8, 5.0])
    assert r_near.verdict == "NEAR_NAC"

    r_dead = score_geometry_readiness("Dead_WT", [0.0] * 5, [False] * 5, [12.0] * 5)
    assert r_dead.verdict == "BLOCKED"


def test_geometry_verification():
    v_ok = verify_geometry_round(
        "Mut_A", "WT",
        parent_s_nac=0.05, design_s_nac=0.42,
        parent_cf_rate=0.60, design_cf_rate=1.00,
        parent_min_dist_A=4.5, design_min_dist_A=3.2,
    )
    assert v_ok.status == "CONFIRMED"

    v_part = verify_geometry_round(
        "Mut_B", "WT",
        parent_s_nac=0.00, design_s_nac=0.02,
        parent_cf_rate=0.80, design_cf_rate=0.80,
        parent_min_dist_A=4.8, design_min_dist_A=3.6,
    )
    assert v_part.status == "PARTIAL"

    v_fail = verify_geometry_round(
        "Mut_C", "WT",
        parent_s_nac=0.10, design_s_nac=0.00,
        parent_cf_rate=0.80, design_cf_rate=0.40,
        parent_min_dist_A=3.9, design_min_dist_A=6.0,
    )
    assert v_fail.status == "FALSIFIED"


def test_geometry_proposer_on_real_repuo_dual_model():
    base = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign/cases/nylon_oligomer_cascade/results/step1_tetramer_dec8_and_probes")
    b2_pdbs = sorted(glob.glob(str(base / "boltz_outputs/RePuO_B0F9F6__PA6_HHHH/**/*_model_*.pdb"), recursive=True))
    m1_cifs = sorted(glob.glob(str(base / "mol1_outputs/RePuO_B0F9F6__PA6_HHHH/**/predictions/*.cif"), recursive=True))
    assert len(b2_pdbs) == 5 and len(m1_cifs) == 5

    actions = propose_geometry_actions(
        {"Boltz-2": b2_pdbs, "Mol-1": m1_cifs},
        min_occupancy=0.40,
        max_actions=8,
    )
    assert len(actions) >= 2
    assert all(a.zone == "GeometryOnly" for a in actions)
    assert all(a.category in ("STERIC_CARVING", "TUNNEL_WIDENING") for a in actions)

    recomb = recombine_geometry_proposals(actions, max_mutations=2, max_designs=4)
    assert len(recomb) >= 1
    assert len(recomb[0].mutations) == 2
