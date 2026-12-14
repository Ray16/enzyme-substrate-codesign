"""Unit tests for the Active-Site–Substrate Pharmacophore Co-Design Engine."""
from __future__ import annotations

import tempfile
from pathlib import Path

from codesign.pharmacophore import EnsemblePharmacophoreReport, PharmacophoreProposal
from codesign.pharmacophore_designer import (
    DESIGNABLE_SIDECHAIN,
    IMMUTABLE_BACKBONE,
    IMMUTABLE_CATALYTIC,
    CodesignAction,
    parse_a3m_frequencies,
    propose_codesign_actions,
    recombine_orthogonal_proposals,
    score_engineering_readiness,
    score_msa_pssm_guardrail,
    verify_design_round,
)
from codesign.pocket_pharmacophore import (
    ActiveSitePharmacophore,
    ModalityMatchResult,
    PocketPharmacophoreNode,
)


def _dummy_match(buried: float, trap: float, metal: int = 1, cof: int = 1, unmatched=(), traps=()) -> ModalityMatchResult:
    return ModalityMatchResult(
        structure_path="dummy.pdb",
        nac_cf=0.5,
        nac_raw=0.5,
        buried_ligand_match_rate=buried,
        all_ligand_match_rate=buried,
        directional_hbond_match_rate=buried,
        zone12_trap_score=trap,
        matched_by_source={"sidechain": 5, "backbone": 1, "cofactor": cof, "metal": metal},
        unmatched_buried_features=list(unmatched),
        zone12_traps=list(traps),
        zone_histogram_enz={},
        zone_histogram_lig={},
        enzyme_node_counts={"sidechain": 20},
        ligand_extraction_valid=True,
    )


def _dummy_report(label: str, proposals: list[PharmacophoreProposal]) -> EnsemblePharmacophoreReport:
    return EnsemblePharmacophoreReport(
        label=label,
        n_poses=5,
        n_clash_free=5,
        mean_nac_cf=0.05,
        mean_nac_raw=0.05,
        min_distance_A=3.5,
        mean_angle_deg=105.0,
        angle_std_deg=8.0,
        mean_polar_satisfaction=0.55,
        mean_total_satisfaction=0.60,
        n_valid_extractions=5,
        extraction_issues=[],
        feature_occupancy=[],
        trap_contacts=[],
        proposals=proposals,
        pose_profiles=[],
    )


def test_stage1_engineering_readiness():
    # Tier 1 ready hit
    r_t1 = score_engineering_readiness(
        "ChnD_WT",
        [_dummy_match(0.50, 0.00, metal=1, cof=2) for _ in range(5)],
        mean_s_nac=0.58,
    )
    assert r_t1.verdict == "TIER1_READY"
    assert r_t1.readiness_score > 0.65

    # Engineering-ready WT lead (open pocket, 1 designable gap)
    r_lead = score_engineering_readiness(
        "RePuO_B0F9F6",
        [_dummy_match(0.58, 0.00, metal=0, cof=1, unmatched=["internal_amide_co:Acceptor"]) for _ in range(5)],
        mean_s_nac=0.00,
    )
    assert r_lead.verdict == "ENGINEERING_READY"
    assert r_lead.designable_gap_ratio == 1.0


def test_dual_model_proposer_and_substrate_lever():
    # Pocket with designable L206 (Zone3), designable K112 (Zone2, interface), and immutable backbone G50 (Zone2)
    pocket = ActiveSitePharmacophore(
        structure_path="dummy.pdb",
        catalytic_center=(0.0, 0.0, 0.0),
        cofactor_names=["FAD"],
        metal_names=[],
        nodes=[
            PocketPharmacophoreNode("N1", "Hydrophobe", "sidechain", DESIGNABLE_SIDECHAIN, "A", 206, "LEU", ("CD1",), (10.0, 0.0, 0.0), None, 10.0, "Zone3", 0.7, False),
            PocketPharmacophoreNode("N2", "PosIonizable", "sidechain", DESIGNABLE_SIDECHAIN, "A", 112, "LYS", ("NZ",), (6.5, 0.0, 0.0), None, 6.5, "Zone2", 0.7, True),
            PocketPharmacophoreNode("N3", "Acceptor", "backbone", IMMUTABLE_BACKBONE, "A", 50, "GLY", ("O",), (7.0, 0.0, 0.0), None, 7.0, "Zone2", 0.8, False),
        ],
        n_sidechain_nodes=2,
        n_backbone_nodes=1,
        n_cofactor_nodes=0,
        n_metal_nodes=0,
        n_interface_nodes=1,
    )

    p_l206_b2 = PharmacophoreProposal("UNSATISFIED_POLARITY", "A:LEU206", ["L206Q", "L206N"], "internal_amide_co:Acceptor", 0.80, "Missing amide H-bond", 0.80)
    p_l206_m1 = PharmacophoreProposal("UNSATISFIED_POLARITY", "A:LEU206", ["L206N", "L206Q"], "internal_amide_co:Acceptor", 0.80, "Missing amide H-bond", 0.80)
    p_k112_m1 = PharmacophoreProposal("COMPETING_TRAP", "A:LYS112", ["K112Q"], "distal_carboxylate:NegIonizable", 0.60, "Traps COO-", 0.70)
    p_g50_b2 = PharmacophoreProposal("UNSATISFIED_POLARITY", "A:GLY50", ["G50Q"], "internal_amide_nh:Donor", 0.80, "Backbone clash", 0.80)

    actions = propose_codesign_actions(
        {
            "Boltz-2": _dummy_report("RePuO_B2", [p_l206_b2, p_g50_b2]),
            "Mol-1": _dummy_report("RePuO_M1", [p_l206_m1, p_k112_m1]),
        },
        pocket_pharmacophore=pocket,
    )
    # Dual-model consensus L206Q/N must rank #1!
    assert actions[0].residue == "A:LEU206"
    assert actions[0].action_type == "ENZYME_MUTATION"
    assert actions[0].category == "POLAR_TRACK"
    assert actions[0].models_supporting == ("Boltz-2", "Mol-1")
    # Immutable backbone G50 must be routed to a SUBSTRATE_LEVER, NOT an enzyme mutation!
    g50_act = [a for a in actions if a.residue == "A:GLY50"][0]
    assert g50_act.action_type == "SUBSTRATE_LEVER"
    assert g50_act.category == "SPACER_SHIFT"
    # Interface K112Q must carry CAUTION_INTERFACE guardrail
    k112_act = [a for a in actions if a.residue == "A:LYS112"][0]
    assert k112_act.is_interface is True
    assert k112_act.guardrails[0].status == "CAUTION_INTERFACE"

    # Orthogonal recombination combines Zone3 POLAR_TRACK (L206Q) + Zone2 TRAP_ABLATION (K112Q)
    recomb = recombine_orthogonal_proposals(actions)
    assert len(recomb) == 1
    assert set(recomb[0].mutations) == {"L206Q", "K112Q"}
    assert recomb[0].any_interface_risk is True


def test_msa_pssm_guardrail():
    a3m_content = ">query\nALA\n>h1\nAQA\n>h2\nAQA\n>h3\nALA\n>h4\nAAA\n"
    with tempfile.NamedTemporaryFile("w", suffix=".a3m", delete=False) as tf:
        tf.write(a3m_content)
        tmp_path = Path(tf.name)
    try:
        freqs = parse_a3m_frequencies(tmp_path)
        assert len(freqs) == 3
        # Position 1 is 100% conserved A -> A1W should trigger CAUTION_CONSERVED
        g_cons = score_msa_pssm_guardrail("A1W", a3m_freqs=freqs)
        assert g_cons.status == "CAUTION_CONSERVED"
        # Position 2 has 40% L, 40% Q -> L2Q should PASS
        g_pass = score_msa_pssm_guardrail("L2Q", a3m_freqs=freqs)
        assert g_pass.status == "PASS"
        # Immutable catalytic site is always blocked
        g_blk = score_msa_pssm_guardrail("L2Q", mutability_tier=IMMUTABLE_CATALYTIC, a3m_freqs=freqs)
        assert g_blk.status == "BLOCK_IMMUTABLE"
    finally:
        tmp_path.unlink(missing_ok=True)


def test_closed_loop_verification():
    act = CodesignAction(
        action_type="ENZYME_MUTATION",
        category="POLAR_TRACK",
        zone="Zone3",
        target_feature="internal_amide_co:Acceptor",
        residue="A:LEU206",
        suggested_edits=("L206Q",),
        models_supporting=("Boltz-2", "Mol-1"),
        mean_occupancy=0.80,
        mutability_tier=DESIGNABLE_SIDECHAIN,
        is_interface=False,
        priority_score=1.28,
    )
    parent = [_dummy_match(0.45, 0.00, unmatched=["internal_amide_co:Acceptor"]) for _ in range(5)]
    good_design = [_dummy_match(0.75, 0.00, unmatched=[]) for _ in range(5)]
    bad_design = [_dummy_match(0.40, 0.40, unmatched=["internal_amide_co:Acceptor"]) for _ in range(5)]

    v_ok = verify_design_round("RePuO_L206Q", "RePuO_WT", act, parent, good_design, parent_s_nac=0.00, design_s_nac=0.45)
    assert v_ok.status == "CONFIRMED"
    assert v_ok.intended_mechanism_met is True

    v_bad = verify_design_round("RePuO_L206D", "RePuO_WT", act, parent, bad_design, parent_s_nac=0.00, design_s_nac=0.00)
    assert v_bad.status == "FALSIFIED"
