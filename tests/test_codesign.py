"""Unit tests for the iterative enzyme-substrate co-design package."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from attack_geometry.config import AtomSelector, GeometryConfig, LigandSpec
from codesign import (
    CodesignCampaignConfig,
    EnzymeSpec,
    SubstrateSpec,
    apply_point_mutation,
    evaluate_complex_compatibility,
    propose_next_round_enzymes,
    run_codesign_campaign,
    run_codesign_round,
)
from codesign.cli import main as codesign_cli_main


def _pdb_line(
    rec: str,
    serial: int,
    name: str,
    resname: str,
    chain: str,
    resnum: int,
    xyz: tuple[float, float, float],
    element: str,
) -> str:
    x, y, z = xyz
    return (
        f"{rec:<6}{serial:>5d} {name:^4s} {resname:>3s} {chain:1s}{resnum:>4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {element:>2s}\n"
    )


def _write_diacid_complex_pdb(path: Path, *, with_clash: bool = True, anchored_distal: bool = False) -> Path:
    """Write a synthetic enzyme + NAD + aliphatic diacid complex PDB.

    - Protein chain A: 5 residues (seq = 'MSWLA'):
      - Res 1 (MET): catalytic-adjacent
      - Res 2 (SER): protected catalytic residue
      - Res 3 (TRP): bulky tunnel residue (clashes with linker if with_clash=True)
      - Res 4 (LEU): hydrophobic residue facing the distal carboxylate (~4.8 A from CB);
        if anchored_distal=True, replaced by ARG making a salt bridge to distal carboxylate.
      - Res 5 (ALA): outer rim
    - Cofactor chain C (NAD): C4N at (0, 0, 0)
    - Substrate chain S (SUB): aliphatic diacid with reactive head carboxylate at x=3.2
      and distal tail carboxylate at x=12.0.
    """
    lines: list[str] = []
    s = 1

    # Res 1 MET (away)
    for name, xyz, el in [("N", (-5.0, 5.0, 0.0), "N"), ("CA", (-4.0, 5.0, 0.0), "C"), ("CB", (-3.5, 4.0, 0.0), "C")]:
        lines.append(_pdb_line("ATOM", s, name, "MET", "A", 1, xyz, el))
        s += 1

    # Res 2 SER (protected catalytic residue near reactive head, realistic H-bond distance ~2.7 A)
    for name, xyz, el in [
        ("N", (2.0, -6.5, 0.0), "N"),
        ("CA", (2.5, -5.5, 0.0), "C"),
        ("CB", (2.8, -4.5, 0.0), "C"),
        ("OG", (3.7, -3.9, 0.0), "O"),
    ]:
        lines.append(_pdb_line("ATOM", s, name, "SER", "A", 2, xyz, el))
        s += 1

    # Res 3 TRP (tunnel residue near middle of diacid at x=7.5)
    trp_cz_y = 1.8 if with_clash else 4.8
    for name, xyz, el in [
        ("N", (7.5, 6.5, 0.0), "N"),
        ("CA", (7.5, 5.5, 0.0), "C"),
        ("CB", (7.5, 4.2, 0.0), "C"),
        ("CZ2", (7.5, trp_cz_y, 0.0), "C"),
    ]:
        lines.append(_pdb_line("ATOM", s, name, "TRP", "A", 3, xyz, el))
        s += 1

    # Res 4 LEU (or ARG if anchored_distal) facing distal carboxylate at x=12.0
    if anchored_distal:
        for name, xyz, el in [
            ("N", (12.0, 6.8, 0.0), "N"),
            ("CA", (12.0, 5.8, 0.0), "C"),
            ("CB", (12.0, 4.5, 0.0), "C"),
            ("NH1", (12.5, 3.9, 0.0), "N"),
        ]:
            lines.append(_pdb_line("ATOM", s, name, "ARG", "A", 4, xyz, el))
            s += 1
    else:
        for name, xyz, el in [
            ("N", (12.0, 6.8, 0.0), "N"),
            ("CA", (12.0, 5.8, 0.0), "C"),
            ("CB", (12.0, 4.5, 0.0), "C"),
            ("CD1", (12.0, 3.8, 0.0), "C"),
        ]:
            lines.append(_pdb_line("ATOM", s, name, "LEU", "A", 4, xyz, el))
            s += 1

    # Res 5 ALA
    for name, xyz, el in [("N", (16.0, 6.0, 0.0), "N"), ("CA", (16.0, 5.0, 0.0), "C"), ("CB", (16.0, 4.0, 0.0), "C")]:
        lines.append(_pdb_line("ATOM", s, name, "ALA", "A", 5, xyz, el))
        s += 1

    # Cofactor NAD on chain C
    lines.append(_pdb_line("HETATM", s, "C4N", "NAD", "C", 1, (0.0, 0.0, 0.0), "C"))
    s += 1
    lines.append(_pdb_line("HETATM", s, "N1N", "NAD", "C", 1, (-1.4, 0.0, 0.0), "N"))
    s += 1

    # Substrate aliphatic diacid on chain S:
    # Reactive head carboxylate at x=3.2 (C1, O1, O2), aliphatic linker C2..C5, distal carboxylate at x=12.0 (C6, O3, O4)
    sub_atoms = [
        ("C1", (3.2, 0.0, 0.0), "C"),
        ("O1", (3.7, 1.15, 0.0), "O"),
        ("O2", (3.7, -1.15, 0.0), "O"),
        ("C2", (4.7, 0.0, 0.0), "C"),
        ("C3", (6.2, 0.0, 0.0), "C"),
        ("C4", (7.5, 0.0, 0.0), "C"),
        ("C5", (9.0, 0.0, 0.0), "C"),
        ("C6", (10.5, 0.0, 0.0), "C"),
        ("C7", (12.0, 0.0, 0.0), "C"),
        ("O3", (12.5, 1.15, 0.0), "O"),
        ("O4", (12.5, -1.15, 0.0), "O"),
    ]
    for name, xyz, el in sub_atoms:
        lines.append(_pdb_line("HETATM", s, name, "SUB", "S", 1, xyz, el))
        s += 1

    lines.append("END\n")
    path.write_text("".join(lines))
    return path


def _sample_enzyme(seq: str = "MSWLA", enz_id: str = "test_dh") -> EnzymeSpec:
    return EnzymeSpec(
        id=enz_id,
        sequence=seq,
        mechanism="hydride_transfer",
        protein_chain="A",
        cofactors=(LigandSpec(id="C", ccd="NAD"),),
        geometry=GeometryConfig(
            donor=AtomSelector(chain="C", atom="C4N"),
            electrophile=AtomSelector(chain="S", atom="C1"),
            leaving=AtomSelector(chain="S", atom="O1"),
        ),
        protected_residues=(2,),
    )


def _sample_substrate() -> SubstrateSpec:
    return SubstrateSpec(
        id="adipic_diacid",
        smiles="OC(=O)CCCCC(=O)O",
        chain="S",
        reactive_group="carboxylate",
        distal_groups=("carboxylate",),
    )


def test_diacid_distal_anchoring_and_clash_suggestions(tmp_path: Path) -> None:
    pdb = _write_diacid_complex_pdb(tmp_path / "wt.pdb", with_clash=True, anchored_distal=False)
    enz = _sample_enzyme()
    sub = _sample_substrate()

    report = evaluate_complex_compatibility([pdb], enz, sub)
    assert report.n_poses == 1
    assert report.mean_distance_A is not None
    assert abs(report.mean_distance_A - 3.2) < 1e-2

    # Should identify reactive_head and distal_tail carboxylates
    roles = {fg.role: fg for fg in report.functional_groups}
    assert "reactive_head" in roles
    assert "distal_tail" in roles
    assert roles["distal_tail"].kind == "carboxylate"
    assert roles["distal_tail"].charge == -1
    assert not roles["distal_tail"].satisfied

    # Should propose Arg/Lys at position 4 (LEU4) to grab the remote carboxylate oxygen
    anchor_suggs = [s for s in report.suggestions if s.category == "anchor_polar_group"]
    assert any(s.resnum == 4 and ("R" in s.proposed_aas or "K" in s.proposed_aas) for s in anchor_suggs)

    # Should detect steric clash at TRP3 and propose smaller sidechains
    clash_suggs = [s for s in report.suggestions if s.category == "relieve_steric_clash"]
    assert any(s.resnum == 3 and "A" in s.proposed_aas for s in clash_suggs)

    # Should emit substrate-side feedback as well
    assert any(s.target == "substrate" for s in report.suggestions)

    # Now compare against a clash-free, Arg4-anchored mutant: score must improve
    pdb_mut = _write_diacid_complex_pdb(tmp_path / "mut.pdb", with_clash=False, anchored_distal=True)
    enz_mut = apply_point_mutation(enz, "L4R")
    assert enz_mut is not None
    assert enz_mut.sequence == "MSWRA"
    report_mut = evaluate_complex_compatibility([pdb_mut], enz_mut, sub)
    assert report_mut.anchoring_score > report.anchoring_score
    assert report_mut.clash_score > report.clash_score
    assert report_mut.overall_score > report.overall_score


def test_apply_point_mutation_respects_protected_residues() -> None:
    enz = _sample_enzyme()
    # Position 2 (SER) is protected
    assert apply_point_mutation(enz, "S2A") is None
    # Wrong WT residue
    assert apply_point_mutation(enz, "A3G") is None
    # Valid mutation
    mut = apply_point_mutation(enz, "W3A")
    assert mut is not None
    assert mut.sequence == "MSALA"
    assert mut.mutations == ("W3A",)
    assert mut.parent_id == "test_dh"


def test_round_and_campaign_with_external_substrate_hook(tmp_path: Path) -> None:
    # Prepare fake Boltz-2 precomputed results directory for round 0
    results_dir = tmp_path / "precomputed"
    pair_dir = results_dir / "test_dh__adipic_diacid" / "predictions" / "test_dh__adipic_diacid"
    pair_dir.mkdir(parents=True)
    _write_diacid_complex_pdb(pair_dir / "test_dh__adipic_diacid_model_0.pdb", with_clash=True)
    (pair_dir / "confidence_test_dh__adipic_diacid_model_0.json").write_text(
        json.dumps({"iptm": 0.72, "ligand_iptm": 0.78, "complex_plddt": 0.85, "confidence_score": 0.80})
    )

    enz = _sample_enzyme()
    sub = _sample_substrate()

    state = run_codesign_round(
        round_idx=0,
        enzymes=[enz],
        substrates=[sub],
        round_dir=tmp_path / "round_0",
        precomputed_results_dir=results_dir,
        max_variants_per_enzyme=4,
    )
    assert len(state.reports) == 1
    assert len(state.proposed_enzymes) >= 1
    assert (tmp_path / "round_0" / "substrate_feedback.json").exists()
    assert (tmp_path / "round_0" / "compatibility_summary.csv").exists()
    assert (tmp_path / "round_0" / "compatibility_report.md").exists()

    # Check substrate feedback JSON contract for external generator
    fb = json.loads((tmp_path / "round_0" / "substrate_feedback.json").read_text())
    assert fb["schema_version"] == "codesign_v1"
    assert fb["substrates"][0]["substrate_id"] == "adipic_diacid"
    assert len(fb["substrates"][0]["unsatisfied_functional_groups"]) >= 1

    # Test campaign with external substrate callback (dry run for Boltz)
    cfg = CodesignCampaignConfig(
        output_dir=str(tmp_path / "campaign"),
        enzymes=[enz],
        substrates=[sub],
        n_rounds=2,
    )
    called_rounds: list[int] = []

    def mock_substrate_gen(prev_state):
        called_rounds.append(prev_state.round_idx)
        return [
            SubstrateSpec(
                id="suberic_diacid",
                smiles="OC(=O)CCCCCCC(=O)O",
                chain="S",
                parent_id="adipic_diacid",
            )
        ]

    history = run_codesign_campaign(cfg, run_msa=False, run_boltz=False, substrate_proposal_fn=mock_substrate_gen)
    assert len(history) == 2
    assert called_rounds == [0]
    assert (tmp_path / "campaign" / "round_1" / "boltz_inputs" / "test_dh__suberic_diacid.yaml").exists()


def test_codesign_cli_evaluate(tmp_path: Path) -> None:
    pdb = _write_diacid_complex_pdb(tmp_path / "wt.pdb", with_clash=False, anchored_distal=True)
    enz_mut = apply_point_mutation(_sample_enzyme(), "L4R")
    assert enz_mut is not None
    cfg_path = tmp_path / "eval_cfg.json"
    cfg_path.write_text(
        json.dumps({"enzyme": enz_mut.to_dict(), "substrate": _sample_substrate().to_dict()})
    )
    out_path = tmp_path / "report.json"
    rc = codesign_cli_main(["evaluate", str(pdb), "--config", str(cfg_path), "--output", str(out_path)])
    assert rc == 0
    rep = json.loads(out_path.read_text())
    assert rep["enzyme_id"] == "test_dh_L4R"
    assert rep["substrate_id"] == "adipic_diacid"
    assert rep["pass_clash"] is True
    assert rep["geometry"]["mean_distance_A"] < 3.5
    assert rep["subscores"]["anchoring"] >= 0.5


def test_smiles_agnostic_reactive_geometry_resolver(tmp_path: Path) -> None:
    """Verify resolve_reactive_geometry picks terminal aldehyde over internal amide C=O."""
    from attack_geometry.structure import load_structure
    from codesign.compatibility import resolve_reactive_geometry

    # Synthetic PA6 dimer aldehyde with Boltz-style arbitrary atom names (O11, C14, ...)
    lines = [
        _pdb_line("ATOM", 1, "CA", "ALA", "A", 1, (0.0, 5.0, 0.0), "C"),
        _pdb_line("HETATM", 2, "C4N", "NAD", "C", 1, (0.0, 0.0, 0.0), "C"),
        # Terminal aldehyde: C14=O11 bonded only to C16
        _pdb_line("HETATM", 3, "O11", "LIG", "S", 1, (2.5, 1.2, 0.0), "O"),
        _pdb_line("HETATM", 4, "C14", "LIG", "S", 1, (3.2, 0.2, 0.0), "C"),
        _pdb_line("HETATM", 5, "C16", "LIG", "S", 1, (4.7, 0.2, 0.0), "C"),
        # Internal amide: C20(=O21)-N22-C23
        _pdb_line("HETATM", 6, "C20", "LIG", "S", 1, (6.2, 0.2, 0.0), "C"),
        _pdb_line("HETATM", 7, "O21", "LIG", "S", 1, (6.2, 1.4, 0.0), "O"),
        _pdb_line("HETATM", 8, "N22", "LIG", "S", 1, (7.5, 0.2, 0.0), "N"),
        _pdb_line("HETATM", 9, "C23", "LIG", "S", 1, (8.9, 0.2, 0.0), "C"),
        "END\n",
    ]
    pdb = tmp_path / "nylon_ald.pdb"
    pdb.write_text("".join(lines))

    base_geom = GeometryConfig(
        donor=AtomSelector(chain="C", atom="C4N"),
        electrophile=AtomSelector(chain="S", atom="AUTO"),
        leaving=AtomSelector(chain="S", atom="AUTO"),
    )
    sub = SubstrateSpec(id="PA6_HH_ald", smiles="O=CCCCCC(=O)NCCCCCC(=O)O", chain="S", reactive_group="carbonyl")
    resolved = resolve_reactive_geometry(load_structure(pdb), base_geom, sub)
    assert resolved.electrophile.atom_names == ("C14",)
    assert resolved.leaving is not None
    assert resolved.leaving.atom_names == ("O11",)


def test_amide_planarity_and_combined_mutants(tmp_path: Path) -> None:
    """Verify trans vs cis amide detection and orthogonal double-mutant recombination."""
    from attack_geometry.structure import load_structure
    from codesign import check_amide_planarity, propose_combined_mutants

    # Trans amide: C1-C2(=O)-N3-C4 with omega ~ 180 deg
    trans_lines = [
        _pdb_line("HETATM", 1, "C1", "LIG", "S", 1, (0.0, 1.0, 0.0), "C"),
        _pdb_line("HETATM", 2, "C2", "LIG", "S", 1, (1.5, 0.0, 0.0), "C"),
        _pdb_line("HETATM", 3, "O2", "LIG", "S", 1, (1.5, -1.23, 0.0), "O"),
        _pdb_line("HETATM", 4, "N3", "LIG", "S", 1, (2.8, 0.0, 0.0), "N"),
        _pdb_line("HETATM", 5, "C4", "LIG", "S", 1, (4.0, -1.0, 0.0), "C"),
        "END\n",
    ]
    p_trans = tmp_path / "trans.pdb"
    p_trans.write_text("".join(trans_lines))
    ok_t, omegas_t = check_amide_planarity(load_structure(p_trans).atoms)
    assert ok_t and len(omegas_t) == 1 and abs(omegas_t[0]) > 170.0

    # Cis amide: C4 on same side as C1 (omega ~ 0 deg)
    cis_lines = [
        _pdb_line("HETATM", 1, "C1", "LIG", "S", 1, (0.0, 1.0, 0.0), "C"),
        _pdb_line("HETATM", 2, "C2", "LIG", "S", 1, (1.5, 0.0, 0.0), "C"),
        _pdb_line("HETATM", 3, "O2", "LIG", "S", 1, (1.5, -1.23, 0.0), "O"),
        _pdb_line("HETATM", 4, "N3", "LIG", "S", 1, (2.8, 0.0, 0.0), "N"),
        _pdb_line("HETATM", 5, "C4", "LIG", "S", 1, (4.0, 1.0, 0.0), "C"),
        "END\n",
    ]
    p_cis = tmp_path / "cis.pdb"
    p_cis.write_text("".join(cis_lines))
    ok_c, omegas_c = check_amide_planarity(load_structure(p_cis).atoms)
    assert not ok_c and abs(omegas_c[0]) < 15.0

    # Orthogonal double-mutant recombination
    wt = _sample_enzyme()
    m1 = apply_point_mutation(wt, "W3A")
    m2 = apply_point_mutation(wt, "L4R")
    assert m1 is not None and m2 is not None
    pdb_mut = _write_diacid_complex_pdb(tmp_path / "m.pdb", with_clash=False, anchored_distal=True)
    r1 = evaluate_complex_compatibility([pdb_mut], m1, _sample_substrate())
    r2 = evaluate_complex_compatibility([pdb_mut], m2, _sample_substrate())
    combos = propose_combined_mutants([r1, r2], {m1.id: m1, m2.id: m2})
    assert len(combos) == 1
    assert set(combos[0].mutations) == {"W3A", "L4R"}
    assert combos[0].sequence == "MSARA"


def test_prefold_and_postfold_validation(tmp_path: Path) -> None:
    """Verify general pre-fold input QC and post-fold structural validity checks."""
    from attack_geometry.structure import load_structure
    from codesign import validate_cofold_input, validate_cofolded_structure

    enz = _sample_enzyme()
    sub = _sample_substrate()

    # Valid input
    ok_in = validate_cofold_input(enz, sub)
    assert ok_in.valid

    # Chain collision should fail pre-fold validation
    bad_sub = SubstrateSpec(id="bad", smiles="CCC", chain="C")  # collides with NAD on chain C
    bad_in = validate_cofold_input(enz, bad_sub)
    assert not bad_in.valid
    assert any("duplicate chain" in e for e in bad_in.errors)

    # Valid co-folded structure passes
    pdb = _write_diacid_complex_pdb(tmp_path / "good.pdb", with_clash=False, anchored_distal=False)
    ok_st = validate_cofolded_structure(load_structure(pdb), enz, sub)
    assert ok_st.valid

    # Mismatched sequence in co-folded structure fails
    wrong_enz = apply_point_mutation(enz, "L4R")
    assert wrong_enz is not None
    bad_st = validate_cofolded_structure(load_structure(pdb), wrong_enz, sub)
    assert not bad_st.valid
    assert any("sequence differs" in e for e in bad_st.errors)


def test_assess_oligomeric_interface(tmp_path: Path) -> None:
    """Verify diagnostic oligomeric-state recommendation from biological assembly geometry."""
    from attack_geometry.structure import load_structure
    from codesign import assess_oligomeric_interface

    # Dimer with partner chain B 4.5 A from active site residue 2 -> oligomer_from_round_0
    lines = [
        _pdb_line("ATOM", 1, "CA", "SER", "A", 2, (0.0, 0.0, 0.0), "C"),
        _pdb_line("ATOM", 2, "CA", "PHE", "B", 272, (4.5, 0.0, 0.0), "C"),
        "END\n",
    ]
    p_close = tmp_path / "close_dimer.pdb"
    p_close.write_text("".join(lines))
    res_close = assess_oligomeric_interface(load_structure(p_close), [2])
    assert res_close["recommendation"] == "oligomer_from_round_0"
    assert res_close["closest_partner_chain"] == "B"

    # Dimer with partner chain B 9.0 A away -> monomer_screen_dimer_verify
    lines_rim = [
        _pdb_line("ATOM", 1, "CA", "SER", "A", 2, (0.0, 0.0, 0.0), "C"),
        _pdb_line("ATOM", 2, "CA", "PHE", "B", 272, (9.0, 0.0, 0.0), "C"),
        "END\n",
    ]
    p_rim = tmp_path / "rim_dimer.pdb"
    p_rim.write_text("".join(lines_rim))
    res_rim = assess_oligomeric_interface(load_structure(p_rim), [2])
    assert res_rim["recommendation"] == "monomer_screen_dimer_verify"


def test_compute_continuous_nac_mechanism_aware() -> None:
    import pytest
    from codesign.compatibility import compute_continuous_nac

    # Hydride transfer (d0=3.2 A, theta0=107 deg)
    enz_ht = EnzymeSpec.from_dict({
        "id": "ht",
        "sequence": "ACDEFGHIK",
        "mechanism": "hydride_transfer",
        "target_angle_deg": 107.0,
        "thresholds": {"max_distance_A": 4.0, "min_angle_deg": 82.0, "max_angle_deg": 132.0},
    })
    assert compute_continuous_nac(3.1, 107.0, enz_ht) == pytest.approx(1.0)
    assert compute_continuous_nac(4.0, 107.0, enz_ht) == pytest.approx(0.60653, rel=1e-3)
    assert compute_continuous_nac(3.2, 152.0, enz_ht) < 0.25

    # Inline SN2 (d0=3.2 A, theta0=180 deg)
    enz_sn2 = EnzymeSpec.from_dict({
        "id": "sn2",
        "sequence": "ACDEFGHIK",
        "mechanism": "inline_sn2",
    })
    assert compute_continuous_nac(3.2, 180.0, enz_sn2) == pytest.approx(1.0)
    assert compute_continuous_nac(3.2, 107.0, enz_sn2) < 0.15

    # Distance-only covalent catalysis (theta0=None -> angle omitted cleanly)
    enz_cov = EnzymeSpec.from_dict({
        "id": "cov",
        "sequence": "ACDEFGHIK",
        "mechanism": "covalent_catalysis",
    })
    assert compute_continuous_nac(2.8, 45.0, enz_cov) == pytest.approx(1.0)
    assert compute_continuous_nac(3.1, 45.0, enz_cov) == pytest.approx(compute_continuous_nac(3.1, None, enz_cov))





