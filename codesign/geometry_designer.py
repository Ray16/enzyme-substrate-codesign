"""Geometry-Only (S_NAC-Only) Co-Design Baseline — Zero Pharmacophore Matching.

Provides a clean, apples-to-apples ablation baseline against
`codesign/pharmacophore_designer.py`:
  - Uses the EXACT same dual-model (Boltz-2 + Mol-1) fusion, MSA PSSM
    evolutionary guardrail, and output schema (`CodesignAction`,
    `RecombinedDesign`),
  - Uses ONLY continuous catalytic geometry (`S_NAC(d, θ)`), heavy-atom
    steric clashes / tight contacts, and reactive-corridor steric clearance
    (NO pharmacophore feature typing, NO HBA/HBD polarity matching, NO
    Zone 1–2 carboxylate trap rules).
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

import gemmi
import numpy as np

from codesign.pharmacophore import AA3_TO_1, _compute_pose_nac, _parse_complex
from codesign.pharmacophore_designer import (
    DESIGNABLE_SIDECHAIN,
    IMMUTABLE_CATALYTIC,
    CodesignAction,
    RecombinedDesign,
    parse_a3m_frequencies,
    score_msa_pssm_guardrail,
)

# Conservative volume step-down map for pure steric/tunnel carving
STERIC_STEP_DOWN: dict[str, tuple[str, ...]] = {
    "TRP": ("A", "F", "L"),
    "TYR": ("F", "A", "S"),
    "PHE": ("A", "L", "V"),
    "MET": ("A", "V", "L"),
    "LEU": ("A", "V"),
    "ILE": ("V", "A"),
    "VAL": ("A",),
    "ARG": ("A", "S", "L"),
    "LYS": ("A", "S", "L"),
    "GLN": ("A", "S"),
    "GLU": ("A", "S"),
    "HIS": ("A", "S"),
}

BULKY_AA3 = frozenset(STERIC_STEP_DOWN.keys())


@dataclass(frozen=True)
class GeometryReadiness:
    """Geometry-only Stage 1 Discovery ranking (no pharmacophore terms)."""
    label: str
    mean_s_nac: float
    clash_free_rate: float
    min_attack_dist_A: float | None
    readiness_score: float
    verdict: str  # "TIER1_READY" | "NEAR_NAC" | "BLOCKED"

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class GeometryVerification:
    """Geometry-only closed-loop verification of Round t vs. Parent."""
    design_label: str
    parent_label: str
    delta_s_nac: float
    delta_clash_free_rate: float
    delta_min_dist_A: float | None
    status: str  # "CONFIRMED" | "PARTIAL" | "FALSIFIED"
    summary: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# ---------------------------------------------------------------------------
# Stage 1: Geometry-Only Readiness Scorer
# ---------------------------------------------------------------------------

def score_geometry_readiness(
    label: str,
    s_nac_values: Sequence[float],
    clash_free_flags: Sequence[bool],
    attack_dists_A: Sequence[float | None] = (),
) -> GeometryReadiness:
    """Rank a WT homolog purely by S_NAC, clash-free rate, and attack distance."""
    if not s_nac_values:
        raise ValueError("s_nac_values must be non-empty")
    n = len(s_nac_values)
    mean_nac = sum(s_nac_values) / n
    cf_rate = sum(1 for f in clash_free_flags if f) / max(1, len(clash_free_flags))
    valid_d = [d for d in attack_dists_A if d is not None]
    min_d = min(valid_d) if valid_d else None

    dist_term = max(0.0, min(1.0, (6.0 - min_d) / 3.0)) if min_d is not None else 0.0
    score = round(0.60 * mean_nac + 0.25 * cf_rate + 0.15 * dist_term, 4)

    if mean_nac >= 0.30 and cf_rate >= 0.60:
        verdict = "TIER1_READY"
    elif (min_d is not None and min_d <= 5.5) or mean_nac >= 0.10:
        verdict = "NEAR_NAC"
    else:
        verdict = "BLOCKED"

    return GeometryReadiness(
        label=label,
        mean_s_nac=round(mean_nac, 4),
        clash_free_rate=round(cf_rate, 4),
        min_attack_dist_A=round(min_d, 3) if min_d is not None else None,
        readiness_score=score,
        verdict=verdict,
    )


# ---------------------------------------------------------------------------
# Stage 2: Pure 3D Geometry Proposal Engine (No Pharmacophore)
# ---------------------------------------------------------------------------

def _scan_pose_sterics(
    structure_path: str | Path,
    *,
    ligand_chain: str | None = None,
    clash_cutoff_A: float = 2.6,
    corridor_cutoff_A: float = 4.2,
    locked_positions: Sequence[int] = (),
) -> tuple[list[tuple[str, str, int, float]], list[tuple[str, str, int, float]]]:
    """Return (steric_clashes, bulky_corridor_residues) using pure heavy-atom distances."""
    lig_ch, lig_atoms, prot_atoms, _cof_atoms = _parse_complex(
        structure_path, ligand_chain=ligand_chain
    )
    if not lig_atoms or not prot_atoms:
        return [], []

    lig_xyz = np.array([a[2] for a in lig_atoms], dtype=float)
    locked = set(locked_positions)

    # Group sidechain heavy atoms by (chain, resname, resnum)
    backbone_names = {"N", "CA", "C", "O", "OXT"}
    res_min_dist: dict[tuple[str, str, int], float] = {}
    for pa in prot_atoms:
        if pa["atom_name"] in backbone_names:
            continue
        rnum = int(pa["resnum"])
        if rnum in locked:
            continue
        pt = np.array(pa["xyz"], dtype=float)
        d = float(np.min(np.linalg.norm(lig_xyz - pt[None, :], axis=-1)))
        key = (pa["chain"], pa["resname"], rnum)
        if key not in res_min_dist or d < res_min_dist[key]:
            res_min_dist[key] = d

    clashes = [
        (ch, rn, rnum, d)
        for (ch, rn, rnum), d in res_min_dist.items()
        if d <= clash_cutoff_A and rn in BULKY_AA3
    ]
    corridor = [
        (ch, rn, rnum, d)
        for (ch, rn, rnum), d in res_min_dist.items()
        if clash_cutoff_A < d <= corridor_cutoff_A and rn in BULKY_AA3
    ]
    clashes.sort(key=lambda x: x[3])
    corridor.sort(key=lambda x: x[3])
    return clashes, corridor


def propose_geometry_actions(
    structures_by_model: Mapping[str, Sequence[str | Path]],
    *,
    ligand_chain: str | None = None,
    locked_positions: Sequence[int] = (),
    a3m_path: str | Path | None = None,
    clash_cutoff_A: float = 2.6,
    corridor_cutoff_A: float = 4.2,
    min_occupancy: float = 0.40,
    max_actions: int = 10,
) -> list[CodesignAction]:
    """Generate geometry-only steric carving & tunnel-widening proposals (no pharmacophore)."""
    if not structures_by_model:
        return []

    a3m_freqs = parse_a3m_frequencies(a3m_path) if a3m_path and Path(a3m_path).exists() else None

    # Track per-model occupancy for clashes vs. tight bulky corridor contacts
    # key = (category, "A:TRP58", resname, resnum) -> {model: count_of_poses}
    hits_by_model: dict[tuple[str, str, str, int], dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
    n_poses_by_model: dict[str, int] = {}

    for model_name, paths in structures_by_model.items():
        n_poses_by_model[model_name] = max(1, len(paths))
        for sp in paths:
            clashes, corridor = _scan_pose_sterics(
                sp,
                ligand_chain=ligand_chain,
                clash_cutoff_A=clash_cutoff_A,
                corridor_cutoff_A=corridor_cutoff_A,
                locked_positions=locked_positions,
            )
            for ch, rn, rnum, d in clashes:
                hits_by_model[("STERIC_CARVING", f"{ch}:{rn}{rnum}", rn, rnum)][model_name].append(d)
            for ch, rn, rnum, d in corridor:
                hits_by_model[("TUNNEL_WIDENING", f"{ch}:{rn}{rnum}", rn, rnum)][model_name].append(d)

    actions: list[CodesignAction] = []
    seen_res: set[str] = set()
    # Process STERIC_CARVING before TUNNEL_WIDENING so clashing residues aren't duplicated
    sorted_keys = sorted(hits_by_model.keys(), key=lambda k: (0 if k[0] == "STERIC_CARVING" else 1, k[1]))

    for cat, res_key, rn, rnum in sorted_keys:
        if res_key in seen_res:
            continue
        model_dists = hits_by_model[(cat, res_key, rn, rnum)]
        occs = {m: len(ds) / n_poses_by_model[m] for m, ds in model_dists.items()}
        qual_models = tuple(sorted(m for m, o in occs.items() if o >= min_occupancy))
        if not qual_models:
            continue

        mean_occ = sum(occs[m] for m in qual_models) / len(qual_models)
        min_d = min(min(model_dists[m]) for m in qual_models)
        wt1 = AA3_TO_1.get(rn, "X")
        targets = STERIC_STEP_DOWN.get(rn, ())
        muts = [f"{wt1}{rnum}{t}" for t in targets if t != wt1]
        if not muts:
            continue

        tier = IMMUTABLE_CATALYTIC if rnum in set(locked_positions) else DESIGNABLE_SIDECHAIN
        guardrails = tuple(
            score_msa_pssm_guardrail(mut, mutability_tier=tier, is_interface=False, a3m_freqs=a3m_freqs)
            for mut in muts
        )
        viable = tuple(g.mutation for g in guardrails if g.status != "BLOCK_IMMUTABLE")
        if not viable:
            continue

        consensus_mult = 1.45 if len(qual_models) >= 2 else 1.0
        cat_weight = 1.25 if cat == "STERIC_CARVING" else 0.85
        caution_pen = 0.85 if all(g.status != "PASS" for g in guardrails) else 1.0
        prio = round(mean_occ * consensus_mult * cat_weight * caution_pen, 4)

        seen_res.add(res_key)
        actions.append(
            CodesignAction(
                action_type="ENZYME_MUTATION",
                category=cat,
                zone="GeometryOnly",
                target_feature=f"heavy_atom_contact<= {min_d:.2f}A",
                residue=res_key,
                suggested_edits=viable,
                models_supporting=qual_models,
                mean_occupancy=round(mean_occ, 3),
                mutability_tier=tier,
                is_interface=False,
                priority_score=prio,
                guardrails=guardrails,
                rationale=f"Geometry-only {cat.lower()}: bulky {res_key} at {min_d:.2f} Å (occ {mean_occ:.0%}).",
            )
        )

    actions.sort(key=lambda a: (-a.priority_score, -len(a.models_supporting), a.residue or ""))
    return actions[:max_actions]


def recombine_geometry_proposals(
    actions: Sequence[CodesignAction],
    *,
    max_mutations: int = 2,
    max_designs: int = 6,
) -> list[RecombinedDesign]:
    """Combine top distinct-residue geometry-only mutations."""
    enz = [a for a in actions if a.action_type == "ENZYME_MUTATION" and a.suggested_edits]
    if len(enz) < 2 or max_mutations < 2:
        return []
    out: list[RecombinedDesign] = []
    for i in range(len(enz)):
        for j in range(i + 1, len(enz)):
            a, b = enz[i], enz[j]
            if a.residue == b.residue:
                continue
            out.append(
                RecombinedDesign(
                    mutations=(a.suggested_edits[0], b.suggested_edits[0]),
                    zones=("GeometryOnly", "GeometryOnly"),
                    categories=(a.category, b.category),
                    target_features=(a.target_feature, b.target_feature),
                    combined_priority=round(a.priority_score + b.priority_score, 4),
                    any_interface_risk=False,
                    rationale=f"Geometry-only pair: {a.suggested_edits[0]} + {b.suggested_edits[0]}.",
                )
            )
    out.sort(key=lambda d: -d.combined_priority)
    return out[:max_designs]


def verify_geometry_round(
    design_label: str,
    parent_label: str,
    *,
    parent_s_nac: float,
    design_s_nac: float,
    parent_cf_rate: float,
    design_cf_rate: float,
    parent_min_dist_A: float | None = None,
    design_min_dist_A: float | None = None,
) -> GeometryVerification:
    """Geometry-only closed-loop verification (pure S_NAC + clash-free rate + distance)."""
    d_snac = design_s_nac - parent_s_nac
    d_cf = design_cf_rate - parent_cf_rate
    d_dist = (design_min_dist_A - parent_min_dist_A) if (parent_min_dist_A is not None and design_min_dist_A is not None) else None

    if d_snac >= 0.05 and d_cf >= -0.10:
        status = "CONFIRMED"
        summary = f"Confirmed (geometry-only): ΔS_NAC={d_snac:+.2f}, Δcf={d_cf:+.0%}."
    elif (d_dist is not None and d_dist <= -0.40) or d_cf >= 0.20:
        status = "PARTIAL"
        summary = f"Partial (geometry-only): ΔS_NAC={d_snac:+.2f}, Δd_min={d_dist if d_dist is not None else 0.0:+.2f} Å."
    else:
        status = "FALSIFIED"
        summary = f"Falsified (geometry-only): ΔS_NAC={d_snac:+.2f}, Δcf={d_cf:+.0%}."

    return GeometryVerification(
        design_label=design_label,
        parent_label=parent_label,
        delta_s_nac=round(d_snac, 4),
        delta_clash_free_rate=round(d_cf, 4),
        delta_min_dist_A=round(d_dist, 3) if d_dist is not None else None,
        status=status,
        summary=summary,
    )
