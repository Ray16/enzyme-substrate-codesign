"""Enzyme-substrate structural compatibility evaluation and rational co-design suggestions.

Combines catalytic geometry scoring (``attack_geometry``), active-site functional-group
contact analysis (``contact_analysis``), spatial role assignment (reactive head vs.
internal linker vs. distal tail), steric bottleneck profiling, and Boltz-2 confidence
metrics into a single actionable ``CompatibilityReport``.
"""
from __future__ import annotations

import math
import statistics
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from attack_geometry.boltz import DEFAULT_CONFIDENCE_SCALARS, read_confidence
from attack_geometry.config import AtomSelector, ExtraMetricSpec, GeometryConfig
from attack_geometry.metrics import (
    clash_fraction,
    evaluate_attack_geometry,
    evaluate_extra_metrics,
    evaluate_extra_thresholds,
    evaluate_thresholds,
    summarize_ensemble,
)
from attack_geometry.structure import (
    THREE_TO_ONE,
    AtomRecord,
    Structure,
    load_structure,
)
from contact_analysis.substrate_contacts import (
    analyze_pose,
    detect_functional_groups,
    split_ligands,
)

from .models import (
    CompatibilityReport,
    DesignSuggestion,
    EnzymeSpec,
    FunctionalGroupContact,
    SCHEMA_VERSION,
    SubstrateSpec,
)

BULKY_RESNAMES = frozenset({
    "TRP", "TYR", "PHE", "HIS", "HIE", "HID", "HIP",
    "ARG", "LYS", "LEU", "ILE", "MET", "GLN", "GLU",
})

BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O", "OXT"})

#: Default truncation targets when relieving steric clashes/crowding in a pocket or tunnel.
STERIC_RELIEF_AAS: tuple[str, ...] = ("A", "G", "V", "S", "T")


def _aa1(resname: str) -> str:
    return THREE_TO_ONE.get(resname.upper(), "X")


def _group_center(group: dict[str, Any]) -> np.ndarray:
    atoms = group.get("atoms") or []
    if not atoms:
        return np.zeros(3, dtype=float)
    return np.mean(np.asarray([a.xyz for a in atoms], dtype=float), axis=0)


def assign_group_roles(
    groups: Sequence[dict[str, Any]],
    catalytic_xyz: np.ndarray | None,
) -> list[tuple[str, float | None]]:
    """Classify each substrate functional group as ``reactive_head``, ``linker``, or ``distal_tail``.

    For bifunctional or oligomeric substrates (e.g., aliphatic diacids or nylon
    oligomers), this explicitly distinguishes the attacking/reactive end from
    internal amide/ester linkers and the remote/distal end so anchoring
    mutations can target either end.
    """
    if not groups:
        return []
    centers = [_group_center(g) for g in groups]
    if catalytic_xyz is None:
        # Without a catalytic reference, use the molecular span along the principal axis
        if len(groups) == 1:
            return [("reactive_head", None)]
        dists_between = np.linalg.norm(
            np.asarray(centers)[:, None, :] - np.asarray(centers)[None, :, :], axis=-1
        )
        i_max, j_max = np.unravel_index(int(np.argmax(dists_between)), dists_between.shape)
        roles: list[tuple[str, float | None]] = []
        for idx in range(len(groups)):
            if idx == i_max:
                roles.append(("reactive_head", None))
            elif idx == j_max:
                roles.append(("distal_tail", None))
            else:
                roles.append(("linker", None))
        return roles

    dists = [float(np.linalg.norm(c - catalytic_xyz)) for c in centers]
    head_idx = int(np.argmin(dists))
    head_xyz = centers[head_idx]
    dist_from_head = [float(np.linalg.norm(c - head_xyz)) for c in centers]
    tail_idx = int(np.argmax(dist_from_head))

    roles = []
    for idx, d_cat in enumerate(dists):
        if idx == head_idx or d_cat <= 4.5:
            roles.append(("reactive_head", d_cat))
        elif idx == tail_idx and len(groups) >= 2 and dist_from_head[idx] >= 5.0:
            roles.append(("distal_tail", d_cat))
        else:
            roles.append(("linker", d_cat))
    return roles


def _bonded_atoms(atom: AtomRecord, candidates: Sequence[AtomRecord], cutoff: float = 1.9) -> list[AtomRecord]:
    if not candidates:
        return []
    pts = np.asarray([c.xyz for c in candidates], dtype=float)
    dists = np.linalg.norm(pts - atom.xyz, axis=1)
    return [c for c, d in zip(candidates, dists) if 0.1 < d < cutoff]


def resolve_reactive_geometry(
    structure: Structure,
    base_geometry: GeometryConfig,
    substrate: SubstrateSpec,
) -> GeometryConfig:
    """Resolve SMILES-agnostic reactive substrate atoms from the 3D covalent graph.

    Boltz-2 assigns arbitrary atom names (e.g., ``C14``, ``O11``, ``N7``) to
    SMILES ligands. When ``base_geometry`` references ``AUTO`` or an atom name
    not present on ``substrate.chain``, this helper uses ``substrate.reactive_group``
    (``'aldehyde'``, ``'carbonyl'``, ``'amine'``, ``'amine_alpha_c'``,
    ``'hydroxyl'``, ``'carboxylate'``) to automatically locate the exact reactive
    heavy atoms on the substrate.
    """
    sub_atoms = [a for a in structure.atoms if a.chain == substrate.chain and a.record_type == "HETATM"]
    if not sub_atoms:
        return base_geometry

    sub_names = {a.name for a in sub_atoms}
    elec_sel = base_geometry.electrophile
    needs_auto = (
        elec_sel.chain == substrate.chain
        and (
            (elec_sel.atom is not None and (elec_sel.atom.upper() == "AUTO" or elec_sel.atom not in sub_names))
            or (elec_sel.atom_names and not any(n in sub_names for n in elec_sel.atom_names))
        )
    )
    if not needs_auto or not substrate.reactive_group:
        return base_geometry

    rg = substrate.reactive_group.strip().lower()
    c_atoms = [a for a in sub_atoms if a.element.upper() == "C"]
    o_atoms = [a for a in sub_atoms if a.element.upper() == "O"]
    n_atoms = [a for a in sub_atoms if a.element.upper() == "N"]
    groups = detect_functional_groups(sub_atoms)

    elec_names: list[str] = []
    leaving_names: list[str] = []

    if rg in {"aldehyde", "carbonyl"}:
        # Prefer terminal aldehyde C=O (no bonded N, <= 1 bonded C) over internal amide C=O
        aldehydes: list[tuple[AtomRecord, AtomRecord]] = []
        ketones: list[tuple[AtomRecord, AtomRecord]] = []
        for g in groups:
            if g["kind"] != "carbonyl":
                continue
            c = g["center"]
            o_list = [a for a in g["atoms"] if a.element.upper() == "O"]
            if not o_list:
                continue
            if _bonded_atoms(c, n_atoms):
                continue  # skip amide carbonyls
            if len(_bonded_atoms(c, c_atoms)) <= 1:
                aldehydes.append((c, o_list[0]))
            else:
                ketones.append((c, o_list[0]))
        chosen = aldehydes if aldehydes else ketones
        elec_names = [c.name for c, _ in chosen]
        leaving_names = [o.name for _, o in chosen]
    elif rg in {"amine", "primary_amine"}:
        amines = [g["center"] for g in groups if g["kind"] == "amine"]
        if base_geometry.leaving is not None and base_geometry.leaving.chain == substrate.chain:
            # Hydride transfer (AmDH): electrophile is alpha-C bonded to amine N, leaving is amine N
            for n_atom in amines:
                alpha_cs = _bonded_atoms(n_atom, c_atoms)
                for c_atom in alpha_cs:
                    elec_names.append(c_atom.name)
                leaving_names.append(n_atom.name)
        else:
            # Covalent / transaminase: electrophile is the primary amine N directly
            elec_names = [n.name for n in amines]
    elif rg == "hydroxyl":
        ohs = [g["center"] for g in groups if g["kind"] == "hydroxyl"]
        for o_atom in ohs:
            alpha_cs = _bonded_atoms(o_atom, c_atoms)
            for c_atom in alpha_cs:
                elec_names.append(c_atom.name)
            leaving_names.append(o_atom.name)
    elif rg == "carboxylate":
        for g in groups:
            if g["kind"] == "carboxylate":
                elec_names.append(g["center"].name)
                leaving_names.extend(a.name for a in g["atoms"] if a.element.upper() == "O")

    if not elec_names:
        return base_geometry

    new_elec = AtomSelector(chain=substrate.chain, atom_names=tuple(dict.fromkeys(elec_names)))
    new_leaving = base_geometry.leaving
    if base_geometry.leaving is not None and base_geometry.leaving.chain == substrate.chain and leaving_names:
        new_leaving = AtomSelector(chain=substrate.chain, atom_names=tuple(dict.fromkeys(leaving_names)))

    # Also auto-resolve any extra_metrics targeting substrate.chain with missing/AUTO atom name
    new_extras: list[ExtraMetricSpec] = []
    for em in base_geometry.extra_metrics:
        em_elec = em.electrophile
        if (
            em_elec.chain == substrate.chain
            and em_elec.atom is not None
            and (em_elec.atom.upper() == "AUTO" or em_elec.atom not in sub_names)
            and leaving_names
        ):
            em_elec = AtomSelector(chain=substrate.chain, atom_names=tuple(dict.fromkeys(leaving_names)))
            new_extras.append(
                ExtraMetricSpec(
                    name=em.name,
                    donor=em.donor,
                    electrophile=em_elec,
                    leaving=em.leaving,
                    dihedral_ref=em.dihedral_ref,
                    max_distance_A=em.max_distance_A,
                    min_angle_deg=em.min_angle_deg,
                    max_angle_deg=em.max_angle_deg,
                    min_dihedral_deg=em.min_dihedral_deg,
                    max_dihedral_deg=em.max_dihedral_deg,
                )
            )
        else:
            new_extras.append(em)

    return GeometryConfig(
        donor=base_geometry.donor,
        electrophile=new_elec,
        leaving=new_leaving,
        dihedral_ref=base_geometry.dihedral_ref,
        extra_metrics=tuple(new_extras),
    )


def _protein_residues_by_num(
    structure: Structure,
    chain: str,
) -> dict[int, tuple[str, dict[str, np.ndarray]]]:
    out: dict[int, tuple[str, dict[str, np.ndarray]]] = {}
    for a in structure.atoms:
        if a.record_type != "ATOM" or a.chain != chain:
            continue
        if a.resnum not in out:
            out[a.resnum] = (a.resname.upper(), {})
        out[a.resnum][1][a.name] = a.xyz
    return out


def find_anchor_candidates(
    structure: Structure,
    group: dict[str, Any],
    protein_chain: str,
    protected_residues: Sequence[int] = (),
    min_dist_A: float = 2.8,
    max_dist_A: float = 6.8,
    max_candidates: int = 3,
) -> list[dict[str, Any]]:
    """Find non-catalytic pocket residues positioned to anchor an unsatisfied polar group.

    Checks sidechain-facing orientation (CA->CB vector pointing toward the group)
    and recommends complementary amino acids:
    - Anionic groups (carboxylate, phosphate): Arg/Lys salt bridge or Gln/Asn/Ser/Thr H-bond.
    - Cationic groups (amine): Asp/Glu salt bridge or Asn/Gln/Ser/Thr H-bond.
    - Neutral polar groups (amide, carbonyl, hydroxyl, ester): Gln/Asn/Ser/Thr/Tyr/His H-bond.
    """
    protected = set(protected_residues)
    g_atoms = group.get("atoms") or []
    if not g_atoms:
        return []
    g_pts = np.asarray([a.xyz for a in g_atoms], dtype=float)
    g_center = np.mean(g_pts, axis=0)
    charge = int(group.get("charge", 0))

    residues = _protein_residues_by_num(structure, protein_chain)
    candidates: list[dict[str, Any]] = []

    for resnum, (resname, atoms) in residues.items():
        if resnum in protected or "CA" not in atoms:
            continue
        ca = atoms["CA"]
        anchor_ref = atoms.get("CB", ca)
        # Sidechain heavy atoms if present
        sc_pts = [xyz for name, xyz in atoms.items() if name not in BACKBONE_ATOMS]
        ref_pts = np.asarray(sc_pts if sc_pts else [anchor_ref], dtype=float)
        min_d = float(np.linalg.norm(ref_pts[:, None, :] - g_pts[None, :, :], axis=-1).min())
        cb_d = float(np.linalg.norm(anchor_ref - g_center))

        if not (min_dist_A <= min_d <= max_dist_A or min_dist_A <= cb_d <= max_dist_A):
            continue

        # Check orientation: CB should not point strongly away from the substrate group
        facing_cos = 1.0
        if "CB" in atoms:
            v_sc = atoms["CB"] - ca
            v_sub = g_center - ca
            n1 = float(np.linalg.norm(v_sc))
            n2 = float(np.linalg.norm(v_sub))
            if n1 > 1e-6 and n2 > 1e-6:
                facing_cos = float(np.dot(v_sc, v_sub) / (n1 * n2))
                if facing_cos < -0.15:
                    continue

        wt_aa = _aa1(resname)
        if charge < 0:
            # Prefer Arg/Lys for salt bridges when space allows (>= 3.8 A to CB), plus polar donors
            proposed = ("R", "K", "Q", "N", "S", "T") if cb_d >= 3.8 else ("S", "T", "N", "Q", "K", "R")
        elif charge > 0:
            proposed = ("D", "E", "N", "Q", "S", "T")
        else:
            proposed = ("Q", "N", "S", "T", "Y", "H")

        proposed_filtered = tuple(aa for aa in proposed if aa != wt_aa)
        if not proposed_filtered:
            continue

        candidates.append({
            "chain": protein_chain,
            "resnum": resnum,
            "wt_resname": resname,
            "wt_aa": wt_aa,
            "min_dist_A": round(min_d, 3),
            "cb_dist_A": round(cb_d, 3),
            "facing_cos": round(facing_cos, 3),
            "proposed_aas": list(proposed_filtered[:4]),
            "mutation_codes": [f"{wt_aa}{resnum}{aa}" for aa in proposed_filtered[:4]],
        })

    candidates.sort(key=lambda c: (abs(c["cb_dist_A"] - 4.8), c["min_dist_A"]))
    return candidates[:max_candidates]


def find_steric_bottlenecks(
    structure: Structure,
    substrate_atoms: Sequence[AtomRecord],
    protein_chain: str,
    protected_residues: Sequence[int] = (),
    catalytic_xyz: np.ndarray | None = None,
    clash_cutoff_A: float = 2.6,
    crowd_cutoff_A: float = 3.1,
) -> list[dict[str, Any]]:
    """Identify protein residues clashing with or tightly crowding the substrate."""
    if not substrate_atoms:
        return []
    protected = set(protected_residues)
    sub_pts = np.asarray([a.xyz for a in substrate_atoms], dtype=float)
    residues = _protein_residues_by_num(structure, protein_chain)

    bottlenecks: list[dict[str, Any]] = []
    for resnum, (resname, atoms) in residues.items():
        if resnum in protected:
            continue
        sc_items = [(n, xyz) for n, xyz in atoms.items() if n not in BACKBONE_ATOMS]
        if not sc_items:
            continue
        sc_pts = np.asarray([xyz for _, xyz in sc_items], dtype=float)
        dmat = np.linalg.norm(sc_pts[:, None, :] - sub_pts[None, :, :], axis=-1)
        min_idx = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
        min_d = float(dmat[min_idx])

        is_clash = min_d <= clash_cutoff_A
        is_bulky_crowd = (min_d <= crowd_cutoff_A) and (resname in BULKY_RESNAMES)
        if not (is_clash or is_bulky_crowd):
            continue

        closest_sub_atom = substrate_atoms[int(min_idx[1])]
        dist_from_cat = (
            float(np.linalg.norm(closest_sub_atom.xyz - catalytic_xyz))
            if catalytic_xyz is not None
            else None
        )
        wt_aa = _aa1(resname)
        relief_aas = [aa for aa in STERIC_RELIEF_AAS if aa != wt_aa][:4]
        bottlenecks.append({
            "chain": protein_chain,
            "resnum": resnum,
            "wt_resname": resname,
            "wt_aa": wt_aa,
            "min_dist_A": round(min_d, 3),
            "severity": "clash" if is_clash else "crowding",
            "closest_substrate_atom": closest_sub_atom.name,
            "dist_from_catalytic_A": round(dist_from_cat, 3) if dist_from_cat is not None else None,
            "proposed_aas": relief_aas,
            "mutation_codes": [f"{wt_aa}{resnum}{aa}" for aa in relief_aas],
        })

    bottlenecks.sort(key=lambda b: (0 if b["severity"] == "clash" else 1, b["min_dist_A"]))
    return bottlenecks


def _score_geometry(
    mean_distance_A: float | None,
    mean_angle_deg: float | None,
    enzyme: EnzymeSpec,
    extra_pass_rate: float = 1.0,
) -> float:
    """Compute a smooth [0, 1] catalytic geometry score."""
    if mean_distance_A is None:
        return 0.5
    max_d = enzyme.thresholds.max_distance_A if enzyme.thresholds.max_distance_A is not None else 4.0
    if mean_distance_A <= max_d:
        dist_score = 1.0
    else:
        # Smooth exponential decay beyond threshold (half-score at +1.5 A)
        dist_score = math.exp(-((mean_distance_A - max_d) / 1.8) ** 2)

    angle_score = 1.0
    if mean_angle_deg is not None:
        target = enzyme.target_angle_deg
        lo = enzyme.thresholds.min_angle_deg
        hi = enzyme.thresholds.max_angle_deg
        if lo is not None and hi is not None and lo <= mean_angle_deg <= hi:
            if target is not None:
                half_span = max(15.0, (hi - lo) / 2.0)
                angle_score = max(0.75, 1.0 - 0.25 * abs(mean_angle_deg - target) / half_span)
            else:
                angle_score = 1.0
        else:
            if target is not None:
                err = abs(mean_angle_deg - target)
            elif lo is not None and mean_angle_deg < lo:
                err = lo - mean_angle_deg
            elif hi is not None and mean_angle_deg > hi:
                err = mean_angle_deg - hi
            else:
                err = 0.0
            angle_score = math.exp(-(err / 35.0) ** 2)

    return float(max(0.0, min(1.0, 0.55 * dist_score + 0.30 * angle_score + 0.15 * extra_pass_rate)))


def _score_clash(mean_clash_fraction: float, max_clash: float = 0.15) -> float:
    if mean_clash_fraction <= 0.0:
        return 1.0
    return float(max(0.0, 1.0 - mean_clash_fraction / max_clash))


def _score_confidence(conf: dict[str, float | None]) -> float | None:
    for key in ("ligand_iptm", "iptm", "confidence_score", "complex_plddt"):
        val = conf.get(key)
        if val is not None:
            return float(max(0.0, min(1.0, val)))
    return None


def _build_suggestions(
    enzyme: EnzymeSpec,
    substrate: SubstrateSpec,
    fg_contacts: Sequence[FunctionalGroupContact],
    bottlenecks: Sequence[dict[str, Any]],
    pass_geometry: bool,
    mean_distance_A: float | None,
    mean_angle_deg: float | None,
    rep_structure: Structure,
    catalytic_xyz: np.ndarray | None,
) -> list[DesignSuggestion]:
    suggestions: list[DesignSuggestion] = []

    # 1. Enzyme-side steric clash / crowding relief (highest priority for oligomeric substrates)
    for b in bottlenecks[:5]:
        sev = b["severity"]
        dist_cat = b.get("dist_from_catalytic_A")
        region_note = (
            f" (~{dist_cat:.1f} A from catalytic center)" if dist_cat is not None else ""
        )
        suggestions.append(
            DesignSuggestion(
                target="enzyme",
                category="relieve_steric_clash",
                priority="high" if sev == "clash" else "medium",
                rationale=(
                    f"{b['wt_resname']}{b['resnum']} ({sev}, {b['min_dist_A']:.2f} A to substrate "
                    f"{b['closest_substrate_atom']}{region_note}) sterically impedes {substrate.id}; "
                    f"truncate to smaller sidechain to open the binding tunnel."
                ),
                protein_chain=b["chain"],
                resnum=int(b["resnum"]),
                wt_resname=str(b["wt_resname"]),
                proposed_aas=tuple(b["proposed_aas"]),
                mutation_codes=tuple(b["mutation_codes"]),
                details=dict(b),
            )
        )

    # 2. Enzyme-side polar/electrostatic anchoring for unsatisfied functional groups
    #    Prioritizes reactive_head and distal_tail (e.g., remote carboxylate on diacid/nylon oligomer)
    for fg in fg_contacts:
        if fg.satisfied or not fg.nearest_anchor_candidates:
            continue
        is_charged = fg.charge != 0
        is_end = fg.role in {"reactive_head", "distal_tail"}
        priority = "high" if (is_charged and is_end) else ("medium" if is_end or is_charged else "low")
        for cand in fg.nearest_anchor_candidates[:2]:
            interaction_goal = (
                "positively charged salt-bridge/H-bond anchor"
                if fg.charge < 0
                else ("negatively charged salt-bridge/H-bond anchor" if fg.charge > 0 else "polar H-bond anchor")
            )
            suggestions.append(
                DesignSuggestion(
                    target="enzyme",
                    category="anchor_polar_group",
                    priority=priority,
                    rationale=(
                        f"Unsatisfied {fg.role} {fg.kind} (charge {fg.charge:+d}) on {substrate.id}; "
                        f"mutate {cand['wt_resname']}{cand['resnum']} (CB {cand['cb_dist_A']:.1f} A away) "
                        f"to introduce a {interaction_goal}."
                    ),
                    protein_chain=str(cand["chain"]),
                    resnum=int(cand["resnum"]),
                    wt_resname=str(cand["wt_resname"]),
                    proposed_aas=tuple(cand["proposed_aas"]),
                    mutation_codes=tuple(cand["mutation_codes"]),
                    details={"functional_group": fg.to_dict(), "candidate": cand},
                )
            )

    # 3. Catalytic preorganization failure -> flag nearest first-shell residues for saturation
    if not pass_geometry and catalytic_xyz is not None:
        residues = _protein_residues_by_num(rep_structure, enzyme.protein_chain)
        protected = set(enzyme.protected_residues)
        shell: list[tuple[float, int, str]] = []
        for resnum, (resname, atoms) in residues.items():
            if resnum in protected or "CA" not in atoms:
                continue
            ref = atoms.get("CB", atoms["CA"])
            d = float(np.linalg.norm(ref - catalytic_xyz))
            if 3.5 <= d <= 7.5:
                shell.append((d, resnum, resname))
        shell.sort()
        for d, resnum, resname in shell[:3]:
            wt_aa = _aa1(resname)
            suggestions.append(
                DesignSuggestion(
                    target="enzyme",
                    category="catalytic_preorganization",
                    priority="high",
                    rationale=(
                        f"Suboptimal catalytic geometry (dist={mean_distance_A}, angle={mean_angle_deg}); "
                        f"first-shell residue {resname}{resnum} ({d:.1f} A from catalytic center) is a "
                        f"prime site for saturation mutagenesis."
                    ),
                    protein_chain=enzyme.protein_chain,
                    resnum=resnum,
                    wt_resname=resname,
                    proposed_aas=(),
                    mutation_codes=(),
                    details={"dist_to_catalytic_A": round(d, 3)},
                )
            )

    # 4. Substrate-side feedback for external small-molecule generator
    if bottlenecks:
        cat_dists = [b["dist_from_catalytic_A"] for b in bottlenecks if b.get("dist_from_catalytic_A") is not None]
        span_note = (
            f" at {min(cat_dists):.1f}-{max(cat_dists):.1f} A from the reactive center"
            if cat_dists
            else ""
        )
        suggestions.append(
            DesignSuggestion(
                target="substrate",
                category="substrate_steric_bottleneck",
                priority="high" if any(b["severity"] == "clash" for b in bottlenecks) else "medium",
                rationale=(
                    f"{len(bottlenecks)} steric bottleneck residue(s) detected{span_note} "
                    f"for {substrate.id} in {enzyme.id}; consider shorter/more flexible linker "
                    f"or co-mutating tunnel residues {[b['wt_aa'] + str(b['resnum']) for b in bottlenecks[:3]]}."
                ),
                details={
                    "bottleneck_residues": [f"{b['wt_aa']}{b['resnum']}" for b in bottlenecks[:5]],
                    "bottleneck_distances_from_catalytic_A": cat_dists,
                },
            )
        )

    unsat_ends = [fg for fg in fg_contacts if not fg.satisfied and fg.role in {"distal_tail", "linker"}]
    if unsat_ends:
        suggestions.append(
            DesignSuggestion(
                target="substrate",
                category="substrate_unsatisfied_polar_group",
                priority="medium",
                rationale=(
                    f"{len(unsat_ends)} distal/linker polar group(s) ({[fg.kind for fg in unsat_ends]}) "
                    f"lack stabilizing enzyme contacts; either introduce anchoring mutations in {enzyme.id} "
                    f"or adjust distal capping/polarity in the next substrate generation round."
                ),
                details={"unsatisfied_groups": [fg.to_dict() for fg in unsat_ends]},
            )
        )

    return suggestions


def evaluate_complex_compatibility(
    pose_paths: Sequence[str | Path],
    enzyme: EnzymeSpec,
    substrate: SubstrateSpec,
    confidence_paths: Sequence[str | Path] | None = None,
    geometry_override: GeometryConfig | None = None,
) -> CompatibilityReport:
    """Evaluate structural compatibility of an ``(enzyme, substrate)`` complex ensemble."""
    paths = [Path(p) for p in pose_paths]
    if not paths:
        raise ValueError(f"No pose structures supplied for {enzyme.id} x {substrate.id}")

    pair_id = f"{enzyme.id}__{substrate.id}"
    geom_cfg = geometry_override or enzyme.geometry
    cofactor_chains = [c.id for c in enzyme.cofactors]

    structures = [load_structure(p) for p in paths]

    # 1. Catalytic geometry across poses
    pose_geoms = []
    extra_pass_flags: list[bool] = []
    clash_fracs: list[float] = []
    catalytic_xyzs: list[np.ndarray] = []

    for st in structures:
        cf = clash_fraction(
            st,
            protein_chain=enzyme.protein_chain,
            cutoff_A=2.2,
        )
        clash_fracs.append(cf)

        if geom_cfg is not None:
            resolved_cfg = resolve_reactive_geometry(st, geom_cfg, substrate)
            try:
                g = evaluate_attack_geometry(st, resolved_cfg)
                pose_geoms.append(g)
                # Locate center atom xyz for spatial role assignment
                for a in st.atoms:
                    if a.chain == g.center_chain and a.name == g.center_atom:
                        catalytic_xyzs.append(a.xyz)
                        break
            except ValueError:
                pass
            if resolved_cfg.extra_metrics:
                try:
                    em = evaluate_extra_metrics(st, resolved_cfg)
                    em_reasons = evaluate_extra_thresholds(em, resolved_cfg)
                    extra_pass_flags.append(len(em_reasons) == 0)
                except ValueError:
                    extra_pass_flags.append(False)

    mean_clash = float(statistics.mean(clash_fracs)) if clash_fracs else 0.0
    extra_pass_rate = (
        sum(1 for x in extra_pass_flags if x) / len(extra_pass_flags)
        if extra_pass_flags
        else 1.0
    )

    mean_distance_A: float | None = None
    median_distance_A: float | None = None
    mean_angle_deg: float | None = None
    pass_geometry = True
    failure_modes: list[str] = []

    if pose_geoms:
        ens = summarize_ensemble(pose_geoms)
        mean_distance_A = ens.mean_distance_A
        median_distance_A = ens.median_distance_A
        mean_angle_deg = ens.mean_angle_deg
        ok_geom, reasons = evaluate_thresholds(
            {
                "distance_A": ens.mean_distance_A,
                "angle_deg": ens.mean_angle_deg,
                "clash_fraction": mean_clash,
            },
            enzyme.thresholds,
        )
        # Separate geometry pass from clash pass
        geom_reasons = [r for r in reasons if not r.startswith("clash")]
        pass_geometry = (len(geom_reasons) == 0) and (extra_pass_rate >= 0.5)
        failure_modes.extend(geom_reasons)
        if extra_pass_rate < 0.5:
            failure_modes.append(f"extra_metrics_pass_rate={extra_pass_rate:.2f}<0.50")
    elif geom_cfg is not None:
        pass_geometry = False
        failure_modes.append("geometry_atom_selection_failed")

    max_clash_thresh = enzyme.thresholds.max_clash_fraction if enzyme.thresholds.max_clash_fraction is not None else 0.05
    pass_clash = mean_clash <= max_clash_thresh
    if not pass_clash:
        failure_modes.append(f"clash_fraction={mean_clash:.3f}>{max_clash_thresh:.3f}")

    # 2. Boltz-2 confidence metrics (optional)
    conf_metrics: dict[str, float | None] = {k: None for k in DEFAULT_CONFIDENCE_SCALARS}
    if confidence_paths:
        per_pose_conf = [read_confidence(cp) for cp in confidence_paths if Path(cp).exists()]
        if per_pose_conf:
            for k in DEFAULT_CONFIDENCE_SCALARS:
                vals = [c[k] for c in per_pose_conf if c.get(k) is not None]
                conf_metrics[k] = round(float(statistics.mean(vals)), 4) if vals else None

    # 3. Active-site functional-group contacts & spatial roles on representative pose
    #    (pick the pose with best catalytic distance, or first pose)
    if pose_geoms and len(pose_geoms) == len(structures):
        rep_idx = int(np.argmin([g.distance_A for g in pose_geoms]))
    else:
        rep_idx = 0
    rep_st = structures[rep_idx]
    cat_xyz = catalytic_xyzs[rep_idx] if rep_idx < len(catalytic_xyzs) else None

    fg_contacts: list[FunctionalGroupContact] = []
    bottlenecks: list[dict[str, Any]] = []
    try:
        _cof, _metals, sub_atoms = split_ligands(
            rep_st,
            substrate_chains=[substrate.chain],
            cofactor_chains=cofactor_chains,
        )
        groups = detect_functional_groups(sub_atoms)
        roles = assign_group_roles(groups, cat_xyz)
        pose_contact_res = analyze_pose(
            rep_st,
            protein_chain=enzyme.protein_chain,
            substrate_chains=[substrate.chain],
            cofactor_chains=cofactor_chains,
        )
        per_group_records = pose_contact_res.get("groups") or []

        for idx, (grp, (role, d_cat)) in enumerate(zip(groups, roles)):
            rec = per_group_records[idx] if idx < len(per_group_records) else {}
            contact_list = rec.get("contacts") or []
            cats = {c.get("category") for c in contact_list if isinstance(c, dict)}
            has_sb = "salt_bridge" in cats
            has_hb = "h_bond" in cats
            has_bb = "backbone_hbond" in cats
            has_met = bool(rec.get("metal_coordinated", False))
            has_hp = "hydrophobic" in cats
            satisfied = has_sb or has_hb or has_bb or has_met
            contacting = sorted({
                f"{c['resname']}{c['resnum']}({c['category']})"
                for c in contact_list
                if isinstance(c, dict) and "resnum" in c
            })
            anchor_cands = (
                tuple(
                    find_anchor_candidates(
                        rep_st,
                        grp,
                        protein_chain=enzyme.protein_chain,
                        protected_residues=enzyme.protected_residues,
                    )
                )
                if not satisfied
                else ()
            )
            fg_contacts.append(
                FunctionalGroupContact(
                    group_index=idx,
                    kind=str(grp["kind"]),
                    charge=int(grp["charge"]),
                    role=role,
                    atom_names=tuple(a.name for a in grp["atoms"]),
                    dist_to_catalytic_A=d_cat,
                    has_salt_bridge=has_sb,
                    has_hbond=has_hb,
                    has_backbone_hbond=has_bb,
                    has_metal=has_met,
                    has_hydrophobic=has_hp,
                    satisfied=satisfied,
                    contacting_residues=tuple(contacting),
                    nearest_anchor_candidates=anchor_cands,
                )
            )

        bottlenecks = find_steric_bottlenecks(
            rep_st,
            sub_atoms,
            protein_chain=enzyme.protein_chain,
            protected_residues=enzyme.protected_residues,
            catalytic_xyz=cat_xyz,
        )
    except ValueError as exc:
        failure_modes.append(f"contact_analysis_error:{exc}")

    # 4. Composite scoring
    geom_score = _score_geometry(mean_distance_A, mean_angle_deg, enzyme, extra_pass_rate)
    clash_score = _score_clash(mean_clash)
    if fg_contacts:
        # Weight reactive_head and distal_tail twice as much as internal linkers
        weights = [2.0 if fg.role in {"reactive_head", "distal_tail"} else 1.0 for fg in fg_contacts]
        anchoring_score = sum(
            w * (1.0 if fg.satisfied else (0.25 if fg.has_hydrophobic else 0.0))
            for w, fg in zip(weights, fg_contacts)
        ) / sum(weights)
    else:
        anchoring_score = 0.5

    conf_score = _score_confidence(conf_metrics)
    if conf_score is not None:
        overall = (
            0.40 * geom_score
            + 0.25 * clash_score
            + 0.20 * anchoring_score
            + 0.15 * conf_score
        )
    else:
        overall = (
            0.47 * geom_score
            + 0.29 * clash_score
            + 0.24 * anchoring_score
        )

    compatible = pass_geometry and pass_clash and (overall >= 0.60)

    # 5. Generate actionable co-design suggestions
    suggestions = _build_suggestions(
        enzyme=enzyme,
        substrate=substrate,
        fg_contacts=fg_contacts,
        bottlenecks=bottlenecks,
        pass_geometry=pass_geometry,
        mean_distance_A=mean_distance_A,
        mean_angle_deg=mean_angle_deg,
        rep_structure=rep_st,
        catalytic_xyz=cat_xyz,
    )

    return CompatibilityReport(
        enzyme_id=enzyme.id,
        substrate_id=substrate.id,
        pair_id=pair_id,
        mechanism=enzyme.mechanism,
        n_poses=len(structures),
        overall_score=float(overall),
        geometry_score=float(geom_score),
        clash_score=float(clash_score),
        anchoring_score=float(anchoring_score),
        confidence_score=conf_score,
        mean_distance_A=mean_distance_A,
        median_distance_A=median_distance_A,
        mean_angle_deg=mean_angle_deg,
        mean_clash_fraction=mean_clash,
        confidence_metrics=conf_metrics,
        functional_groups=tuple(fg_contacts),
        steric_bottlenecks=tuple(bottlenecks),
        pass_geometry=pass_geometry,
        pass_clash=pass_clash,
        compatible=compatible,
        failure_modes=tuple(failure_modes),
        suggestions=tuple(suggestions),
        pose_paths=tuple(str(p) for p in paths),
    )


def build_substrate_feedback(
    round_idx: int,
    reports: Sequence[CompatibilityReport],
    substrates_by_id: dict[str, SubstrateSpec],
) -> dict[str, Any]:
    """Build a structured JSON payload for an external small-molecule generation repo."""
    by_sub: dict[str, list[CompatibilityReport]] = {}
    for r in reports:
        by_sub.setdefault(r.substrate_id, []).append(r)

    substrate_entries: list[dict[str, Any]] = []
    for sub_id, sub_reports in sorted(by_sub.items()):
        sub_spec = substrates_by_id.get(sub_id)
        best = max(sub_reports, key=lambda r: r.overall_score)
        sub_suggestions = [
            s.to_dict()
            for r in sub_reports
            for s in r.suggestions
            if s.target == "substrate"
        ]
        substrate_entries.append({
            "substrate_id": sub_id,
            "smiles": sub_spec.smiles if sub_spec else None,
            "ccd": sub_spec.ccd if sub_spec else None,
            "best_enzyme_id": best.enzyme_id,
            "best_overall_score": round(best.overall_score, 4),
            "best_subscores": {
                "geometry": round(best.geometry_score, 4),
                "clash": round(best.clash_score, 4),
                "anchoring": round(best.anchoring_score, 4),
                "confidence": round(best.confidence_score, 4) if best.confidence_score is not None else None,
            },
            "compatible_enzymes": [r.enzyme_id for r in sub_reports if r.compatible],
            "failure_modes": sorted({fm for r in sub_reports for fm in r.failure_modes}),
            "steric_bottleneck_distances_A": sorted({
                b["dist_from_catalytic_A"]
                for r in sub_reports
                for b in r.steric_bottlenecks
                if b.get("dist_from_catalytic_A") is not None
            }),
            "unsatisfied_functional_groups": [
                {"role": fg.role, "kind": fg.kind, "charge": fg.charge}
                for fg in best.functional_groups
                if not fg.satisfied
            ],
            "substrate_suggestions": sub_suggestions,
        })

    return {
        "schema_version": SCHEMA_VERSION,
        "round_idx": round_idx,
        "instructions_for_substrate_generator": (
            "Propose modified substrates as JSON {'substrates': [{'id': ..., 'smiles': ..., "
            "'parent_id': ..., 'chain': 'S', 'reactive_group': ...}]} to improve compatibility "
            "with the evaluated enzymes while preserving the target reactive handle."
        ),
        "substrates": substrate_entries,
    }
