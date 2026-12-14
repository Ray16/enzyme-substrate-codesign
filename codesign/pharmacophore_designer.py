"""Active-Site–Substrate Pharmacophore Co-Design Engine.

Closes the two-stage co-design loop on top of `codesign/pharmacophore.py` and
`codesign/pocket_pharmacophore.py`:

  Stage 1 — Discovery Readiness (`score_engineering_readiness`):
    Rank WT homologs on Immutable-Core Compatibility + Designable-Gap Ratio +
    Differential Pharmacophore Complementarity (Buried Match − Zone 1–2 Trap).

  Stage 2 — Reasoning-Driven Co-Design:
    1. `propose_codesign_actions`: Dual-model (Boltz-2 + Mol-1) fusion of
       pharmacophore defects mapped by Zone × Mutability Tier into typed
       Enzyme Mutations OR Substrate Co-Design Levers.
    2. `score_msa_pssm_guardrail`: Fast zero-GPU evolutionary conservation &
       dimer-interface guardrail using existing `.a3m` MSAs.
    3. `recombine_orthogonal_proposals`: Orthogonal multi-zone recombination
       (combining distinct zones/features without stacking competing edits).
    4. `verify_design_round`: Closed-loop mechanistic verification of Round t
       vs. Parent on both ΔS_NAC(d, θ) and intended pharmacophore contact/trap
       resolution (`CONFIRMED` / `PARTIAL` / `FALSIFIED`).
"""
from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Mapping, Sequence

from codesign.pharmacophore import (
    AA3_TO_1,
    EnsemblePharmacophoreReport,
    PharmacophoreProposal,
)
from codesign.pocket_pharmacophore import (
    ActiveSitePharmacophore,
    ModalityMatchResult,
    PocketPharmacophoreNode,
)

IMMUTABLE_CATALYTIC = "IMMUTABLE_CATALYTIC"
IMMUTABLE_BACKBONE = "IMMUTABLE_BACKBONE"
DESIGNABLE_SIDECHAIN = "DESIGNABLE_SIDECHAIN"

AA1_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"


# ---------------------------------------------------------------------------
# Dataclasses
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class EngineeringReadiness:
    """Stage 1 Discovery ranking score for a WT homolog."""
    label: str
    mean_s_nac: float
    mean_buried_match: float
    mean_zone12_trap: float
    differential_complementarity: float
    catalytic_lock_rate: float
    designable_gap_ratio: float
    n_designable_defects: int
    n_immutable_defects: int
    readiness_score: float
    verdict: str  # "TIER1_READY" | "ENGINEERING_READY" | "SUBSTRATE_CO_DESIGN" | "CLOSED_CORE"

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class GuardrailReport:
    """Evolutionary conservation, mutability-tier, and interface risk check."""
    mutation: str
    mutability_tier: str
    is_interface: bool
    wt_freq: float | None
    mut_freq: float | None
    pssm_llr: float | None
    status: str  # "PASS" | "CAUTION_INTERFACE" | "CAUTION_CONSERVED" | "BLOCK_IMMUTABLE"
    note: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class CodesignAction:
    """Falsifiable enzyme mutation or substrate co-design proposal."""
    action_type: str       # "ENZYME_MUTATION" | "SUBSTRATE_LEVER"
    category: str          # "TRAP_ABLATION" | "POLAR_TRACK" | "STERIC_CARVING" | "SOFT_RIM_CLAMP" | "SPACER_SHIFT" | "DISTAL_CAP_OR_MASK"
    zone: str              # "Zone1".."Zone4"
    target_feature: str    # e.g., "internal_amide_co:Acceptor" or "distal_carboxylate:NegIonizable"
    residue: str | None    # e.g., "A:LEU206" (None for substrate lever)
    suggested_edits: tuple[str, ...]  # e.g., ("L206Q", "L206N") or ("shift_spacer_C5_to_C6",)
    models_supporting: tuple[str, ...]
    mean_occupancy: float
    mutability_tier: str
    is_interface: bool
    priority_score: float
    guardrails: tuple[GuardrailReport, ...] = ()
    rationale: str = ""

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["suggested_edits"] = list(self.suggested_edits)
        d["models_supporting"] = list(self.models_supporting)
        d["guardrails"] = [g.to_dict() for g in self.guardrails]
        return d


@dataclass(frozen=True)
class RecombinedDesign:
    """Orthogonal multi-mutation design combining distinct zones/features."""
    mutations: tuple[str, ...]
    zones: tuple[str, ...]
    categories: tuple[str, ...]
    target_features: tuple[str, ...]
    combined_priority: float
    any_interface_risk: bool
    rationale: str

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["mutations"] = list(self.mutations)
        d["zones"] = list(self.zones)
        d["categories"] = list(self.categories)
        d["target_features"] = list(self.target_features)
        return d


@dataclass(frozen=True)
class HypothesisVerification:
    """Closed-loop mechanistic verification of Round t vs. Parent."""
    design_label: str
    parent_label: str
    intended_action: str
    delta_s_nac: float
    delta_buried_match: float
    delta_zone12_trap: float
    delta_differential_comp: float
    intended_mechanism_met: bool
    status: str  # "CONFIRMED" | "PARTIAL" | "FALSIFIED"
    summary: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# ---------------------------------------------------------------------------
# Stage 1: Discovery Readiness Scorer
# ---------------------------------------------------------------------------

def score_engineering_readiness(
    label: str,
    modality_results: Sequence[ModalityMatchResult],
    *,
    mean_s_nac: float | None = None,
    pocket_pharmacophore: ActiveSitePharmacophore | None = None,
) -> EngineeringReadiness:
    """Rank a WT homolog on Immutable-Core Compatibility + Designable-Gap Ratio."""
    if not modality_results:
        raise ValueError("modality_results must be non-empty")

    n = len(modality_results)
    s_nac = float(mean_s_nac) if mean_s_nac is not None else 0.0
    buried = sum(r.buried_ligand_match_rate for r in modality_results) / n
    trap = sum(r.zone12_trap_score for r in modality_results) / n
    diff_comp = buried - trap

    # Catalytic lock rate: fraction of poses with at least 1 cofactor or metal direct match
    cat_locks = sum(
        1 for r in modality_results
        if (r.matched_by_source.get("metal", 0) + r.matched_by_source.get("cofactor", 0)) > 0
    )
    cat_lock_rate = cat_locks / n

    # Classify defects by mutability tier if pocket_pharmacophore is supplied
    node_by_res: dict[str, list[PocketPharmacophoreNode]] = defaultdict(list)
    if pocket_pharmacophore is not None:
        for nd in pocket_pharmacophore.nodes:
            node_by_res[f"{nd.chain}:{nd.resname}{nd.resnum}"].append(nd)

    n_des, n_imm = 0, 0
    for r in modality_results:
        for t in r.zone12_traps:
            res_key = t.split("(")[0].strip()
            nodes = node_by_res.get(res_key, [])
            if nodes and all(nd.mutability == DESIGNABLE_SIDECHAIN for nd in nodes):
                n_des += 1
            elif nodes:
                n_imm += 1
            else:
                n_des += 1
        # Unmatched buried features are designable unless we know no designable sidechains exist in Zone2-3
        if r.unmatched_buried_features:
            has_des_z23 = True
            if pocket_pharmacophore is not None:
                has_des_z23 = any(
                    nd.zone in ("Zone2", "Zone3") and nd.mutability == DESIGNABLE_SIDECHAIN
                    for nd in pocket_pharmacophore.nodes
                )
            if has_des_z23:
                n_des += len(r.unmatched_buried_features)
            else:
                n_imm += len(r.unmatched_buried_features)

    tot_def = n_des + n_imm
    designable_ratio = (n_des / tot_def) if tot_def > 0 else 1.0

    # Composite readiness score in [0, 1]
    readiness = max(
        0.0,
        min(
            1.0,
            0.45 * s_nac
            + 0.25 * max(0.0, diff_comp)
            + 0.15 * cat_lock_rate
            + 0.15 * designable_ratio,
        ),
    )

    if s_nac >= 0.30 and trap <= 0.10:
        verdict = "TIER1_READY"
    elif cat_lock_rate == 0.0 and s_nac < 0.05 and designable_ratio < 0.30:
        verdict = "CLOSED_CORE"
    elif designable_ratio < 0.50 and tot_def > 0:
        verdict = "SUBSTRATE_CO_DESIGN"
    else:
        verdict = "ENGINEERING_READY"

    return EngineeringReadiness(
        label=label,
        mean_s_nac=round(s_nac, 4),
        mean_buried_match=round(buried, 4),
        mean_zone12_trap=round(trap, 4),
        differential_complementarity=round(diff_comp, 4),
        catalytic_lock_rate=round(cat_lock_rate, 4),
        designable_gap_ratio=round(designable_ratio, 4),
        n_designable_defects=n_des,
        n_immutable_defects=n_imm,
        readiness_score=round(readiness, 4),
        verdict=verdict,
    )


# ---------------------------------------------------------------------------
# Stage 2.1: MSA PSSM Evolutionary & Interface Guardrail
# ---------------------------------------------------------------------------

def parse_a3m_frequencies(a3m_path: str | Path) -> list[dict[str, float]]:
    """Parse an A3M file into per-query-column amino-acid frequencies (ignoring lowercase insertions)."""
    lines = Path(a3m_path).read_text(encoding="utf-8", errors="ignore").splitlines()
    seqs: list[str] = []
    cur: list[str] = []
    for line in lines:
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
                cur = []
        else:
            # Strip lowercase insertion characters per A3M spec
            cur.append("".join(ch for ch in line.strip() if not ch.islower()))
    if cur:
        seqs.append("".join(cur))
    if not seqs:
        return []

    qlen = len(seqs[0])
    counts = [defaultdict(int) for _ in range(qlen)]
    totals = [0] * qlen
    for s in seqs:
        if len(s) != qlen:
            continue
        for i, ch in enumerate(s):
            if ch in AA1_ALPHABET:
                counts[i][ch] += 1
                totals[i] += 1

    freqs: list[dict[str, float]] = []
    for i in range(qlen):
        t = totals[i]
        if t == 0:
            freqs.append({})
        else:
            freqs.append({aa: c / t for aa, c in counts[i].items()})
    return freqs


def score_msa_pssm_guardrail(
    mutation: str,
    *,
    mutability_tier: str = DESIGNABLE_SIDECHAIN,
    is_interface: bool = False,
    a3m_freqs: Sequence[Mapping[str, float]] | None = None,
    wt_conservation_cutoff: float = 0.85,
    llr_cutoff: float = -3.0,
) -> GuardrailReport:
    """Evaluate a point mutation (e.g., 'L206Q') against mutability tier, interface flag, and MSA PSSM."""
    if mutability_tier in (IMMUTABLE_CATALYTIC, IMMUTABLE_BACKBONE):
        return GuardrailReport(
            mutation=mutation,
            mutability_tier=mutability_tier,
            is_interface=is_interface,
            wt_freq=None,
            mut_freq=None,
            pssm_llr=None,
            status="BLOCK_IMMUTABLE",
            note=f"Blocked: site is {mutability_tier}; use a substrate co-design lever instead.",
        )

    wt_freq, mut_freq, llr = None, None, None
    if a3m_freqs and len(mutation) >= 3 and mutation[0].isalpha() and mutation[-1].isalpha():
        wt_aa, mut_aa = mutation[0].upper(), mutation[-1].upper()
        try:
            pos_idx = int(mutation[1:-1]) - 1
        except ValueError:
            pos_idx = -1
        if 0 <= pos_idx < len(a3m_freqs) and a3m_freqs[pos_idx]:
            col = a3m_freqs[pos_idx]
            eps = 1e-3
            wt_freq = round(float(col.get(wt_aa, 0.0)), 4)
            mut_freq = round(float(col.get(mut_aa, 0.0)), 4)
            llr = round(math.log((mut_freq + eps) / (wt_freq + eps)), 3)

    if is_interface:
        return GuardrailReport(
            mutation=mutation,
            mutability_tier=mutability_tier,
            is_interface=True,
            wt_freq=wt_freq,
            mut_freq=mut_freq,
            pssm_llr=llr,
            status="CAUTION_INTERFACE",
            note="Cross-subunit dimer/oligomer interface residue; verify interface ipTM after co-folding.",
        )

    if wt_freq is not None and wt_freq >= wt_conservation_cutoff and (llr is not None and llr < llr_cutoff):
        return GuardrailReport(
            mutation=mutation,
            mutability_tier=mutability_tier,
            is_interface=False,
            wt_freq=wt_freq,
            mut_freq=mut_freq,
            pssm_llr=llr,
            status="CAUTION_CONSERVED",
            note=f"Strongly conserved WT ({wt_freq:.0%}, PSSM LLR {llr:.2f}); check stability/expression.",
        )

    return GuardrailReport(
        mutation=mutation,
        mutability_tier=mutability_tier,
        is_interface=False,
        wt_freq=wt_freq,
        mut_freq=mut_freq,
        pssm_llr=llr,
        status="PASS",
        note="Designable sidechain within evolutionary tolerance.",
    )


# ---------------------------------------------------------------------------
# Stage 2.2: Dual-Model Differential Pharmacophore Proposer
# ---------------------------------------------------------------------------

def _parse_res_key(res_str: str) -> tuple[str, str, int] | None:
    """Parse 'A:LEU206' -> ('A', 'LEU', 206)."""
    if ":" not in res_str:
        return None
    ch, rest = res_str.split(":", 1)
    resname = rest[:3].upper()
    try:
        resnum = int(rest[3:])
    except ValueError:
        return None
    return ch.strip(), resname, resnum


def _substrate_lever_for_feature(target_feature: str, mode: str) -> tuple[str, tuple[str, ...], str]:
    if "distal_carboxylate" in target_feature or mode == "COMPETING_TRAP":
        return (
            "DISTAL_CAP_OR_MASK",
            ("mask_or_esterify_distal_carboxylate", "switch_to_excess_cosubstrate_assay"),
            "Defect sits on an immutable/interface catalytic site; mask distal −COO⁻ or compete it out via assay co-substrate.",
        )
    if "internal_amide" in target_feature:
        return (
            "SPACER_SHIFT",
            ("shift_spacer_C5_vs_C6", "switch_dimer_vs_tetramer_route"),
            "Unsatisfied buried internal amide faces an immutable backbone/cofactor wall; shift spacer length to register with existing polar nodes.",
        )
    return (
        "OLIGOMER_LENGTH_SWITCH",
        ("shorten_oligomer_to_diad_Route1",),
        "Steric/polarity mismatch sits on an immutable core; shorten oligomer length or switch scaffold.",
    )


def propose_codesign_actions(
    reports_by_model: Mapping[str, EnsemblePharmacophoreReport],
    *,
    pocket_pharmacophore: ActiveSitePharmacophore | None = None,
    a3m_path: str | Path | None = None,
    min_occupancy: float = 0.40,
    max_actions: int = 12,
) -> list[CodesignAction]:
    """Fuse single- or dual-model EnsemblePharmacophoreReports into ranked, guardrail-checked CodesignActions."""
    if not reports_by_model:
        return []

    a3m_freqs = parse_a3m_frequencies(a3m_path) if a3m_path and Path(a3m_path).exists() else None

    # Index pocket nodes by residue key for mutability tier, zone, and interface lookup
    res_meta: dict[str, dict[str, Any]] = {}
    if pocket_pharmacophore is not None:
        for nd in pocket_pharmacophore.nodes:
            key = f"{nd.chain}:{nd.resname}{nd.resnum}"
            cur = res_meta.get(key)
            if cur is None:
                res_meta[key] = {
                    "zone": nd.zone,
                    "tier": nd.mutability,
                    "is_interface": nd.is_interface,
                }
            else:
                # Most restrictive tier wins
                if nd.mutability == IMMUTABLE_CATALYTIC:
                    cur["tier"] = IMMUTABLE_CATALYTIC
                elif nd.mutability == IMMUTABLE_BACKBONE and cur["tier"] != IMMUTABLE_CATALYTIC:
                    cur["tier"] = IMMUTABLE_BACKBONE
                cur["is_interface"] = cur["is_interface"] or nd.is_interface

    # Group proposals across models by (mode, target_residue, ligand_feature)
    grouped: dict[tuple[str, str, str], list[tuple[str, PharmacophoreProposal]]] = defaultdict(list)
    for model_name, rep in reports_by_model.items():
        for prop in rep.proposals:
            if prop.evidence_occupancy < min_occupancy:
                continue
            key = (prop.mode, prop.target_residue, prop.ligand_feature)
            grouped[key].append((model_name, prop))

    actions: list[CodesignAction] = []
    for (mode, residue, target_feature), items in grouped.items():
        models = tuple(sorted({m for m, _ in items}))
        mean_occ = sum(p.evidence_occupancy for _, p in items) / len(items)
        # Merge suggested mutations preserving order
        muts_seen: list[str] = []
        for _, p in items:
            for mut in p.suggested_mutations:
                if mut not in muts_seen:
                    muts_seen.append(mut)

        meta = res_meta.get(residue, {"zone": "Zone3", "tier": DESIGNABLE_SIDECHAIN, "is_interface": False})
        zone = meta["zone"]
        tier = meta["tier"]
        is_iface = bool(meta["is_interface"])

        # Dual-model consensus bonus + trap priority bonus
        consensus_mult = 1.45 if len(models) >= 2 else 1.0
        mode_weight = 1.25 if mode == "COMPETING_TRAP" else (1.10 if mode == "UNSATISFIED_POLARITY" else 0.95)
        base_priority = round(mean_occ * consensus_mult * mode_weight, 4)

        # If site is IMMUTABLE, emit a Substrate Co-Design Lever instead of a blocked mutation
        if tier in (IMMUTABLE_CATALYTIC, IMMUTABLE_BACKBONE):
            cat, levers, rat = _substrate_lever_for_feature(target_feature, mode)
            actions.append(
                CodesignAction(
                    action_type="SUBSTRATE_LEVER",
                    category=cat,
                    zone=zone,
                    target_feature=target_feature,
                    residue=residue,
                    suggested_edits=levers,
                    models_supporting=models,
                    mean_occupancy=round(mean_occ, 3),
                    mutability_tier=tier,
                    is_interface=is_iface,
                    priority_score=round(base_priority * 0.9, 4),
                    guardrails=(),
                    rationale=rat,
                )
            )
            continue

        # Otherwise emit a typed Enzyme Mutation with evolutionary & interface guardrails
        if mode == "COMPETING_TRAP":
            cat = "TRAP_ABLATION"
        elif mode == "UNSATISFIED_POLARITY":
            cat = "SOFT_RIM_CLAMP" if zone == "Zone4" else "POLAR_TRACK"
        else:
            cat = "STERIC_CARVING"

        guardrails = tuple(
            score_msa_pssm_guardrail(
                mut,
                mutability_tier=tier,
                is_interface=is_iface,
                a3m_freqs=a3m_freqs,
            )
            for mut in muts_seen
        )
        # Keep only non-blocked mutations; penalize slightly if all are interface/conserved cautions
        viable = tuple(g.mutation for g in guardrails if g.status != "BLOCK_IMMUTABLE")
        if not viable:
            continue
        caution_pen = 0.85 if all(g.status != "PASS" for g in guardrails) else 1.0

        actions.append(
            CodesignAction(
                action_type="ENZYME_MUTATION",
                category=cat,
                zone=zone,
                target_feature=target_feature,
                residue=residue,
                suggested_edits=viable,
                models_supporting=models,
                mean_occupancy=round(mean_occ, 3),
                mutability_tier=tier,
                is_interface=is_iface,
                priority_score=round(base_priority * caution_pen, 4),
                guardrails=guardrails,
                rationale=items[0][1].rationale,
            )
        )

    actions.sort(key=lambda a: (-a.priority_score, -len(a.models_supporting), a.residue or ""))
    return actions[:max_actions]


# ---------------------------------------------------------------------------
# Stage 2.3: Orthogonal Multi-Zone Recombiner
# ---------------------------------------------------------------------------

def recombine_orthogonal_proposals(
    actions: Sequence[CodesignAction],
    *,
    max_mutations: int = 2,
    max_designs: int = 6,
) -> list[RecombinedDesign]:
    """Combine enzyme mutation actions targeting DISTINCT zones/features (never stacking competing edits)."""
    enz_actions = [a for a in actions if a.action_type == "ENZYME_MUTATION" and a.suggested_edits]
    if len(enz_actions) < 2 or max_mutations < 2:
        return []

    designs: list[RecombinedDesign] = []
    n = len(enz_actions)
    for i in range(n):
        for j in range(i + 1, n):
            a, b = enz_actions[i], enz_actions[j]
            # Must target distinct residues AND distinct ligand features (and ideally distinct categories/zones)
            if a.residue == b.residue or a.target_feature == b.target_feature:
                continue
            if a.zone == b.zone and a.category == b.category:
                continue
            muts = (a.suggested_edits[0], b.suggested_edits[0])
            comb_prio = round(a.priority_score + b.priority_score + (0.20 if a.zone != b.zone else 0.0), 4)
            designs.append(
                RecombinedDesign(
                    mutations=muts,
                    zones=(a.zone, b.zone),
                    categories=(a.category, b.category),
                    target_features=(a.target_feature, b.target_feature),
                    combined_priority=comb_prio,
                    any_interface_risk=a.is_interface or b.is_interface,
                    rationale=f"Orthogonal recombination: {muts[0]} ({a.zone} {a.category}) + {muts[1]} ({b.zone} {b.category}).",
                )
            )

    designs.sort(key=lambda d: (-d.combined_priority, d.any_interface_risk))
    return designs[:max_designs]


# ---------------------------------------------------------------------------
# Stage 2.4: Closed-Loop Mechanistic Verifier
# ---------------------------------------------------------------------------

def verify_design_round(
    design_label: str,
    parent_label: str,
    intended_action: CodesignAction,
    parent_results: Sequence[ModalityMatchResult],
    design_results: Sequence[ModalityMatchResult],
    *,
    parent_s_nac: float,
    design_s_nac: float,
) -> HypothesisVerification:
    """Verify Round t vs. Parent on BOTH ΔS_NAC(d, θ) AND exact intended pharmacophore resolution."""
    def _agg(res: Sequence[ModalityMatchResult]) -> tuple[float, float, float, float]:
        n = max(1, len(res))
        bur = sum(r.buried_ligand_match_rate for r in res) / n
        trp = sum(r.zone12_trap_score for r in res) / n
        # Occupancy of the exact targeted unmatched feature or trap
        unm_occ = sum(1 for r in res if intended_action.target_feature in r.unmatched_buried_features) / n
        trp_occ = sum(
            1 for r in res
            if any((intended_action.residue or "") in t for t in r.zone12_traps)
        ) / n
        return bur, trp, unm_occ, trp_occ

    p_bur, p_trp, p_unm, p_res_trp = _agg(parent_results)
    d_bur, d_trp, d_unm, d_res_trp = _agg(design_results)

    d_snac = design_s_nac - parent_s_nac
    d_buried = d_bur - p_bur
    d_trap = d_trp - p_trp
    d_diff = (d_bur - d_trp) - (p_bur - p_trp)

    if intended_action.category == "TRAP_ABLATION":
        mech_met = (d_trp < p_trp - 0.10) or (d_res_trp < p_res_trp - 0.10)
    else:
        mech_met = (d_unm < p_unm - 0.10) or (d_buried > 0.08)

    if d_snac >= 0.05 and mech_met and d_trap <= 0.05:
        status = "CONFIRMED"
        summary = f"Confirmed: ΔS_NAC={d_snac:+.2f}, ΔDiffComp={d_diff:+.2f}, intended {intended_action.category} achieved."
    elif (d_snac >= 0.05 or mech_met) and d_trap <= 0.10:
        status = "PARTIAL"
        summary = f"Partial: ΔS_NAC={d_snac:+.2f}, ΔDiffComp={d_diff:+.2f} (either geometry or pharmacophore improved, not both)."
    else:
        status = "FALSIFIED"
        summary = f"Falsified: ΔS_NAC={d_snac:+.2f}, ΔDiffComp={d_diff:+.2f}; update Zone 1–4 map for next round."

    return HypothesisVerification(
        design_label=design_label,
        parent_label=parent_label,
        intended_action=f"{intended_action.category}: {','.join(intended_action.suggested_edits)}",
        delta_s_nac=round(d_snac, 4),
        delta_buried_match=round(d_buried, 4),
        delta_zone12_trap=round(d_trap, 4),
        delta_differential_comp=round(d_diff, 4),
        intended_mechanism_met=mech_met,
        status=status,
        summary=summary,
    )
