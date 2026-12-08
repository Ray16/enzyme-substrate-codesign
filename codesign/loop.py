"""Iterative enzyme-substrate co-design loop orchestration.

Supports multi-round concurrent optimization of enzyme active sites and
candidate substrates:
1. Matrix evaluation of (enzyme_variant x substrate_candidate) pairs via
   batched MSA retrieval and Boltz-2 co-folding (or precomputed poses).
2. Mechanism-aware catalytic geometry + role-annotated active-site contact
   evaluation + steric bottleneck detection.
3. Automated proposal of next-round enzyme mutations (tunnel clash relief,
   distal/reactive polar anchoring) and structured JSON feedback export for
   an external small-molecule generation repository.
"""
from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Sequence

from attack_geometry.boltz import (
    BoltzConfig,
    build_boltz_input,
    discover_boltz_models,
    run_boltz_predict,
    write_boltz_input,
)
from attack_geometry.config import load_config
from boltz_cofold.msa import prepare_msas_from_fasta

from .compatibility import build_substrate_feedback, evaluate_complex_compatibility
from .models import (
    CodesignRoundState,
    CompatibilityReport,
    EnzymeSpec,
    SCHEMA_VERSION,
    SubstrateSpec,
)

MUT_CODE_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")


@dataclass
class CodesignCampaignConfig:
    """Configuration for an iterative enzyme-substrate co-design campaign."""

    output_dir: str
    enzymes: list[EnzymeSpec]
    substrates: list[SubstrateSpec]
    n_rounds: int = 2
    max_variants_per_enzyme: int = 4
    msa_dir: str | None = None
    msa_cache_dir: str | None = None
    boltz: BoltzConfig = field(default_factory=BoltzConfig)
    skip_existing: bool = True
    substrate_proposals_template: str | None = None

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "CodesignCampaignConfig":
        enzymes = [EnzymeSpec.from_dict(e) for e in data.get("enzymes", ())]
        substrates = [SubstrateSpec.from_dict(s) for s in data.get("substrates", ())]
        if not enzymes:
            raise ValueError("CodesignCampaignConfig requires at least one entry in 'enzymes'")
        if not substrates:
            raise ValueError("CodesignCampaignConfig requires at least one entry in 'substrates'")
        return cls(
            output_dir=str(data.get("output_dir", "codesign_out")),
            enzymes=enzymes,
            substrates=substrates,
            n_rounds=int(data.get("n_rounds", 2)),
            max_variants_per_enzyme=int(data.get("max_variants_per_enzyme", 4)),
            msa_dir=str(data["msa_dir"]) if data.get("msa_dir") else None,
            msa_cache_dir=str(data["msa_cache_dir"]) if data.get("msa_cache_dir") else None,
            boltz=BoltzConfig.from_dict(data.get("boltz")),
            skip_existing=bool(data.get("skip_existing", True)),
            substrate_proposals_template=(
                str(data["substrate_proposals_template"])
                if data.get("substrate_proposals_template")
                else None
            ),
        )

    @classmethod
    def from_file(cls, path: str | Path) -> "CodesignCampaignConfig":
        return cls.from_dict(load_config(path))


def apply_point_mutation(enzyme: EnzymeSpec, mutation_code: str) -> EnzymeSpec | None:
    """Apply a single point mutation (e.g. ``'L145R'``) to an ``EnzymeSpec`` (1-based numbering).

    Returns ``None`` if the position is protected, out of bounds, or the WT residue
    does not match ``enzyme.sequence``.
    """
    m = MUT_CODE_RE.match(mutation_code.strip().upper())
    if not m:
        return None
    wt_aa, pos_str, mut_aa = m.group(1), m.group(2), m.group(3)
    pos = int(pos_str)
    if pos in set(enzyme.protected_residues):
        return None
    if pos < 1 or pos > len(enzyme.sequence):
        return None
    if enzyme.sequence[pos - 1] != wt_aa or mut_aa == wt_aa:
        return None

    new_seq = enzyme.sequence[: pos - 1] + mut_aa + enzyme.sequence[pos:]
    all_muts = (*enzyme.mutations, f"{wt_aa}{pos}{mut_aa}")
    base_id = enzyme.parent_id or enzyme.id
    new_id = f"{base_id}_{'_'.join(all_muts)}"
    return EnzymeSpec(
        id=new_id,
        sequence=new_seq,
        mechanism=enzyme.mechanism,
        protein_chain=enzyme.protein_chain,
        partner_chains=enzyme.partner_chains,
        nucleic_acids=enzyme.nucleic_acids,
        protein_modifications=enzyme.protein_modifications,
        constraints=enzyme.constraints,
        cofactors=enzyme.cofactors,
        geometry=enzyme.geometry,
        thresholds=enzyme.thresholds,
        target_angle_deg=enzyme.target_angle_deg,
        protected_residues=enzyme.protected_residues,
        parent_id=base_id,
        mutations=all_muts,
        metadata={**enzyme.metadata, "derived_from": enzyme.id},
    )


def propose_next_round_enzymes(
    reports: Sequence[CompatibilityReport],
    enzymes_by_id: dict[str, EnzymeSpec],
    max_variants_per_enzyme: int = 4,
) -> list[EnzymeSpec]:
    """Convert top enzyme-side ``DesignSuggestion``s into validated next-round ``EnzymeSpec``s."""
    priority_rank = {"high": 0, "medium": 1, "low": 2}
    cat_rank = {"relieve_steric_clash": 0, "anchor_polar_group": 1, "catalytic_preorganization": 2}

    seen_seqs: set[str] = {e.sequence for e in enzymes_by_id.values()}
    proposed: list[EnzymeSpec] = []
    per_parent_count: dict[str, int] = {}

    # Collect (enzyme_id, suggestion) pairs sorted by priority & category
    candidates: list[tuple[int, int, float, str, Any]] = []
    for r in reports:
        for s in r.suggestions:
            if s.target != "enzyme" or not s.mutation_codes:
                continue
            candidates.append((
                priority_rank.get(s.priority, 9),
                cat_rank.get(s.category, 9),
                -r.overall_score,
                r.enzyme_id,
                s,
            ))
    candidates.sort(key=lambda x: (x[0], x[1], x[2]))

    for _pr, _cr, _neg_sc, enz_id, sugg in candidates:
        parent = enzymes_by_id.get(enz_id)
        if parent is None:
            continue
        root_id = parent.parent_id or parent.id
        if per_parent_count.get(root_id, 0) >= max_variants_per_enzyme:
            continue
        # Pick up to 2 top amino acid substitutions per suggestion site
        added_here = 0
        for code in sugg.mutation_codes:
            if per_parent_count.get(root_id, 0) >= max_variants_per_enzyme or added_here >= 2:
                break
            variant = apply_point_mutation(parent, code)
            if variant is None or variant.sequence in seen_seqs:
                continue
            seen_seqs.add(variant.sequence)
            proposed.append(variant)
            per_parent_count[root_id] = per_parent_count.get(root_id, 0) + 1
            added_here += 1

    return proposed


def load_external_substrate_proposals(path: str | Path) -> list[SubstrateSpec]:
    """Load substrate candidates proposed by an external small-molecule generator."""
    data = load_config(path)
    raw_list = data.get("substrates") if isinstance(data, dict) else None
    if not isinstance(raw_list, list):
        raise ValueError(f"Expected 'substrates' list in external proposal file: {path}")
    return [SubstrateSpec.from_dict(item) for item in raw_list]


def _write_round_reports(
    round_dir: Path,
    state: CodesignRoundState,
) -> dict[str, str]:
    round_dir.mkdir(parents=True, exist_ok=True)
    state_json = round_dir / "state.json"
    feedback_json = round_dir / "substrate_feedback.json"
    proposals_json = round_dir / "next_round_enzyme_proposals.json"
    summary_csv = round_dir / "compatibility_summary.csv"
    summary_md = round_dir / "compatibility_report.md"

    state_json.write_text(json.dumps(state.to_dict(), indent=2) + "\n")
    feedback_json.write_text(json.dumps(state.substrate_feedback, indent=2) + "\n")
    proposals_json.write_text(
        json.dumps(
            {
                "schema_version": SCHEMA_VERSION,
                "round_idx": state.round_idx,
                "enzymes": [e.to_dict() for e in state.proposed_enzymes],
            },
            indent=2,
        )
        + "\n"
    )

    ranked = sorted(state.reports, key=lambda r: r.overall_score, reverse=True)
    fieldnames = [
        "pair_id",
        "enzyme_id",
        "substrate_id",
        "mechanism",
        "n_poses",
        "overall_score",
        "geometry_score",
        "clash_score",
        "anchoring_score",
        "confidence_score",
        "mean_distance_A",
        "mean_angle_deg",
        "mean_clash_fraction",
        "ligand_iptm",
        "compatible",
        "n_bottlenecks",
        "top_enzyme_mutations",
        "failure_modes",
    ]
    with summary_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in ranked:
            top_muts = [
                code
                for s in r.suggestions
                if s.target == "enzyme"
                for code in s.mutation_codes[:2]
            ][:6]
            writer.writerow({
                "pair_id": r.pair_id,
                "enzyme_id": r.enzyme_id,
                "substrate_id": r.substrate_id,
                "mechanism": r.mechanism,
                "n_poses": r.n_poses,
                "overall_score": round(r.overall_score, 4),
                "geometry_score": round(r.geometry_score, 4),
                "clash_score": round(r.clash_score, 4),
                "anchoring_score": round(r.anchoring_score, 4),
                "confidence_score": round(r.confidence_score, 4) if r.confidence_score is not None else "",
                "mean_distance_A": round(r.mean_distance_A, 3) if r.mean_distance_A is not None else "",
                "mean_angle_deg": round(r.mean_angle_deg, 2) if r.mean_angle_deg is not None else "",
                "mean_clash_fraction": round(r.mean_clash_fraction, 4),
                "ligand_iptm": r.confidence_metrics.get("ligand_iptm") or "",
                "compatible": r.compatible,
                "n_bottlenecks": len(r.steric_bottlenecks),
                "top_enzyme_mutations": ";".join(top_muts),
                "failure_modes": ";".join(r.failure_modes),
            })

    lines = [
        f"# Enzyme–Substrate Co-Design Report (Round {state.round_idx})",
        "",
        f"- Evaluated pairs: **{len(ranked)}**",
        f"- Compatible pairs: **{sum(1 for r in ranked if r.compatible)}**",
        f"- Proposed next-round enzyme variants: **{len(state.proposed_enzymes)}**",
        "",
        "| Pair | Overall | Geom | Clash | Anchor | Conf | Dist (Å) | Angle (°) | Compatible | Top Suggested Mutations |",
        "|---|---:|---:|---:|---:|---:|---:|---:|:---:|---|",
    ]
    for r in ranked:
        top_muts = [
            code
            for s in r.suggestions
            if s.target == "enzyme"
            for code in s.mutation_codes[:2]
        ][:4]
        d_s = f"{r.mean_distance_A:.2f}" if r.mean_distance_A is not None else "—"
        a_s = f"{r.mean_angle_deg:.1f}" if r.mean_angle_deg is not None else "—"
        c_s = f"{r.confidence_score:.3f}" if r.confidence_score is not None else "—"
        lines.append(
            f"| `{r.pair_id}` | {r.overall_score:.3f} | {r.geometry_score:.3f} | "
            f"{r.clash_score:.3f} | {r.anchoring_score:.3f} | {c_s} | "
            f"{d_s} | {a_s} | {'YES' if r.compatible else 'NO'} | "
            f"{', '.join(top_muts) if top_muts else '—'} |"
        )
    summary_md.write_text("\n".join(lines) + "\n")

    return {
        "state_json": str(state_json),
        "substrate_feedback_json": str(feedback_json),
        "next_round_enzyme_proposals_json": str(proposals_json),
        "compatibility_summary_csv": str(summary_csv),
        "compatibility_report_md": str(summary_md),
    }


def run_codesign_round(
    round_idx: int,
    enzymes: Sequence[EnzymeSpec],
    substrates: Sequence[SubstrateSpec],
    round_dir: str | Path,
    *,
    boltz_config: BoltzConfig | None = None,
    msa_dir: str | Path | None = None,
    msa_cache_dir: str | Path | None = None,
    run_msa: bool = False,
    run_boltz: bool = False,
    skip_existing: bool = True,
    max_variants_per_enzyme: int = 4,
    precomputed_results_dir: str | Path | None = None,
) -> CodesignRoundState:
    """Execute one round of enzyme-substrate co-folding and compatibility evaluation."""
    rdir = Path(round_dir).expanduser()
    inputs_dir = rdir / "boltz_inputs"
    results_dir = (
        Path(precomputed_results_dir).expanduser()
        if precomputed_results_dir is not None
        else rdir / "boltz_results"
    )
    inputs_dir.mkdir(parents=True, exist_ok=True)
    bcfg = boltz_config or BoltzConfig()

    # 1. Deduplicated batched MSA retrieval (never single-seq, never MSA transplant)
    msa_map: dict[str, Path] = {}
    if run_msa:
        target_msa_dir = Path(msa_dir).expanduser() if msa_dir else (rdir / "msa")
        cache_dir = Path(msa_cache_dir).expanduser() if msa_cache_dir else (target_msa_dir / "cache")
        target_msa_dir.mkdir(parents=True, exist_ok=True)
        fasta_path = target_msa_dir / "enzymes.fasta"
        fasta_path.write_text("".join(f">{e.id}\n{e.sequence}\n" for e in enzymes))
        rows = prepare_msas_from_fasta(fasta_path, out_dir=target_msa_dir, cache_dir=cache_dir)
        for row in rows:
            msa_map[row["id"]] = Path(row["csv"])
    elif msa_dir is not None:
        index_tsv = Path(msa_dir).expanduser() / "index.tsv"
        if index_tsv.exists():
            with index_tsv.open(newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    csv_col = row.get("csv") or row.get("csv_path")
                    if row.get("id") and csv_col:
                        msa_map[row["id"]] = Path(csv_col)

    # 2. Write Boltz-2 inputs for every (enzyme, substrate) pair
    pair_specs: list[tuple[str, EnzymeSpec, SubstrateSpec, Path]] = []
    for enz in enzymes:
        for sub in substrates:
            pair_id = f"{enz.id}__{sub.id}"
            ligands = [*enz.cofactors, sub.to_ligand_spec()]
            doc = build_boltz_input(
                sequence=enz.sequence,
                ligands=ligands,
                protein_chain=enz.protein_chain,
                msa_path=msa_map.get(enz.id),
                partner_chains=enz.partner_chains,
                nucleic_acids=enz.nucleic_acids,
                protein_modifications=enz.protein_modifications,
                constraints=enz.constraints,
            )
            yaml_path = write_boltz_input(doc, inputs_dir / f"{pair_id}.yaml")
            pair_specs.append((pair_id, enz, sub, yaml_path))

    # 3. Optional live Boltz-2 prediction
    if run_boltz:
        results_dir.mkdir(parents=True, exist_ok=True)
        for pair_id, _enz, _sub, yaml_path in pair_specs:
            pair_out = results_dir / pair_id
            existing_map = discover_boltz_models(pair_out) if pair_out.exists() else {}
            existing_count = sum(len(v) for v in existing_map.values())
            if skip_existing and existing_count >= bcfg.diffusion_samples:
                continue
            res = run_boltz_predict(yaml_path, pair_out, bcfg)
            if res.get("returncode", 0) != 0:
                raise RuntimeError(
                    f"Boltz-2 prediction failed for {pair_id} (rc={res.get('returncode')}): "
                    f"{res.get('stderr', '')[-600:]}"
                )

    # 4. Evaluate all pairs that have predicted structures available
    reports: list[CompatibilityReport] = []
    if results_dir.exists():
        all_models = discover_boltz_models(results_dir)
        by_design: dict[str, list[Any]] = {}
        for (design_id, _mode), refs in all_models.items():
            by_design.setdefault(design_id, []).extend(refs)

        for pair_id, enz, sub, _yaml in pair_specs:
            models = by_design.get(pair_id, [])
            pose_paths = [m.structure_path for m in models if m.structure_path]
            conf_paths = [m.confidence_path for m in models if m.confidence_path]
            if not pose_paths:
                continue
            reports.append(
                evaluate_complex_compatibility(
                    pose_paths=pose_paths,
                    enzyme=enz,
                    substrate=sub,
                    confidence_paths=conf_paths,
                )
            )

    enzymes_by_id = {e.id: e for e in enzymes}
    substrates_by_id = {s.id: s for s in substrates}

    proposed_enzymes = propose_next_round_enzymes(
        reports,
        enzymes_by_id=enzymes_by_id,
        max_variants_per_enzyme=max_variants_per_enzyme,
    )
    substrate_feedback = build_substrate_feedback(
        round_idx=round_idx,
        reports=reports,
        substrates_by_id=substrates_by_id,
    )

    state = CodesignRoundState(
        round_idx=round_idx,
        reports=tuple(reports),
        proposed_enzymes=tuple(proposed_enzymes),
        substrate_feedback=substrate_feedback,
        metadata={
            "n_input_pairs": len(pair_specs),
            "inputs_dir": str(inputs_dir),
            "results_dir": str(results_dir),
        },
    )
    _write_round_reports(rdir, state)
    return state


def run_codesign_campaign(
    config: CodesignCampaignConfig,
    *,
    run_msa: bool = False,
    run_boltz: bool = False,
    substrate_proposal_fn: Callable[[CodesignRoundState], Sequence[SubstrateSpec]] | None = None,
) -> list[CodesignRoundState]:
    """Run an iterative multi-round enzyme-substrate co-design campaign."""
    out_root = Path(config.output_dir).expanduser()
    out_root.mkdir(parents=True, exist_ok=True)

    current_enzymes = list(config.enzymes)
    current_substrates = list(config.substrates)
    history: list[CodesignRoundState] = []

    for r_idx in range(config.n_rounds):
        state = run_codesign_round(
            round_idx=r_idx,
            enzymes=current_enzymes,
            substrates=current_substrates,
            round_dir=out_root / f"round_{r_idx}",
            boltz_config=config.boltz,
            msa_dir=config.msa_dir,
            msa_cache_dir=config.msa_cache_dir,
            run_msa=run_msa,
            run_boltz=run_boltz,
            skip_existing=config.skip_existing,
            max_variants_per_enzyme=config.max_variants_per_enzyme,
        )
        history.append(state)

        if r_idx + 1 >= config.n_rounds:
            break

        # Advance enzyme pool with proposed variants (keeping top parents + new variants)
        if state.proposed_enzymes:
            current_enzymes = list(state.proposed_enzymes)

        # Advance substrate pool via callback or external proposal file if available
        if substrate_proposal_fn is not None:
            new_subs = list(substrate_proposal_fn(state))
            if new_subs:
                current_substrates = new_subs
        elif config.substrate_proposals_template:
            prop_path = Path(
                config.substrate_proposals_template.format(round_idx=r_idx + 1)
            ).expanduser()
            if prop_path.exists():
                current_substrates = load_external_substrate_proposals(prop_path)

    return history
