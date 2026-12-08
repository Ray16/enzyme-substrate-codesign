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
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Sequence

from attack_geometry.boltz import (
    BoltzConfig,
    build_boltz_command,
    build_boltz_input,
    discover_boltz_models,
    run_boltz_predict,
    write_boltz_input,
)
from attack_geometry.config import load_config
from boltz_cofold.msa import prepare_msas_from_fasta

from .compatibility import (
    build_substrate_feedback,
    evaluate_complex_compatibility,
    physical_rank_key,
)
from .models import (
    CodesignRoundState,
    CompatibilityReport,
    EnzymeSpec,
    SCHEMA_VERSION,
    SubstrateSpec,
)
from .validation import validate_cofold_input

MUT_CODE_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")


@dataclass
class CodesignCampaignConfig:
    """Configuration for an iterative enzyme-substrate co-design campaign."""

    output_dir: str
    enzymes: list[EnzymeSpec]
    substrates: list[SubstrateSpec]
    n_rounds: int = 2
    max_variants_per_enzyme: int = 4
    retain_top_parents: int = 1
    focus_substrates: list[str] = field(default_factory=list)
    eval_workers: int = 4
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
            retain_top_parents=int(data.get("retain_top_parents", 1)),
            focus_substrates=[str(s) for s in data.get("focus_substrates", ())],
            eval_workers=max(1, int(data.get("eval_workers", 4))),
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


def propose_combined_mutants(
    reports: Sequence[CompatibilityReport],
    enzymes_by_id: dict[str, EnzymeSpec],
    max_combos_per_parent: int = 3,
) -> list[EnzymeSpec]:
    """Recombine top orthogonal single-site hits from the same parent into multi-site mutants."""
    # Best physical rank key per enzyme variant (lower tuple is better)
    best_key: dict[str, tuple[Any, ...]] = {}
    for r in reports:
        k = physical_rank_key(r)
        if r.enzyme_id not in best_key or k < best_key[r.enzyme_id]:
            best_key[r.enzyme_id] = k

    by_root: dict[str, list[tuple[tuple[Any, ...], EnzymeSpec]]] = {}
    for enz_id, rkey in best_key.items():
        enz = enzymes_by_id.get(enz_id)
        if enz is None or not enz.mutations:
            continue
        root = enz.parent_id or enz.id
        by_root.setdefault(root, []).append((rkey, enz))

    seen_seqs: set[str] = {e.sequence for e in enzymes_by_id.values()}
    combos: list[EnzymeSpec] = []

    for _root, ranked in by_root.items():
        ranked.sort(key=lambda x: x[0])
        added = 0
        for i, (_s1, e1) in enumerate(ranked):
            if added >= max_combos_per_parent:
                break
            pos1 = {
                int(m.group(2))
                for code in e1.mutations
                if (m := MUT_CODE_RE.match(code))
            }
            for _s2, e2 in ranked[i + 1 :]:
                if added >= max_combos_per_parent:
                    break
                pos2 = {
                    int(m.group(2))
                    for code in e2.mutations
                    if (m := MUT_CODE_RE.match(code))
                }
                if pos1 & pos2:
                    continue  # same site; skip non-orthogonal pair
                combined = e1
                for code in e2.mutations:
                    nxt = apply_point_mutation(combined, code)
                    if nxt is None:
                        combined = None
                        break
                    combined = nxt
                if combined is None or combined.sequence in seen_seqs:
                    continue
                seen_seqs.add(combined.sequence)
                combos.append(combined)
                added += 1

    return combos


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

    # Rank reports strictly by physical gates and native observables (no arbitrary composite weights)
    ranked = sorted(state.reports, key=physical_rank_key)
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
        "continuous_nac",
        "mean_clash_fraction",
        "ligand_iptm",
        "extra_metrics",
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
                "continuous_nac": round(r.continuous_nac, 4) if r.continuous_nac is not None else "",
                "mean_clash_fraction": round(r.mean_clash_fraction, 4),
                "ligand_iptm": r.confidence_metrics.get("ligand_iptm") or "",
                "extra_metrics": ";".join(
                    f"{k}={v}" for k, v in r.extra_metrics_summary.items() if v is not None
                ),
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
        "| Pair | Compatible | Dist (Å) | Angle (°) | NAC | Clash | Anchors | ligand_iptm | Top Suggested Mutations |",
        "|---|:---:|---:|---:|---:|---:|:---:|---:|---|",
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
        n_s = f"{r.continuous_nac:.3f}" if r.continuous_nac is not None else "—"
        c_s = f"{r.confidence_score:.3f}" if r.confidence_score is not None else "—"
        n_sat = sum(1 for fg in r.functional_groups if fg.satisfied)
        n_tot = len(r.functional_groups)
        anc_s = f"{n_sat}/{n_tot}" if n_tot else "—"
        lines.append(
            f"| `{r.pair_id}` | {'YES' if r.compatible else 'NO'} | {d_s} | {a_s} | {n_s} | "
            f"{r.mean_clash_fraction:.3f} | {anc_s} | {c_s} | "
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


def make_sharded_boltz_predictor(
    gpu_ids: Sequence[int],
    *,
    gpu_reserve_bin: str | None = "/nfs/lambda_stor_01/homes/rzhu/bin/gpu_reserve",
    label_prefix: str = "codesign",
    threads_per_worker: int = 4,
) -> Callable[[list[tuple[str, Path, Path]], BoltzConfig], None]:
    """Create a high-throughput multi-GPU ``predict_fn`` that loads Boltz-2 once per GPU.

    Shards pending YAML inputs round-robin into one temporary shard directory per GPU
    and invokes a single ``boltz predict <shard_dir>`` process per GPU, eliminating
    repeated 20-30s model-weight reload overhead between pairs. Uses ``gpu_reserve``
    automatically when present; falls back to ``CUDA_VISIBLE_DEVICES`` on unreserved
    standalone hosts.
    """
    gpus = [int(g) for g in gpu_ids]
    if not gpus:
        raise ValueError("make_sharded_boltz_predictor requires at least one GPU index")

    use_reserve = bool(gpu_reserve_bin and Path(gpu_reserve_bin).exists())

    def _predict_sharded(pending: list[tuple[str, Path, Path]], bcfg: BoltzConfig) -> None:
        if not pending:
            return
        results_root = pending[0][2].parent
        shards_root = results_root / "_shards"
        if shards_root.exists():
            shutil.rmtree(shards_root)
        shards_root.mkdir(parents=True, exist_ok=True)

        # Round-robin shard assignment across active GPUs
        buckets: dict[int, list[tuple[str, Path]]] = {g: [] for g in gpus}
        for idx, (pair_id, yaml_path, _pair_out) in enumerate(pending):
            buckets[gpus[idx % len(gpus)]].append((pair_id, yaml_path))

        active_shards: list[tuple[int, Path, Path]] = []
        for g, items in buckets.items():
            if not items:
                continue
            sdir = shards_root / f"shard_gpu{g}"
            sdir.mkdir(parents=True, exist_ok=True)
            for _pid, ypath in items:
                shutil.copy2(ypath, sdir / ypath.name)
            sout = results_root / f"shard_gpu{g}_out"
            sout.mkdir(parents=True, exist_ok=True)
            active_shards.append((g, sdir, sout))

        base_env = os.environ.copy()
        py_lib = str(Path(sys.executable).resolve().parent.parent / "lib")
        base_env["LD_LIBRARY_PATH"] = f"{py_lib}:{base_env.get('LD_LIBRARY_PATH', '')}".rstrip(":")
        t_str = str(max(1, threads_per_worker))
        for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            base_env[var] = t_str

        def _run_shard(gpu_idx: int, sdir: Path, sout: Path) -> None:
            base_cmd = build_boltz_command(sdir, sout, bcfg)
            env = base_env.copy()
            if use_reserve and gpu_reserve_bin:
                cmd = [
                    gpu_reserve_bin,
                    "run",
                    str(gpu_idx),
                    "--label",
                    f"{label_prefix}-g{gpu_idx}",
                    "--",
                    *base_cmd,
                ]
            else:
                env["CUDA_VISIBLE_DEVICES"] = str(gpu_idx)
                cmd = base_cmd
            proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
            if proc.returncode != 0:
                raise RuntimeError(
                    f"Sharded Boltz-2 failed on GPU {gpu_idx} (rc={proc.returncode}): "
                    f"{(proc.stderr or proc.stdout)[-800:]}"
                )

        errors: list[str] = []
        with ThreadPoolExecutor(max_workers=len(active_shards)) as pool:
            futs = {
                pool.submit(_run_shard, g, sdir, sout): g
                for g, sdir, sout in active_shards
            }
            for fut in as_completed(futs):
                try:
                    fut.result()
                except Exception as exc:
                    errors.append(str(exc))

        if errors:
            raise RuntimeError("Sharded Boltz-2 batch errors:\n" + "\n".join(errors))

    return _predict_sharded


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
    eval_workers: int = 4,
    precomputed_results_dir: str | Path | None = None,
    predict_fn: Callable[[list[tuple[str, Path, Path]], BoltzConfig], None] | None = None,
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

    # 2. Pre-fold input validation & Boltz-2 YAML preparation for every (enzyme, substrate) pair
    pair_specs: list[tuple[str, EnzymeSpec, SubstrateSpec, Path]] = []
    validation_records: dict[str, dict[str, Any]] = {}
    validation_errors: list[str] = []
    for enz in enzymes:
        for sub in substrates:
            pair_id = f"{enz.id}__{sub.id}"
            val = validate_cofold_input(enz, sub, msa_path=msa_map.get(enz.id))
            validation_records[pair_id] = val.to_dict()
            if not val.valid:
                validation_errors.extend(val.errors)
                continue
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

    (rdir / "input_validation.json").write_text(json.dumps(validation_records, indent=2) + "\n")
    if validation_errors:
        raise ValueError(
            "Pre-fold input validation failed:\n  - " + "\n  - ".join(validation_errors)
        )

    # 3. Optional live Boltz-2 prediction (skip_existing checks both per-pair and sharded layouts)
    if run_boltz:
        results_dir.mkdir(parents=True, exist_ok=True)
        existing_all = discover_boltz_models(results_dir) if skip_existing else {}
        existing_counts: dict[str, int] = {}
        for (design_id, _mode), refs in existing_all.items():
            existing_counts[design_id] = existing_counts.get(design_id, 0) + sum(
                1 for r in refs if r.structure_path
            )

        pending: list[tuple[str, Path, Path]] = []
        for pair_id, _enz, _sub, yaml_path in pair_specs:
            pair_out = results_dir / pair_id
            if skip_existing and existing_counts.get(pair_id, 0) >= bcfg.diffusion_samples:
                continue
            pending.append((pair_id, yaml_path, pair_out))

        if pending:
            if predict_fn is not None:
                predict_fn(pending, bcfg)
            else:
                for pair_id, yaml_path, pair_out in pending:
                    res = run_boltz_predict(yaml_path, pair_out, bcfg)
                    if res.get("returncode", 0) != 0:
                        raise RuntimeError(
                            f"Boltz-2 prediction failed for {pair_id} (rc={res.get('returncode')}): "
                            f"{res.get('stderr', '')[-600:]}"
                        )

    # 4. Parallel post-fold evaluation across all pairs with predicted structures
    reports: list[CompatibilityReport] = []
    if results_dir.exists():
        all_models = discover_boltz_models(results_dir)
        by_design: dict[str, list[Any]] = {}
        for (design_id, _mode), refs in all_models.items():
            by_design.setdefault(design_id, []).extend(refs)

        eval_jobs: list[tuple[int, EnzymeSpec, SubstrateSpec, list[str], list[str]]] = []
        for idx, (pair_id, enz, sub, _yaml) in enumerate(pair_specs):
            models = by_design.get(pair_id, [])
            pose_paths = [m.structure_path for m in models if m.structure_path]
            conf_paths = [m.confidence_path for m in models if m.confidence_path]
            if pose_paths:
                eval_jobs.append((idx, enz, sub, pose_paths, conf_paths))

        if eval_jobs:
            workers = max(1, min(eval_workers, len(eval_jobs)))
            if workers == 1:
                reports = [
                    evaluate_complex_compatibility(
                        pose_paths=pp, enzyme=enz, substrate=sub, confidence_paths=cp
                    )
                    for _idx, enz, sub, pp, cp in eval_jobs
                ]
            else:
                indexed_results: dict[int, CompatibilityReport] = {}
                with ThreadPoolExecutor(max_workers=workers) as pool:
                    futs = {
                        pool.submit(
                            evaluate_complex_compatibility,
                            pose_paths=pp,
                            enzyme=enz,
                            substrate=sub,
                            confidence_paths=cp,
                        ): idx
                        for idx, enz, sub, pp, cp in eval_jobs
                    }
                    for fut in as_completed(futs):
                        indexed_results[futs[fut]] = fut.result()
                reports = [indexed_results[idx] for idx, *_ in eval_jobs]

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
    enzyme_proposal_fn: Callable[[CodesignRoundState], Sequence[EnzymeSpec]] | None = None,
    substrate_proposal_fn: Callable[[CodesignRoundState], Sequence[SubstrateSpec]] | None = None,
    predict_fn: Callable[[list[tuple[str, Path, Path]], BoltzConfig], None] | None = None,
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
            eval_workers=config.eval_workers,
            predict_fn=predict_fn,
        )
        history.append(state)

        if r_idx + 1 >= config.n_rounds:
            break

        # Advance enzyme pool: optionally retain top parents + new single/combined variants
        enzymes_by_id = {e.id: e for e in current_enzymes}
        next_pool: list[EnzymeSpec] = []
        seen_seqs: set[str] = set()

        if config.retain_top_parents > 0 and state.reports:
            best_by_enz: dict[str, tuple[Any, ...]] = {}
            for rep in state.reports:
                k = physical_rank_key(rep)
                if rep.enzyme_id not in best_by_enz or k < best_by_enz[rep.enzyme_id]:
                    best_by_enz[rep.enzyme_id] = k
            top_ids = sorted(best_by_enz, key=lambda eid: best_by_enz[eid])[
                : config.retain_top_parents
            ]
            for eid in top_ids:
                parent = enzymes_by_id.get(eid)
                if parent is not None and parent.sequence not in seen_seqs:
                    next_pool.append(parent)
                    seen_seqs.add(parent.sequence)

        if enzyme_proposal_fn is not None:
            for cand in enzyme_proposal_fn(state):
                if cand.sequence not in seen_seqs:
                    next_pool.append(cand)
                    seen_seqs.add(cand.sequence)
        else:
            for cand in state.proposed_enzymes:
                if cand.sequence not in seen_seqs:
                    next_pool.append(cand)
                    seen_seqs.add(cand.sequence)

            # In Round 1 -> Round 2+, also recombine orthogonal top single-site hits
            if r_idx >= 1 and state.reports:
                for combo in propose_combined_mutants(state.reports, enzymes_by_id):
                    if combo.sequence not in seen_seqs:
                        next_pool.append(combo)
                        seen_seqs.add(combo.sequence)

        if next_pool:
            current_enzymes = next_pool

        # Narrow to focus_substrates after Round 0 if configured (unless overridden externally)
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
        elif r_idx == 0 and config.focus_substrates:
            focus_set = set(config.focus_substrates)
            focused = [s for s in current_substrates if s.id in focus_set]
            if focused:
                current_substrates = focused

    return history
