"""Command-line interface for iterative enzyme-substrate compatibility and co-design."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Sequence

from attack_geometry.config import load_config

from .compatibility import evaluate_complex_compatibility
from .loop import (
    CodesignCampaignConfig,
    make_sharded_boltz_predictor,
    run_codesign_campaign,
    run_codesign_round,
)
from .models import EnzymeSpec, SubstrateSpec


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="enzyme-codesign",
        description="Iterative enzyme-substrate structural compatibility and co-design CLI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_eval = sub.add_parser(
        "evaluate",
        help="Evaluate compatibility of one or more poses for an (enzyme, substrate) pair.",
    )
    p_eval.add_argument("poses", nargs="+", help="PDB/mmCIF pose files.")
    p_eval.add_argument("--config", required=True, help="YAML/JSON file with 'enzyme' and 'substrate'.")
    p_eval.add_argument("--confidence", nargs="*", default=None, help="Optional Boltz-2 confidence JSONs.")
    p_eval.add_argument("--output", "-o", default=None, help="Write CompatibilityReport JSON here.")

    p_round = sub.add_parser(
        "run-round",
        help="Run a single co-design round (prepare inputs, optional MSA/Boltz, evaluate, propose).",
    )
    p_round.add_argument("--config", required=True, help="Campaign YAML/JSON config.")
    p_round.add_argument("--round-idx", type=int, default=0, help="Round index (default: 0).")
    p_round.add_argument("--round-dir", default=None, help="Override round output directory.")
    p_round.add_argument("--results-dir", default=None, help="Precomputed Boltz-2 results directory.")
    p_round.add_argument("--run-msa", action="store_true", help="Fetch batched MSAs via ColabFold API.")
    p_round.add_argument("--run-boltz", action="store_true", help="Execute Boltz-2 predictions.")
    p_round.add_argument("--gpus", default=None, help="Comma-separated GPU indices for sharded multi-GPU Boltz-2.")
    p_round.add_argument("--eval-workers", type=int, default=None, help="Parallel CPU workers for post-fold evaluation.")

    p_run = sub.add_parser(
        "run",
        help="Run a multi-round iterative enzyme-substrate co-design campaign.",
    )
    p_run.add_argument("--config", required=True, help="Campaign YAML/JSON config.")
    p_run.add_argument("--run-msa", action="store_true", help="Fetch batched MSAs via ColabFold API.")
    p_run.add_argument("--run-boltz", action="store_true", help="Execute Boltz-2 predictions.")
    p_run.add_argument("--gpus", default=None, help="Comma-separated GPU indices for sharded multi-GPU Boltz-2.")
    p_run.add_argument("--eval-workers", type=int, default=None, help="Parallel CPU workers for post-fold evaluation.")

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "evaluate":
        raw = load_config(args.config)
        enzyme = EnzymeSpec.from_dict(raw["enzyme"])
        substrate = SubstrateSpec.from_dict(raw["substrate"])
        report = evaluate_complex_compatibility(
            pose_paths=args.poses,
            enzyme=enzyme,
            substrate=substrate,
            confidence_paths=args.confidence,
        )
        payload = json.dumps(report.to_dict(), indent=2)
        if args.output:
            Path(args.output).write_text(payload + "\n")
        else:
            print(payload)
        return 0

    if args.command == "run-round":
        cfg = CodesignCampaignConfig.from_file(args.config)
        rdir = Path(args.round_dir) if args.round_dir else (Path(cfg.output_dir) / f"round_{args.round_idx}")
        predict_fn = (
            make_sharded_boltz_predictor([int(x.strip()) for x in args.gpus.split(",") if x.strip()])
            if args.gpus
            else None
        )
        state = run_codesign_round(
            round_idx=args.round_idx,
            enzymes=cfg.enzymes,
            substrates=cfg.substrates,
            round_dir=rdir,
            boltz_config=cfg.boltz,
            msa_dir=cfg.msa_dir,
            msa_cache_dir=cfg.msa_cache_dir,
            run_msa=args.run_msa,
            run_boltz=args.run_boltz,
            skip_existing=cfg.skip_existing,
            max_variants_per_enzyme=cfg.max_variants_per_enzyme,
            eval_workers=args.eval_workers if args.eval_workers is not None else cfg.eval_workers,
            precomputed_results_dir=args.results_dir,
            predict_fn=predict_fn,
        )
        print(
            json.dumps(
                {
                    "round_idx": state.round_idx,
                    "n_evaluated_pairs": len(state.reports),
                    "n_compatible_pairs": sum(1 for r in state.reports if r.compatible),
                    "n_proposed_enzymes": len(state.proposed_enzymes),
                    "round_dir": str(rdir),
                },
                indent=2,
            )
        )
        return 0

    if args.command == "run":
        cfg = CodesignCampaignConfig.from_file(args.config)
        if args.eval_workers is not None:
            cfg.eval_workers = max(1, args.eval_workers)
        predict_fn = (
            make_sharded_boltz_predictor([int(x.strip()) for x in args.gpus.split(",") if x.strip()])
            if args.gpus
            else None
        )
        history = run_codesign_campaign(
            cfg,
            run_msa=args.run_msa,
            run_boltz=args.run_boltz,
            predict_fn=predict_fn,
        )
        print(
            json.dumps(
                [
                    {
                        "round_idx": st.round_idx,
                        "n_evaluated_pairs": len(st.reports),
                        "n_compatible_pairs": sum(1 for r in st.reports if r.compatible),
                        "n_proposed_enzymes": len(st.proposed_enzymes),
                    }
                    for st in history
                ],
                indent=2,
            )
        )
        return 0

    return 1
