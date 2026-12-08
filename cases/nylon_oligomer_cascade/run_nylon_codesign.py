#!/usr/bin/env python3
"""Reproducible driver for the Nylon Oligomer Amine-to-Hydroxyl Co-Design Case Study.

Runs Round 0 (WT compatibility screen across PA6 H/HH/HHHH and PA66 CG oligomers)
and Round 1+ (automated active-site mutagenesis + fresh batched MSA + Boltz-2
re-evaluation) for:
  - Step 1: Amine -> Aldehyde (CfusAmDH [6IAU] & Cv-omega-TA [4A6T])
  - Step 2: Aldehyde -> Alcohol (Ht-ADH [1RJW])

Example:
    python cases/nylon_oligomer_cascade/run_nylon_codesign.py --step step1 --run-msa --run-boltz
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from codesign import CodesignCampaignConfig, run_codesign_campaign, run_codesign_round


STEP_CONFIGS = {
    "step1": REPO_ROOT / "cases" / "nylon_oligomer_cascade" / "step1_deamination_config.yaml",
    "step2": REPO_ROOT / "cases" / "nylon_oligomer_cascade" / "step2_reduction_config.yaml",
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--step",
        choices=["step1", "step2", "both"],
        default="both",
        help="Which cascade step to run (default: both).",
    )
    parser.add_argument(
        "--round-only",
        type=int,
        default=None,
        help="Run only a single round index (e.g. 0) instead of the full multi-round campaign.",
    )
    parser.add_argument("--run-msa", action="store_true", help="Fetch fresh batched MSAs.")
    parser.add_argument("--run-boltz", action="store_true", help="Execute live Boltz-2 predictions.")
    args = parser.parse_args()

    steps = ["step1", "step2"] if args.step == "both" else [args.step]
    summary = {}

    for step in steps:
        cfg = CodesignCampaignConfig.from_file(STEP_CONFIGS[step])
        if args.round_only is not None:
            rdir = Path(cfg.output_dir) / f"round_{args.round_only}"
            st = run_codesign_round(
                round_idx=args.round_only,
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
            )
            summary[step] = [
                {
                    "round_idx": st.round_idx,
                    "n_evaluated_pairs": len(st.reports),
                    "n_compatible_pairs": sum(1 for r in st.reports if r.compatible),
                    "n_proposed_enzymes": len(st.proposed_enzymes),
                }
            ]
        else:
            history = run_codesign_campaign(
                cfg,
                run_msa=args.run_msa,
                run_boltz=args.run_boltz,
            )
            summary[step] = [
                {
                    "round_idx": st.round_idx,
                    "n_evaluated_pairs": len(st.reports),
                    "n_compatible_pairs": sum(1 for r in st.reports if r.compatible),
                    "n_proposed_enzymes": len(st.proposed_enzymes),
                }
                for st in history
            ]

    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
