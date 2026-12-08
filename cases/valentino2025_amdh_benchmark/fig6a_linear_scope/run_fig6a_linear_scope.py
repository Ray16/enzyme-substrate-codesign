#!/usr/bin/env python3
"""Valentino et al. (Green Chem. 2025, 27, 6283-6292) Fig. 6A Linear Chain-Length Scope (C4-C7).

Co-folds protonated +1 linear omega-hydroxyiminium intermediates (C4, C5, C7; C6 loaded
directly from results/fig2_fig3_6hh_iminium) with Ch1-AmDH WT and AmDH+
(T124C/M130V/C142Y/V146L/N155S) + reduced NADH (NAI) using Boltz-2 (200 sampling steps x 5
diffusion samples, FP32, seed=42) on GPUs [1, 2].

Outputs:
  - results/fig6a_linear_scope/             (Boltz-2 inputs & predictions for C4, C5, C7)
  - results/fig6a_linear_summary.json       (8-complex evaluation across all 5 diffusion samples)
  - figures/valentino2025_fig6a_chain_length.png (2-panel 300 DPI publication figure)
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from attack_geometry.boltz import BoltzConfig
from cases.valentino2025_amdh_benchmark.analyze_benchmark import analyze_pair
from cases.valentino2025_amdh_benchmark.run_benchmark import CH1_AMDH_WT, mutate
from codesign.loop import make_sharded_boltz_predictor, run_codesign_round
from codesign.models import EnzymeSpec, SubstrateSpec

BASE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BASE_DIR / "results"
MSA_DIR = BASE_DIR / "msa_cache"
FIG_DIR = BASE_DIR / "figures"

FIG6A_DIR = RESULTS_DIR / "fig6a_linear_scope"
FIG2_DIR = RESULTS_DIR / "fig2_fig3_6hh_iminium"
SUMMARY_JSON = RESULTS_DIR / "fig6a_linear_summary.json"
OUT_PNG = FIG_DIR / "valentino2025_fig6a_chain_length.png"

ENZYME_DEFS = [
    ("Ch1_AmDH_WT", [], "WT"),
    ("Ch1_AmDH_plus", ["T124C", "M130V", "C142Y", "V146L", "N155S"], "AmDH+"),
]

# Full C4-C7 linear chain-length series (all protonated +1 iminium intermediates, q=+1, achiral)
CHAIN_SERIES = [
    {
        "chain_label": "C4",
        "n_carbons": 4,
        "substrate_id": "C4_linear_iminium",
        "source_substrate_id": "C4_linear_iminium",
        "smiles": "[NH2+]=CCCCO",
        "diol": "1,4-butanediol",
        "product": "4-aminobutanol",
        "run_root": FIG6A_DIR,
        "precomputed": False,
    },
    {
        "chain_label": "C5",
        "n_carbons": 5,
        "substrate_id": "C5_linear_iminium",
        "source_substrate_id": "C5_linear_iminium",
        "smiles": "[NH2+]=CCCCCO",
        "diol": "1,5-pentanediol",
        "product": "5-aminopentanol",
        "run_root": FIG6A_DIR,
        "precomputed": False,
    },
    {
        "chain_label": "C6",
        "n_carbons": 6,
        "substrate_id": "C6_linear_iminium",
        "source_substrate_id": "6_hydroxyhexanal_iminium",
        "smiles": "[NH2+]=CCCCCCO",
        "diol": "1,6-hexanediol",
        "product": "6-aminohexanol",
        "run_root": FIG2_DIR,
        "precomputed": True,
    },
    {
        "chain_label": "C7",
        "n_carbons": 7,
        "substrate_id": "C7_linear_iminium",
        "source_substrate_id": "C7_linear_iminium",
        "smiles": "[NH2+]=CCCCCCCO",
        "diol": "1,7-heptanediol",
        "product": "7-aminoheptanol",
        "run_root": FIG6A_DIR,
        "precomputed": False,
    },
]


def _cached_msas_available(msa_dir: Path, enzyme_ids: list[str]) -> bool:
    index_tsv = msa_dir / "index.tsv"
    if not index_tsv.exists():
        return False
    found: set[str] = set()
    with index_tsv.open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cid = row.get("id")
            cpath = row.get("csv") or row.get("csv_path")
            if cid and cpath and Path(cpath).exists():
                found.add(cid)
    return all(eid in found for eid in enzyme_ids)


def run_cofolding() -> None:
    FIG6A_DIR.mkdir(parents=True, exist_ok=True)
    MSA_DIR.mkdir(parents=True, exist_ok=True)

    enzymes = [
        EnzymeSpec.from_dict(
            {
                "id": name,
                "sequence": mutate(CH1_AMDH_WT, muts),
                "mechanism": "hydride_transfer",
                "protein_chain": "A",
                "cofactors": [{"id": "C", "ccd": "NAI"}],
                "geometry": {
                    "donor": {"chain": "C", "atom": "C4N"},
                    "electrophile": {"chain": "S", "atom": "AUTO"},
                    "leaving": {"chain": "S", "atom": "AUTO"},
                },
                "thresholds": {"distance_max_A": 4.0, "angle_min_deg": 75.0, "angle_max_deg": 135.0},
                "target_angle_deg": 107.0,
                "protected_residues": [78, 114, 141, 271],
                "parent_id": "Ch1_AmDH_WT" if muts else None,
                "mutations": muts,
                "metadata": {"short_name": short},
            }
        )
        for name, muts, short in ENZYME_DEFS
    ]

    new_substrates = [
        SubstrateSpec.from_dict(
            {
                "id": item["substrate_id"],
                "smiles": item["smiles"],
                "chain": "S",
                "reactive_group": "imine",
                "distal_groups": ["hydroxyl"],
                "metadata": {
                    "chain_label": item["chain_label"],
                    "diol": item["diol"],
                    "product": item["product"],
                },
            }
        )
        for item in CHAIN_SERIES
        if not item["precomputed"]
    ]

    gpus = [1, 2]
    boltz_cfg = BoltzConfig(
        executable="boltz",
        sampling_steps=200,
        diffusion_samples=5,
        recycling_steps=3,
        max_parallel_samples=1,
        output_format="pdb",
        accelerator="gpu",
        devices=1,
        fp32=True,
        seed=42,
    )
    predictor = make_sharded_boltz_predictor(
        gpu_ids=gpus,
        label_prefix="val2025_f6a",
    )

    use_existing_index = _cached_msas_available(MSA_DIR, [e.id for e in enzymes])
    print(
        f"Running Fig. 6A linear scope ({len(enzymes)} enzymes x {len(new_substrates)} new substrates = "
        f"{len(enzymes) * len(new_substrates)} complexes; C6 reused from fig2_fig3_6hh_iminium) "
        f"on GPUs {gpus} (reuse_msa_index={use_existing_index})...",
        flush=True,
    )
    run_codesign_round(
        round_idx=0,
        enzymes=enzymes,
        substrates=new_substrates,
        round_dir=FIG6A_DIR,
        boltz_config=boltz_cfg,
        msa_dir=MSA_DIR,
        msa_cache_dir=MSA_DIR,
        run_msa=not use_existing_index,
        run_boltz=True,
        eval_workers=4,
        predict_fn=predictor,
    )


def evaluate_all() -> dict:
    records = []
    for item in CHAIN_SERIES:
        for enz_id, _muts, short_name in ENZYME_DEFS:
            rec = analyze_pair(
                run_root=item["run_root"],
                enzyme_id=enz_id,
                substrate_id=item["source_substrate_id"],
                is_iminium=True,
            )
            angs = [m["angle_deg"] for m in rec["per_model"]]
            rec["angle_std_deg"] = round(float(np.std(angs)), 1)
            rec["chain_label"] = item["chain_label"]
            rec["n_carbons"] = item["n_carbons"]
            rec["canonical_substrate_id"] = item["substrate_id"]
            rec["smiles"] = item["smiles"]
            rec["diol"] = item["diol"]
            rec["product"] = item["product"]
            rec["enzyme_short"] = short_name
            rec["reused_from_fig2"] = item["precomputed"]
            records.append(rec)

    payload = {
        "benchmark": "Valentino et al. (Green Chem. 2025, 27, 6283-6292) Fig. 6A Linear Chain-Length Scope (C4-C7)",
        "model": "Ch1-AmDH monomer (WT vs AmDH+) + NADH (NAI) + protonated +1 linear omega-hydroxyiminium",
        "nac_formula": "exp(-0.5 * (max(0, d - 3.2) / 0.8)^2) * exp(-0.5 * ((theta - 107.0) / 25.0)^2)",
        "records": records,
    }
    SUMMARY_JSON.write_text(json.dumps(payload, indent=2) + "\n")
    return payload


def make_figure(payload: dict) -> Path:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    records = payload["records"]

    chains = ["C4", "C5", "C6", "C7"]
    x = np.arange(len(chains), dtype=float)
    x_labels = [
        "C4\n(1,4-butanediol)",
        "C5\n(1,5-pentanediol)",
        "C6\n(1,6-hexanediol)",
        "C7\n(1,7-heptanediol)",
    ]

    by_key = {(r["chain_label"], r["enzyme_short"]): r for r in records}

    wt_nac = np.array([by_key[(c, "WT")]["continuous_nac_mean"] for c in chains])
    wt_nac_sd = np.array([by_key[(c, "WT")]["continuous_nac_std"] for c in chains])
    pl_nac = np.array([by_key[(c, "AmDH+")]["continuous_nac_mean"] for c in chains])
    pl_nac_sd = np.array([by_key[(c, "AmDH+")]["continuous_nac_std"] for c in chains])

    wt_dist = np.array([by_key[(c, "WT")]["dist_mean_A"] for c in chains])
    wt_dist_sd = np.array([by_key[(c, "WT")]["dist_std_A"] for c in chains])
    pl_dist = np.array([by_key[(c, "AmDH+")]["dist_mean_A"] for c in chains])
    pl_dist_sd = np.array([by_key[(c, "AmDH+")]["dist_std_A"] for c in chains])

    wt_hf = [by_key[(c, "WT")]["head_first_count"] for c in chains]
    pl_hf = [by_key[(c, "AmDH+")]["head_first_count"] for c in chains]

    col_wt = "#64748b"
    col_pl = "#15803d"
    width = 0.34

    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.6), dpi=300)
    plt.subplots_adjust(wspace=0.25, bottom=0.17, top=0.79, left=0.07, right=0.97)

    # --- Panel A: Continuous NAC Score p_NAC(d, theta) ---
    ax = axes[0]
    bars_wt_a = ax.bar(
        x - width / 2, wt_nac, width, yerr=wt_nac_sd, capsize=3.5,
        color=col_wt, edgecolor="#0f172a", linewidth=0.9, alpha=0.88,
        error_kw=dict(ecolor="#334155", elinewidth=1.0),
        label="Ch1-AmDH WT", zorder=3,
    )
    bars_pl_a = ax.bar(
        x + width / 2, pl_nac, width, yerr=pl_nac_sd, capsize=3.5,
        color=col_pl, edgecolor="#0f172a", linewidth=0.9, alpha=0.92,
        error_kw=dict(ecolor="#14532d", elinewidth=1.0),
        label="Ch1-AmDH+ (5-mut)", zorder=3,
    )

    for i in range(len(chains)):
        y_wt = wt_nac[i] + wt_nac_sd[i] + 0.025
        y_pl = pl_nac[i] + pl_nac_sd[i] + 0.025
        ax.text(
            x[i] - width / 2, min(y_wt, 1.07), f"{wt_nac[i]:.2f}",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#334155",
        )
        ax.text(
            x[i] + width / 2, min(y_pl, 1.07), f"{pl_nac[i]:.2f}",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#14532d",
        )

    ax.set_xticks(x)
    ax.set_xticklabels(x_labels, fontsize=8.8)
    ax.set_ylim(0.0, 1.24)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Linear α,ω-Diol Chain Length (+1 Iminium Intermediate)", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("Continuous NAC Score  $p_{\\mathrm{NAC}}(d,\\theta)$", fontsize=9.6, fontweight="bold")
    ax.set_title("A. Continuous NAC Score Across C4–C7", fontsize=11.0, fontweight="bold", pad=10)
    ax.text(
        0.50, 0.96,
        r"$p_{\mathrm{NAC}}(d,\theta)=\exp\!\left[-\frac{1}{2}\left(\frac{(d-3.2)_+^2}{0.8^2}+\frac{(\theta-107^\circ)^2}{(25^\circ)^2}\right)\right]$",
        transform=ax.transAxes, ha="center", va="top", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#f0fdf4", edgecolor="#16a34a", alpha=0.95),
        zorder=5,
    )
    ax.grid(axis="y", alpha=0.22, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)

    # --- Panel B: Ensemble Mean C4N···C_im Distance (A) ---
    ax = axes[1]
    ymax_b = max(float(np.max(wt_dist + wt_dist_sd)), float(np.max(pl_dist + pl_dist_sd)), 5.8) + 0.72
    ax.axhspan(2.45, 4.0, color="#dcfce7", alpha=0.45, zorder=0)
    ax.axhline(4.0, color="#16a34a", linestyle="--", linewidth=1.2, alpha=0.9, zorder=1)
    ax.text(
        3.48, 2.55, "NAC ≤ 4.0 Å", fontsize=8.4, color="#166534",
        fontweight="bold", ha="right", va="bottom",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#dcfce7", edgecolor="#16a34a", alpha=0.9),
        zorder=4,
    )

    ax.errorbar(
        x - 0.08, wt_dist, yerr=wt_dist_sd, fmt="s-", color=col_wt,
        markersize=8.0, linewidth=2.0, markeredgecolor="#0f172a", markeredgewidth=0.9,
        ecolor="#64748b", elinewidth=1.1, capsize=3.5, label="Ch1-AmDH WT", zorder=4,
    )
    ax.errorbar(
        x + 0.08, pl_dist, yerr=pl_dist_sd, fmt="o-", color=col_pl,
        markersize=8.5, linewidth=2.2, markeredgecolor="#0f172a", markeredgewidth=0.9,
        ecolor="#15803d", elinewidth=1.1, capsize=3.5, label="Ch1-AmDH+ (5-mut)", zorder=5,
    )

    for i in range(len(chains)):
        wt_y = wt_dist[i] + wt_dist_sd[i] + 0.09
        pl_y = pl_dist[i] - pl_dist_sd[i] - (0.14 if i == 3 else 0.09)
        pl_x = x[i] + (0.24 if i == 3 else 0.08)
        ax.text(
            x[i] - 0.08, wt_y,
            f"{wt_dist[i]:.2f} Å ({wt_hf[i]}/5)",
            ha="center", va="bottom",
            fontsize=7.7, fontweight="bold", color="#334155", zorder=6,
        )
        ax.text(
            pl_x, pl_y,
            f"{pl_dist[i]:.2f} Å ({pl_hf[i]}/5)",
            ha="center", va="top",
            fontsize=7.7, fontweight="bold", color="#14532d", zorder=6,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(x_labels, fontsize=8.8)
    ax.set_xlim(-0.55, 3.60)
    ax.set_ylim(2.45, ymax_b)
    ax.set_xlabel("Linear α,ω-Diol Chain Length (+1 Iminium Intermediate)", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("Ensemble Mean C4N···C_im Distance (Å)", fontsize=9.6, fontweight="bold")
    ax.set_title("B. Hydride-Transfer Distance (All 5 Samples; head-first /5)", fontsize=10.8, fontweight="bold", pad=10)
    ax.grid(axis="y", alpha=0.22, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels, loc="upper center", bbox_to_anchor=(0.52, 0.905),
        ncol=2, frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=9.2,
    )
    fig.suptitle(
        "Valentino et al. (Green Chem. 2025) Fig. 6A: Linear Chain-Length Scope (C4–C7) in Ch1-AmDH WT vs. AmDH+",
        fontsize=12.0, fontweight="bold", y=0.97,
    )
    fig.savefig(OUT_PNG, dpi=300)
    plt.close(fig)
    return OUT_PNG


def print_table(payload: dict) -> None:
    print("\n=== VALENTINO ET AL. (2025) FIG. 6A LINEAR CHAIN-LENGTH SCOPE (C4-C7) ===")
    header = (
        f"{'Chain':<5} {'Enzyme':<8} {'Dist mean±sd (min) A':<22} "
        f"{'Angle deg':<12} {'HF':<5} {'Prod':<5} {'p_NAC mean±sd':<16} {'ipTM':<7}"
    )
    print(header)
    print("-" * len(header))
    for r in payload["records"]:
        print(
            f"{r['chain_label']:<5} {r['enzyme_short']:<8} "
            f"{r['dist_mean_A']:.3f}±{r['dist_std_A']:.3f} ({r['dist_min_A']:.3f})   "
            f"{r['angle_mean_deg']:5.1f}±{r['angle_std_deg']:<4.1f}  "
            f"{r['head_first_count']}/5   {r['productive_count']}/5   "
            f"{r['continuous_nac_mean']:.4f}±{r['continuous_nac_std']:.4f}   "
            f"{r['ligand_iptm_mean']:.4f}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Valentino 2025 Fig. 6A linear C4-C7 scope benchmark.")
    parser.add_argument("--plot-only", action="store_true", help="Skip Boltz-2 and re-evaluate/re-plot only.")
    args = parser.parse_args()

    if not args.plot_only:
        run_cofolding()

    payload = evaluate_all()
    png = make_figure(payload)
    print_table(payload)
    print(f"\nSaved JSON: {SUMMARY_JSON}")
    print(f"Saved PNG:  {png}")


if __name__ == "__main__":
    main()
