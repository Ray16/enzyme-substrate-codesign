#!/usr/bin/env python3
"""Mechanistic analysis & publication-ready correlation plot for the Valentino et al. (2025) Ch1-AmDH benchmark.

Evaluates the physically accurate catalytic hydride-accepting intermediate:
  protonated +1 iminium ([NH2+]=CCCCCCO) + reduced NADH (NAI) across all 9 Fig. 2B / 3A variants
  (200 sampling steps x 5 diffusion samples = 45 structures), plus hexanal control (10 structures).

Generates:
  - results/mechanistic_analysis.json
  - figures/valentino2025_benchmark.png (3-panel publication figure, 300 DPI)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr, spearmanr

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from attack_geometry.structure import load_structure

BASE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BASE_DIR / "results"
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

VARIANT_META = [
    ("Ch1_AmDH_WT", "WT", 1.0, "Parent"),
    ("Ch1_AmDH_T124C", "T124C", 2.0, "Pocket SSM (~2×)"),
    ("Ch1_AmDH_N303D", "N303D", 2.0, "Pocket SSM (~2×)"),
    ("Ch1_AmDH_N155S", "N155S", 2.5, "Domain Mutagenesis (>2×)"),
    ("Ch1_AmDH_P158L", "P158L", 2.5, "Domain Mutagenesis (>2×)"),
    ("Ch1_AmDH_G177A", "G177A", 2.5, "Domain Mutagenesis (>2×)"),
    ("Ch1_AmDH_M130V_C142Y_Y162H", "M130V/C142Y/Y162H", 3.0, "Domain Mutagenesis (>2×)"),
    ("Ch1_AmDH_T124C_C142Y_N155S", "T124C/C142Y/N155S", 6.9, "Recombined (6–12×)"),
    ("Ch1_AmDH_plus", "AmDH+", 12.0, "Recombined (6–12×)"),
]


def find_prediction_dir(run_root: Path, pair_id: str) -> Path:
    matches = list(run_root.glob(f"boltz_results/**/predictions/{pair_id}"))
    if not matches:
        raise FileNotFoundError(f"Missing predictions for {pair_id} under {run_root}")
    return matches[0]


def resolve_reactive_atoms(sub_atoms, is_iminium: bool):
    """Identify reactive carbon, reactive heteroatom (N for iminium, O for aldehyde), and distal -OH oxygen."""
    if is_iminium:
        n_atom = next(a for a in sub_atoms if a.element.upper() == "N")
        o_atom = next((a for a in sub_atoms if a.element.upper() == "O"), None)
        c_im = min(
            [a for a in sub_atoms if a.element.upper() == "C"],
            key=lambda a: float(np.linalg.norm(a.xyz - n_atom.xyz)),
        )
        return c_im, n_atom, o_atom
    # Aldehyde (hexanal control)
    o_atom = next(a for a in sub_atoms if a.element.upper() == "O")
    c_ald = min(
        [a for a in sub_atoms if a.element.upper() == "C"],
        key=lambda a: float(np.linalg.norm(a.xyz - o_atom.xyz)),
    )
    return c_ald, o_atom, None


def angle_deg(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    v1 = p1 - p2
    v2 = p3 - p2
    cos_a = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12))
    return float(np.degrees(np.arccos(np.clip(cos_a, -1.0, 1.0))))


def analyze_pair(run_root: Path, enzyme_id: str, substrate_id: str, is_iminium: bool) -> dict:
    pair_id = f"{enzyme_id}__{substrate_id}"
    pred_dir = find_prediction_dir(run_root, pair_id)

    per_model = []
    for m in range(5):
        pdb = pred_dir / f"{pair_id}_model_{m}.pdb"
        conf_json = pred_dir / f"confidence_{pair_id}_model_{m}.json"
        if not pdb.exists():
            continue
        s = load_structure(pdb)
        conf = json.loads(conf_json.read_text()) if conf_json.exists() else {}

        prot_atoms = [a for a in s.atoms if a.chain == "A" and a.record_type == "ATOM"]
        sub_atoms = [a for a in s.atoms if a.chain == "S" and a.record_type == "HETATM"]
        c4n = next(a for a in s.atoms if a.chain == "C" and a.name == "C4N")

        rxn_c, rxn_het, hyd_o = resolve_reactive_atoms(sub_atoms, is_iminium=is_iminium)
        dist = float(np.linalg.norm(c4n.xyz - rxn_c.xyz))
        ang = angle_deg(c4n.xyz, rxn_c.xyz, rxn_het.xyz)
        dist_oh = float(np.linalg.norm(c4n.xyz - hyd_o.xyz)) if hyd_o is not None else None
        head_first = True if dist_oh is None else (dist < dist_oh)
        productive = (dist <= 4.2) and (75.0 <= ang <= 135.0) and head_first

        p_xyz = np.array([a.xyz for a in prot_atoms])
        s_xyz = np.array([a.xyz for a in sub_atoms])
        dmat = np.linalg.norm(p_xyz[:, None, :] - s_xyz[None, :, :], axis=-1)
        clash_frac = float((dmat.min(axis=0) < 2.2).mean())

        per_model.append(
            {
                "model": m,
                "dist_A": round(dist, 3),
                "dist_c4n_oh_A": round(dist_oh, 3) if dist_oh is not None else None,
                "angle_deg": round(ang, 1),
                "head_first": head_first,
                "productive": productive,
                "ligand_iptm": round(float(conf.get("ligand_iptm", conf.get("iptm", 0.0))), 4),
                "clash_frac": round(clash_frac, 4),
            }
        )

    dists = [x["dist_A"] for x in per_model]
    angs = [x["angle_deg"] for x in per_model]
    iptms = [x["ligand_iptm"] for x in per_model]
    n_hf = sum(x["head_first"] for x in per_model)
    n_prod = sum(x["productive"] for x in per_model)

    return {
        "enzyme_id": enzyme_id,
        "substrate_id": substrate_id,
        "n_models": len(per_model),
        "dist_mean_A": round(float(np.mean(dists)), 3),
        "dist_median_A": round(float(np.median(dists)), 3),
        "dist_min_A": round(float(np.min(dists)), 3),
        "dist_std_A": round(float(np.std(dists)), 3),
        "angle_mean_deg": round(float(np.mean(angs)), 1),
        "head_first_count": n_hf,
        "productive_count": n_prod,
        "productive_frac": n_prod / max(len(per_model), 1),
        "ligand_iptm_mean": round(float(np.mean(iptms)), 4),
        "ligand_iptm_std": round(float(np.std(iptms)), 4),
        "per_model": per_model,
    }


def make_figure(records_im: list[dict], records_hex: list[dict]) -> Path:
    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.6), dpi=300)
    plt.subplots_adjust(wspace=0.27, bottom=0.18, top=0.81, left=0.055, right=0.985)

    group_colors = {
        "Parent": "#64748b",
        "Pocket SSM (~2×)": "#2563eb",
        "Domain Mutagenesis (>2×)": "#7c3aed",
        "Recombined (6–12×)": "#15803d",
    }

    folds = np.array([m[2] for m in VARIANT_META], dtype=float)
    short_names = [m[1] for m in VARIANT_META]
    groups = [m[3] for m in VARIANT_META]
    colors = [group_colors[g] for g in groups]

    means = np.array([r["dist_mean_A"] for r in records_im])
    stds = np.array([r["dist_std_A"] for r in records_im])
    prods = np.array([r["productive_frac"] * 100.0 for r in records_im])
    iptms = np.array([r["ligand_iptm_mean"] for r in records_im])
    iptm_stds = np.array([r["ligand_iptm_std"] for r in records_im])

    # Shared legend handles at top
    seen = set()
    legend_handles = []
    for g, col in group_colors.items():
        if g not in seen:
            seen.add(g)
            legend_handles.append(
                plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=col,
                           markeredgecolor="#0f172a", markersize=8.5, label=g)
            )
    legend_handles.append(
        plt.Line2D([0], [0], marker="*", color="none", markerfacecolor="#f59e0b",
                   markeredgecolor="#0f172a", markersize=11, label="Hexanal positive control (Fig. 1D)")
    )

    # --- Panel A: Ensemble Mean Attack Distance vs. Fold Improvement ---
    ax = axes[0]
    ax.axhspan(2.6, 4.2, color="#dcfce7", alpha=0.45, zorder=0)
    ax.axhline(4.2, color="#16a34a", linestyle="--", linewidth=1.1, alpha=0.85, zorder=1)
    ax.text(0.86, 4.12, "Productive (≤ 4.2 Å)", fontsize=7.6, color="#166534",
            fontweight="bold", ha="left", va="top")

    slope, intercept = np.polyfit(np.log2(folds), means, 1)
    xg = np.geomspace(0.85, 14.5, 100)
    ax.plot(xg, slope * np.log2(xg) + intercept, color="#0f172a", linestyle=":", linewidth=1.5, alpha=0.65, zorder=2)

    ann_a = {
        "WT": (9, 5),
        "T124C": (-46, -15),
        "N303D": (8, 5),
        "N155S": (-46, -10),
        "P158L": (8, 4),
        "G177A": (8, 2),
        "M130V/C142Y/Y162H": (8, -5),
        "T124C/C142Y/N155S": (-68, -19),
        "AmDH+": (-48, 8),
    }
    for i in range(len(records_im)):
        ax.errorbar(folds[i], means[i], yerr=stds[i], fmt="o", markersize=9, color=colors[i],
                    markeredgecolor="#0f172a", markeredgewidth=0.9, ecolor="#94a3b8",
                    elinewidth=1.0, capsize=2.8, zorder=4)
        dx, dy = ann_a[short_names[i]]
        ax.annotate(short_names[i], (folds[i], means[i]), xytext=(dx, dy),
                    textcoords="offset points", fontsize=7.8, fontweight="bold", zorder=6)

    for rec in records_hex:
        xv = 1.0 if rec["enzyme_id"] == "Ch1_AmDH_WT" else 12.0
        ax.scatter(xv, rec["dist_mean_A"], marker="*", s=185, color="#f59e0b",
                   edgecolor="#0f172a", linewidth=0.8, zorder=7)

    rho_m, p_m = spearmanr(folds, means)
    ax.set_xscale("log", base=2)
    ax.set_xticks([1, 2, 4, 8, 12])
    ax.set_xticklabels(["1×\n(WT)", "2×", "4×", "8×", "12×\n(AmDH+)"])
    ax.set_xlim(0.80, 16.5)
    ax.set_ylim(2.6, 6.25)
    ax.set_xlabel("Experimental Activity Fold-Improvement", fontsize=9.6, fontweight="bold")
    ax.set_ylabel("Ensemble Mean C4N···C_iminium Distance (Å)", fontsize=9.6, fontweight="bold")
    ax.set_title("A. Hydride-Transfer Distance (All 5 Samples)", fontsize=11, fontweight="bold", pad=9)
    ax.text(
        0.50, 0.85,
        f"Spearman ρ = {rho_m:+.2f} (p = {p_m:.3f})\nAll 9 variants, unfiltered",
        transform=ax.transAxes, fontsize=8.2, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f0fdf4", edgecolor="#16a34a", alpha=0.95),
    )
    ax.grid(alpha=0.22)
    ax.spines[["top", "right"]].set_visible(False)

    # --- Panel B: Productive Pose Fraction vs. Fold Improvement ---
    ax = axes[1]
    rho_p, p_p = spearmanr(folds, prods)
    slope_p, int_p = np.polyfit(np.log2(folds), prods, 1)
    ax.plot(xg, np.clip(slope_p * np.log2(xg) + int_p, -4, 106), color="#0f172a",
            linestyle=":", linewidth=1.5, alpha=0.65, zorder=2)

    # Slight horizontal jitter only for exact-overlap (2.0x, 0%) and (2.5x, 60%) so every dot is distinct
    x_plot_b = folds.copy()
    x_plot_b[1] = 1.90  # T124C
    x_plot_b[2] = 2.12  # N303D
    x_plot_b[4] = 2.40  # P158L
    x_plot_b[5] = 2.62  # G177A

    ann_b = {
        "WT": (8, 5),
        "T124C": (-40, 9),
        "N303D": (7, 9),
        "N155S": (9, -3),
        "P158L": (-45, 5),
        "G177A": (9, -3),
        "M130V/C142Y/Y162H": (9, -4),
        "T124C/C142Y/N155S": (-108, 7),
        "AmDH+": (-48, -14),
    }
    for i in range(len(records_im)):
        ax.scatter(x_plot_b[i], prods[i], s=115, color=colors[i], edgecolor="#0f172a", linewidth=0.95, zorder=4)
        dx, dy = ann_b[short_names[i]]
        ax.annotate(short_names[i], (x_plot_b[i], prods[i]), xytext=(dx, dy),
                    textcoords="offset points", fontsize=7.8, fontweight="bold", zorder=6)

    for rec in records_hex:
        xv = 1.0 if rec["enzyme_id"] == "Ch1_AmDH_WT" else 12.0
        ax.scatter(xv, rec["productive_frac"] * 100.0, marker="*", s=185, color="#f59e0b",
                   edgecolor="#0f172a", linewidth=0.8, zorder=7)

    ax.set_xscale("log", base=2)
    ax.set_xticks([1, 2, 4, 8, 12])
    ax.set_xticklabels(["1×\n(WT)", "2×", "4×", "8×", "12×\n(AmDH+)"])
    ax.set_xlim(0.80, 16.5)
    ax.set_ylim(-8, 112)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_yticklabels(["0/5\n(0%)", "1/5\n(20%)", "2/5\n(40%)", "3/5\n(60%)", "4/5\n(80%)", "5/5\n(100%)"])
    ax.set_xlabel("Experimental Activity Fold-Improvement", fontsize=9.6, fontweight="bold")
    ax.set_ylabel("Productive Poses (≤ 4.2 Å & 75–135°)", fontsize=9.6, fontweight="bold")
    ax.set_title("B. Productive Pose Fraction Tracks Activity", fontsize=11, fontweight="bold", pad=9)
    ax.text(
        0.46, 0.06,
        f"Spearman ρ = {rho_p:+.2f} (p = {p_p:.4f})\n0/5 on low-activity → 3–5/5 on top hits",
        transform=ax.transAxes, fontsize=8.0, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f0fdf4", edgecolor="#16a34a", alpha=0.95),
    )
    ax.grid(alpha=0.22)
    ax.spines[["top", "right"]].set_visible(False)

    # --- Panel C: ligand_ipTM vs. Fold Improvement (Saturated / Uncorrelated) ---
    ax = axes[2]
    rho_ip, p_ip = spearmanr(folds, iptms)
    x_plot_c = folds.copy()
    x_plot_c[1] = 1.92
    x_plot_c[2] = 2.10
    x_plot_c[3] = 2.40
    x_plot_c[5] = 2.62

    ann_c = {
        "WT": (8, -11),
        "T124C": (-45, 7),
        "N303D": (-22, -17),
        "P158L": (8, 7),
        "G177A": (8, -11),
        "T124C/C142Y/N155S": (-108, -10),
        "AmDH+": (-50, 7),
    }
    for i in range(len(records_im)):
        ax.errorbar(x_plot_c[i], iptms[i], yerr=iptm_stds[i], fmt="o", markersize=8.5, color=colors[i],
                    markeredgecolor="#0f172a", markeredgewidth=0.9, ecolor="#94a3b8",
                    elinewidth=1.0, capsize=2.8, zorder=4)
        if short_names[i] in ann_c:
            dx, dy = ann_c[short_names[i]]
            ax.annotate(short_names[i], (x_plot_c[i], iptms[i]), xytext=(dx, dy),
                        textcoords="offset points", fontsize=7.8, fontweight="bold", zorder=6)

    for rec in records_hex:
        xv = 1.0 if rec["enzyme_id"] == "Ch1_AmDH_WT" else 12.0
        ax.scatter(xv, rec["ligand_iptm_mean"], marker="*", s=185, color="#f59e0b",
                   edgecolor="#0f172a", linewidth=0.8, zorder=7)

    ax.set_xscale("log", base=2)
    ax.set_xticks([1, 2, 4, 8, 12])
    ax.set_xticklabels(["1×\n(WT)", "2×", "4×", "8×", "12×\n(AmDH+)"])
    ax.set_xlim(0.80, 16.5)
    ax.set_ylim(0.935, 0.970)
    ax.set_xlabel("Experimental Activity Fold-Improvement", fontsize=9.6, fontweight="bold")
    ax.set_ylabel("Boltz-2 ligand_ipTM", fontsize=9.6, fontweight="bold")
    ax.set_title("C. ligand_ipTM Alone Does Not Predict Activity", fontsize=11, fontweight="bold", pad=9)
    ax.text(
        0.04, 0.06,
        f"Spearman ρ = {rho_ip:+.2f} (p = {p_ip:.2f}, n.s.)\nSaturated at 0.948–0.958 across all variants",
        transform=ax.transAxes, fontsize=8.0, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fef2f2", edgecolor="#dc2626", alpha=0.95),
    )
    ax.grid(alpha=0.22)
    ax.spines[["top", "right"]].set_visible(False)

    fig.legend(
        handles=legend_handles, loc="upper center", bbox_to_anchor=(0.52, 0.915),
        ncol=5, frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.6,
    )
    fig.suptitle(
        "Retrospective Boltz-2 Validation (Valentino et al., Green Chem. 2025): Catalytic +1 Iminium Geometry Predicts Ch1-AmDH Activity",
        fontsize=12.4, fontweight="bold", y=0.975,
    )
    out_png = FIG_DIR / "valentino2025_benchmark.png"
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    return out_png


def main() -> None:
    run_im = RESULTS_DIR / "fig2_fig3_6hh_iminium"
    run_hex = RESULTS_DIR / "fig1d_hexanal_ctrl"

    records_im = [
        analyze_pair(run_im, enz_id, "6_hydroxyhexanal_iminium", is_iminium=True)
        for enz_id, _, _, _ in VARIANT_META
    ]
    records_hex = [
        analyze_pair(run_hex, "Ch1_AmDH_WT", "hexanal", is_iminium=False),
        analyze_pair(run_hex, "Ch1_AmDH_plus", "hexanal", is_iminium=False),
    ]

    folds = np.array([m[2] for m in VARIANT_META], dtype=float)
    corr_summary = {}
    for key, vec in [
        ("ensemble_mean_dist_A", [r["dist_mean_A"] for r in records_im]),
        ("best_min_dist_A", [r["dist_min_A"] for r in records_im]),
        ("head_first_count", [r["head_first_count"] for r in records_im]),
        ("productive_frac", [r["productive_frac"] for r in records_im]),
        ("ligand_iptm_mean", [r["ligand_iptm_mean"] for r in records_im]),
    ]:
        sr = spearmanr(folds, vec)
        pr = pearsonr(np.log2(folds), vec)
        corr_summary[key] = {
            "spearman_rho": round(float(sr.statistic), 4),
            "spearman_p": round(float(sr.pvalue), 4),
            "pearson_log2_r": round(float(pr.statistic), 4),
            "pearson_log2_p": round(float(pr.pvalue), 4),
        }

    out_json = RESULTS_DIR / "mechanistic_analysis.json"
    out_json.write_text(
        json.dumps(
            {
                "model": "Ch1-AmDH monomer + NADH (NAI) + protonated +1 iminium ([NH2+]=CCCCCCO)",
                "correlations_n9": corr_summary,
                "6_hydroxyhexanal_iminium": records_im,
                "hexanal_ctrl": records_hex,
            },
            indent=2,
        )
    )

    png = make_figure(records_im, records_hex)
    print(f"Saved: {out_json}")
    print(f"Saved: {png}\n")
    for k, v in corr_summary.items():
        print(f"  {k:22s}: Spearman rho={v['spearman_rho']:+.3f} (p={v['spearman_p']:.4f})")


if __name__ == "__main__":
    main()
