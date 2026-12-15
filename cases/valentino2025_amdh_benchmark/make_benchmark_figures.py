#!/usr/bin/env python3
"""Regenerate all Valentino et al. (Green Chem. 2025) benchmark figures strictly from
tracked CSVs in cases/valentino2025_amdh_benchmark/data/ at 300 DPI and 18 pt typography.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

CASE = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign/cases/valentino2025_amdh_benchmark")
DATA = CASE / "data"
FIGS = CASE / "figures"
FIG6A = CASE / "fig6a_linear_scope/figures"
FIG6BC = CASE / "fig6bc_cyclic_amines/figures"

DPI = 300

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 18,
    "axes.titlesize": 20,
    "axes.labelsize": 18,
    "xtick.labelsize": 16,
    "ytick.labelsize": 16,
    "legend.fontsize": 16,
    "figure.titlesize": 22,
})


def load_csv(path: Path) -> list[dict]:
    with path.open() as f:
        return list(csv.DictReader(f))


def short_variant(name: str) -> str:
    return (
        name.replace("Ch1_AmDH_plus", "AmDH+ (8 mut)")
        .replace("Ch1_AmDH_WT", "WT")
        .replace("Ch1_AmDH_", "")
        .replace("_", "/")
    )


def make_fig1_variants() -> None:
    """Fig. 2B/3A: 9 Ch1-AmDH variants on C6 +1 iminium — Continuous p_NAC vs. ligand_ipTM (300 DPI / 18 pt)."""
    rows = load_csv(DATA / "fig2_fig3_variants_summary.csv")
    vrows = [r for r in rows if r["exp_fold_improvement"] != "positive_ctrl"]
    ctrl = [r for r in rows if r["exp_fold_improvement"] == "positive_ctrl"]

    x_exp = np.array([float(r["exp_fold_improvement"]) for r in vrows])
    y_nac = np.array([float(r["continuous_nac_mean"]) for r in vrows])
    e_nac = np.array([float(r["continuous_nac_std"]) for r in vrows])
    y_iptm = np.array([float(r["ligand_iptm_mean"]) for r in vrows])
    e_iptm = np.array([float(r["ligand_iptm_std"]) for r in vrows])
    labels = [short_variant(r["enzyme_id"]) for r in vrows]

    rho_nac, p_nac = spearmanr(x_exp, y_nac)
    rho_iptm, p_iptm = spearmanr(x_exp, y_iptm)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(23, 9.8), dpi=DPI, facecolor="white")
    fig.suptitle(
        "Valentino et al. (Green Chem. 2025) Fig. 2B/3A: Catalytic Geometry $S_{\\mathrm{NAC}}(d, \\theta)$ vs. Boltz-2 Confidence (ipTM)",
        fontsize=22, fontweight="bold", color="#0f172a", y=0.97,
    )

    # Panel A: Continuous p_NAC vs Exp Fold Improvement
    colors = ["#64748b" if v == 1.0 else ("#059669" if v >= 6.0 else "#1d4ed8") for v in x_exp]
    ax1.errorbar(
        x_exp, y_nac, yerr=e_nac, fmt="none", ecolor="#94a3b8", elinewidth=1.8, capsize=5, zorder=2
    )
    ax1.scatter(x_exp, y_nac, s=260, c=colors, edgecolor="white", linewidth=1.8, zorder=4)

    # Manual collision-free offsets for all 9 variants
    offsets_a = {
        "WT": (0.45, -0.055),
        "T124C": (0.45, 0.045),
        "N303D": (0.45, -0.065),
        "N155S": (0.45, 0.03),
        "P158L": (0.45, -0.065),
        "G177A": (0.45, 0.055),
        "M130V/C142Y/Y162H": (1.25, 0.015),
        "T124C/C142Y/N155S": (0.35, -0.065),
        "AmDH+ (8 mut)": (-0.45, -0.08),
    }
    for x, y, lbl in zip(x_exp, y_nac, labels):
        dx, dy = offsets_a.get(lbl, (0.4, 0.04))
        ha = "left" if dx >= 0 else "right"
        ax1.annotate(
            lbl, (x, y), xytext=(x + dx, y + dy),
            fontsize=15, fontweight="bold", color="#0f172a", ha=ha, va="center",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=1.2), zorder=5,
        )

    ax1.text(
        0.03, 0.95,
        f"Spearman ρ = +{rho_nac:.2f}\np = {p_nac:.4f} (n = 9)",
        transform=ax1.transAxes, ha="left", va="top",
        fontsize=17, fontweight="bold", color="#065f46",
        bbox=dict(boxstyle="round,pad=0.4", fc="#ecfdf5", ec="#10b981", lw=1.5),
    )
    ax1.set_xlim(0.2, 13.0)
    ax1.set_ylim(-0.06, 1.06)
    ax1.set_xlabel("Experimental Fold-Improvement over WT (Literature)", fontsize=18, fontweight="bold")
    ax1.set_ylabel("Boltz-2 Continuous $S_{\\mathrm{NAC}}(d, \\theta)$ (Mean ± SD, 5 Models)", fontsize=18, fontweight="bold")
    ax1.set_title("A. Continuous Near-Attack Conformation ($S_{\\mathrm{NAC}}(d, \\theta)$)", fontsize=20, fontweight="bold", loc="left", pad=12)
    ax1.grid(True, linestyle="--", alpha=0.32)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    leg_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#64748b", markeredgecolor="white", markersize=12, label="WT (1×)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#1d4ed8", markeredgecolor="white", markersize=12, label="Intermediate (2–3×)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#059669", markeredgecolor="white", markersize=12, label="High-Activity (7–12×)"),
    ]
    ax1.legend(handles=leg_handles, loc="upper right", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=14.5)

    # Panel B: ligand_ipTM vs Exp Fold Improvement
    ax2.errorbar(
        x_exp, y_iptm, yerr=e_iptm, fmt="none", ecolor="#94a3b8", elinewidth=1.8, capsize=5, zorder=2
    )
    ax2.scatter(x_exp, y_iptm, s=260, c=colors, edgecolor="white", linewidth=1.8, zorder=4)

    offsets_b = {
        "WT": (-0.25, -0.0068),
        "T124C": (-0.30, 0.0060),
        "N303D": (0.35, -0.0075),
        "N155S": (0.55, -0.0038),
        "P158L": (0.55, 0.0062),
        "G177A": (0.55, -0.0078),
        "M130V/C142Y/Y162H": (0.65, 0.0035),
        "T124C/C142Y/N155S": (0.35, -0.0045),
        "AmDH+ (8 mut)": (-0.45, 0.0040),
    }
    for x, y, lbl in zip(x_exp, y_iptm, labels):
        dx, dy = offsets_b.get(lbl, (0.4, 0.003))
        ha = "left" if dx >= 0 else "right"
        ax2.annotate(
            lbl, (x, y), xytext=(x + dx, y + dy),
            fontsize=15, fontweight="semibold", color="#334155", ha=ha, va="center",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=1.1), zorder=5,
        )

    ax2.text(
        0.03, 0.95,
        f"Spearman ρ = {rho_iptm:+.2f}\np = {p_iptm:.2f} (n = 9 · No Signal)",
        transform=ax2.transAxes, ha="left", va="top",
        fontsize=17, fontweight="bold", color="#991b1b",
        bbox=dict(boxstyle="round,pad=0.4", fc="#fef2f2", ec="#ef4444", lw=1.5),
    )
    ax2.set_xlim(0.2, 13.0)
    ax2.set_ylim(0.935, 0.972)
    ax2.set_xlabel("Experimental Fold-Improvement over WT (Literature)", fontsize=18, fontweight="bold")
    ax2.set_ylabel("Boltz-2 Ligand ipTM (Mean ± SD, 5 Models)", fontsize=18, fontweight="bold")
    ax2.set_title("B. Generic Binding Confidence (Ligand ipTM — Flat)", fontsize=20, fontweight="bold", loc="left", pad=12)
    ax2.grid(True, linestyle="--", alpha=0.32)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.tight_layout(rect=[0, 0.01, 1, 0.92], w_pad=3.2)
    out = FIGS / "valentino2025_benchmark.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print(f"Saved 300-DPI Fig 1: {out} (rho_nac={rho_nac:.3f}, p={p_nac:.4f}; rho_iptm={rho_iptm:.3f})")


def make_fig2_linear_scope() -> None:
    """Fig. 6A: C4–C7 Linear Diol Scope — Enzymatic NAC × Hemiacetal Ring–Chain Equilibrium (300 DPI / 18 pt)."""
    rows = load_csv(DATA / "fig6a_linear_scope_summary.csv")
    chains = ["C4", "C5", "C6", "C7"]
    wt = {r["chain"]: r for r in rows if r["enzyme_id"] == "Ch1_AmDH_WT"}
    pl = {r["chain"]: r for r in rows if r["enzyme_id"] == "Ch1_AmDH_plus"}

    x = np.arange(len(chains))
    w = 0.26

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(23, 9.5), dpi=DPI, facecolor="white")
    fig.suptitle(
        "Valentino et al. Fig. 6A: Stacking Two-Step NAC Geometry with Aqueous Ring–Chain Equilibrium Reproduces C6 Optimum",
        fontsize=21, fontweight="bold", color="#0f172a", y=0.97,
    )

    # Panel A: Component metrics across C4-C7
    ht = [float(pl[c]["htadh_continuous_nac"]) for c in chains]
    am = [float(pl[c]["amdh_continuous_nac"]) for c in chains]
    fo = [float(pl[c]["hurd_saunders_f_open"]) for c in chains]

    ax1.bar(x - w, ht, width=w, color="#d97706", edgecolor="#0f172a", linewidth=0.9, label="Step 1 · HtADH $S_{\\mathrm{NAC}}(d, \\theta)$")
    ax1.bar(x,     am, width=w, color="#1d4ed8", edgecolor="#0f172a", linewidth=0.9, label="Step 2 · Ch1-AmDH+ $S_{\\mathrm{NAC}}(d, \\theta)$")
    ax1.bar(x + w, fo, width=w, color="#059669", edgecolor="#0f172a", linewidth=0.9, label="Open-Chain Aldehyde $f_{\\mathrm{open}}$ (Hurd & Saunders)")

    for xi, v1, v2, v3 in zip(x, ht, am, fo):
        ax1.text(xi - w, v1 + 0.02, f"{v1:.2f}", ha="center", va="bottom", fontsize=14, fontweight="bold", color="#92400e")
        ax1.text(xi,     v2 + 0.02, f"{v2:.2f}", ha="center", va="bottom", fontsize=14, fontweight="bold", color="#1e3a8a")
        ax1.text(xi + w, v3 + 0.02, f"{v3:.2f}", ha="center", va="bottom", fontsize=14, fontweight="bold", color="#065f46")

    ax1.set_xticks(x)
    ax1.set_xticklabels(["C4\n(1,4-diol)", "C5\n(1,5-diol)", "C6\n(1,6-diol)", "C7\n(1,7-diol)"], fontsize=16, fontweight="bold")
    ax1.set_ylim(0, 1.08)
    ax1.set_ylabel("Component Score / Open-Chain Fraction", fontsize=18, fontweight="bold")
    ax1.set_title("A. Physical Components: Enzymatic NAC vs. Lactol Trap ($f_{\\mathrm{open}}$)", fontsize=19.5, fontweight="bold", loc="left", pad=12)
    ax1.legend(loc="upper left", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=15)
    ax1.grid(axis="y", linestyle="--", alpha=0.32)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Effective Cascade Score (WT vs AmDH+)
    eff_wt = [float(wt[c]["effective_cascade_score"]) for c in chains]
    eff_pl = [float(pl[c]["effective_cascade_score"]) for c in chains]
    w2 = 0.34
    ax2.bar(x - w2/2, eff_wt, width=w2, color="#94a3b8", edgecolor="#0f172a", linewidth=0.9, label="HtADH × Ch1-AmDH WT")
    ax2.bar(x + w2/2, eff_pl, width=w2, color="#059669", edgecolor="#0f172a", linewidth=0.9, label="HtADH × Ch1-AmDH+ (8 mut)")

    for xi, vw, vp in zip(x, eff_wt, eff_pl):
        ax2.text(xi - w2/2, vw + 0.003, f"{vw:.3f}", ha="center", va="bottom", fontsize=14.5, fontweight="semibold", color="#475569")
        ax2.text(xi + w2/2, vp + 0.003, f"{vp:.3f}", ha="center", va="bottom", fontsize=15, fontweight="bold", color="#065f46")

    ax2.annotate(
        "Experimental C6 Optimum\n(5.9× AmDH+ over WT)",
        xy=(2 + w2/2, eff_pl[2] + 0.008), xytext=(0.12, 0.116),
        fontsize=15.5, fontweight="bold", color="#065f46",
        bbox=dict(boxstyle="round,pad=0.35", fc="#ecfdf5", ec="#10b981", lw=1.4),
        arrowprops=dict(arrowstyle="->", color="#059669", lw=2.0),
    )

    ax2.set_xticks(x)
    ax2.set_xticklabels(["C4\n(5-ring lactol)", "C5\n(6-ring lactol)", "C6\n(open-chain)", "C7\n(open-chain)"], fontsize=16, fontweight="bold")
    ax2.set_ylim(0, 0.145)
    ax2.set_ylabel("Effective Score ($p_{\\mathrm{HtADH}} \\times p_{\\mathrm{AmDH}} \\times f_{\\mathrm{open}}$)", fontsize=18, fontweight="bold")
    ax2.set_title("B. Combined Cascade Score: WT vs. Ch1-AmDH+", fontsize=19.5, fontweight="bold", loc="left", pad=12)
    ax2.legend(loc="upper right", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=15)
    ax2.grid(axis="y", linestyle="--", alpha=0.32)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.tight_layout(rect=[0, 0.01, 1, 0.92], w_pad=3.2)
    FIG6A.mkdir(parents=True, exist_ok=True)
    out = FIG6A / "valentino2025_fig6a_cascade_model.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print(f"Saved 300-DPI Fig 2 (Fig 6A): {out}")


def make_fig3_cyclic_amines() -> None:
    """Fig. 6B/C: C4–C7 Cyclic Amines — WT vs. AmDH+ NAC & Hydride Distance / ipTM (300 DPI / 18 pt)."""
    rows = load_csv(DATA / "fig6bc_cyclic_amines_summary.csv")
    rings = ["C4", "C5", "C6", "C7"]
    ring_lbls = ["C4\nPyrrolinium", "C5\nPiperideinium", "C6\nAzepinium", "C7\nAzocinium"]
    wt = {r["ring_code"]: r for r in rows if r["enzyme_short"] == "WT"}
    pl = {r["ring_code"]: r for r in rows if r["enzyme_short"] == "AmDH+"}

    x = np.arange(len(rings))
    w = 0.34

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(23, 9.5), dpi=DPI, facecolor="white")
    fig.suptitle(
        "Valentino et al. Fig. 6B/C: Cyclic Iminium Scope (C4–C7) — Ch1-AmDH WT vs. AmDH+",
        fontsize=22, fontweight="bold", color="#0f172a", y=0.97,
    )

    # Panel A: Continuous p_NAC
    nac_wt = [float(wt[c]["continuous_nac_mean"]) for c in rings]
    nac_pl = [float(pl[c]["continuous_nac_mean"]) for c in rings]
    ax1.bar(x - w/2, nac_wt, width=w, color="#94a3b8", edgecolor="#0f172a", linewidth=0.9, label="Ch1-AmDH WT")
    ax1.bar(x + w/2, nac_pl, width=w, color="#7c3aed", edgecolor="#0f172a", linewidth=0.9, label="Ch1-AmDH+ (8 mut)")

    for xi, vw, vp in zip(x, nac_wt, nac_pl):
        ax1.text(xi - w/2, vw + 0.018, f"{vw:.2f}", ha="center", va="bottom", fontsize=15, color="#475569", fontweight="semibold")
        ax1.text(xi + w/2, vp + 0.018, f"{vp:.2f}", ha="center", va="bottom", fontsize=15, color="#5b21b6", fontweight="bold")

    ax1.annotate("2.9× gain\n(AmDH+ > WT)", xy=(0 + w/2, nac_pl[0] + 0.06), xytext=(0.35, 0.72),
                 fontsize=15, fontweight="bold", color="#5b21b6",
                 arrowprops=dict(arrowstyle="->", color="#7c3aed", lw=1.8))
    ax1.annotate("1.7× gain", xy=(1 + w/2, nac_pl[1] + 0.06), xytext=(1.25, 0.62),
                 fontsize=15, fontweight="bold", color="#5b21b6",
                 arrowprops=dict(arrowstyle="->", color="#7c3aed", lw=1.8))

    ax1.set_xticks(x)
    ax1.set_xticklabels(ring_lbls, fontsize=16, fontweight="bold")
    ax1.set_ylim(0, 0.85)
    ax1.set_ylabel("Boltz-2 Continuous $S_{\\mathrm{NAC}}(d, \\theta)$ (Mean, 5 Models)", fontsize=18, fontweight="bold")
    ax1.set_title("A. Hydride-Transfer Geometry ($S_{\\mathrm{NAC}}(d, \\theta)$)", fontsize=20, fontweight="bold", loc="left", pad=12)
    ax1.legend(loc="upper right", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=15.5)
    ax1.grid(axis="y", linestyle="--", alpha=0.32)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Hydride Distance C4N...C_im (with ipTM callout on C6)
    d_wt = [float(wt[c]["dist_mean_A"]) for c in rings]
    d_pl = [float(pl[c]["dist_mean_A"]) for c in rings]
    iptm_pl = [float(pl[c]["ligand_iptm_mean"]) for c in rings]

    ax2.bar(x - w/2, d_wt, width=w, color="#94a3b8", edgecolor="#0f172a", linewidth=0.9, label="Ch1-AmDH WT (Å)")
    ax2.bar(x + w/2, d_pl, width=w, color="#1d4ed8", edgecolor="#0f172a", linewidth=0.9, label="Ch1-AmDH+ (Å)")
    ax2.axhline(4.0, color="#dc2626", linestyle="--", linewidth=1.8, label="NAC Distance Cutoff (4.0 Å)")

    for xi, vw, vp, ip in zip(x, d_wt, d_pl, iptm_pl):
        ax2.text(xi - w/2, vw + 0.18, f"{vw:.2f} Å", ha="center", va="bottom", fontsize=14.5, color="#475569", fontweight="semibold")
        ax2.text(xi + w/2, vp + 0.18, f"{vp:.2f} Å", ha="center", va="bottom", fontsize=14.5, color="#1e3a8a", fontweight="bold")
        ax2.text(xi + w/2, vp * 0.5, f"ipTM\n{ip:.3f}", ha="center", va="center", fontsize=13.5, color="white", fontweight="bold")

    ax2.annotate(
        "C6 Azepinium: Tightest Binder\n(ipTM = 0.961 · 3.47 Å)",
        xy=(2 + w/2, d_pl[2] + 0.65), xytext=(1.15, 6.2),
        fontsize=15, fontweight="bold", color="#1e3a8a",
        bbox=dict(boxstyle="round,pad=0.35", fc="#eff6ff", ec="#3b82f6", lw=1.4),
        arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.8),
    )

    ax2.set_xticks(x)
    ax2.set_xticklabels(ring_lbls, fontsize=16, fontweight="bold")
    ax2.set_ylim(0, 8.9)
    ax2.set_ylabel("Mean Hydride Distance $d(\\mathrm{C4N} \\cdots \\mathrm{C}_{\\mathrm{im}})$ (Å)", fontsize=18, fontweight="bold")
    ax2.set_title("B. Hydride Distance & Binding Confidence (C4–C7)", fontsize=20, fontweight="bold", loc="left", pad=12)
    ax2.legend(loc="upper right", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=15)
    ax2.grid(axis="y", linestyle="--", alpha=0.32)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.tight_layout(rect=[0, 0.01, 1, 0.92], w_pad=3.2)
    FIG6BC.mkdir(parents=True, exist_ok=True)
    out = FIG6BC / "valentino2025_fig6bc_cyclic_amines.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print(f"Saved 300-DPI Fig 3 (Fig 6B/C): {out}")


if __name__ == "__main__":
    make_fig1_variants()
    make_fig2_linear_scope()
    make_fig3_cyclic_amines()
