"""Publication-grade (300 DPI, 18 pt, minimal text) pharmacophore visualization.

Replaces cluttered 3D sphere-and-stick overlays with a clean two-panel
Pharmacophore Barcode + Ensemble Complementarity Heatmap paired directly with
the continuous 2D Gaussian preorganization score S_NAC(d, theta).
"""
from __future__ import annotations

from pathlib import Path
from typing import Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec
import numpy as np

from .pharmacophore import EnsemblePharmacophoreReport


# Colorblind-safe palette (Okabe-Ito inspired)
COLORS = {
    "PosIonizable": "#0072B2",   # Blue (+)
    "NegIonizable": "#D55E00",   # Vermilion (-)
    "Acceptor":     "#E69F00",   # Amber (HBA)
    "Donor":        "#009E73",   # Teal (HBD)
    "Hydrophobe":   "#94A3B8",   # Slate grey (HYD)
    "Aromatic":     "#CC79A7",   # Magenta
    "Trap":         "#DC2626",   # Red
    "Satisfied":    "#0F766E",   # Deep teal
    "Ink":          "#1E293B",   # Dark slate
    "Muted":        "#64748B",
}


def _group_satisfaction_row(rep: EnsemblePharmacophoreReport) -> dict[str, float]:
    """Summarize mean satisfaction rate by functional group across an ensemble."""
    buckets: dict[str, list[float]] = {
        "Reactive Head": [],
        "Amide C=O (HBA)": [],
        "Amide N-H (HBD)": [],
        "Aliphatic (HYD)": [],
        "Distal -COO-": [],
    }
    for fo in rep.feature_occupancy:
        gl = fo["group_label"]
        fam = fo["family"]
        rate = fo["satisfaction_rate"]
        if gl in ("terminal_amine", "terminal_aldehyde"):
            buckets["Reactive Head"].append(rate)
        elif gl == "internal_amide_co" and fam == "Acceptor":
            buckets["Amide C=O (HBA)"].append(rate)
        elif gl == "internal_amide_nh" and fam == "Donor":
            buckets["Amide N-H (HBD)"].append(rate)
        elif gl == "aliphatic_spacer":
            buckets["Aliphatic (HYD)"].append(rate)
        elif gl == "distal_carboxylate":
            buckets["Distal -COO-"].append(rate)
    return {k: (float(np.mean(v)) if v else 0.0) for k, v in buckets.items()}


def plot_pharmacophore_codesign_map(
    reports: Sequence[EnsemblePharmacophoreReport],
    short_labels: Sequence[str],
    out_path: str | Path,
    *,
    dpi: int = 300,
) -> Path:
    """Render a 300-DPI, 18 pt, minimal-text 2-panel pharmacophore co-design figure.

    Panel A: Linear pharmacophore barcode of a nylon tetramer (PA6_HHHH) showing
             typed chemical features (Pos, HBA, HBD, HYD, Neg) and directional
             positive-design vs. negative-design pocket actions.
    Panel B: Ensemble feature-satisfaction heatmap + 2D Gaussian S_NAC(d, theta)
             bar strip across real enzyme-substrate ensembles.
    """
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 18,
        "axes.titlesize": 20,
        "axes.labelsize": 18,
        "xtick.labelsize": 18,
        "ytick.labelsize": 18,
    })

    fig = plt.figure(figsize=(24, 10.8), facecolor="white")
    gs = GridSpec(
        2, 2,
        width_ratios=[1.28, 1.0],
        height_ratios=[0.30, 1.0],
        wspace=0.22,
        hspace=0.14,
        left=0.025, right=0.97, top=0.845, bottom=0.10,
    )

    fig.suptitle(
        "Pharmacophore-Guided Enzyme–Substrate Co-Design",
        fontsize=25, fontweight="bold", color=COLORS["Ink"], y=0.95,
    )

    # =========================================================================
    # PANEL A: Clean Linear Pharmacophore Barcode (spans both rows on left)
    # =========================================================================
    ax_a = fig.add_subplot(gs[:, 0])
    ax_a.set_xlim(-0.8, 13.8)
    ax_a.set_ylim(-3.8, 3.9)
    ax_a.set_aspect("equal", adjustable="box")
    ax_a.axis("off")
    ax_a.set_title("A.  Ligand Pharmacophore Barcode (PA6 HHHH)", loc="left", fontweight="bold", pad=16, color=COLORS["Ink"])

    # Backbone zig-zag coordinates for simplified 12-node representation:
    xs = np.array([0.5, 1.7, 2.9, 3.8, 5.0, 6.2, 7.1, 8.3, 9.5, 10.4, 11.6, 12.8])
    ys = np.array([0.0, 0.25, -0.15, 0.25, 0.0, -0.15, 0.25, 0.0, -0.15, 0.25, 0.0, 0.10])

    # Draw covalent backbone segments BEHIND capsules so HYD text is unobstructed
    ax_a.plot(xs, ys, color=COLORS["Ink"], linewidth=3.5, zorder=1)

    # Draw hydrophobic spacer capsules
    for idx in (1, 4, 7, 10):
        cap = patches.FancyBboxPatch(
            (xs[idx] - 0.54, ys[idx] - 0.36), 1.08, 0.72,
            boxstyle="round,pad=0.05,rounding_size=0.30",
            facecolor="#E2E8F0", edgecolor="#94A3B8", linewidth=2.0, zorder=2,
        )
        ax_a.add_patch(cap)
        ax_a.text(xs[idx], ys[idx], "HYD", ha="center", va="center", fontsize=15, fontweight="bold", color="#475569", zorder=4)

    # Draw typed pharmacophore halos (true circles thanks to equal aspect!)
    def draw_halo(x, y, color, label, radius=0.42, text_color="white"):
        outer = patches.Circle((x, y), radius + 0.14, facecolor=color, alpha=0.22, edgecolor="none", zorder=2)
        inner = patches.Circle((x, y), radius, facecolor=color, edgecolor="white", linewidth=2.5, zorder=3)
        ax_a.add_patch(outer)
        ax_a.add_patch(inner)
        ax_a.text(x, y, label, ha="center", va="center", fontsize=18, fontweight="bold", color=text_color, zorder=5)

    # Reactive head (+ NH3+)
    draw_halo(xs[0], ys[0], COLORS["PosIonizable"], "+", radius=0.45)
    ax_a.text(xs[0], -0.92, "NH₃⁺", ha="center", va="top", fontsize=18, fontweight="bold", color=COLORS["PosIonizable"])

    # 3 Internal amides: C=O (Acceptor, downward) & N-H (Donor, upward)
    for k, (ci, ni) in enumerate([(2, 3), (5, 6), (8, 9)], 1):
        draw_halo(xs[ci], ys[ci] - 0.42, COLORS["Acceptor"], "A", radius=0.36)
        ax_a.plot([xs[ci], xs[ci]], [ys[ci], ys[ci] - 0.42], color=COLORS["Ink"], linewidth=2.5, zorder=1)
        ax_a.annotate(
            "", xy=(xs[ci], ys[ci] - 1.38), xytext=(xs[ci], ys[ci] - 0.80),
            arrowprops=dict(arrowstyle="-|>", color=COLORS["Acceptor"], lw=2.5, mutation_scale=16),
            zorder=4,
        )
        draw_halo(xs[ni], ys[ni] + 0.42, COLORS["Donor"], "D", radius=0.36)
        ax_a.plot([xs[ni], xs[ni]], [ys[ni], ys[ni] + 0.42], color=COLORS["Ink"], linewidth=2.5, zorder=1)
        ax_a.annotate(
            "", xy=(xs[ni], ys[ni] + 1.38), xytext=(xs[ni], ys[ni] + 0.80),
            arrowprops=dict(arrowstyle="-|>", color=COLORS["Donor"], lw=2.5, mutation_scale=16),
            zorder=4,
        )
        ax_a.text((xs[ci] + xs[ni]) / 2, -1.78, f"Amide {k}", ha="center", va="top", fontsize=17, color=COLORS["Muted"])

    # Distal carboxylate (- COO-)
    draw_halo(xs[11], ys[11], COLORS["NegIonizable"], "−", radius=0.45)
    ax_a.text(xs[11], -0.92, "COO⁻", ha="center", va="top", fontsize=18, fontweight="bold", color=COLORS["NegIonizable"])

    # --- Top callouts ---
    box_cat = patches.FancyBboxPatch(
        (-0.55, 2.05), 2.85, 1.25,
        boxstyle="round,pad=0.12,rounding_size=0.22",
        facecolor="#EFF6FF", edgecolor=COLORS["PosIonizable"], linewidth=2.5,
    )
    ax_a.add_patch(box_cat)
    ax_a.text(0.88, 2.68, "Catalytic NAC\nS(d, θ) → 1", ha="center", va="center", fontsize=18, fontweight="bold", color=COLORS["PosIonizable"])
    ax_a.annotate(
        "", xy=(xs[0], 0.62), xytext=(xs[0], 2.00),
        arrowprops=dict(arrowstyle="<->", color=COLORS["PosIonizable"], lw=2.8, mutation_scale=18),
    )

    box_pos = patches.FancyBboxPatch(
        (3.05, 2.05), 5.35, 1.25,
        boxstyle="round,pad=0.12,rounding_size=0.22",
        facecolor="#FFFBEB", edgecolor=COLORS["Acceptor"], linewidth=2.5, linestyle="--",
    )
    ax_a.add_patch(box_pos)
    ax_a.text(5.72, 2.68, "Missing Polarity (Positive)\nRePuO: L206Q / L206N", ha="center", va="center", fontsize=18, fontweight="bold", color="#B45309")
    ax_a.annotate(
        "", xy=(xs[2] + 0.25, 0.10), xytext=(4.55, 2.00),
        arrowprops=dict(arrowstyle="-|>", color=COLORS["Acceptor"], lw=2.5, ls="--", mutation_scale=18),
    )

    box_sol = patches.FancyBboxPatch(
        (9.35, 2.05), 4.05, 1.25,
        boxstyle="round,pad=0.12,rounding_size=0.22",
        facecolor="#F0FDFA", edgecolor=COLORS["Satisfied"], linewidth=2.5,
    )
    ax_a.add_patch(box_sol)
    ax_a.text(11.38, 2.68, "Open Exit Tunnel\nSoft Rim Clamp", ha="center", va="center", fontsize=18, fontweight="bold", color=COLORS["Satisfied"])

    # --- Bottom callout: Negative Design Trap ---
    box_trap = patches.FancyBboxPatch(
        (8.15, -3.55), 5.35, 1.25,
        boxstyle="round,pad=0.12,rounding_size=0.22",
        facecolor="#FEF2F2", edgecolor=COLORS["Trap"], linewidth=2.5,
    )
    ax_a.add_patch(box_trap)
    ax_a.text(10.82, -2.92, "Competing Trap (Negative)\nω-TA: R417Q / W63F", ha="center", va="center", fontsize=18, fontweight="bold", color=COLORS["Trap"])
    ax_a.annotate(
        "", xy=(xs[11], -1.45), xytext=(11.8, -2.25),
        arrowprops=dict(arrowstyle="-|>", color=COLORS["Trap"], lw=2.8, mutation_scale=18),
    )

    # Compact visual legend bottom-left (true circles)
    leg_items = [
        (COLORS["PosIonizable"], "+  Pos"),
        (COLORS["Acceptor"], "A  HBA"),
        (COLORS["Donor"], "D  HBD"),
        (COLORS["Hydrophobe"], "HYD"),
        (COLORS["NegIonizable"], "−  Neg"),
    ]
    lx = -0.35
    for col, txt in leg_items:
        ax_a.add_patch(patches.Circle((lx, -3.10), 0.22, facecolor=col, edgecolor="none"))
        ax_a.text(lx + 0.34, -3.10, txt, ha="left", va="center", fontsize=17, color=COLORS["Ink"])
        lx += 1.70

    # =========================================================================
    # PANEL B TOP: Continuous 2D Gaussian Preorganization S_NAC(d, theta)
    # =========================================================================
    ax_b_top = fig.add_subplot(gs[0, 1])
    n_var = len(reports)
    nac_vals = [float(r.mean_nac_cf or 0.0) for r in reports]
    x_pos = np.arange(n_var)
    bar_colors = [COLORS["Satisfied"] if v >= 0.30 else ("#F59E0B" if v > 0 else "#CBD5E1") for v in nac_vals]
    bars = ax_b_top.bar(x_pos, nac_vals, width=0.55, color=bar_colors, edgecolor=COLORS["Ink"], linewidth=1.8)
    ax_b_top.set_ylim(0, 1.08)
    ax_b_top.set_xlim(-0.5, n_var - 0.5)
    ax_b_top.set_xticks([])
    ax_b_top.set_yticks([0.0, 0.5, 1.0])
    ax_b_top.set_ylabel("S_NAC", fontweight="bold")
    ax_b_top.spines["top"].set_visible(False)
    ax_b_top.spines["right"].set_visible(False)
    ax_b_top.set_title("B.  Ensemble Complementarity & Preorganization", loc="left", fontweight="bold", pad=12, color=COLORS["Ink"])
    for b, v in zip(bars, nac_vals):
        ax_b_top.text(b.get_x() + b.get_width() / 2, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=18, fontweight="bold", color=COLORS["Ink"])

    # =========================================================================
    # PANEL B BOTTOM: Feature-Satisfaction Heatmap
    # =========================================================================
    ax_b = fig.add_subplot(gs[1, 1])
    row_names = ["Reactive Head", "Amide C=O (HBA)", "Amide N-H (HBD)", "Aliphatic (HYD)", "Distal -COO-"]
    mat = np.zeros((len(row_names), n_var), dtype=float)
    for j, rep in enumerate(reports):
        gdict = _group_satisfaction_row(rep)
        for i, rn in enumerate(row_names):
            mat[i, j] = gdict[rn]

    im = ax_b.imshow(mat, cmap="YlGnBu", vmin=0.0, vmax=1.0, aspect="auto")
    ax_b.set_xticks(np.arange(n_var))
    ax_b.set_xticklabels(short_labels, fontweight="bold")
    ax_b.set_yticks(np.arange(len(row_names)))
    ax_b.set_yticklabels(row_names, fontweight="bold")

    # Annotate percentages + TRAP highlights
    for i in range(len(row_names)):
        for j in range(n_var):
            val = mat[i, j]
            is_trap_cell = (row_names[i] == "Distal -COO-" and len(reports[j].trap_contacts) > 0 and (reports[j].mean_nac_cf or 0.0) < 0.1)
            txt_col = "white" if val >= 0.62 else COLORS["Ink"]
            lbl = f"{int(round(val * 100))}%"
            if is_trap_cell:
                lbl = f"TRAP\n{int(round(val * 100))}%"
                rect = patches.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, edgecolor=COLORS["Trap"], linewidth=3.5)
                ax_b.add_patch(rect)
                txt_col = COLORS["Trap"] if val < 0.62 else "#FEE2E2"
            ax_b.text(j, i, lbl, ha="center", va="center", fontsize=18, fontweight="bold", color=txt_col)

    # Clean white cell gridlines
    ax_b.set_xticks(np.arange(-0.5, n_var, 1), minor=True)
    ax_b.set_yticks(np.arange(-0.5, len(row_names), 1), minor=True)
    ax_b.grid(which="minor", color="white", linestyle="-", linewidth=3.0)
    ax_b.tick_params(which="minor", bottom=False, left=False)

    cbar = fig.colorbar(im, ax=ax_b, fraction=0.045, pad=0.03)
    cbar.set_label("Occupancy", fontsize=18, fontweight="bold")
    cbar.ax.tick_params(labelsize=18)

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=dpi, facecolor="white")
    plt.close(fig)
    return out_path
