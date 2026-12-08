#!/usr/bin/env python3
"""Publication-ready 3-panel figure decomposing the Fig. 6A C4-C7 diol-to-amino-alcohol cascade:
  A. Boltz-2 Enzymatic NAC: Step 1 (HtADH) & Step 2 (Ch1-AmDH WT vs AmDH+)
  B. Solution Ring-Chain Tautomerism: Free Open-Chain Aldehyde Fraction f_open (Hurd & Saunders, JACS 1952)
  C. Combined First-Principles Cascade Score: p_ADH x p_AmDH x f_open -> Reproduces the C6 Optimum!
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT_PNG = Path(__file__).resolve().parent / "figures" / "valentino2025_fig6a_cascade_model.png"
OUT_PNG.parent.mkdir(parents=True, exist_ok=True)

chains = ["C4\n(butanediol)", "C5\n(pentanediol)", "C6\n(hexanediol)", "C7\n(heptanediol)"]
x = np.arange(len(chains))

# Boltz-2 5-sample ensemble continuous NAC scores (d0=3.2 A, sd=0.8 A, th0=107 deg, sth=25 deg)
p_adh = np.array([0.330, 0.233, 0.301, 0.210])
p_amdh_wt = np.array([0.609, 0.339, 0.072, 0.242])
p_amdh_plus = np.array([0.523, 0.690, 0.423, 0.306])

# Aqueous dioxane free open-chain aldehyde fraction f_open (Hurd & Saunders, JACS 1952, Table I; C7 interpolated between C6=85% and C8=80%)
f_open = np.array([0.114, 0.061, 0.850, 0.825])
ring_notes = ["5-ring\n(~89% closed)", "6-ring\n(~94% closed)", "7-ring\n(Table I: 85%)", "8-ring\n(interp. C6/C8)"]

# Combined first-principles cascade score
eff_wt = p_adh * p_amdh_wt * f_open
eff_plus = p_adh * p_amdh_plus * f_open

fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2), dpi=300)
plt.subplots_adjust(wspace=0.28, bottom=0.17, top=0.81, left=0.055, right=0.985)

# --- Panel A: Enzymatic Pre-Organization (Boltz-2 NAC) ---
ax = axes[0]
w = 0.26
b1 = ax.bar(x - w, p_adh, w, color="#f59e0b", edgecolor="#0f172a", linewidth=0.8, label="Step 1: HtADH (WT)")
b2 = ax.bar(x, p_amdh_wt, w, color="#64748b", edgecolor="#0f172a", linewidth=0.8, label="Step 2: Ch1-AmDH (WT)")
b3 = ax.bar(x + w, p_amdh_plus, w, color="#15803d", edgecolor="#0f172a", linewidth=0.8, label="Step 2: Ch1-AmDH+ (5-mut)")
for bars in (b1, b2, b3):
    for bar in bars:
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2, h + 0.018, f"{h:.2f}", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(chains, fontsize=8.8)
ax.set_ylim(0, 0.86)
ax.set_ylabel("Continuous NAC Score $p_{\\mathrm{NAC}}(d,\\theta)$", fontsize=9.6, fontweight="bold")
ax.set_title("A. Enzymatic Pre-Organization (Boltz-2)", fontsize=11, fontweight="bold", pad=8)
ax.legend(fontsize=7.8, loc="upper right", frameon=True, facecolor="white")
ax.grid(axis="y", alpha=0.22)
ax.spines[["top", "right"]].set_visible(False)

# --- Panel B: Aqueous Ring-Chain Tautomerism (Hurd & Saunders, JACS 1952) ---
ax = axes[1]
bar_cols = ["#94a3b8", "#94a3b8", "#2563eb", "#2563eb"]
bars = ax.bar(x, f_open * 100.0, width=0.54, color=bar_cols, edgecolor="#0f172a", linewidth=0.9)
for i, bar in enumerate(bars):
    h = bar.get_height()
    pct_s = f"{h:.1f}%" if i == 3 else f"{h:.0f}%"
    ax.text(bar.get_x() + bar.get_width() / 2, h + 2.5, f"{pct_s}\n{ring_notes[i]}",
            ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1e293b")
ax.set_xticks(x)
ax.set_xticklabels(chains, fontsize=8.8)
ax.set_ylim(0, 118)
ax.set_ylabel("Free Open-Chain Aldehyde $f_{\\mathrm{open}}$ (%)", fontsize=9.6, fontweight="bold")
ax.set_title("B. Solution Hemiacetal Equilibrium (Hurd & Saunders)", fontsize=10.5, fontweight="bold", pad=8)
ax.grid(axis="y", alpha=0.22)
ax.spines[["top", "right"]].set_visible(False)

# --- Panel C: Combined First-Principles Cascade Score ---
ax = axes[2]
w2 = 0.34
c1 = ax.bar(x - w2 / 2, eff_wt, w2, color="#64748b", edgecolor="#0f172a", linewidth=0.85, label="WT Cascade (ADH × AmDH)")
c2 = ax.bar(x + w2 / 2, eff_plus, w2, color="#15803d", edgecolor="#0f172a", linewidth=0.85, label="AmDH+ Cascade (ADH × AmDH+)")
for bar in c1:
    h = bar.get_height()
    ax.text(bar.get_x() + bar.get_width() / 2, h + 0.003, f"{h:.3f}", ha="center", va="bottom", fontsize=7.6, color="#334155", fontweight="bold")
for i, bar in enumerate(c2):
    h = bar.get_height()
    lbl = f"{h:.3f}" + (" (5.9×)" if i == 2 else "")
    ax.text(bar.get_x() + bar.get_width() / 2, h + 0.003, lbl, ha="center", va="bottom", fontsize=8.0, color="#14532d", fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(chains, fontsize=8.8)
ax.set_ylim(0, 0.138)
ax.set_ylabel("Effective Cascade Score ($p_{\\mathrm{ADH}} \\times p_{\\mathrm{AmDH}} \\times f_{\\mathrm{open}}$)", fontsize=9.2, fontweight="bold")
ax.set_title("C. Combined Model Reproduces C6 Peak", fontsize=11, fontweight="bold", pad=8)
ax.legend(fontsize=8.0, loc="upper left", frameon=True, facecolor="white")
ax.grid(axis="y", alpha=0.22)
ax.spines[["top", "right"]].set_visible(False)

fig.suptitle(
    "First-Principles Decomposition of Valentino et al. (2025) Fig. 6A: Enzymatic NAC × Solution Aldehyde Availability",
    fontsize=12.4, fontweight="bold", y=0.95,
)
fig.savefig(OUT_PNG, dpi=300)
plt.close(fig)
print("Saved:", OUT_PNG)
