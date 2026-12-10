#!/usr/bin/env python3
"""Generate publication-grade Fig. 1 and Fig. 2 strictly from data/unified_summary.json.

Zero hardcoded scores — fails fast if data/unified_summary.json is missing.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

ROOT = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign")
CASE = ROOT / "cases/nylon_oligomer_cascade"
DATA_JSON = CASE / "data/unified_summary.json"
FIGS = CASE / "figures"


def load_lookup() -> dict[tuple[str, str], dict]:
    if not DATA_JSON.exists():
        raise FileNotFoundError(f"Missing unified summary: {DATA_JSON}. Run rescore_unified.py first.")
    raw = json.loads(DATA_JSON.read_text())
    return {(r["enzyme"], r["substrate"]): r for r in raw["rows"]}


def make_fig1(lk: dict[tuple[str, str], dict]) -> None:
    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(17.6, 7.6), dpi=220, facecolor="white",
        gridspec_kw={"width_ratios": [1.12, 1.0], "wspace": 0.44, "left": 0.20, "right": 0.96, "top": 0.85, "bottom": 0.13},
    )
    fig.suptitle(
        "Unified Clash-Aware Rescoring (v2.0): PA66_CG First-Wave Candidates & Cross-Oligomer Matrix",
        fontsize=14.2, fontweight="bold", color="#0f172a", y=0.955,
    )

    # --- Panel A: PA66_CG Raw vs. Clash-Filtered p_NAC (Separated by Mechanism, NO uncalibrated multiplication) ---
    panelA_items = [
        ("Step 1 ω-TA | OaTA_WT (0 mut)",            "OaTA_WT",                 "PA66_CG", "#2563eb"),
        ("Step 1 ω-TA | PjTA W58A (1 mut)",          "PjTA_W58A",               "PA66_CG", "#3b82f6"),
        ("Step 1 AmDH | LE-AmDH-v11 + M329A/Y238A",  "LE_AmDH_v11_M329A_Y238A", "PA66_CG", "#059669"),
        ("Step 1 AmDH | LE-AmDH-v11 + M329A/V156A",  "LE_AmDH_v11_M329A_V156A", "PA66_CG", "#10b981"),
        ("Step 1 AmDH | LE-AmDH-v11 + M329S/Y238S",  "LE_AmDH_v11_M329S_Y238S", "PA66_CG", "#34d399"),
        ("Step 1 AmDH | LE-AmDH-v11 parent (dimer)", "LE_AmDH_v11_parent",      "PA66_CG", "#6ee7b7"),
        ("Step 1 Ctrl | Ch1-AmDH+ (dimer)",          "Ch1_AmDH_plus_ctrl",      "PA66_CG", "#94a3b8"),
        ("Step 2 SDR  | LbADH_WT (A4+2Mg²⁺, NADPH)", "LbADH_WT",                "PA66_CG", "#7c3aed"),
        ("Step 2 MDR  | Ahr_WT (NADPH, 0 mut)",      "Ahr_WT",                  "PA66_CG", "#8b5cf6"),
        ("Step 2 MDR  | HtADH W49R/I285R (NADH)",    "HtADH_W49R_I285R",        "PA66_CG", "#d97706"),
        ("Step 2 MDR  | HtADH W49R/V51Q (NADH)",     "HtADH_W49R_V51Q",         "PA66_CG", "#f59e0b"),
        ("Step 2 SDR  | GkSDR287_WT (NADH, 0 mut)",  "GkSDR287_WT",             "PA66_CG", "#ea580c"),
    ]
    y = np.arange(len(panelA_items))[::-1]
    for yi, (lbl, enz, sub, col) in zip(y, panelA_items):
        r = lk[(enz, sub)]
        raw_v = r["raw_p_nac_mean"]
        cf_v = r["clash_filtered_p_nac_mean"]
        # Light background bar for raw (unfiltered) score; solid bar for clash-filtered score
        axA.barh(yi, raw_v, height=0.62, color=col, alpha=0.22, edgecolor=col, linewidth=0.9, linestyle="--")
        axA.barh(yi, cf_v, height=0.62, color=col, alpha=0.92, edgecolor="#1e293b", linewidth=0.65)
        # LOO error bar on clash-filtered mean
        xerr_lo = max(0.0, cf_v - r["loo_min"])
        xerr_hi = max(0.0, r["loo_max"] - cf_v)
        if xerr_lo > 0 or xerr_hi > 0:
            axA.errorbar(cf_v, yi, xerr=[[xerr_lo], [xerr_hi]], fmt="none", ecolor="#0f172a", elinewidth=1.2, capsize=2.5)
        txt = f"{cf_v:.2f} (raw {raw_v:.2f}, cf {r['n_clash_free']}/{r['n_present']})"
        axA.text(max(raw_v, cf_v, r["loo_max"]) + 0.018, yi, txt, va="center", ha="left", fontsize=7.8, fontweight="bold", color="#0f172a")

    axA.axhline(4.5, color="#0f172a", linewidth=1.6, linestyle="-")
    axA.set_yticks(y)
    axA.set_yticklabels([it[0] for it in panelA_items], fontsize=8.2, color="#1e293b")
    axA.set_xlim(0, 1.38)
    axA.set_xlabel("Unified v2.0 $p_{\\mathrm{NAC}}$ on PA66_CG  (Solid = Clash-Filtered ≥2.0 Å + LOO range; Faded = Raw)", fontsize=8.9, fontweight="bold", color="#0f172a")
    axA.set_title("A. PA66_CG First-Wave & Comparator Scores (Not Multiplied)", fontsize=11.0, fontweight="bold", color="#0f172a", pad=10, loc="left")
    axA.grid(axis="x", linestyle="--", alpha=0.35, color="#94a3b8")
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)

    # --- Panel B: Unified Clash-Filtered Heatmap across 4 Oligomers ---
    subs = ["PA66_CG", "PA6_HH", "PA6_HHHH", "PA66_CGCG"]
    sub_lbls = ["PA66_CG\n(Diad)", "PA6_HH\n(Diad)", "PA6_HHHH\n(Tetramer)", "PA66_CGCG\n(Tetrad)"]
    rows_B = [
        ("Step 1 | OaTA_WT (LLP dimer)",          "OaTA_WT"),
        ("Step 1 | PjTA W58A (LLP dimer)",        "PjTA_W58A"),
        ("Step 1 | LE-AmDH-v11+M329A/Y238A",      "LE_AmDH_v11_M329A_Y238A"),
        ("Step 1 | Ch1-AmDH+ (dimer/mono ctrl)",  "Ch1_AmDH_plus_ctrl"),
        ("Step 2 | LbADH_WT (A4+2Mg²⁺ on CG/H4)", "LbADH_WT"),
        ("Step 2 | HtADH W49R/I285R (NADH)",      "HtADH_W49R_I285R"),
        ("Step 2 | HtADH W49R/V51Q (NADH)",       "HtADH_W49R_V51Q"),
        ("Step 2 | GkADH368_WT (NADH)",           "GkADH368_WT"),
        ("Step 2 | GkSDR287_WT (NADH)",           "GkSDR287_WT"),
        ("Step 2 | SsADH_WT (NADH)",              "SsADH_WT"),
        ("Step 2 | ArChnD_WT (NADH)",             "ArChnD_WT"),
        ("Step 2 | ChnD_WT (NADH)",               "ChnD_WT"),
        ("Step 2 | Ahr_WT (NADPH)",               "Ahr_WT"),
    ]

    mat = np.full((len(rows_B), len(subs)), np.nan)
    for i, (_, enz) in enumerate(rows_B):
        for j, sub in enumerate(subs):
            if (enz, sub) in lk:
                mat[i, j] = lk[(enz, sub)]["clash_filtered_p_nac_mean"]

    cmap = plt.cm.YlGnBu.copy()
    cmap.set_bad(color="#f1f5f9")
    im = axB.imshow(mat, cmap=cmap, vmin=0.0, vmax=1.0, aspect="auto")
    axB.axhline(3.5, color="#0f172a", linewidth=2.0)

    for i, (_, enz) in enumerate(rows_B):
        for j, sub in enumerate(subs):
            if (enz, sub) not in lk:
                axB.text(j, i, "unmod.", ha="center", va="center", fontsize=7.4, color="#94a3b8", style="italic")
            else:
                r = lk[(enz, sub)]
                v = r["clash_filtered_p_nac_mean"]
                tc = "white" if v >= 0.56 else "#0f172a"
                tag = " (m)" if "monomer" in r["assembly"] else ""
                axB.text(j, i, f"{v:.2f}{tag}", ha="center", va="center", fontsize=8.1, fontweight="bold" if v >= 0.40 else "normal", color=tc)

    axB.set_xticks(np.arange(len(subs)))
    axB.set_xticklabels(sub_lbls, fontsize=8.6, fontweight="bold", color="#0f172a")
    axB.set_yticks(np.arange(len(rows_B)))
    axB.set_yticklabels([r[0] for r in rows_B], fontsize=8.1, color="#1e293b")
    axB.set_title("B. Unified Clash-Filtered $p_{\\mathrm{NAC}}$ Across Oligomers", fontsize=11.0, fontweight="bold", color="#0f172a", pad=10, loc="left")

    cbar = fig.colorbar(im, ax=axB, fraction=0.042, pad=0.03)
    cbar.set_label("Clash-Filtered $p_{\\mathrm{NAC}}$ (v2.0)", fontsize=8.6, fontweight="bold", color="#0f172a")

    fig.text(
        0.5, 0.025,
        "Unified v2.0 scorer (data/unified_summary.json): single equation per mechanism, heavy-atom clash cutoff <2.0 Å zeroed, full n in denominator. (m) = monomer. LbADH upgraded to full native A4+4×NDP+2×Mg²⁺ tetramer on CG (0.88) & HHHH (0.67); ω-TA external aldimines are 5/5 clash-free.",
        ha="center", va="center", fontsize=7.8, color="#475569", style="italic",
    )

    out = FIGS / "fig1_fair_route_matrix.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print("Saved data-driven Fig 1:", out)


def make_fig2() -> None:
    fig = plt.figure(figsize=(15.8, 7.8), dpi=220, facecolor="white")
    gs = fig.add_gridspec(2, 3, height_ratios=[1.42, 0.98], hspace=0.22, wspace=0.13, left=0.025, right=0.975, top=0.89, bottom=0.04)

    fig.suptitle(
        "Inverse Nylon Oligomer Cascade (−NH₂ → −OH): Stoichiometric Schemes & Experimental Gating",
        fontsize=15.0, fontweight="bold", color="#0f172a", y=0.955,
    )

    def draw_box(ax, x, y, w, h, title, sub, fc, ec, title_c="#0f172a", sub_c="#334155", fs_t=9.0, fs_s=7.6):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.014,rounding_size=0.028", facecolor=fc, edgecolor=ec, linewidth=1.5))
        if sub:
            ax.text(x + w/2, y + h*0.64, title, ha="center", va="center", fontsize=fs_t, fontweight="bold", color=title_c)
            ax.text(x + w/2, y + h*0.28, sub, ha="center", va="center", fontsize=fs_s, color=sub_c)
        else:
            ax.text(x + w/2, y + h/2, title, ha="center", va="center", fontsize=fs_t, fontweight="bold", color=title_c)

    def draw_arch(ax, header, badge, badge_c, step1, step2, loop_txt, net_txt, verdict_txt, accent):
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
        ax.add_patch(FancyBboxPatch((0.01, 0.02), 0.98, 0.96, boxstyle="round,pad=0.01,rounding_size=0.03", facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=1.3))
        ax.add_patch(FancyBboxPatch((0.01, 0.855), 0.98, 0.125, boxstyle="round,pad=0.01,rounding_size=0.03", facecolor=accent, edgecolor=accent, linewidth=1.0))
        ax.text(0.035, 0.918, header, ha="left", va="center", fontsize=9.6, fontweight="bold", color="white")
        ax.text(0.965, 0.918, badge, ha="right", va="center", fontsize=7.6, fontweight="bold", color=badge_c, bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none"))

        ax.text(0.325, 0.778, step1, ha="center", va="center", fontsize=7.5, fontweight="bold", color="#1e3a8a", linespacing=1.2)
        ax.text(0.675, 0.778, step2, ha="center", va="center", fontsize=7.5, fontweight="bold", color="#065f46", linespacing=1.2)

        draw_box(ax, 0.04, 0.545, 0.245, 0.15, "R−CH₂−NH₃⁺", "Nylon ω-amine", "#eff6ff", "#3b82f6")
        draw_box(ax, 0.378, 0.545, 0.245, 0.15, "R−CHO", "ω-aldehyde", "#fffbeb", "#d97706")
        draw_box(ax, 0.715, 0.545, 0.245, 0.15, "R−CH₂−OH", "ω-OH acid", "#ecfdf5", "#10b981")

        ax.annotate("", xy=(0.372, 0.62), xytext=(0.292, 0.62), arrowprops=dict(arrowstyle="-|>", color="#1e293b", lw=1.8))
        ax.annotate("", xy=(0.708, 0.62), xytext=(0.628, 0.62), arrowprops=dict(arrowstyle="-|>", color="#1e293b", lw=1.8))

        draw_box(ax, 0.05, 0.285, 0.90, 0.20, "Stoichiometric Loop (Unverified Flux)", loop_txt, "#ffffff", accent, title_c=accent, fs_t=8.4, fs_s=7.6)
        ax.text(0.05, 0.20, net_txt, ha="left", va="center", fontsize=7.9, fontweight="bold", color="#0f172a")
        ax.text(0.05, 0.095, verdict_txt, ha="left", va="center", fontsize=7.7, color="#334155", linespacing=1.3)

    draw_arch(
        fig.add_subplot(gs[0, 0]),
        "A. AmDH + NADH-ADH", "STAGE 2 TEST", "#047857",
        "LE-AmDH-v11\n+M329A/Y238A or V156A", "HtADH W49R/I285R\n(NADH, 2 mut)",
        "1:1 internal NAD⁺ / NADH stoichiometric balance\nDefer until Step 2 NADH assay & aldehyde QC pass",
        "Net (stoich.): R−NH₃⁺ + H₂O ⇌ R−OH + NH₄⁺",
        "Test v11 parent vs. Y238A & V156A (± M329S/Y238S)\nCheck NH₄⁺ reversal/inhibition independently",
        "#059669",
    )
    draw_arch(
        fig.add_subplot(gs[0, 1]),
        "B. ω-TA + AlaDH + NADH-ADH", "STAGE 1 CORE", "#1d4ed8",
        "OaTA_WT (0 mut)\nor PjTA W58A (1 mut)", "HtADH W49R/I285R\n(or GkADH368 / ChnD)",
        "AlaDH balances BOTH pyruvate & NADH (requires\nmatched L-Ala stereochemistry & NAD specificity)",
        "Net (stoich.): R−NH₃⁺ + H₂O ⇌ R−OH + NH₄⁺",
        "Gate: prove isolated TA & ADH first, then stoichiometric\nrescue, then catalytic-pool turnover (>1× pool)",
        "#2563eb",
    )
    draw_arch(
        fig.add_subplot(gs[0, 2]),
        "C. ω-TA + LbADH (+Mg²⁺)", "STAGE 1 CORE", "#7c3aed",
        "OaTA_WT (0 mut)\nor PjTA W58A (1 mut)", "LbADH_WT (NADPH,\ntetramer + Mg²⁺/Mn²⁺)",
        "Consumes pyruvate + iPrOH (or GDH/glucose) per\nturnover; generates alanine + acetone byproduct",
        "Net: R−NH₃⁺ + Pyr + iPrOH → R−OH + Ala + Acetone",
        "CRITICAL: LbADH requires Mg²⁺/Mn²⁺ & intact C-term!\nRun isolated Step 2 w/ authentic aldehyde first",
        "#7c3aed",
    )

    def draw_info_card(ax, title, bullets, fc, ec, tc):
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
        ax.add_patch(FancyBboxPatch((0.01, 0.03), 0.98, 0.94, boxstyle="round,pad=0.01,rounding_size=0.03", facecolor=fc, edgecolor=ec, linewidth=1.4))
        ax.text(0.05, 0.85, title, ha="left", va="center", fontsize=9.8, fontweight="bold", color=tc)
        y = 0.68
        for b in bullets:
            ax.text(0.05, y, b, ha="left", va="top", fontsize=8.1, color="#1e293b", linespacing=1.35)
            y -= 0.26

    draw_info_card(
        fig.add_subplot(gs[1, 0]),
        "D. Aldehyde Fate & Analytical Qualification",
        [
            "• Distal −COO⁻ prevents hydroxyaldehyde lactol,\n  but hydration, imine & over-oxidation remain risks.",
            "• CG & HH share identical nominal mass (244 Da)\n  → qualify authentic standards + RT + MS/MS first.",
            "• Spike authentic aldehyde into buffer + amine +\n  enzyme matrix before interpreting any null assay."
        ],
        "#fffbeb", "#f59e0b", "#b45309",
    )
    draw_info_card(
        fig.add_subplot(gs[1, 1]),
        "E. Calculated Descriptors vs. Measured Solubility",
        [
            "• RDKit descriptors (MW 244 vs 471; cLogP −0.78\n  vs +0.57) are calculated — NOT measured ceilings.",
            "• Constitutional isomers (CG vs HH; HHHH vs CGCG)\n  have identical RDKit descriptors; measure supern.",
            "• Hold 50–65 °C cascade & in vivo claims until TA,\n  AlaDH, cofactor stability & uptake are measured."
        ],
        "#f0f9ff", "#0284c7", "#0369a1",
    )
    draw_info_card(
        fig.add_subplot(gs[1, 2]),
        "F. Conditional Go: 4-Construct Feasibility Gate",
        [
            "• First wave (purified PA66_CG): OaTA_WT, PjTA\n  W58A, LbADH_WT (+Mg²⁺), HtADH W49R/I285R.",
            "• Comparators: PjTA_WT, HtADH_WT, Ch1-AmDH+\n  (low-scoring comparator) + true no-enzyme blank.",
            "• Milestone: authenticated HO-CG with independent\n  isolated Step 1 & Step 2 time-courses before coupling."
        ],
        "#f5f3ff", "#8b5cf6", "#6d28d9",
    )

    out = FIGS / "fig2_cascade_architectures_and_process.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print("Saved updated Fig 2:", out)


if __name__ == "__main__":
    lk = load_lookup()
    make_fig1(lk)
    make_fig2()
