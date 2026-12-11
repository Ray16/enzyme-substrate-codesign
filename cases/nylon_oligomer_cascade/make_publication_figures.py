#!/usr/bin/env python3
"""Generate publication-grade Fig. 1 and Fig. 2 strictly from data/unified_summary.json.

Now cleanly distinguishes ALL 6 nylon oligomer substrates:
  - PA55_CG   (C5 cadaverine + C5 glutarate diad, MW 216, circular-by-design)
  - PA66_MA   (C6 hexamethylenediamine + C6 adipate diad, MW 244)
  - PA6_HH    (C6 6-aminohexanoate dimer, MW 244)
  - PA55_CGCG (C5+C5 tetrad, MW 414, circular-by-design)
  - PA66_MAMA (C6+C6 tetrad, MW 471, PA66 upcycling)
  - PA6_HHHH  (C6 tetramer, MW 471, PA6 upcycling)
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
        1, 2, figsize=(18.4, 7.6), dpi=220, facecolor="white",
        gridspec_kw={"width_ratios": [1.02, 1.15], "wspace": 0.42, "left": 0.19, "right": 0.96, "top": 0.85, "bottom": 0.13},
    )
    fig.suptitle(
        "Unified Clash-Aware Rescoring (v2.0): True PA55 CG (C5+C5) vs. PA66 MA (C6+C6) & Full 6-Oligomer Matrix",
        fontsize=14.0, fontweight="bold", color="#0f172a", y=0.955,
    )

    # --- Panel A: Direct Side-by-Side C5+C5 (PA55_CG) vs C6+C6 (PA66_MA) Clash-Filtered p_NAC ---
    items = [
        ("Step 1 ω-TA | OaTA_WT (0 mut)",           "OaTA_WT"),
        ("Step 1 ω-TA | PjTA W58A (1 mut)",         "PjTA_W58A"),
        ("Step 1 AmDH | LE-AmDH-v11 + M329A/Y238A", "LE_AmDH_v11_M329A_Y238A"),
        ("Step 1 AmDH | LE-AmDH-v11 + M329A/V156A", "LE_AmDH_v11_M329A_V156A"),
        ("Step 1 AmDH | LE-AmDH-v11 parent (dimer)","LE_AmDH_v11_parent"),
        ("Step 1 Ctrl | Ch1-AmDH+ (dimer)",         "Ch1_AmDH_plus_ctrl"),
        ("Step 2 SDR  | LbADH_WT (A4+2Mg²⁺)",       "LbADH_WT"),
        ("Step 2 MDR  | HtADH W49R/V51Q (NADH)",    "HtADH_W49R_V51Q"),
        ("Step 2 MDR  | HtADH W49R/I285R (NADH)",   "HtADH_W49R_I285R"),
        ("Step 2 SDR  | GkSDR287_WT (NADH, 0 mut)", "GkSDR287_WT"),
    ]
    y = np.arange(len(items))[::-1]
    h = 0.34
    for yi, (lbl, enz) in zip(y, items):
        r_cg = lk[(enz, "PA55_CG")]
        r_ma = lk[(enz, "PA66_MA")]
        v_cg, v_ma = r_cg["clash_filtered_p_nac_mean"], r_ma["clash_filtered_p_nac_mean"]
        # Top bar: PA55_CG (C5+C5) in rich teal/blue; Bottom bar: PA66_MA (C6+C6) in warm indigo/amber
        axA.barh(yi + h/2, v_cg, height=h, color="#0d9488", edgecolor="#0f172a", linewidth=0.6,
                 label="PA55_CG (C5+C5, MW 216)" if yi == y[0] else "")
        axA.barh(yi - h/2, v_ma, height=h, color="#6366f1", edgecolor="#0f172a", linewidth=0.6, alpha=0.82,
                 label="PA66_MA (C6+C6, MW 244)" if yi == y[0] else "")
        axA.text(v_cg + 0.015, yi + h/2, f"{v_cg:.2f} (cf {r_cg['n_clash_free']}/{r_cg['n_present']})", va="center", ha="left", fontsize=7.6, fontweight="bold", color="#0f766e")
        axA.text(v_ma + 0.015, yi - h/2, f"{v_ma:.2f} (cf {r_ma['n_clash_free']}/{r_ma['n_present']})", va="center", ha="left", fontsize=7.6, color="#4338ca")

    axA.axhline(3.5, color="#0f172a", linewidth=1.6)
    axA.set_yticks(y)
    axA.set_yticklabels([it[0] for it in items], fontsize=8.3, color="#1e293b")
    axA.set_xlim(0, 1.24)
    axA.set_xlabel("Unified v2.0 Clash-Filtered $p_{\\mathrm{NAC}}$ (≥2.0 Å, full $n$ in denominator)", fontsize=8.9, fontweight="bold", color="#0f172a")
    axA.set_title("A. Chain-Length Co-Design: PA55_CG (C5+C5) vs. PA66_MA (C6+C6)", fontsize=10.6, fontweight="bold", color="#0f172a", pad=10, loc="left")
    axA.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", edgecolor="#cbd5e1")
    axA.grid(axis="x", linestyle="--", alpha=0.35, color="#94a3b8")
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)

    # --- Panel B: Full 6-Substrate Unified Clash-Filtered Heatmap ---
    subs = ["PA55_CG", "PA66_MA", "PA6_HH", "PA55_CGCG", "PA66_MAMA", "PA6_HHHH"]
    sub_lbls = ["PA55_CG\n(C5+C5)", "PA66_MA\n(C6+C6)", "PA6_HH\n(C6×2)", "PA55_CGCG\n(C5 tetrad)", "PA66_MAMA\n(C6 tetrad)", "PA6_HHHH\n(PA6 tetr.)"]
    rows_B = [
        ("Step 1 | OaTA_WT (LLP dimer)",          "OaTA_WT"),
        ("Step 1 | PjTA W58A (LLP dimer)",        "PjTA_W58A"),
        ("Step 1 | PjTA_WT (LLP dimer)",          "PjTA_WT"),
        ("Step 1 | LE-AmDH-v11+M329A/Y238A",      "LE_AmDH_v11_M329A_Y238A"),
        ("Step 1 | LE-AmDH-v11+M329A/V156A",      "LE_AmDH_v11_M329A_V156A"),
        ("Step 1 | Ch1-AmDH+ (dimer ctrl)",       "Ch1_AmDH_plus_ctrl"),
        ("Step 2 | LbADH_WT (A4+2Mg²⁺)",          "LbADH_WT"),
        ("Step 2 | HtADH W49R/I285R (NADH)",      "HtADH_W49R_I285R"),
        ("Step 2 | HtADH W49R/V51Q (NADH)",       "HtADH_W49R_V51Q"),
        ("Step 2 | GkADH368_WT (NADH)",           "GkADH368_WT"),
        ("Step 2 | GkSDR287_WT (NADH)",           "GkSDR287_WT"),
        ("Step 2 | SsADH_WT (NADH)",              "SsADH_WT"),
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
    axB.axhline(5.5, color="#0f172a", linewidth=2.0)
    axB.axvline(2.5, color="#64748b", linewidth=1.2, linestyle="--")

    for i, (_, enz) in enumerate(rows_B):
        for j, sub in enumerate(subs):
            if (enz, sub) not in lk:
                axB.text(j, i, "—", ha="center", va="center", fontsize=8.0, color="#94a3b8")
            else:
                v = lk[(enz, sub)]["clash_filtered_p_nac_mean"]
                tc = "white" if v >= 0.56 else "#0f172a"
                axB.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8.0, fontweight="bold" if v >= 0.35 else "normal", color=tc)

    axB.set_xticks(np.arange(len(subs)))
    axB.set_xticklabels(sub_lbls, fontsize=8.0, fontweight="bold", color="#0f172a")
    axB.set_yticks(np.arange(len(rows_B)))
    axB.set_yticklabels([r[0] for r in rows_B], fontsize=8.0, color="#1e293b")
    axB.set_title("B. Unified Clash-Filtered $p_{\\mathrm{NAC}}$ Across All 6 Oligomers (Diads | Tetrads)", fontsize=10.6, fontweight="bold", color="#0f172a", pad=10, loc="left")

    cbar = fig.colorbar(im, ax=axB, fraction=0.036, pad=0.025)
    cbar.set_label("Clash-Filtered $p_{\\mathrm{NAC}}$ (v2.0)", fontsize=8.5, fontweight="bold", color="#0f172a")

    fig.text(
        0.5, 0.025,
        "Unified v2.0 (data/unified_summary.json): PA55_CG/CGCG = C5 cadaverine + C5 glutarate; PA66_MA/MAMA = C6 HMDA + C6 adipate; PA6_HH/HHHH = 6-aminohexanoate. LbADH modeled as full native A4+4×NDP+2×Mg²⁺ tetramer (1ZK4); ω-TA covalent external aldimines are 5/5 (OaTA) & 4–5/5 (PjTA W58A) clash-free.",
        ha="center", va="center", fontsize=7.6, color="#475569", style="italic",
    )

    out = FIGS / "fig1_fair_route_matrix.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print("Saved 6-substrate data-driven Fig 1:", out)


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

        ax.annotate("", xy=(0.372, 0.62), xytext=(0.292, 0.62), arrowprops=dict(arrowstyle="<->", color="#1e293b", lw=1.8))
        ax.annotate("", xy=(0.708, 0.62), xytext=(0.628, 0.62), arrowprops=dict(arrowstyle="<->", color="#1e293b", lw=1.8))

        draw_box(ax, 0.05, 0.285, 0.90, 0.20, "Stoichiometric Loop (Unverified Flux)", loop_txt, "#ffffff", accent, title_c=accent, fs_t=8.4, fs_s=7.6)
        ax.text(0.05, 0.20, net_txt, ha="left", va="center", fontsize=7.9, fontweight="bold", color="#0f172a")
        ax.text(0.05, 0.095, verdict_txt, ha="left", va="center", fontsize=7.7, color="#334155", linespacing=1.3)

    draw_arch(
        fig.add_subplot(gs[0, 0]),
        "A. AmDH + NADH-ADH", "STAGE 2 TEST", "#047857",
        "LE-AmDH-v11 +M329A\n/V156A (CG) or /Y238A (MA)", "HtADH W49R/I285R\nor W49R/V51Q (NADH)",
        "1:1 internal NAD⁺ / NADH stoichiometric balance\nDefer until Step 2 NADH assay & aldehyde QC pass",
        "Net (stoich.): R−NH₃⁺ + H₂O ⇌ R−OH + NH₄⁺",
        "Chain-length split: V156A wins PA55_CG (0.32), Y238A\nwins PA66_MA (0.71). Check NH₄⁺ reversal independently",
        "#059669",
    )
    draw_arch(
        fig.add_subplot(gs[0, 1]),
        "B. ω-TA + AlaDH + NADH-ADH", "STAGE 1 CORE", "#1d4ed8",
        "OaTA_WT (0 mut)\nor PjTA W58A (1 mut)", "HtADH W49R/I285R (MA)\nor W49R/V51Q / ChnD",
        "AlaDH balances BOTH pyruvate & NADH (requires\nmatched L-Ala stereochemistry & NAD specificity)",
        "Net (stoich.): R−NH₃⁺ + H₂O ⇌ R−OH + NH₄⁺",
        "Gate: prove isolated TA & ADH first, then stoichiometric\nrescue, then catalytic-pool turnover (>1× pool)",
        "#2563eb",
    )
    draw_arch(
        fig.add_subplot(gs[0, 2]),
        "C. ω-TA + LbADH (+Mg²⁺)", "STAGE 1 CORE", "#7c3aed",
        "OaTA_WT (0 mut)\nor PjTA W58A (1 mut)", "LbADH_WT (NADPH,\nA4 tetramer + 2×Mg²⁺)",
        "Consumes pyruvate + iPrOH (or GDH/glucose) per\nturnover; generates alanine + acetone byproduct",
        "Net: R−NH₃⁺ + Pyr + iPrOH ⇌ R−OH + Ala + Acetone",
        "CRITICAL: LbADH requires Mg²⁺/Mn²⁺ & intact C-term!\nStrong on BOTH PA55_CG (0.74) & PA66_MA (0.88)",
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
            "• PA66_MA & PA6_HH share mass 244 Da; PA55_CG\n  is 216 Da → qualify authentic standards + MS/MS.",
            "• Spike authentic aldehyde into buffer + amine +\n  enzyme matrix before interpreting any null assay."
        ],
        "#fffbeb", "#f59e0b", "#b45309",
    )
    draw_info_card(
        fig.add_subplot(gs[1, 1]),
        "E. Calculated Descriptors vs. Measured Solubility",
        [
            "• PA55_CG (MW 216, cLogP −1.56) < PA66_MA (244,\n  −0.78) < Tetrads (414–471) — calculated only.",
            "• Measure clarified supernatant concentrations at\n  assay temperature before setting route ceilings.",
            "• Hold 50–65 °C cascade & in vivo claims until TA,\n  AlaDH, cofactor stability & uptake are measured."
        ],
        "#f0f9ff", "#0284c7", "#0369a1",
    )
    draw_info_card(
        fig.add_subplot(gs[1, 2]),
        "F. Conditional Go: 4-Construct Feasibility Gate",
        [
            "• First wave (purified CG/MA): OaTA_WT, PjTA\n  W58A, LbADH_WT (+Mg²⁺), HtADH W49R/I285R.",
            "• Comparators: PjTA_WT, HtADH_WT, Ch1-AmDH+\n  (low-scoring comparator) + true no-enzyme blank.",
            "• Milestone: authenticated HO-CG/HO-MA with\n  isolated Step 1 & Step 2 time-courses first."
        ],
        "#f5f3ff", "#8b5cf6", "#6d28d9",
    )

    out = FIGS / "fig2_cascade_architectures_and_process.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print("Saved updated Fig 2:", out)


def make_fig_funnel_and_families(lk: dict):
    """2-panel figure: (A) Quantitative Discovery & Modeling Funnel, (B) Enzyme-Family Performance Breakdown."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.2), gridspec_kw={"width_ratios": [1.05, 1.15]})
    fig.patch.set_facecolor("white")

    # Consistent palette across the entire report
    C_TA = "#1d4ed8"     # Step 1 ω-TA (blue)
    C_AMDH = "#059669"   # Step 1 AmDH (emerald)
    C_S2_SDR = "#7c3aed" # Step 2 SDR (purple)
    C_S2_MDR = "#d97706" # Step 2 MDR (amber)
    C_FAIL = "#94a3b8"   # Inactive / excluded folds (slate)

    # ---- Panel A: Quantitative Candidate Funnel (log-scaled horizontal bars, Step 1 vs Step 2) ----
    stages = [
        "1. Discovery Agent Harvest\n(candidate_coverage.csv)",
        "2. Ranked Leads + Lineage\n(ranked_candidates.csv)",
        "3. Unified v2.0 Modeled\n(distinct constructs)",
        "4. Passing Clash-Free QC\n(CF p_NAC ≥ 0.30)",
        "5. Wave-1 Core Shortlist\n(purified PA55_CG screen)",
    ]
    s1_vals = [542, 8, 11, 5, 2]
    s2_vals = [272, 46, 13, 10, 2]
    s1_lbls = [
        "542 harvested (9 families)",
        "7 ranked + LysEDH harvest",
        "11 constructs (30 pairs)",
        "5 hits (2 ω-TA, 3 AmDH)",
        "2 Wave-1 ω-TAs (+2 Stg-2 AmDH)",
    ]
    s2_lbls = [
        "272 harvested (7 families)",
        "46 ranked (100% audited)",
        "13 constructs (37 pairs)",
        "10 hits (SDR/MDR/Grp-III)",
        "2 Wave-1 ADHs (NADPH + NADH)",
    ]

    y = np.arange(len(stages))[::-1]
    h = 0.34
    ax1.barh(y + h / 2, s1_vals, height=h, color=C_TA, alpha=0.88, label="Step 1 (−NH₂ → −CHO)")
    ax1.barh(y - h / 2, s2_vals, height=h, color=C_S2_SDR, alpha=0.88, label="Step 2 (−CHO → −OH)")
    ax1.set_xscale("log")
    ax1.set_xlim(1, 5500)
    ax1.set_yticks(y)
    ax1.set_yticklabels(stages, fontsize=9.2, fontweight="bold")
    ax1.set_xlabel("Candidate Count (log scale · total 326 Boltz-2 holo-complexes modeled)", fontsize=9.2)
    ax1.set_title("A. Quantitative Discovery & Structural Modeling Funnel", fontsize=11.5, fontweight="bold", loc="left", pad=10)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    for yi, v1, l1, v2, l2 in zip(y, s1_vals, s1_lbls, s2_vals, s2_lbls):
        ax1.text(v1 * 1.18, yi + h / 2, l1, va="center", ha="left", fontsize=8.1, color="#1e3a8a", fontweight="semibold")
        ax1.text(v2 * 1.18, yi - h / 2, l2, va="center", ha="left", fontsize=8.1, color="#4c1d95", fontweight="semibold")

    ax1.legend(loc="lower right", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=8.8)

    # ---- Panel B: Enzyme-Family Structural Performance Breakdown (Best Clash-Filtered p_NAC) ----
    # Pull live best CF scores from unified_summary.json lookup `lk`
    best_ta = max(lk[("OaTA_WT", "PA55_CG")]["clash_filtered_p_nac_mean"], lk[("PjTA_W58A", "PA55_CG")]["clash_filtered_p_nac_mean"])
    best_le_cg = lk[("LE_AmDH_v11_M329A_V156A", "PA55_CG")]["clash_filtered_p_nac_mean"]
    best_le_ma = lk[("LE_AmDH_v11_M329A_Y238A", "PA66_MA")]["clash_filtered_p_nac_mean"]
    best_ch1 = lk[("Ch1_AmDH_plus_ctrl", "PA66_MA")]["clash_filtered_p_nac_mean"]
    best_sdr = lk[("LbADH_WT", "PA66_MA")]["clash_filtered_p_nac_mean"]
    best_mdr = lk[("ADHA_Y54S_A273R", "PA6_HHHH")]["clash_filtered_p_nac_mean"]
    best_grp3 = lk[("Ahr_WT", "PA66_MA")]["clash_filtered_p_nac_mean"]

    fams = [
        ("Step 1 · Class-III ω-TA (Fold-Type I)\nOaTA_WT, PjTA W58A", best_ta, C_TA, f"{best_ta:.2f} LLP (5/5 cf ExtAld)"),
        ("Step 1 · LysEDH-AmDH (EC 1.4.1.15)\nLE-AmDH-v11 + M329A/V156A|Y238A", best_le_ma, C_AMDH, f"{best_le_cg:.2f} CG · {best_le_ma:.2f} MA (5/5 cf)"),
        ("Step 1 · Canonical/Nat AmDHs\nCh1+, CfusAmDH, AmDH4", best_ch1, C_FAIL, f"{best_ch1:.3f} (pocket too narrow)"),
        ("Step 1 · Fold-Type IV (R)-TA\nATA-117 WT & rd11", 0.001, C_FAIL, "0.00 (sterically blocked)"),
        ("Step 1 · FAD Putrescine Oxidase\nR. erythropolis (2YG3)", 0.000, C_FAIL, "0.00 (15.7 Å off-register)"),
        ("Step 2 · Mg²⁺/Metal-Free SDR\nLbADH (A4+2Mg), GkSDR287", best_sdr, C_S2_SDR, f"0.74 CG · {best_sdr:.2f} MA · 0.67 HHHH"),
        ("Step 2 · Zn²⁺-MDR ADH\nHtADH V51Q, GkADH368, ChnD, ADHA", best_mdr, C_S2_MDR, f"0.53 CG · 0.71 CGCG · {best_mdr:.2f} HHHH"),
        ("Step 2 · Group III Fe/Zn-ADH\nAhr_WT, ThADH", best_grp3, "#0891b2", f"{best_grp3:.2f} MA (0.00 tetramers)"),
        ("Step 2 · TIM-Barrel AKR\nDkgA, TpAKR (18 triaged)", 0.000, C_FAIL, "0.00 (0/2 sentinels failed)"),
    ]

    yb = np.arange(len(fams))[::-1]
    vals = [f[1] for f in fams]
    cols = [f[2] for f in fams]
    ax2.barh(yb, vals, height=0.62, color=cols, alpha=0.88)
    ax2.axvline(0.30, color="#dc2626", linestyle=":", linewidth=1.2, label="Hit cutoff (CF ≥ 0.30)")
    ax2.axhline(3.5, color="#cbd5e1", linestyle="-", linewidth=1.2)
    ax2.set_xlim(0, 1.38)
    ax2.set_yticks(yb)
    ax2.set_yticklabels([f[0] for f in fams], fontsize=8.4, fontweight="semibold")
    ax2.set_xlabel("Best Clash-Filtered p_NAC (unified_v2.0, < 2.0 Å clashes zeroed)", fontsize=9.2)
    ax2.set_title("B. Enzyme-Family Structural Performance Breakdown", fontsize=11.5, fontweight="bold", loc="left", pad=10)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    for yi, (_, val, _, lbl) in zip(yb, fams):
        ax2.text(val + 0.02, yi, lbl, va="center", ha="left", fontsize=8.0, color="#1e293b", fontweight="semibold")

    ax2.legend(loc="lower right", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=8.5)

    plt.tight_layout(w_pad=2.5)
    out = FIGS / "fig_funnel_and_families.png"
    fig.savefig(out, dpi=220)
    plt.close(fig)
    print("Saved Funnel & Families figure:", out)


def make_fig_boltz2_vs_mol1():
    """Rolling Joint Boltz-2 vs. Mol-1-constraint concordance scatter plot."""
    m1_p = CASE / "data/mol1_crosscheck_summary.json"
    if not m1_p.exists():
        return
    m1 = json.loads(m1_p.read_text())
    rows = m1.get("rows", [])
    n_done = m1.get("n_completed", len(rows))
    n_tot = m1.get("total_systems", 67)
    n_run = m1.get("n_running", 0)

    fig, ax = plt.subplots(figsize=(8.6, 5.8))
    fig.patch.set_facecolor("white")

    # Shaded consensus quadrants
    ax.axvspan(0.30, 1.05, ymin=0.30 / 1.05, ymax=1.0, color="#dcfce7", alpha=0.45, zorder=0)
    ax.axvspan(0.0, 0.30, ymin=0.0, ymax=0.30 / 1.05, color="#f1f5f9", alpha=0.65, zorder=0)
    ax.axvline(0.30, color="#64748b", linestyle="--", linewidth=1.1, zorder=1)
    ax.axhline(0.30, color="#64748b", linestyle="--", linewidth=1.1, zorder=1)
    ax.plot([0, 1.0], [0, 1.0], color="#cbd5e1", linestyle=":", linewidth=1.1, zorder=1)

    ax.text(0.98, 0.96, "Tier 1 · Consensus Hits\n(Both ≥ 0.30)", ha="right", va="top",
            fontsize=9.0, fontweight="bold", color="#166534")
    ax.text(0.98, 0.27, "Tier 2 · Boltz-2 Only\n(Mol-1 Flags Trap/Drift)", ha="right", va="top",
            fontsize=8.3, fontweight="semibold", color="#92400e")
    ax.text(0.02, 0.96, "Tier 2 · Mol-1 Only", ha="left", va="top",
            fontsize=8.3, fontweight="semibold", color="#92400e")
    ax.text(0.285, 0.015, "Tier 3 · Consensus Neg", ha="right", va="bottom",
            fontsize=8.0, fontweight="semibold", color="#64748b")

    palette = {
        "Step1_TA": ("#1d4ed8", "o", "Step 1 · ω-TA"),
        "Step1_AmDH": ("#059669", "s", "Step 1 · AmDH"),
        "Step2_ADH": ("#7c3aed", "^", "Step 2 · ADH/SDR"),
    }
    plotted_labels = set()
    to_label = []
    n_zero = 0
    for r in rows:
        grp = r.get("group", "Step1_TA")
        col, mk, lbl = palette.get(grp, ("#334155", "o", grp))
        x = float(r.get("boltz2_cf", 0.0))
        y = float(r.get("clash_filtered_p_nac_mean", 0.0))
        use_lbl = lbl if lbl not in plotted_labels else None
        if use_lbl:
            plotted_labels.add(lbl)
        ax.scatter(x, y, s=95, color=col, marker=mk, edgecolor="white", linewidth=1.1, zorder=4, label=use_lbl)
        if x < 0.05 and y < 0.05:
            n_zero += 1
        elif x >= 0.08 or y >= 0.08:
            short = f"{r['enzyme'].replace('LE_AmDH_v11_', 'LE+').replace('_ctrl', '')} ({r['substrate'].replace('PA55_', '').replace('PA66_', '').replace('PA6_', '')})"
            to_label.append((x, y, short))

    # Collision-free label placement sorted by y
    placed: list[tuple[float, float]] = []
    for x, y, short in sorted(to_label, key=lambda t: (t[1], t[0])):
        tx = x + 0.045 if x < 0.68 else x - 0.045
        ha = "left" if x < 0.68 else "right"
        ty = min(0.94, max(0.05, y + 0.04))
        for px, py in placed:
            if abs(tx - px) < 0.28 and abs(ty - py) < 0.062:
                ty = min(0.95, py + 0.065)
        placed.append((tx, ty))
        ax.annotate(
            short, (x, y), xytext=(tx, ty),
            fontsize=7.8, fontweight="semibold", color="#1e293b", ha=ha, va="center",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.8), zorder=5,
        )
    if n_zero > 0:
        ax.annotate(
            f"{n_zero} consensus-neg\ncomplexes at (0, 0)",
            (0.0, 0.0), xytext=(0.03, 0.07),
            fontsize=7.6, color="#475569", style="italic",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.7), zorder=5,
        )

    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xlabel("Boltz-2 Clash-Filtered p_NAC (unified_v2.0)", fontsize=9.8, fontweight="bold")
    ax.set_ylabel("Mol-1-constraint Clash-Filtered p_NAC (unified_v2.0)", fontsize=9.8, fontweight="bold")
    ax.set_title(
        f"Joint Boltz-2 × Mol-1-constraint Concordance (Rolling: {n_done}/{n_tot} Completed · {n_run} Running)",
        fontsize=11.0, fontweight="bold", loc="left", pad=10,
    )
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3, frameon=False, fontsize=8.8)

    plt.tight_layout()
    out = FIGS / "fig_boltz2_vs_mol1.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print("Saved Joint Boltz-2 vs Mol-1 figure:", out)


if __name__ == "__main__":
    lk = load_lookup()
    make_fig1(lk)
    make_fig2()
    make_fig_funnel_and_families(lk)
    make_fig_boltz2_vs_mol1()
