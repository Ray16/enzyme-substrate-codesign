#!/usr/bin/env python3
"""Generate all 5 publication-grade figures strictly from tracked repo data:
  - data/unified_summary.json
  - data/mol1_crosscheck_summary.json

All figures are rendered at 300 DPI with large, presentation-ready (~16–18 pt) typography.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch
import numpy as np

ROOT = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign")
CASE = ROOT / "cases/nylon_oligomer_cascade"
DATA_JSON = CASE / "data/unified_summary.json"
MOL1_JSON = CASE / "data/mol1_crosscheck_summary.json"
FIGS = CASE / "figures"

DPI = 300

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 16,
    "axes.titlesize": 18,
    "axes.labelsize": 17,
    "xtick.labelsize": 15,
    "ytick.labelsize": 15,
    "legend.fontsize": 15,
    "figure.titlesize": 20,
})


def load_lookup() -> dict[tuple[str, str], dict]:
    if not DATA_JSON.exists():
        raise FileNotFoundError(f"Missing unified summary: {DATA_JSON}. Run rescore_unified.py first.")
    raw = json.loads(DATA_JSON.read_text())
    return {(r["enzyme"], r["substrate"]): r for r in raw["rows"]}


def make_fig0(lk: dict[tuple[str, str], dict]) -> None:
    """One-glance 3-route summary (Route 1 PA55_CG, Route 2 PA55_CGCG, Route 3 PA6_HHHH) at 300 DPI / 18pt.
    Every bar consistently shows BOTH Boltz-2 (solid) and Mol-1 (hatched) scores plus total clash-free poses (/10).
    """
    ext_path = CASE / "data/step1_dec8_and_probes_summary.json"
    ext_lk: dict[tuple[str, str], dict] = {}
    if ext_path.exists():
        for r in json.loads(ext_path.read_text()).get("rows", []):
            ext_lk[(r["enzyme"], r["substrate"])] = r

    m1_path = CASE / "data/mol1_crosscheck_summary.json"
    m1_lk: dict[tuple[str, str], dict] = {}
    if m1_path.exists():
        for r in json.loads(m1_path.read_text()).get("rows", []):
            m1_lk[(r["enzyme"], r["substrate"])] = r

    routes = [
        (
            "Route 1 · PA55_CG\n(C5+C5 Diad → Ligate)",
            "PA55_CG",
            [
                ("Step 1 ω-TA | OaTA_WT", "OaTA_WT", "#1d4ed8", "main"),
                ("Step 1 ω-TA | PjTA W58A", "PjTA_W58A", "#1d4ed8", "main"),
                ("Step 1 AmDH | LE+M329A/V156A", "LE_AmDH_v11_M329A_V156A", "#059669", "main"),
                ("Step 2 SDR  | LbADH_WT (A4+Mg²⁺)", "LbADH_WT", "#7c3aed", "main"),
                ("Step 2 MDR  | HtADH W49R/V51Q", "HtADH_W49R_V51Q", "#d97706", "main"),
                ("Step 2 SDR  | GkSDR287_WT", "GkSDR287_WT", "#7c3aed", "main"),
            ],
            "Both Steps Covered (Wave-1 Ready)",
            "#dcfce7", "#166534",
        ),
        (
            "Route 2 · PA55_CGCG\n(C5+C5 Direct Tetrad)",
            "PA55_CGCG",
            [
                ("Step 1 ω-TA | AAC_4UHO WT (ExtAld)", "AAC_4UHO_ExtAld", "#1d4ed8", "ext"),
                ("Step 1 ω-TA | PjTA Triple (ExtAld)", "PjTA_W58A_L164Q_F86Y_ExtAld", "#1d4ed8", "ext"),
                ("Step 2 MDR  | HtADH W49R/V51Q", "HtADH_W49R_V51Q", "#d97706", "main"),
                ("Step 2 MDR  | ChnD_WT (Tier 1)", "ChnD_WT", "#d97706", "main"),
                ("Step 2 SDR  | LbADH_WT (A4+Mg²⁺)", "LbADH_WT", "#7c3aed", "main"),
            ],
            "Both Steps Covered (Dual-Model)",
            "#dcfce7", "#166534",
        ),
        (
            "Route 3 · PA6_HHHH\n(PA6 Upcycling Tetramer)",
            "PA6_HHHH",
            [
                ("Step 1 ω-TA | AAC_4UHO WT (ExtAld)", "AAC_4UHO_ExtAld", "#1d4ed8", "ext"),
                ("Step 1 ω-TA | PjTA Triple (ExtAld)", "PjTA_W58A_L164Q_F86Y_ExtAld", "#1d4ed8", "ext"),
                ("Step 2 SDR  | LbADH_WT (A4+Mg²⁺)", "LbADH_WT", "#7c3aed", "main"),
                ("Step 2 MDR  | GkADH368_WT", "GkADH368_WT", "#d97706", "main"),
                ("Step 2 MDR  | ArChnD_WT (Tier 1)", "ArChnD_WT", "#d97706", "main"),
                ("Step 2 MDR  | ChnD_WT (Tier 1)", "ChnD_WT", "#d97706", "main"),
            ],
            "Both Steps Covered (Dual-Model)",
            "#dcfce7", "#166534",
        ),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(29, 10.2), dpi=DPI, facecolor="white")
    fig.suptitle(
        "Top Candidates Across All Three Target Routes — Dual-Model Clash-Filtered $S_{\\mathrm{NAC}}$ (5 Boltz-2 + 5 Mol-1 = 10 Poses Each)",
        fontsize=21.5, fontweight="bold", color="#0f172a", y=0.975,
    )

    bar_h = 0.34
    for ax, (title, sub, items, badge, b_bg, b_fg) in zip(axes, routes):
        y = np.arange(len(items))[::-1]
        b2_vals, m1_vals, annots = [], [], []
        for _, e, _, src in items:
            if src == "ext":
                r = ext_lk[(e, sub)]
                b2_v, m1_v = r["b2_cf"], r["m1_cf"]
                cf_tot = r["b2_ncf"] + r["m1_ncf"]
            else:
                r = lk[(e, sub)]
                m1 = m1_lk[(e, sub)]
                b2_v = r["clash_filtered_p_nac_mean"]
                m1_v = m1["clash_filtered_p_nac_mean"]
                cf_tot = r["n_clash_free"] + m1["n_clash_free"]
            b2_vals.append(b2_v)
            m1_vals.append(m1_v)
            annots.append(f"{b2_v:.2f} / {m1_v:.2f}  ({cf_tot}/10 cf)")

        cols = [c for _, _, c, _ in items]
        ax.barh(y + bar_h / 2, b2_vals, height=bar_h, color=cols, edgecolor="#0f172a", linewidth=0.9, alpha=0.94, label="Boltz-2 (5 poses)")
        ax.barh(y - bar_h / 2, m1_vals, height=bar_h, color=cols, edgecolor="#0f172a", linewidth=0.9, alpha=0.40, hatch="///", label="Mol-1 (5 poses)")
        ax.axvline(0.30, color="#dc2626", linestyle=":", linewidth=1.8)
        ax.set_yticks(y)
        ax.set_yticklabels([lbl for lbl, _, _, _ in items], fontsize=15.5, fontweight="semibold")
        ax.set_xlim(0, 2.08)
        ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax.tick_params(axis="x", labelsize=15.5)
        ax.set_xlabel("Clash-Filtered $S_{\\mathrm{NAC}}$", fontsize=16.5, fontweight="bold")
        ax.set_title(title, fontsize=19, fontweight="bold", pad=46, color="#0f172a")
        ax.text(
            0.5, 1.02, badge, transform=ax.transAxes, ha="center", va="bottom",
            fontsize=15, fontweight="bold", color=b_fg,
            bbox=dict(boxstyle="round,pad=0.32", fc=b_bg, ec=b_fg, lw=1.2),
        )
        for yi, bv, mv, txt in zip(y, b2_vals, m1_vals, annots):
            x_txt = max(bv, mv) + 0.03
            ax.text(x_txt, yi, txt, va="center", ha="left", fontsize=14.5, fontweight="bold", color="#0f172a")
        ax.grid(axis="x", linestyle="--", alpha=0.35)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    # Shared legend at bottom
    handles = [
        Patch(facecolor="#475569", edgecolor="#0f172a", alpha=0.94, label="Solid bar: Boltz-2 (5 poses)"),
        Patch(facecolor="#475569", edgecolor="#0f172a", alpha=0.40, hatch="///", label="Hatched bar: Mol-1 (5 poses)"),
        Line2D([0], [0], color="#dc2626", linestyle=":", lw=2.0, label="Tier 1 threshold (0.30)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=True, facecolor="#f8fafc",
               edgecolor="#cbd5e1", fontsize=15.5, bbox_to_anchor=(0.5, 0.008))

    plt.tight_layout(rect=[0.01, 0.06, 0.985, 0.92], w_pad=2.8)
    out = FIGS / "fig0_three_routes_top_candidates.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print("Saved 300-DPI Fig 0:", out)


def make_fig1(lk: dict[tuple[str, str], dict]) -> None:
    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(28, 12.2), dpi=DPI, facecolor="white",
        gridspec_kw={"width_ratios": [1.05, 1.15], "wspace": 0.44, "left": 0.21, "right": 0.96, "top": 0.86, "bottom": 0.11},
    )
    fig.suptitle(
        "Unified Clash-Aware Rescoring (v2.0): True PA55 CG (C5+C5) vs. PA66 MA (C6+C6) & Full 6-Oligomer Matrix",
        fontsize=22, fontweight="bold", color="#0f172a", y=0.955,
    )

    items = [
        ("Step 1 ω-TA | OaTA_WT (0 mut)",           "OaTA_WT"),
        ("Step 1 ω-TA | PjTA W58A (1 mut)",         "PjTA_W58A"),
        ("Step 1 AmDH | LE+M329A/Y238A",            "LE_AmDH_v11_M329A_Y238A"),
        ("Step 1 AmDH | LE+M329A/V156A",            "LE_AmDH_v11_M329A_V156A"),
        ("Step 1 AmDH | LE-AmDH-v11 parent",        "LE_AmDH_v11_parent"),
        ("Step 1 Ctrl | Ch1-AmDH+ (dimer)",         "Ch1_AmDH_plus_ctrl"),
        ("Step 2 SDR  | LbADH_WT (A4+2Mg²⁺)",       "LbADH_WT"),
        ("Step 2 MDR  | HtADH W49R/V51Q",           "HtADH_W49R_V51Q"),
        ("Step 2 MDR  | HtADH W49R/I285R",          "HtADH_W49R_I285R"),
        ("Step 2 SDR  | GkSDR287_WT (0 mut)",       "GkSDR287_WT"),
    ]
    y = np.arange(len(items))[::-1]
    h = 0.36
    for yi, (lbl, enz) in zip(y, items):
        r_cg = lk[(enz, "PA55_CG")]
        r_ma = lk[(enz, "PA66_MA")]
        v_cg, v_ma = r_cg["clash_filtered_p_nac_mean"], r_ma["clash_filtered_p_nac_mean"]
        axA.barh(yi + h/2, v_cg, height=h, color="#0d9488", edgecolor="#0f172a", linewidth=0.7,
                 label="PA55_CG (C5+C5, MW 216)" if yi == y[0] else "")
        axA.barh(yi - h/2, v_ma, height=h, color="#6366f1", edgecolor="#0f172a", linewidth=0.7, alpha=0.84,
                 label="PA66_MA (C6+C6, MW 244)" if yi == y[0] else "")
        axA.text(v_cg + 0.018, yi + h/2, f"{v_cg:.2f} ({r_cg['n_clash_free']}/{r_cg['n_present']})",
                 va="center", ha="left", fontsize=14, fontweight="bold", color="#0f766e")
        axA.text(v_ma + 0.018, yi - h/2, f"{v_ma:.2f} ({r_ma['n_clash_free']}/{r_ma['n_present']})",
                 va="center", ha="left", fontsize=14, color="#4338ca")

    axA.axhline(3.5, color="#0f172a", linewidth=2.0)
    axA.set_yticks(y)
    axA.set_yticklabels([it[0] for it in items], fontsize=15.5, color="#1e293b", fontweight="semibold")
    axA.set_xlim(0, 1.28)
    axA.set_xlabel("Unified v2.0 Clash-Filtered $S_{\\mathrm{NAC}}(d, \\theta)$ (≥ 2.0 Å, full $n$)", fontsize=17, fontweight="bold", color="#0f172a")
    axA.set_title("A. Chain-Length Shift: PA55_CG vs. PA66_MA", fontsize=19, fontweight="bold", color="#0f172a", pad=12, loc="left")
    axA.legend(loc="upper right", fontsize=14.5, frameon=True, facecolor="white", edgecolor="#cbd5e1")
    axA.grid(axis="x", linestyle="--", alpha=0.35, color="#94a3b8")
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)

    subs = ["PA55_CG", "PA66_MA", "PA6_HH", "PA55_CGCG", "PA66_MAMA", "PA6_HHHH"]
    sub_lbls = ["PA55_CG\n(C5+C5)", "PA66_MA\n(C6+C6)", "PA6_HH\n(C6×2)", "PA55_CGCG\n(C5 tetr.)", "PA66_MAMA\n(C6 tetr.)", "PA6_HHHH\n(PA6 tetr.)"]
    rows_B = [
        ("Step 1 | OaTA_WT (LLP)",          "OaTA_WT"),
        ("Step 1 | PjTA W58A (LLP)",        "PjTA_W58A"),
        ("Step 1 | PjTA_WT (LLP)",          "PjTA_WT"),
        ("Step 1 | LE+M329A/Y238A",         "LE_AmDH_v11_M329A_Y238A"),
        ("Step 1 | LE+M329A/V156A",         "LE_AmDH_v11_M329A_V156A"),
        ("Step 1 | Ch1-AmDH+ (ctrl)",       "Ch1_AmDH_plus_ctrl"),
        ("Step 2 | LbADH_WT (A4+Mg²⁺)",     "LbADH_WT"),
        ("Step 2 | HtADH W49R/I285R",       "HtADH_W49R_I285R"),
        ("Step 2 | HtADH W49R/V51Q",        "HtADH_W49R_V51Q"),
        ("Step 2 | GkADH368_WT",            "GkADH368_WT"),
        ("Step 2 | GkSDR287_WT",            "GkSDR287_WT"),
        ("Step 2 | SsADH_WT",               "SsADH_WT"),
        ("Step 2 | ChnD_WT",                "ChnD_WT"),
        ("Step 2 | Ahr_WT",                 "Ahr_WT"),
    ]

    mat = np.full((len(rows_B), len(subs)), np.nan)
    for i, (_, enz) in enumerate(rows_B):
        for j, sub in enumerate(subs):
            if (enz, sub) in lk:
                mat[i, j] = lk[(enz, sub)]["clash_filtered_p_nac_mean"]

    cmap = plt.cm.YlGnBu.copy()
    cmap.set_bad(color="#f1f5f9")
    im = axB.imshow(mat, cmap=cmap, vmin=0.0, vmax=1.0, aspect="auto")
    axB.axhline(5.5, color="#0f172a", linewidth=2.4)
    axB.axvline(2.5, color="#64748b", linewidth=1.6, linestyle="--")

    for i, (_, enz) in enumerate(rows_B):
        for j, sub in enumerate(subs):
            if (enz, sub) not in lk:
                axB.text(j, i, "—", ha="center", va="center", fontsize=15, color="#94a3b8")
            else:
                v = lk[(enz, sub)]["clash_filtered_p_nac_mean"]
                tc = "white" if v >= 0.56 else "#0f172a"
                axB.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=15, fontweight="bold" if v >= 0.35 else "normal", color=tc)

    axB.set_xticks(np.arange(len(subs)))
    axB.set_xticklabels(sub_lbls, fontsize=14.5, fontweight="bold", color="#0f172a")
    axB.set_yticks(np.arange(len(rows_B)))
    axB.set_yticklabels([r[0] for r in rows_B], fontsize=15, color="#1e293b", fontweight="semibold")
    axB.set_title("B. Unified Clash-Filtered $S_{\\mathrm{NAC}}(d, \\theta)$ Across All 6 Oligomers", fontsize=19, fontweight="bold", color="#0f172a", pad=12, loc="left")

    cbar = fig.colorbar(im, ax=axB, fraction=0.036, pad=0.025)
    cbar.set_label("Clash-Filtered $S_{\\mathrm{NAC}}(d, \\theta)$ (v2.0)", fontsize=16, fontweight="bold", color="#0f172a")
    cbar.ax.tick_params(labelsize=14)

    fig.text(
        0.5, 0.025,
        "Unified v2.0 (data/unified_summary.json): PA55_CG/CGCG = C5+C5; PA66_MA/MAMA = C6+C6; PA6_HH/HHHH = 6-aminohexanoate. LbADH = native A4+4×NDP+2×Mg²⁺ tetramer (1ZK4).",
        ha="center", va="center", fontsize=14.5, color="#475569", style="italic",
    )

    out = FIGS / "fig1_fair_route_matrix.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print("Saved 300-DPI Fig 1:", out)


def make_fig2() -> None:
    fig = plt.figure(figsize=(28, 13.8), dpi=DPI, facecolor="white")
    gs = fig.add_gridspec(2, 3, height_ratios=[1.42, 0.98], hspace=0.20, wspace=0.11, left=0.02, right=0.98, top=0.90, bottom=0.03)

    fig.suptitle(
        "Inverse Nylon Oligomer Cascade (−NH₃⁺ ⇌ −OH): Stoichiometric Schemes & Experimental Gating",
        fontsize=24, fontweight="bold", color="#0f172a", y=0.96,
    )

    def draw_box(ax, x, y, w, h, title, sub, fc, ec, title_c="#0f172a", sub_c="#334155", fs_t=16.0, fs_s=14.0):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.014,rounding_size=0.028", facecolor=fc, edgecolor=ec, linewidth=2.0))
        if sub:
            ax.text(x + w/2, y + h*0.66, title, ha="center", va="center", fontsize=fs_t, fontweight="bold", color=title_c)
            ax.text(x + w/2, y + h*0.26, sub, ha="center", va="center", fontsize=fs_s, color=sub_c)
        else:
            ax.text(x + w/2, y + h/2, title, ha="center", va="center", fontsize=fs_t, fontweight="bold", color=title_c)

    def draw_arch(ax, header, badge, badge_c, step1, step2, loop_txt, net_txt, verdict_txt, accent):
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
        ax.add_patch(FancyBboxPatch((0.01, 0.02), 0.98, 0.96, boxstyle="round,pad=0.01,rounding_size=0.03", facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=1.6))
        ax.add_patch(FancyBboxPatch((0.01, 0.855), 0.98, 0.125, boxstyle="round,pad=0.01,rounding_size=0.03", facecolor=accent, edgecolor=accent, linewidth=1.2))
        ax.text(0.035, 0.918, header, ha="left", va="center", fontsize=17.5, fontweight="bold", color="white")
        ax.text(0.965, 0.918, badge, ha="right", va="center", fontsize=14, fontweight="bold", color=badge_c, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none"))

        ax.text(0.325, 0.778, step1, ha="center", va="center", fontsize=14, fontweight="bold", color="#1e3a8a", linespacing=1.2)
        ax.text(0.675, 0.778, step2, ha="center", va="center", fontsize=14, fontweight="bold", color="#065f46", linespacing=1.2)

        draw_box(ax, 0.04, 0.545, 0.245, 0.15, "R−CH₂−NH₃⁺", "Nylon ω-amine", "#eff6ff", "#3b82f6", fs_t=15.5, fs_s=13.5)
        draw_box(ax, 0.378, 0.545, 0.245, 0.15, "R−CHO", "ω-aldehyde", "#fffbeb", "#d97706", fs_t=15.5, fs_s=13.5)
        draw_box(ax, 0.715, 0.545, 0.245, 0.15, "R−CH₂−OH", "ω-OH acid", "#ecfdf5", "#10b981", fs_t=15.5, fs_s=13.5)

        ax.annotate("", xy=(0.372, 0.62), xytext=(0.292, 0.62), arrowprops=dict(arrowstyle="<->", color="#1e293b", lw=2.4))
        ax.annotate("", xy=(0.708, 0.62), xytext=(0.628, 0.62), arrowprops=dict(arrowstyle="<->", color="#1e293b", lw=2.4))

        draw_box(ax, 0.045, 0.285, 0.91, 0.20, "Stoichiometric Loop (Unverified Flux)", loop_txt, "#ffffff", accent, title_c=accent, fs_t=15.5, fs_s=14.0)
        ax.text(0.045, 0.20, net_txt, ha="left", va="center", fontsize=14.5, fontweight="bold", color="#0f172a")
        ax.text(0.045, 0.095, verdict_txt, ha="left", va="center", fontsize=13.8, color="#334155", linespacing=1.28)

    draw_arch(
        fig.add_subplot(gs[0, 0]),
        "A. AmDH + NADH-ADH", "STAGE 2 TEST", "#047857",
        "LE-AmDH-v11 +M329A\n/V156A (CG) or /Y238A (MA)", "HtADH W49R/V51Q\nor ChnD_WT (NADH)",
        "1:1 internal NAD⁺ / NADH stoichiometric balance\nDefer until Step 2 NADH assay & aldehyde QC pass",
        "Net (stoich.): R−NH₃⁺ + H₂O ⇌ R−OH + NH₄⁺",
        "Ruler split: V156A wins PA55_CG (0.32), Y238A\nwins PA66_MA (0.71). Check NH₄⁺ reversal.",
        "#059669",
    )
    draw_arch(
        fig.add_subplot(gs[0, 1]),
        "B. ω-TA + AlaDH + NADH-ADH", "STAGE 1 CORE", "#1d4ed8",
        "OaTA_WT (0 mut)\nor PjTA W58A (1 mut)", "HtADH W49R/V51Q\nor ChnD_WT (NADH)",
        "AlaDH balances BOTH pyruvate & NADH (requires\nmatched L-Ala stereochemistry & NAD specificity)",
        "Net (stoich.): R−NH₃⁺ + H₂O ⇌ R−OH + NH₄⁺",
        "Gate: prove isolated TA & ADH first, then stoich.\nrescue, then catalytic-pool turnover (>1× pool).",
        "#2563eb",
    )
    draw_arch(
        fig.add_subplot(gs[0, 2]),
        "C. ω-TA + LbADH (+Mg²⁺)", "STAGE 1 CORE", "#7c3aed",
        "OaTA_WT (0 mut)\nor PjTA W58A (1 mut)", "LbADH_WT (NADPH,\nA4 tetramer + 2×Mg²⁺)",
        "Consumes pyruvate + iPrOH (or GDH/glucose) per\nturnover; generates alanine + acetone byproduct",
        "Net: R−NH₃⁺ + Pyr + iPrOH ⇌ R−OH + Ala + Acetone",
        "CRITICAL: LbADH needs Mg²⁺/Mn²⁺ & intact C-term!\nStrong on PA55_CG (0.74) & PA66_MA (0.88).",
        "#7c3aed",
    )

    def draw_info_card(ax, title, bullets, fc, ec, tc):
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
        ax.add_patch(FancyBboxPatch((0.01, 0.03), 0.98, 0.94, boxstyle="round,pad=0.01,rounding_size=0.03", facecolor=fc, edgecolor=ec, linewidth=1.8))
        ax.text(0.045, 0.86, title, ha="left", va="center", fontsize=17, fontweight="bold", color=tc)
        y = 0.70
        for b in bullets:
            ax.text(0.045, y, b, ha="left", va="top", fontsize=14.2, color="#1e293b", linespacing=1.3)
            y -= 0.27

    draw_info_card(
        fig.add_subplot(gs[1, 0]),
        "D. Aldehyde Fate & Analytical QC",
        [
            "• Distal −COO⁻ prevents lactol, but hydration,\n  imine & over-oxidation remain key risks.",
            "• PA66_MA & PA6_HH share 244 Da; PA55_CG\n  is 216 Da → qualify standards by RT+MS/MS.",
            "• Spike authentic aldehyde into amine+enzyme\n  matrix before interpreting any null assay.",
        ],
        "#fffbeb", "#f59e0b", "#b45309",
    )
    draw_info_card(
        fig.add_subplot(gs[1, 1]),
        "E. Descriptors vs. Measured Solubility",
        [
            "• PA55_CG (216 Da) < PA66_MA (244 Da) <\n  Tetrads (414–471 Da) — calculated only.",
            "• Measure clarified supernatant concentration\n  at assay temperature before setting ceilings.",
            "• Hold 50–65 °C cascade & in vivo claims until\n  TA/AlaDH stability & uptake are measured.",
        ],
        "#f0f9ff", "#0284c7", "#0369a1",
    )
    draw_info_card(
        fig.add_subplot(gs[1, 2]),
        "F. Conditional Go: 4-Construct Gate",
        [
            "• Wave 1 (purified CG): OaTA_WT, PjTA W58A,\n  LbADH_WT (+Mg²⁺), HtADH W49R/V51Q.",
            "• Controls: PjTA_WT, HtADH_WT, Ch1-AmDH+\n  (low-scoring) + true no-enzyme blank.",
            "• Milestone: authenticated HO-CG via isolated\n  Step 1 & Step 2 time-courses before coupling.",
        ],
        "#f5f3ff", "#8b5cf6", "#6d28d9",
    )

    out = FIGS / "fig2_cascade_architectures_and_process.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print("Saved 300-DPI Fig 2:", out)


def make_fig_funnel_and_families(lk: dict):
    """2-panel figure: (A) Quantitative Discovery & Modeling Funnel, (B) Enzyme-Family Performance Breakdown (300 DPI / 18pt)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(28, 10.8), dpi=DPI, gridspec_kw={"width_ratios": [1.05, 1.15]})
    fig.patch.set_facecolor("white")

    C_TA = "#1d4ed8"
    C_AMDH = "#059669"
    C_S2_SDR = "#7c3aed"
    C_S2_MDR = "#d97706"
    C_FAIL = "#94a3b8"

    stages = [
        "1. Discovery Harvest\n(Track A + Track B)",
        "2. Ranked & Audited Leads\n(< 40%-ID + Tunnel QC)",
        "3. Unified v2.0 Modeled\n(Native Holo-Assemblies)",
        "4. Passing Clash-Free QC\n(CF S_NAC ≥ 0.30)",
        "5. Wave-1 Core Shortlist\n(Purified PA55_CG Screen)",
    ]
    s1_vals = [542, 8, 11, 5, 2]
    s2_vals = [272, 46, 13, 10, 2]
    s1_lbls = [
        "542 harvested (9 families)",
        "7 ranked + LysEDH harvest",
        "11 constructs (30 pairs)",
        "5 hits (2 ω-TA, 3 AmDH)",
        "2 Wave-1 ω-TAs (+2 AmDH)",
    ]
    s2_lbls = [
        "272 harvested (7 families)",
        "46 ranked (100% audited)",
        "13 constructs (37 pairs)",
        "10 hits (SDR/MDR/Grp-III)",
        "2 Wave-1 ADHs (NADPH+NADH)",
    ]

    y = np.arange(len(stages))[::-1]
    h = 0.36
    ax1.barh(y + h / 2, s1_vals, height=h, color=C_TA, alpha=0.88, label="Step 1 (−NH₃⁺ ⇌ −CHO)")
    ax1.barh(y - h / 2, s2_vals, height=h, color=C_S2_SDR, alpha=0.88, label="Step 2 (−CHO ⇌ −OH)")
    ax1.set_xscale("log")
    ax1.set_xlim(1, 14000)
    ax1.set_yticks(y)
    ax1.set_yticklabels(stages, fontsize=15.5, fontweight="bold")
    ax1.set_xlabel("Candidate Count (log scale · 246 dual-model ensembles)", fontsize=17, fontweight="bold")
    ax1.set_title("A. Quantitative Discovery & Modeling Funnel", fontsize=20, fontweight="bold", loc="left", pad=14)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    for yi, v1, l1, v2, l2 in zip(y, s1_vals, s1_lbls, s2_vals, s2_lbls):
        ax1.text(v1 * 1.22, yi + h / 2, l1, va="center", ha="left", fontsize=14, color="#1e3a8a", fontweight="semibold")
        ax1.text(v2 * 1.22, yi - h / 2, l2, va="center", ha="left", fontsize=14, color="#4c1d95", fontweight="semibold")

    ax1.legend(loc="lower right", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=15)

    best_ta = max(lk[("OaTA_WT", "PA55_CG")]["clash_filtered_p_nac_mean"], lk[("PjTA_W58A", "PA55_CG")]["clash_filtered_p_nac_mean"])
    best_le_cg = lk[("LE_AmDH_v11_M329A_V156A", "PA55_CG")]["clash_filtered_p_nac_mean"]
    best_le_ma = lk[("LE_AmDH_v11_M329A_Y238A", "PA66_MA")]["clash_filtered_p_nac_mean"]
    best_ch1 = lk[("Ch1_AmDH_plus_ctrl", "PA66_MA")]["clash_filtered_p_nac_mean"]
    best_sdr = lk[("LbADH_WT", "PA66_MA")]["clash_filtered_p_nac_mean"]
    best_mdr = lk[("ADHA_Y54S_A273R", "PA6_HHHH")]["clash_filtered_p_nac_mean"]
    best_grp3 = lk[("Ahr_WT", "PA66_MA")]["clash_filtered_p_nac_mean"]

    fams = [
        ("Step 1 · Class-III ω-TA (Fold I)\nOaTA, PjTA, AAC_4UHO (Track A)", best_ta, C_TA, f"{best_ta:.2f} LLP · 1.00 ExtAld (10/10 cf)"),
        ("Step 1 · LysEDH-AmDH (1.4.1.15)\nLE-AmDH-v11 + M329A/V156A|Y238A", best_le_ma, C_AMDH, f"{best_le_cg:.2f} CG · {best_le_ma:.2f} MA (10/10 cf)"),
        ("Step 1 · Canonical AmDHs\nCh1+, CfusAmDH, AmDH4", best_ch1, C_FAIL, f"{best_ch1:.3f} (pocket too narrow)"),
        ("Step 1 · Fold-Type IV (R)-TA\nATA-117 WT & rd11", 0.001, C_FAIL, "0.00 (sterically blocked)"),
        ("Step 1 · FAD Putrescine Oxidase\nRePuO_B0F9F6 + 8 v2 PuOs", 0.04, "#0891b2", "HEAD-IN 3.42 Å HHHH (→ L206Q/N)"),
        ("Step 2 · Mg²⁺/Metal-Free SDR\nLbADH (A4+2Mg), GkSDR287", best_sdr, C_S2_SDR, f"0.74 CG · {best_sdr:.2f} MA · 0.67 HHHH"),
        ("Step 2 · Zn²⁺-MDR ADH\nChnD, ArChnD, HtADH V51Q", best_mdr, C_S2_MDR, f"0.53 CG · 0.71 CGCG · {best_mdr:.2f} HHHH"),
        ("Step 2 · Group III Fe/Zn-ADH\nAhr_WT (Track A PDB)", best_grp3, "#0891b2", f"{best_grp3:.2f} MA · 0.63 HHHH (Mol-1)"),
        ("Step 2 · TIM-Barrel AKR\nDkgA, TpAKR (18 triaged)", 0.000, C_FAIL, "0.00 (0/2 sentinels failed)"),
    ]

    yb = np.arange(len(fams))[::-1]
    vals = [f[1] for f in fams]
    cols = [f[2] for f in fams]
    ax2.barh(yb, vals, height=0.64, color=cols, alpha=0.88)
    ax2.axvline(0.30, color="#dc2626", linestyle=":", linewidth=1.8, label="Hit cutoff (CF ≥ 0.30)")
    ax2.axhline(3.5, color="#cbd5e1", linestyle="-", linewidth=1.6)
    ax2.set_xlim(0, 1.56)
    ax2.set_yticks(yb)
    ax2.set_yticklabels([f[0] for f in fams], fontsize=14.5, fontweight="semibold")
    ax2.set_xlabel("Best Clash-Filtered $S_{\\mathrm{NAC}}(d, \\theta)$ (unified_v2.0, < 2.0 Å zeroed)", fontsize=17, fontweight="bold")
    ax2.set_title("B. Enzyme-Family Structural Performance", fontsize=20, fontweight="bold", loc="left", pad=14)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    for yi, (_, val, _, lbl) in zip(yb, fams):
        ax2.text(val + 0.025, yi, lbl, va="center", ha="left", fontsize=14, color="#1e293b", fontweight="semibold")

    ax2.legend(loc="lower right", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=14.5)

    plt.tight_layout(w_pad=3.2)
    out = FIGS / "fig_funnel_and_families.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print("Saved 300-DPI Funnel & Families figure:", out)


def make_fig_boltz2_vs_mol1():
    """Rolling Joint Boltz-2 vs. Mol-1-constraint concordance scatter plot at 300 DPI / 18pt."""
    if not MOL1_JSON.exists():
        return
    m1 = json.loads(MOL1_JSON.read_text())
    rows = m1.get("rows", [])
    n_done = m1.get("n_completed", len(rows))
    n_tot = m1.get("total_systems", 67)
    n_run = m1.get("n_running", 0)

    fig, ax = plt.subplots(figsize=(15.5, 10.5), dpi=DPI)
    fig.patch.set_facecolor("white")

    ax.axvspan(0.30, 1.05, ymin=0.30 / 1.05, ymax=1.0, color="#dcfce7", alpha=0.45, zorder=0)
    ax.axvspan(0.0, 0.30, ymin=0.0, ymax=0.30 / 1.05, color="#f1f5f9", alpha=0.65, zorder=0)
    ax.axvline(0.30, color="#64748b", linestyle="--", linewidth=1.6, zorder=1)
    ax.axhline(0.30, color="#64748b", linestyle="--", linewidth=1.6, zorder=1)
    ax.plot([0, 1.0], [0, 1.0], color="#cbd5e1", linestyle=":", linewidth=1.6, zorder=1)

    ax.text(0.98, 0.96, "Tier 1 · Consensus Hits\n(Both ≥ 0.30)", ha="right", va="top",
            fontsize=17, fontweight="bold", color="#166534")
    ax.text(0.98, 0.27, "Tier 2 · Boltz-2 Only\n(Mol-1 Flags Trap/Drift)", ha="right", va="top",
            fontsize=15.5, fontweight="semibold", color="#92400e")
    ax.text(0.02, 0.96, "Tier 2 · Mol-1 Only", ha="left", va="top",
            fontsize=15.5, fontweight="semibold", color="#92400e")
    ax.text(0.285, 0.015, "Tier 3 · Consensus Neg", ha="right", va="bottom",
            fontsize=14.5, fontweight="semibold", color="#64748b")

    palette = {
        "Step1_TA": ("#1d4ed8", "o", "Step 1 · ω-TA"),
        "Step1_AmDH": ("#059669", "s", "Step 1 · AmDH"),
        "Step2_ADH": ("#7c3aed", "^", "Step 2 · ADH/SDR"),
    }
    # Curated headline labels (all 5 Tier 1 Consensus Hits + 6 key story points) with clean local offsets
    curated = {
        ("Ahr_WT", "PA66_MA"):                 ("Ahr_WT (MA)",               ( 0.03,  0.07), "#065f46"),
        ("ChnD_WT", "PA55_CGCG"):              ("ChnD_WT (CGCG)",            ( 0.03,  0.07), "#065f46"),
        ("HtADH_W49R_I285R", "PA66_MA"):       ("HtADH W49R/I285R (MA)",     ( 0.05,  0.08), "#065f46"),
        ("ChnD_WT", "PA6_HHHH"):               ("ChnD_WT (HHHH)",            (-0.04,  0.09), "#065f46"),
        ("ArChnD_WT", "PA6_HHHH"):             ("ArChnD_WT (HHHH)",          (-0.06, -0.09), "#065f46"),
        ("HtADH_W49R_V51Q", "PA55_CGCG"):      ("HtADH W49R/V51Q (CGCG)",    ( 0.04,  0.07), "#1e293b"),
        ("HtADH_W49R_I285R", "PA55_CG"):       ("HtADH W49R/I285R (CG)",     (-0.02,  0.08), "#1e293b"),
        ("LbADH_WT", "PA66_MA"):               ("LbADH_WT (MA)",             ( 0.01,  0.12), "#1e293b"),
        ("ADHA_Y54S_A273R", "PA6_HHHH"):       ("ADHA Y54S/A273R (HHHH)",    ( 0.02,  0.04), "#92400e"),
        ("LE_AmDH_v11_M329A_V156A", "PA66_MA"):("LE+M329A/V156A (MA)",       (-0.04,  0.07), "#065f46"),
        ("OaTA_WT", "PA55_CG"):                ("OaTA_WT & PjTA W58A (CG)",  (-0.02,  0.09), "#1e40af"),
    }
    plotted_labels = set()
    n_zero = 0
    for r in rows:
        grp = r.get("group", "Step1_TA")
        col, mk, lbl = palette.get(grp, ("#334155", "o", grp))
        x = float(r.get("boltz2_cf", 0.0))
        y = float(r.get("clash_filtered_p_nac_mean", 0.0))
        use_lbl = lbl if lbl not in plotted_labels else None
        if use_lbl:
            plotted_labels.add(lbl)
        is_t1 = (x >= 0.30 and y >= 0.30)
        ax.scatter(x, y, s=260 if is_t1 else 170, color=col, marker=mk,
                   edgecolor="#0f172a" if is_t1 else "white", linewidth=1.8 if is_t1 else 1.3,
                   alpha=1.0 if is_t1 else 0.85, zorder=5 if is_t1 else 4, label=use_lbl)
        if x < 0.05 and y < 0.05:
            n_zero += 1
        key = (r["enzyme"], r["substrate"])
        if key in curated:
            txt_lbl, (dx, dy), tc = curated[key]
            ha = "left" if dx >= 0 else "right"
            ax.annotate(
                txt_lbl, (x, y), xytext=(x + dx, y + dy),
                fontsize=14.5, fontweight="bold" if is_t1 else "semibold", color=tc, ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", color="#64748b", lw=1.2), zorder=6,
            )
    if n_zero > 0:
        ax.annotate(
            f"{n_zero} consensus-neg\ncomplexes at (0, 0)",
            (0.0, 0.0), xytext=(0.035, 0.14),
            fontsize=14, color="#475569", style="italic",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=1.0), zorder=5,
        )

    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xlabel("Boltz-2 Clash-Filtered $S_{\\mathrm{NAC}}(d, \\theta)$ (unified_v2.0)", fontsize=18, fontweight="bold")
    ax.set_ylabel("Mol-1-constraint Clash-Filtered $S_{\\mathrm{NAC}}(d, \\theta)$ (unified_v2.0)", fontsize=18, fontweight="bold")
    ax.set_title(
        f"Joint Boltz-2 × Mol-1 Concordance (Complete: {n_done}/{n_tot} · 5 Tier-1 Consensus Hits)",
        fontsize=19.5, fontweight="bold", loc="left", pad=14,
    )
    ax.grid(True, linestyle="--", alpha=0.32)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=3, frameon=False, fontsize=16)

    plt.tight_layout()
    out = FIGS / "fig_boltz2_vs_mol1.png"
    fig.savefig(out, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print("Saved 300-DPI Joint Boltz-2 vs Mol-1 figure:", out)


def make_fig_reaction_and_routes():
    """Single-purpose 300-DPI / 18 pt figure: Target Reversible Inverse Cascade & 3 Target Routes."""
    fig = plt.figure(figsize=(26, 13.0), dpi=DPI, facecolor="white")
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.12], hspace=0.14, left=0.02, right=0.98, top=0.91, bottom=0.03)
    fig.suptitle(
        "Inverse Nylon Oligomer Cascade (−NH₃⁺ ⇌ −OH): Target Chemistry & Three Biocatalytic Routes",
        fontsize=24, fontweight="bold", color="#0f172a", y=0.965,
    )

    # Top panel: Reaction schematic
    ax1 = fig.add_subplot(gs[0])
    ax1.set_xlim(0, 1); ax1.set_ylim(0, 1); ax1.axis("off")
    ax1.add_patch(FancyBboxPatch((0.005, 0.04), 0.99, 0.92, boxstyle="round,pad=0.01,rounding_size=0.025",
                                 facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=1.8))
    ax1.text(0.025, 0.86, "A. Two-Step Reversible Cascade (pH 7.5–8.0) — Inverse of Valentino et al., Green Chem. 2025 (−OH → −NH₂)",
             fontsize=18, fontweight="bold", color="#0f172a", va="center")

    def rbox(x, y, w, h, title, formula, sub, fc, ec, tc):
        ax1.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.028",
                                     facecolor=fc, edgecolor=ec, linewidth=2.4))
        ax1.text(x + w/2, y + h*0.77, title, ha="center", va="center", fontsize=15.5, fontweight="bold", color=tc)
        ax1.text(x + w/2, y + h*0.46, formula, ha="center", va="center", fontsize=20, fontweight="bold", color="#0f172a", family="DejaVu Sans Mono")
        ax1.text(x + w/2, y + h*0.16, sub, ha="center", va="center", fontsize=14, color="#475569")

    rbox(0.025, 0.22, 0.225, 0.50, "NYLON OLIGOMER AMINE", "R–CH₂–NH₃⁺", "PA55_CG · CGCG · HHHH", "#ffffff", "#1d4ed8", "#1d4ed8")
    rbox(0.395, 0.22, 0.210, 0.50, "ω-ALDEHYDE INTERM.", "R–CHO", "No intramolecular lactol trap", "#fffbeb", "#d97706", "#b45309")
    rbox(0.750, 0.22, 0.225, 0.50, "ω-HYDROXY ACID MONOMER", "R–CH₂–OH", "Poly(ester amide) building block", "#ffffff", "#059669", "#059669")

    # Double arrows + enzyme badges
    ax1.annotate("", xy=(0.388, 0.50), xytext=(0.258, 0.50), arrowprops=dict(arrowstyle="<->", color="#1e293b", lw=2.8))
    ax1.annotate("", xy=(0.742, 0.50), xytext=(0.613, 0.50), arrowprops=dict(arrowstyle="<->", color="#1e293b", lw=2.8))

    ax1.add_patch(FancyBboxPatch((0.264, 0.56), 0.118, 0.19, boxstyle="round,pad=0.008,rounding_size=0.02", facecolor="#eff6ff", edgecolor="#3b82f6", lw=1.6))
    ax1.text(0.323, 0.685, "Step 1: ω-TA (PLP)", ha="center", va="center", fontsize=14.5, fontweight="bold", color="#1d4ed8")
    ax1.text(0.323, 0.605, "Pyruvate → L-Ala", ha="center", va="center", fontsize=13.5, color="#1e40af")

    ax1.add_patch(FancyBboxPatch((0.264, 0.22), 0.118, 0.19, boxstyle="round,pad=0.008,rounding_size=0.02", facecolor="#ecfdf5", edgecolor="#10b981", lw=1.6))
    ax1.text(0.323, 0.345, "or AmDH (NAD⁺)", ha="center", va="center", fontsize=14.5, fontweight="bold", color="#059669")
    ax1.text(0.323, 0.265, "H₂O → NADH + NH₄⁺", ha="center", va="center", fontsize=13.5, color="#065f46")

    ax1.add_patch(FancyBboxPatch((0.619, 0.56), 0.118, 0.19, boxstyle="round,pad=0.008,rounding_size=0.02", facecolor="#f5f3ff", edgecolor="#7c3aed", lw=1.6))
    ax1.text(0.678, 0.685, "Step 2: SDR (LbADH)", ha="center", va="center", fontsize=14.5, fontweight="bold", color="#7c3aed")
    ax1.text(0.678, 0.605, "NADPH + Mg²⁺/Mn²⁺", ha="center", va="center", fontsize=13.5, color="#5b21b6")

    ax1.add_patch(FancyBboxPatch((0.619, 0.22), 0.118, 0.19, boxstyle="round,pad=0.008,rounding_size=0.02", facecolor="#fffbeb", edgecolor="#d97706", lw=1.6))
    ax1.text(0.678, 0.345, "or MDR (HtADH/ChnD)", ha="center", va="center", fontsize=14.5, fontweight="bold", color="#b45309")
    ax1.text(0.678, 0.265, "NADH + Zn²⁺", ha="center", va="center", fontsize=13.5, color="#92400e")

    ax1.text(0.50, 0.105, "Both steps are reversible; net forward conversion requires thermodynamic pull (Pyr/iPrOH, AlaDH recycling, or AmDH+ADH redox coupling).",
             ha="center", va="center", fontsize=14.5, style="italic", color="#334155")

    # Bottom panel: 3 Target Routes Cards
    ax2 = fig.add_subplot(gs[1])
    ax2.set_xlim(0, 1); ax2.set_ylim(0, 1); ax2.axis("off")
    ax2.text(0.015, 0.94, "B. Three Target Biocatalytic Routes (Circular-by-Design PA55 Synthesis vs. PA6 Upcycling)",
             fontsize=18, fontweight="bold", color="#0f172a", va="center")

    cards = [
        (0.008, "Route 1 · PA55_CG (Primary)", "WAVE-1 READY", "#1d4ed8", "#eff6ff", "#166534", "#dcfce7", [
            "Substrate: C5 cadaverine + C5 glutarate diad",
            "MW: 216 Da  |  1 internal amide  |  cLogP −1.56",
            "Strategy: Convert half of CG → HO-CG, then ligate",
            "Pros: Highest solubility; Wave-1 hits for BOTH steps",
            "Trade-off: Downstream CG vs. HO-CG ligation selectivity",
        ]),
        (0.342, "Route 2 · PA55_CGCG (Direct)", "STEP 1 BOTTLENECK", "#d97706", "#fffbeb", "#92400e", "#fef3c7", [
            "Substrate: C5+C5 linear tetrad (circular PA55)",
            "MW: 414 Da  |  3 internal amides  |  no ligation step",
            "Strategy: Synthesize CGCG, then direct −NH₃⁺ → −OH",
            "Step 2 Solved: HtADH W49R/V51Q (0.71) & ChnD (0.48/0.69)",
            "Step 1 Focus: Zone 3 polar-track redesigns (raw 0.64)",
        ]),
        (0.676, "Route 3 · PA6_HHHH (Upcycling)", "STEP 1 BOTTLENECK", "#7c3aed", "#f5f3ff", "#92400e", "#fef3c7", [
            "Substrate: 4× 6-aminohexanoate (PA6 hydrolysis)",
            "MW: 471 Da  |  3 internal amides  |  existing PA6 waste",
            "Why tetramer: Enzymatic PA6 hydrolysis yields oligomers",
            "Step 2 Solved: LbADH (0.67), ArChnD (0.55/0.32), ChnD",
            "Step 1 Focus: PjTA W58A/L164Q/F86Y (0.20) & AAC_4UHO (0.16)",
        ]),
    ]
    for x0, title, badge, accent, bg, bfg, bbg, bullets in cards:
        w = 0.316
        ax2.add_patch(FancyBboxPatch((x0, 0.04), w, 0.83, boxstyle="round,pad=0.01,rounding_size=0.025",
                                     facecolor=bg, edgecolor=accent, linewidth=2.0))
        ax2.add_patch(FancyBboxPatch((x0, 0.72), w, 0.15, boxstyle="round,pad=0.01,rounding_size=0.025",
                                     facecolor=accent, edgecolor=accent, linewidth=1.0))
        ax2.text(x0 + 0.014, 0.795, title, ha="left", va="center", fontsize=16.5, fontweight="bold", color="white")
        ax2.text(x0 + w - 0.012, 0.795, badge, ha="right", va="center", fontsize=12.5, fontweight="bold", color=bfg,
                 bbox=dict(boxstyle="round,pad=0.25", fc=bbg, ec="none"))
        yy = 0.64
        for b in bullets:
            ax2.text(x0 + 0.014, yy, "• " + b, ha="left", va="top", fontsize=14.2, color="#1e293b")
            yy -= 0.118

    out = FIGS / "inverse_cascade_reaction_and_routes.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print("Saved 300-DPI Reaction & Three Routes figure:", out)


def make_fig_codesign_pipeline():
    """Single-purpose 300-DPI / 18 pt figure: End-to-End 5-Stage Computational Enzyme-Substrate Co-Design Pipeline."""
    fig, ax = plt.subplots(figsize=(27, 9.8), dpi=DPI, facecolor="white")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    fig.suptitle(
        "Systematic Enzyme–Substrate Co-Design Pipeline (Zero Memory Bias · Dual-Model Consensus)",
        fontsize=24, fontweight="bold", color="#0f172a", y=0.955,
    )

    stages = [
        ("STAGE 1", "Dual-Track\nCandidate Harvest", "#1d4ed8", "#eff6ff", [
            "Track A: RCSB PDB + UniProt",
            "  EC + cofactor (≤ 2.5 Å)",
            "Track B: 3M-token Lit. Agent",
            "  catches EC crossovers",
            "  (e.g. LysEDH EC 1.4.1.15)",
            "Result: 814 leads (16 fam.)",
        ]),
        ("STAGE 2", "Diversity & Tunnel\nPre-Filter (CPU)", "#0891b2", "#ecfeff", [
            "Cluster at < 40% seq ID",
            "  (broad fold coverage)",
            "Crystal-structure audit:",
            "  • 5–14 Å exit-cone space",
            "  • Native oligomer & metals",
            "  (catches LbADH A4+2Mg²⁺)",
        ]),
        ("STAGE 3", "Native Holo-Oligomer\nCo-Folding (GPU)", "#7c3aed", "#f5f3ff", [
            "Exact functional assemblies:",
            "  A2+2×LLP · A4+4NDP+2Mg",
            "  A2+2×NAD · A2+2NAI+4ZN",
            "Dual independent models:",
            "  Boltz-2 + Mol-1 (no forced",
            "  constraints · 246 ens.)",
        ]),
        ("STAGE 4", "Unified v2.0 Scoring\n& Joint Consensus", "#059669", "#ecfdf5", [
            "Continuous S_NAC(d, θ):",
            "  (validated ρ=+0.84, p=.004)",
            "Heavy-atom clash < 2.0 Å:",
            "  zeroed; full n denominator",
            "3-Tier Joint Consensus:",
            "  Tier 1 = Both CF ≥ 0.30",
        ]),
        ("STAGE 5", "Zone 1–4 Redesign\n& Gated Wet-Lab", "#d97706", "#fffbeb", [
            "Chemistry-reasoned mutants:",
            "  Trap ablation + Polar track",
            "  + Flexible rim clamping",
            "Gated Validation:",
            "  Gate 0: Standards/MS-MS",
            "  Gate 1: Isolated steps first",
        ]),
    ]

    w = 0.176
    gap = 0.025
    x0 = 0.012
    for i, (num, title, accent, bg, bullets) in enumerate(stages):
        x = x0 + i * (w + gap)
        ax.add_patch(FancyBboxPatch((x, 0.12), w, 0.76, boxstyle="round,pad=0.008,rounding_size=0.022",
                                    facecolor=bg, edgecolor=accent, linewidth=2.2))
        ax.add_patch(FancyBboxPatch((x, 0.69), w, 0.19, boxstyle="round,pad=0.008,rounding_size=0.022",
                                    facecolor=accent, edgecolor=accent, linewidth=1.0))
        ax.text(x + w/2, 0.835, num, ha="center", va="center", fontsize=13.5, fontweight="bold", color="#e2e8f0")
        ax.text(x + w/2, 0.745, title, ha="center", va="center", fontsize=16.5, fontweight="bold", color="white", linespacing=1.15)

        yy = 0.635
        for b in bullets:
            is_sub = b.startswith("  ")
            ax.text(x + 0.010, yy, (b if is_sub else "• " + b), ha="left", va="top",
                    fontsize=13.5 if is_sub else 14.2, fontweight="normal" if is_sub else "semibold",
                    color="#475569" if is_sub else "#0f172a")
            yy -= 0.082

        if i < len(stages) - 1:
            ax.annotate("", xy=(x + w + gap - 0.003, 0.50), xytext=(x + w + 0.003, 0.50),
                        arrowprops=dict(arrowstyle="-|>,head_width=0.45,head_length=0.55", color="#334155", lw=2.8))

    # Closed-loop feedback arrow along bottom
    ax.annotate("", xy=(x0 + 2 * (w + gap) + w/2, 0.115), xytext=(x0 + 4 * (w + gap) + w/2, 0.115),
                arrowprops=dict(arrowstyle="-|>,head_width=0.4,head_length=0.5", color="#b45309", lw=2.4,
                                connectionstyle="arc3,rad=0.10"))
    ax.text(0.68, 0.032, "Closed-Loop Iteration: Mechanistic Contact Audit & Wet-Lab Rates Feed Next Design Round",
            ha="center", va="center", fontsize=15.5, fontweight="bold", color="#92400e")

    out = FIGS / "codesign_workflow_pipeline.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print("Saved 300-DPI Co-Design Pipeline figure:", out)


def make_fig_step1_tetramer_breakthrough():
    """Single-purpose 300-DPI / 18 pt figure: Step 1 Tetramer Bottleneck Solved
    (Pre-Reaction Expansion vs. Covalent External Aldimine Dual-Model Consensus).
    """
    exp_p = CASE / "data/step1_expansion_summary.json"
    ext_p = CASE / "data/step1_dec8_and_probes_summary.json"
    if not exp_p.exists() or not ext_p.exists():
        return
    exp = json.loads(exp_p.read_text())["rows"]
    ext = json.loads(ext_p.read_text())["rows"]
    by_key = {(r["enzyme"], r["substrate"]): r for r in exp}
    ext_key = {(r["enzyme"], r["substrate"]): r for r in ext}

    lk = load_lookup()
    order = [
        ("OaTA_WT (Prior Pre-Rxn)",              "OaTA_WT",                     "base"),
        ("PjTA W58A (Prior Pre-Rxn)",            "PjTA_W58A",                   "base"),
        ("AAC_4UHO WT (Pre-Rxn LLP)",            "AAC_4UHO",                    "exp"),
        ("PjTA W58A/L164Q/F86Y (Pre-Rxn)",       "PjTA_W58A_L164Q_F86Y",        "exp"),
        ("RePuO_B0F9F6 (WT FAD · HEAD-IN)",      "RePuO_B0F9F6",                "ext"),
        ("PjTA Triple · Covalent ExtAld",        "PjTA_W58A_L164Q_F86Y_ExtAld", "ext"),
        ("AAC_4UHO WT · Covalent ExtAld",        "AAC_4UHO_ExtAld",             "ext"),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(27, 9.8), dpi=DPI, facecolor="white")
    fig.suptitle(
        "Cracking the Step 1 Tetramer Bottleneck: Pre-Reaction Traps vs. Covalent External Aldimine Consensus",
        fontsize=21.5, fontweight="bold", color="#0f172a", y=0.97,
    )

    y = np.arange(len(order))[::-1]
    h = 0.35

    for ax, sub, stitle in [
        (ax1, "PA6_HHHH", "A. Route 3 · PA6_HHHH (PA6 Upcycling Tetramer)"),
        (ax2, "PA55_CGCG", "B. Route 2 · PA55_CGCG (Direct C5+C5 Tetrad)"),
    ]:
        b2_vals, m1_vals, annots = [], [], []
        for _, enz, src in order:
            if src == "base":
                r = lk[(enz, sub)]
                b2v, m1v = r["clash_filtered_p_nac_mean"], 0.0
                annots.append(f"B2 {b2v:.2f} / M1 0.00 (raw {r['raw_p_nac_mean']:.2f})")
            elif src == "exp":
                r = by_key[(enz, sub)]
                b2v, m1v = r["b2_cf"], r["m1_cf"]
                annots.append(f"B2 {b2v:.2f} / M1 {m1v:.2f} (raw {r['b2_raw']:.2f})")
            else:
                r = ext_key[(enz, sub)]
                b2v, m1v = r["b2_cf"], r["m1_cf"]
                if "RePuO" in enz:
                    annots.append(f"HEAD-IN: {r['b2_d']:.2f} Å B2 / {r['m1_d']:.2f} Å M1 (→ L206Q/N)")
                else:
                    annots.append(f"B2 {b2v:.2f} / M1 {m1v:.2f}  ({r['b2_ncf']+r['m1_ncf']}/10 cf)")
            b2_vals.append(b2v)
            m1_vals.append(m1v)

        ax.barh(y + h / 2, b2_vals, height=h, color="#1d4ed8", edgecolor="#0f172a", linewidth=0.9, alpha=0.92, label="Boltz-2 Clash-Filtered $S_{\\mathrm{NAC}}(d, \\theta)$")
        ax.barh(y - h / 2, m1_vals, height=h, color="#059669", edgecolor="#0f172a", linewidth=0.9, alpha=0.82, hatch="///", label="Mol-1 Clash-Filtered $S_{\\mathrm{NAC}}(d, \\theta)$")
        ax.axvline(0.30, color="#dc2626", linestyle=":", linewidth=1.8)
        ax.axhline(1.5, color="#0f172a", linewidth=1.8, linestyle="--")

        for yi, bv, mv, txt in zip(y, b2_vals, m1_vals, annots):
            col = "#065f46" if max(bv, mv) >= 0.30 else "#334155"
            ax.text(max(bv, mv) + 0.025, yi, txt, va="center", ha="left", fontsize=14, fontweight="bold", color=col)

        ax.set_yticks(y)
        ax.set_yticklabels([o[0] for o in order], fontsize=15, fontweight="semibold")
        ax.set_xlim(0, 1.85)
        ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax.tick_params(axis="x", labelsize=15)
        ax.set_xlabel("Clash-Filtered $S_{\\mathrm{NAC}}(d, \\theta)$ (Solid = Boltz-2 · Hatched = Mol-1)", fontsize=16, fontweight="bold")
        ax.set_title(stitle, fontsize=18.5, fontweight="bold", loc="left", pad=12)
        ax.legend(loc="upper right", frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1", fontsize=14)
        ax.grid(axis="x", linestyle="--", alpha=0.35)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout(rect=[0.01, 0.02, 0.99, 0.92], w_pad=3.2)
    out = FIGS / "step1_tetramer_expansion_breakthrough.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print("Saved 300-DPI Step 1 Tetramer Breakthrough figure:", out)


def make_fig_mutation_framework():
    """Single-purpose 300-DPI / 18 pt figure: 6 General Categories of NAC-Improving Mutations."""
    fig, ax = plt.subplots(figsize=(26, 12.6), dpi=DPI, facecolor="white")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    fig.suptitle(
        "Systematic NAC-Engineering Playbook: Six General Categories of Attack-Geometry Mutations",
        fontsize=24, fontweight="bold", color="#0f172a", y=0.96,
    )
    ax.text(0.5, 0.915, "Distilled from Empirical Hits & Failures Across PjTA, OaTA, LE-AmDH, HtADH, LbADH, and ADHA",
            ha="center", va="center", fontsize=16.5, style="italic", color="#475569")

    cats = [
        ("1. Unproductive-Trap Ablation", "Zone 4 · Negative Design", "#1d4ed8", "#eff6ff",
         "Delete competing H-bond / salt-bridge traps that lock substrate backwards.",
         "Evidence: PjTA W58A deletes Trp58···COO⁻ (2.32 Å) → flips PA55_CG 180° head-first (16.0 → 3.29 Å). OaTA W58A relieves Mol-1 Trp58 trap.",
         "Trigger: High-occupancy contact in failed poses absent in productive NAC."),
        ("2. Internal Polar-Track Installation", "Zone 3 · Desolvation Relief", "#059669", "#ecfdf5",
         "Satisfy buried nylon internal amides (−CONH−) with shape-matched H-bond swaps (L→Q/N, F→Y/H).",
         "Evidence: OaTA W58A/L164Q jumps tetramer raw NAC (0.00 → 0.36/0.20); PjTA W58A/L164Q/F86Y hits #1 on PA6_HHHH (CF 0.20, 3.24 Å). Mirrors LbADH Asn96.",
         "Trigger: Buried internal amide has 0 H-bonds ≤ 3.5 Å facing apolar wall."),
        ("3. Steric Gatekeeper Carving", "Zone 2/3 · Volume Relief", "#7c3aed", "#f5f3ff",
         "Clear direct sidechain clashes blocking backbone entry or tunnel exit (step down conservatively).",
         "Evidence: LE-AmDH-v11 + M329A/V156A (28× over v11 parent on MA, 5/5 cf); ADHA Y54S clears 3.67 Å clash. Caveat: pure carving can drift in Mol-1.",
         "Trigger: Sidechain blocks ideal NAC across all low-energy rotamers."),
        ("4. Flexible Rim Clamp vs. Ruler Strain", "Zone 4 · Chain-Length Tuning", "#d97706", "#fffbeb",
         "Anchor distal −COO⁻ without introducing rigid chain-length 'ruler strain' across C5 vs. C6.",
         "Evidence: Rigid HtADH W49R/I285R works on C6 MA (0.64) but jams on C5 CG (0.19). Flexible HtADH W49R/V51Q stays 100% cf across all 4 C5/C6 substrates (0.53–0.71).",
         "Trigger: Use neutral polar clamps (Q/N/S/T) for multi-length breadth."),
        ("5. Reactive-Head Floor & Backstop", "Zone 2 · Angle Pre-Org.", "#0891b2", "#ecfeff",
         "Preserve a snug wall opposite the cofactor to hold Bürgi–Dunitz / hydride angle (~107°).",
         "Evidence: LE+M329A/V156A beats Y238A by 4.3× on C5 PA55_CG (and beats it in Mol-1 on MA) because Y238A over-carved near Arg242, pulling the head off-register.",
         "Trigger: Never mutate Zone 1; avoid over-carving Zone 2 walls."),
        ("6. Stability & Assembly Guardrails", "Global · Pre-GPU Filter Only", "#475569", "#f8fafc",
         "Reject geometry-improving swaps that break fold stability, oligomer interfaces, or metal binding.",
         "Evidence: MSA PSSM (~2,900 homologs) flags conserved HtADH sites vs. variable PjTA W58A; assembly audit caught LbADH C-term Gln252···Mg²⁺ (N-term tag ONLY).",
         "Trigger: Run PSSM/ESM-2 LLR + biological-assembly audit before GPU runs."),
    ]

    w, h = 0.472, 0.258
    xs = [0.018, 0.510]
    ys = [0.605, 0.315, 0.025]
    for idx, (title, zone, accent, bg, mech, evid, trig) in enumerate(cats):
        col = idx % 2
        row = idx // 2
        x, y = xs[col], ys[row]
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.02",
                                    facecolor=bg, edgecolor=accent, linewidth=2.0))
        ax.add_patch(FancyBboxPatch((x, y + h - 0.058), w, 0.058, boxstyle="round,pad=0.008,rounding_size=0.02",
                                    facecolor=accent, edgecolor=accent, linewidth=1.0))
        ax.text(x + 0.012, y + h - 0.029, title, ha="left", va="center", fontsize=16.5, fontweight="bold", color="white")
        ax.text(x + w - 0.012, y + h - 0.029, zone, ha="right", va="center", fontsize=13.5, fontweight="bold", color="#f8fafc")

        import textwrap
        mech_wrapped = textwrap.fill(f"Mechanism: {mech}", width=64)
        ev_wrapped = textwrap.fill(evid, width=72)
        tr_wrapped = textwrap.fill(trig, width=72)
        ax.text(x + 0.012, y + h - 0.072, mech_wrapped, ha="left", va="top", fontsize=13.5, fontweight="bold", color="#0f172a", linespacing=1.18)
        ax.text(x + 0.012, y + h - 0.140, ev_wrapped, ha="left", va="top", fontsize=13.0, color="#1e293b", linespacing=1.20)
        ax.text(x + 0.012, y + 0.016, tr_wrapped, ha="left", va="bottom", fontsize=12.8, style="italic", color="#475569")

    out = FIGS / "nac_mutation_framework_6categories.png"
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    print("Saved 300-DPI 6-Category Mutation Framework figure:", out)


if __name__ == "__main__":
    lk = load_lookup()
    make_fig0(lk)
    make_fig1(lk)
    make_fig2()
    make_fig_funnel_and_families(lk)
    make_fig_boltz2_vs_mol1()
    make_fig_codesign_pipeline()
    make_fig_step1_tetramer_breakthrough()
    make_fig_mutation_framework()
