#!/usr/bin/env python3
"""Merge final 132/132 Boltz-2 + 55/55 OpenDDE v2 results into the unified registry
and generate publication-grade Boltz-2 vs. OpenDDE v2 and Expanded Route Matrix figures."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[3]
CASE = REPO / "cases/nylon_oligomer_cascade"
DATA = CASE / "data"
FIGS = CASE / "figures"

ROUTES = ["PA55_CG", "PA55_CGCG", "PA6_HHHH"]
ROUTE_LABELS = {
    "PA55_CG": "Route 1\nPA5,5 Diad (CG)",
    "PA55_CGCG": "Route 2\nPA5,5 Tetramer (CGCG)",
    "PA6_HHHH": "Route 3\nPA6 Tetramer (HHHH)",
}


def merge_unified_registry() -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    reg = json.loads((DATA / "unified_candidate_registry.json").read_text())
    boltz_exp = json.loads((DATA / "expanded_candidates_boltz2_summary.json").read_text())
    od_all = json.loads((DATA / "opendde_v2_all_crossval.json").read_text())

    # Index Boltz-2 expanded
    b_map: dict[tuple[str, str], dict[str, Any]] = {}
    for r in boltz_exp:
        b_map[(r["candidate_id"], r["route"])] = {
            "mean": r["mean_s_nac"],
            "max": r["max_s_nac"],
            "iptm": r.get("mean_ligand_iptm"),
        }
    # Index Boltz-2 baseline from unified_summary.json
    usum = json.loads((DATA / "unified_summary.json").read_text())
    alias = {"PA66_MA": "PA55_CG", "PA66_MAMA": "PA55_CGCG"}
    for r in usum.get("rows", []):
        cid = r["enzyme"]
        rt = r["substrate"]
        val = {
            "mean": r.get("clash_filtered_p_nac_mean"),
            "max": r.get("clash_filtered_p_nac_max"),
            "iptm": r.get("mean_ligand_iptm"),
        }
        b_map.setdefault((cid, rt), val)
        if rt in alias:
            b_map.setdefault((cid, alias[rt]), val)

    # Index OpenDDE v2
    od_map: dict[tuple[str, str], dict[str, Any]] = {}
    for r in od_all:
        od_map[(r["candidate_id"], r["route"])] = {
            "mean": r["opendde_mean_snac"],
            "max": r["opendde_max_snac"],
            "cf": r["opendde_cf"],
        }

    # Ensure ChnD_WT and Ahr_WT appear in registry if missing
    existing_ids = {r["candidate_id"] for r in reg}
    for extra in (
        {"candidate_id": "ChnD_WT", "step": "step2", "family": "Zn-MDR ADH", "source_stage": "broad_discovery", "organism": "Rhodococcus sp. HI-31", "cofactor": "NADH+ZN", "oligomer": "homodimer"},
        {"candidate_id": "Ahr_WT", "step": "step2", "family": "Group-III ADH", "source_stage": "broad_discovery", "organism": "Escherichia coli", "cofactor": "NADPH+ZN", "oligomer": "homodimer"},
    ):
        if extra["candidate_id"] not in existing_ids:
            reg.append(extra)

    with (DATA / "literature_evidence/dark_matter_crosswalk.csv").open() as f:
        evidence = {x["uniprot"]: x for x in csv.DictReader(f)}
    for r in reg:
        cid = r["candidate_id"]
        if cid in ("ChnD_WT", "Ahr_WT"):
            uid = {"ChnD_WT": "C0STX5", "Ahr_WT": "P27250"}[cid]
            rec = json.loads((DATA / f"literature_evidence/uniprot_json/{uid}.json").read_text())
            seq = rec["sequence"]["value"]
            r.update(uniprot_id=uid, organism=rec["organism"]["scientificName"],
                     length_aa=len(seq), sequence=seq)
        if cid in ("PjTA_WT", "PjTA_W58A"):
            r.update(uniprot_id="A0A2W0F5X5", sequence_note="6TB1 background, mapped accession only")
        if r.get("uniprot_id") in evidence:
            e = evidence[r["uniprot_id"]]
            if hashlib.sha256(r["sequence"].encode()).hexdigest() != e["sha256"]:
                raise ValueError(f"Sequence mismatch for {cid}")
            r.update({k:e[k] for k in ("genbank_protein","locus","refseq","kegg","ko","cdd","sha256")})
            r["sequence_note"] = "Exact GenBank match, predicted family, no direct assay found"
            if e["uniprot"] == "A0A127ESN6":
                r["organism"] = "Rugositalea oryzae YC6860 (formerly Rhodoplanes sp. Z2-YC6860)"
        for rt in ROUTES:
            b = b_map.get((cid, rt), {})
            o = od_map.get((cid, rt), {})
            r[f"boltz2_{rt}_mean"] = b.get("mean")
            r[f"boltz2_{rt}_max"] = b.get("max")
            r[f"boltz2_{rt}_iptm"] = b.get("iptm")
            r[f"opendde_{rt}_mean"] = o.get("mean")
            r[f"opendde_{rt}_max"] = o.get("max")
            r[f"screen_{rt}"] = ("unpaired" if not b or not o else
                "pass" if b["mean"] >= 0.12 and o["mean"] >= 0.10 else "below")

    # Save enriched unified registry
    (DATA / "unified_candidate_registry.json").write_text(json.dumps(reg, indent=2))
    all_keys = list(dict.fromkeys(k for row in reg for k in row.keys()))
    # Keep CSV clean without huge sequence column at the front
    if "sequence" in all_keys:
        all_keys.remove("sequence")
        all_keys.append("sequence")
    with (DATA / "unified_candidate_registry.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=all_keys, lineterminator="\n")
        w.writeheader()
        w.writerows(reg)

    return reg, boltz_exp, od_all


def plot_boltz2_vs_opendde(od_all: list[dict[str, Any]]) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    matched = [r for r in od_all if r.get("boltz2_mean_snac") is not None]
    bx = np.array([float(r["boltz2_mean_snac"]) for r in matched])
    ox = np.array([float(r["opendde_mean_snac"]) for r in matched])
    bmax = np.array([float(r["boltz2_max_snac"]) for r in matched])
    omax = np.array([float(r["opendde_max_snac"]) for r in matched])
    rho_mean, p_mean = spearmanr(bx, ox)
    rho_max, p_max = spearmanr(bmax, omax)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4), gridspec_kw={"width_ratios": [1.08, 1.15]})

    # Panel A: Cross-architecture scatter (mean S_NAC)
    colors = {"step1": "#D95F02", "step2": "#1B9E77"}
    markers = {"PA55_CG": "o", "PA55_CGCG": "s", "PA6_HHHH": "^"}
    for r in matched:
        st = r["step"]
        rt = r["route"]
        ax1.scatter(
            float(r["boltz2_mean_snac"]),
            float(r["opendde_mean_snac"]),
            c=colors[st],
            marker=markers[rt],
            s=72,
            alpha=0.88,
            edgecolors="white",
            linewidths=0.7,
            zorder=3,
        )

    ax1.plot([0, 1], [0, 1], ls="--", color="#999999", lw=1.0, zorder=1)
    ax1.axhline(0.10, ls=":", color="#CCCCCC", lw=0.9)
    ax1.axvline(0.15, ls=":", color="#CCCCCC", lw=0.9)

    # Annotate key dual-model champions cleanly
    ann_offsets = {
        "ChnD_WT__PA55_CG": (10, 8),
        "ChnD_WT__PA55_CGCG": (10, 6),
        "ChnD_WT__PA6_HHHH": (10, -4),
        "AAC_hom_A0A5J6MI13__PA55_CG": (-118, -14),
        "AAC_hom_A0A5J6MI13__PA6_HHHH": (10, 8),
        "OaTA_hom_A0A7V7E4Z7__PA55_CGCG": (10, 6),
        "PjTA_hom_A0A127ESN6__PA55_CG": (-115, -16),
        "YqhD_Q46856__PA55_CGCG": (-78, -16),
        "FucO_P0A9S1__PA55_CGCG": (10, 10),
        "Ahr_WT__PA6_HHHH": (10, 12),
        "Ahr_hom_P74721__PA55_CG": (10, 18),
        "ChnD_hom_A0A522VZB4__PA55_CG": (-20, 16),
        "Ahr_hom_A0A1E3MC83__PA55_CGCG": (-110, 12),
    }
    short_names = {
        "ChnD_WT__PA55_CG": "ChnD_WT (CG)",
        "ChnD_WT__PA55_CGCG": "ChnD_WT (CGCG)",
        "ChnD_WT__PA6_HHHH": "ChnD_WT (HHHH)",
        "AAC_hom_A0A5J6MI13__PA55_CG": "A0A5J6MI13 (CG)",
        "AAC_hom_A0A5J6MI13__PA6_HHHH": "A0A5J6MI13 (HHHH)",
        "OaTA_hom_A0A7V7E4Z7__PA55_CGCG": "A0A7V7E4Z7 (CGCG)",
        "PjTA_hom_A0A127ESN6__PA55_CG": "A0A127ESN6 (CG)",
        "YqhD_Q46856__PA55_CGCG": "YqhD (CGCG)",
        "FucO_P0A9S1__PA55_CGCG": "FucO (CGCG)",
        "Ahr_WT__PA6_HHHH": "Ahr_WT (HHHH)",
        "Ahr_hom_P74721__PA55_CG": "AdhA P74721 (CG)",
        "ChnD_hom_A0A522VZB4__PA55_CG": "A0A522VZB4 (CG)",
        "Ahr_hom_A0A1E3MC83__PA55_CGCG": "6C49 (CGCG)",
    }
    for r in matched:
        jid = r["job_id"]
        if jid in ann_offsets:
            dx, dy = ann_offsets[jid]
            ax1.annotate(
                short_names[jid],
                (float(r["boltz2_mean_snac"]), float(r["opendde_mean_snac"])),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=7.8,
                fontweight="medium",
                arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6),
            )

    ax1.set_xlim(-0.04, 1.06)
    ax1.set_ylim(-0.04, 0.92)
    ax1.set_xlabel("Boltz-2 Mean Clash-Free $S_{\\mathrm{NAC}}$ ($N=5$)", fontweight="bold")
    ax1.set_ylabel("OpenDDE v2 (selected pairs) Mean Clash-Free $S_{\\mathrm{NAC}}$ ($N=5$)", fontweight="bold")
    ax1.set_title(
        f"A. Model comparison ($n={len(matched)}$ systems)\n"
        f"Spearman $\\rho_{{\\mathrm{{mean}}}} = {rho_mean:.2f}$ ($p = {p_mean:.1e}$), "
        f"$\\rho_{{\\mathrm{{max}}}} = {rho_max:.2f}$ ($p = {p_max:.1e}$)",
        fontweight="bold",
        pad=10,
    )
    # Legend
    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#D95F02", markersize=8, label="Step 1 (ω-TA)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#1B9E77", markersize=8, label="Step 2 (ADH/SDR)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#555555", markersize=7, label="PA5,5 Diad (CG)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#555555", markersize=7, label="PA5,5 Tetramer (CGCG)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#555555", markersize=7, label="PA6 Tetramer (HHHH)"),
    ]
    ax1.legend(handles=handles, frameon=True, framealpha=0.92, fontsize=8, loc="upper left")

    # Panel B: Step 1 & Step 2 Dual-Model Champions (Baseline vs Expanded) in OpenDDE v2
    od_lookup = {(r["candidate_id"], r["route"]): r for r in matched}
    bar_items = [
        ("Step 1 · PA5,5 Diad\nOaTA_WT (Seed)", ("OaTA_WT", "PA55_CG"), "#BDBDBD"),
        ("Step 1 · PA5,5 Diad\nA0A5J6MI13 (Expanded)", ("AAC_hom_A0A5J6MI13", "PA55_CG"), "#D95F02"),
        ("Step 1 · PA5,5 Tetramer\nOaTA_WT (Seed)", ("OaTA_WT", "PA55_CGCG"), "#BDBDBD"),
        ("Step 1 · PA5,5 Tetramer\nA0A7V7E4Z7 (Expanded)", ("OaTA_hom_A0A7V7E4Z7", "PA55_CGCG"), "#D95F02"),
        ("Step 1 · PA6 Tetramer\nOaTA_WT (Seed)", ("OaTA_WT", "PA6_HHHH"), "#BDBDBD"),
        ("Step 1 · PA6 Tetramer\nA0A5J6MI13 (Expanded)", ("AAC_hom_A0A5J6MI13", "PA6_HHHH"), "#D95F02"),
        ("Step 2 · PA5,5 Tetramer\nChnD_WT (Seed)", ("ChnD_WT", "PA55_CGCG"), "#1B9E77"),
        ("Step 2 · PA5,5 Tetramer\nFucO (Bottleneck)", ("FucO_P0A9S1", "PA55_CGCG"), "#66A61E"),
        ("Step 2 · PA6 Tetramer\nChnD_WT (Seed)", ("ChnD_WT", "PA6_HHHH"), "#1B9E77"),
        ("Step 2 · PA6 Tetramer\nAhr_WT (Seed)", ("Ahr_WT", "PA6_HHHH"), "#386CB0"),
    ]
    y = np.arange(len(bar_items))[::-1]
    h = 0.36
    b_vals = [float(od_lookup.get(k, {}).get("boltz2_mean_snac") or 0.0) for _, k, _ in bar_items]
    o_vals = [float(od_lookup.get(k, {}).get("opendde_mean_snac") or 0.0) for _, k, _ in bar_items]
    labels = [lbl for lbl, _, _ in bar_items]

    ax2.barh(y + h / 2, b_vals, height=h, color="#4C78A8", alpha=0.90, label="Boltz-2 Mean $S_{\\mathrm{NAC}}$")
    ax2.barh(y - h / 2, o_vals, height=h, color="#F58518", alpha=0.92, label="OpenDDE v2 Mean $S_{\\mathrm{NAC}}$")
    for yi, bv, ov in zip(y, b_vals, o_vals):
        ax2.text(bv + 0.015, yi + h / 2, f"{bv:.2f}", va="center", fontsize=7.6, color="#2B4C7E")
        ax2.text(ov + 0.015, yi - h / 2, f"{ov:.2f}", va="center", fontsize=7.6, color="#A84A00")

    ax2.set_yticks(y)
    ax2.set_yticklabels(labels, fontsize=8.0)
    ax2.set_xlim(0, 1.12)
    ax2.set_xlabel("Mean Clash-Free $S_{\\mathrm{NAC}}$", fontweight="bold")
    ax2.set_title("B. Selected comparisons by route", fontweight="bold", pad=10)
    ax2.legend(frameon=True, framealpha=0.92, fontsize=8.2, loc="lower right")
    ax2.axhline(3.5, color="#888888", ls="--", lw=0.8)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"boltz2_vs_opendde_v2.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_expanded_route_matrix(reg: list[dict[str, Any]]) -> None:
    rmap = {r["candidate_id"]: r for r in reg}
    step1_ids = [
        ("OaTA_WT", "Seed · ω-TA"),
        ("PjTA_W58A", "Mutant · ω-TA"),
        ("AAC_hom_A0A5J6MI13", "H. terrae · K00822"),
        ("PjTA_hom_A0A127ESN6", "YC6860 · K16871"),
        ("OaTA_hom_A0A7V7E4Z7", "MAG · cd00610"),
        ("AAC_hom_P28269", "P. putida · A2 model"),
    ]
    step2_ids = [
        ("ChnD_WT", "Seed · Zn-MDR"),
        ("Ahr_WT", "Seed · Ahr"),
        ("LbADH_WT", "Seed · SDR (A4)"),
        ("ChnD_hom_P42327", "Expanded · G. stearo. ADH"),
        ("ChnD_hom_A0A522VZB4", "MDR · cd08240"),
        ("ChnD_hom_Q9HTD9", "Expanded · P. aeruginosa ADH"),
        ("Ahr_hom_P74721", "Expanded · Synechocystis AdhA"),
        ("Ahr_hom_A0A1E3MC83", "Expanded · A. baumannii (6C49)"),
        ("YqhD_Q46856", "Bottleneck · E. coli Group-III"),
        ("FucO_P0A9S1", "Bottleneck · E. coli Group-III"),
        ("HtADH_hom_Q46UZ9", "Expanded · FurX (3S2I)"),
        ("LbADH_hom_Q03TH6", "Expanded · L. brevis LbCR (5ZI0)"),
    ]

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(9.6, 9.8), gridspec_kw={"height_ratios": [len(step1_ids), len(step2_ids)]}
    )

    for ax, items, title, cmap in (
        (ax1, step1_ids, "Step 1: Terminal Amine → Aldehyde (Boltz-2 Mean $S_{\\mathrm{NAC}}$ | OpenDDE v2 in parentheses)", "Oranges"),
        (ax2, step2_ids, "Step 2: Terminal Aldehyde → Alcohol (Boltz-2 Mean $S_{\\mathrm{NAC}}$ | OpenDDE v2 in parentheses)", "YlGn"),
    ):
        mat = np.zeros((len(items), len(ROUTES)))
        txt = [["" for _ in ROUTES] for _ in items]
        for i, (cid, _) in enumerate(items):
            row = rmap.get(cid, {})
            for j, rt in enumerate(ROUTES):
                bv = row.get(f"boltz2_{rt}_mean")
                ov = row.get(f"opendde_{rt}_mean")
                if bv is None:
                    mat[i, j] = np.nan
                    txt[i][j] = "—"
                    continue
                bvf = float(bv)
                mat[i, j] = bvf
                if ov is not None:
                    tag = "✓" if (bvf >= 0.12 and float(ov) >= 0.10) else ""
                    txt[i][j] = f"{bvf:.3f}  ({float(ov):.3f}){tag}"
                else:
                    txt[i][j] = f"{bvf:.3f}  (—)"

        im = ax.imshow(mat, cmap=cmap, vmin=0.0, vmax=1.0, aspect="auto")
        ax.set_xticks(range(len(ROUTES)))
        ax.set_xticklabels([ROUTE_LABELS[r] for r in ROUTES], fontsize=9.2, fontweight="bold")
        ax.set_yticks(range(len(items)))
        ax.set_yticklabels([f"{cid}  [{desc}]" for cid, desc in items], fontsize=8.5)
        ax.set_title(title, fontweight="bold", fontsize=10.2, pad=8)
        for i in range(len(items)):
            for j in range(len(ROUTES)):
                col = "white" if mat[i, j] > 0.62 else "#111111"
                ax.text(j, i, txt[i][j], ha="center", va="center", color=col, fontsize=8.4, fontweight="bold")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIGS / f"expanded_route_matrix.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_followup():
    with (DATA / "step1_comparison.csv").open() as f:
        rows = list(csv.DictReader(f))
    ids = list(dict.fromkeys(r["candidate"] for r in rows))
    lookup = {(r["candidate"], r["route"]): r for r in rows}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    fig.subplots_adjust(left=.24, right=.98, top=.78, bottom=.18, wspace=.06)
    fig.text(.24, .92, "Step 1   /   Earlier leads and five follow-up enzymes", size=16, weight="bold")
    for ax, model, name, cutoff in zip(axes, ("boltz2","opendde"), ("Boltz-2","OpenDDE v2"), (.12,.10)):
        mat = np.array([[float(lookup[c,t][model] or "nan") for t in ROUTES] for c in ids])
        cmap = plt.get_cmap("BuGn").copy()
        cmap.set_bad("#e5e7eb")
        ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=1)
        for (i,j), v in np.ndenumerate(mat):
            ax.text(j,i,"—" if np.isnan(v) else f"{v:.3f}",ha="center",va="center",
                    weight="bold" if v >= cutoff else "normal",color="white" if v>.65 else "#12273b")
        ax.set_xticks(range(3),ROUTES)
        ax.set_yticks(range(len(ids)),[f"{c}   A{lookup[c,ROUTES[0]]['chains']}" for c in ids])
        ax.axhline(2.5,color="#1d4257",lw=1.6)
        ax.set_title(f"{name}    ·    {np.isfinite(mat[3:]).sum()}/15 follow-up sets",size=11)
        ax.tick_params(length=0,pad=6)
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.text(.24,.045,"Mean clash-free S_NAC   /   Bold meets the model threshold   /   Grey dash = missing   /   A2 and A4 indicate protein copies",size=9)
    for ext in ("png","pdf"):
        fig.savefig(FIGS / f"step1_followup.{ext}",dpi=300,bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    reg, boltz_exp, od_all = merge_unified_registry()
    plot_boltz2_vs_opendde(od_all)
    plot_expanded_route_matrix(reg)
    plot_followup()
    print(f"Merged unified registry ({len(reg)} candidates) and generated boltz2_vs_opendde_v2.png + expanded_route_matrix.png")


if __name__ == "__main__":
    main()
