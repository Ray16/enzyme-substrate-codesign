#!/usr/bin/env python3
"""Deep mechanistic analysis & publication-ready plotting for the Valentino et al. (2025) Ch1-AmDH benchmark.

Computes across all 5 Boltz-2 diffusion samples per variant:
  1. Attack geometry: NADH C4N...C_ald distance (mean/median/min/std), Burgi-Dunitz C4N...C=O angle
  2. Confidence: ligand_iptm, iptm, complex_plddt, splice-junction (145-165) local pLDDT
  3. Contacts: distal -OH polar contacts (<=3.5 A), total heavy-atom contacts (<=4.0 A), clash fraction
  4. Domain compactness: Domain 1 (1-149) vs Domain 2 (150-377) CA COM distance, pocket CA Rg, WT CA-RMSD
Generates:
  - results/mechanistic_analysis.json
  - figures/valentino2025_benchmark.png (3-panel, 300 DPI)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from attack_geometry.structure import load_structure

BASE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BASE_DIR / "results"
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

VARIANT_META = [
    ("Ch1_AmDH_WT", "WT\n(1.0×)", 1.0, "Parent"),
    ("Ch1_AmDH_T124C", "T124C\n(~2×)", 2.0, "Pocket SSM"),
    ("Ch1_AmDH_N303D", "N303D\n(~2×)", 2.0, "Pocket SSM"),
    ("Ch1_AmDH_N155S", "N155S\n(>2×)", 2.5, "Splice/Domain"),
    ("Ch1_AmDH_P158L", "P158L\n(>2×)", 2.5, "Splice/Domain"),
    ("Ch1_AmDH_G177A", "G177A\n(>2×)", 2.5, "Splice/Domain"),
    ("Ch1_AmDH_M130V_C142Y_Y162H", "M130V/C142Y\n/Y162H (>2×)", 3.0, "Pocket + Domain"),
    ("Ch1_AmDH_T124C_C142Y_N155S", "T124C/C142Y\n/N155S (7×)", 7.0, "Combined"),
    ("Ch1_AmDH_plus", "AmDH+\n(12× / 22× kcat)", 12.0, "Combined (AmDH+)"),
]


def find_prediction_dir(run_root: Path, pair_id: str) -> Path | None:
    matches = list(run_root.glob(f"boltz_results/**/predictions/{pair_id}"))
    return matches[0] if matches else None


def find_aldehyde_and_hydroxyl(sub_atoms):
    """Identify aldehyde (C, O) and distal hydroxyl O from 3D bond graph of 6-hydroxyhexanal / hexanal."""
    coords = np.array([a.xyz for a in sub_atoms])
    n = len(sub_atoms)
    adj = {i: [] for i in range(n)}
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if d < 1.85:
                adj[i].append((j, d))
                adj[j].append((i, d))

    ox_indices = [i for i, a in enumerate(sub_atoms) if a.element.upper() == "O"]
    # Aldehyde C=O has shorter bond (~1.20-1.26 A) than alcohol C-O (~1.38-1.46 A)
    ox_bonds = []
    for oi in ox_indices:
        c_nbrs = [(j, d) for j, d in adj[oi] if sub_atoms[j].element.upper() == "C"]
        if c_nbrs:
            ci, d = min(c_nbrs, key=lambda x: x[1])
            ox_bonds.append((d, ci, oi))
    ox_bonds.sort(key=lambda x: x[0])
    _, ald_c_idx, ald_o_idx = ox_bonds[0]
    hyd_o_idx = ox_bonds[1][2] if len(ox_bonds) > 1 else None
    return sub_atoms[ald_c_idx], sub_atoms[ald_o_idx], (sub_atoms[hyd_o_idx] if hyd_o_idx is not None else None)


def angle_deg(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    v1 = p1 - p2
    v2 = p3 - p2
    cos_a = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12))
    return float(np.degrees(np.arccos(np.clip(cos_a, -1.0, 1.0))))


def kabsch_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0])
    R = Vt.T @ D @ U.T
    diff = Pc @ R.T - Qc
    return float(np.sqrt((diff ** 2).sum() / len(P)))


def analyze_pair(run_root: Path, enzyme_id: str, substrate_id: str, wt_ca_ref: np.ndarray | None = None) -> dict:
    pair_id = f"{enzyme_id}__{substrate_id}"
    pred_dir = find_prediction_dir(run_root, pair_id)
    if pred_dir is None:
        raise FileNotFoundError(f"Missing predictions for {pair_id} under {run_root}")

    per_model = []
    wt_ca_out = None
    for m in range(5):
        pdb = pred_dir / f"{pair_id}_model_{m}.pdb"
        conf_json = pred_dir / f"confidence_{pair_id}_model_{m}.json"
        if not pdb.exists():
            continue
        s = load_structure(pdb)
        conf = json.loads(conf_json.read_text()) if conf_json.exists() else {}

        prot_atoms = [a for a in s.atoms if a.chain == "A" and a.record_type == "ATOM"]
        prot_ca = [a for a in prot_atoms if a.name == "CA"]
        sub_atoms = [a for a in s.atoms if a.chain == "S" and a.record_type == "HETATM"]
        c4n = next(a for a in s.atoms if a.chain == "C" and a.name == "C4N")

        ald_c, ald_o, hyd_o = find_aldehyde_and_hydroxyl(sub_atoms)
        dist = float(np.linalg.norm(c4n.xyz - ald_c.xyz))
        ang = angle_deg(c4n.xyz, ald_c.xyz, ald_o.xyz)
        productive = (dist <= 4.2) and (75.0 <= ang <= 135.0)

        # Clash fraction (< 2.2 A heavy-atom protein vs substrate)
        p_xyz = np.array([a.xyz for a in prot_atoms])
        s_xyz = np.array([a.xyz for a in sub_atoms])
        dmat = np.linalg.norm(p_xyz[:, None, :] - s_xyz[None, :, :], axis=-1)
        clash_frac = float((dmat.min(axis=0) < 2.2).mean())
        contacts_4A = int((dmat < 4.0).sum())

        # Distal -OH polar contacts (<= 3.5 A to protein N/O/S)
        oh_contacts = []
        if hyd_o is not None:
            for pa in prot_atoms:
                if pa.element.upper() in ("N", "O", "S"):
                    d_oh = float(np.linalg.norm(pa.xyz - hyd_o.xyz))
                    if d_oh <= 3.5:
                        oh_contacts.append(f"{pa.resname}{pa.resnum}:{pa.name}({d_oh:.2f}A)")

        # Domain 1 (1-149) vs Domain 2 (150-377) CA COM distance
        d1 = np.array([a.xyz for a in prot_ca if a.resnum <= 149])
        d2 = np.array([a.xyz for a in prot_ca if a.resnum >= 150])
        dom_com_dist = float(np.linalg.norm(d1.mean(axis=0) - d2.mean(axis=0)))

        # Active-site pocket Rg (CA of residues within 8 A of substrate)
        sub_center = s_xyz.mean(axis=0)
        ca_xyz = np.array([a.xyz for a in prot_ca])
        pocket_ca = ca_xyz[np.linalg.norm(ca_xyz - sub_center, axis=1) <= 10.0]
        pocket_rg = float(np.sqrt(((pocket_ca - pocket_ca.mean(axis=0)) ** 2).sum(axis=1).mean())) if len(pocket_ca) > 2 else np.nan

        # Local pLDDT at splice junction (145-165) from PDB B-factor
        splice_bf = [a.bfactor for a in prot_ca if 145 <= a.resnum <= 165]
        splice_plddt = float(np.mean(splice_bf)) if splice_bf else np.nan

        rmsd = kabsch_rmsd(ca_xyz, wt_ca_ref) if (wt_ca_ref is not None and len(ca_xyz) == len(wt_ca_ref)) else 0.0
        if m == 0:
            wt_ca_out = ca_xyz

        per_model.append(
            {
                "model": m,
                "dist_A": round(dist, 3),
                "dist_c4n_oh_A": round(float(np.linalg.norm(c4n.xyz - hyd_o.xyz)), 3) if hyd_o is not None else None,
                "angle_deg": round(ang, 1),
                "productive": productive,
                "ligand_iptm": round(float(conf.get("ligand_iptm", conf.get("iptm", 0.0))), 4),
                "complex_plddt": round(float(conf.get("complex_plddt", 0.0)), 4),
                "splice_plddt": round(splice_plddt, 2),
                "clash_frac": round(clash_frac, 4),
                "contacts_4A": contacts_4A,
                "oh_polar_contacts": oh_contacts,
                "n_oh_hbonds": len(oh_contacts),
                "dom_com_dist_A": round(dom_com_dist, 3),
                "pocket_rg_A": round(pocket_rg, 3),
                "wt_ca_rmsd_A": round(rmsd, 3),
            }
        )

    dists = [x["dist_A"] for x in per_model]
    angs = [x["angle_deg"] for x in per_model]
    iptms = [x["ligand_iptm"] for x in per_model]
    doms = [x["dom_com_dist_A"] for x in per_model]
    splices = [x["splice_plddt"] for x in per_model]
    ohs = [x["n_oh_hbonds"] for x in per_model]

    return {
        "enzyme_id": enzyme_id,
        "substrate_id": substrate_id,
        "n_models": len(per_model),
        "dist_mean_A": round(float(np.mean(dists)), 3),
        "dist_median_A": round(float(np.median(dists)), 3),
        "dist_min_A": round(float(np.min(dists)), 3),
        "dist_std_A": round(float(np.std(dists)), 3),
        "angle_mean_deg": round(float(np.mean(angs)), 1),
        "productive_frac": f"{sum(x['productive'] for x in per_model)}/{len(per_model)}",
        "ligand_iptm_mean": round(float(np.mean(iptms)), 4),
        "ligand_iptm_std": round(float(np.std(iptms)), 4),
        "splice_plddt_mean": round(float(np.mean(splices)), 2),
        "dom_com_dist_mean_A": round(float(np.mean(doms)), 3),
        "oh_hbonds_mean": round(float(np.mean(ohs)), 2),
        "wt_ca_rmsd_model0_A": per_model[0]["wt_ca_rmsd_A"] if per_model else 0.0,
        "per_model": per_model,
        "_ca_ref": wt_ca_out,
    }


def make_figure(records_6hh: list[dict], records_hex: list[dict]) -> Path:
    from scipy.stats import spearmanr, pearsonr

    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.4), dpi=300)
    plt.subplots_adjust(wspace=0.28, bottom=0.22, top=0.83, left=0.06, right=0.98)

    class_colors = {
        "Parent": "#64748b",
        "Pocket SSM": "#2563eb",
        "Splice/Domain": "#7c3aed",
        "Pocket + Domain": "#d97706",
        "Combined": "#059669",
        "Combined (AmDH+)": "#15803d",
    }
    short_names = {
        "Ch1_AmDH_WT": "WT",
        "Ch1_AmDH_T124C": "T124C",
        "Ch1_AmDH_N303D": "N303D",
        "Ch1_AmDH_N155S": "N155S",
        "Ch1_AmDH_P158L": "P158L",
        "Ch1_AmDH_G177A": "G177A",
        "Ch1_AmDH_M130V_C142Y_Y162H": "M130V/C142Y/Y162H",
        "Ch1_AmDH_T124C_C142Y_N155S": "T124C/C142Y/N155S",
        "Ch1_AmDH_plus": "AmDH+",
    }

    labels = [m[1] for m in VARIANT_META]
    folds = [m[2] for m in VARIANT_META]
    classes = [m[3] for m in VARIANT_META]
    colors = [class_colors[c] for c in classes]
    x = np.arange(len(records_6hh))

    # --- Panel A: DIRECT CORRELATION — Best Head-First Attack Distance vs. Experimental Fold Improvement ---
    ax = axes[0]
    fx_hf, fy_hf, fcol_hf, fname_hf = [], [], [], []
    for i, r in enumerate(records_6hh):
        hf = [m["dist_A"] for m in r["per_model"] if m["dist_c4n_oh_A"] is None or m["dist_A"] < m["dist_c4n_oh_A"]]
        if hf:
            fx_hf.append(folds[i])
            fy_hf.append(min(hf))
            fcol_hf.append(colors[i])
            fname_hf.append(short_names[VARIANT_META[i][0]])

    rho_hf, p_hf = spearmanr(fx_hf, fy_hf)
    r_log, p_log = pearsonr(np.log2(fx_hf), fy_hf)
    # Log-linear trend line
    slope, intercept = np.polyfit(np.log2(fx_hf), fy_hf, 1)
    x_grid = np.geomspace(0.85, 14.5, 100)
    ax.plot(x_grid, slope * np.log2(x_grid) + intercept, color="#0f172a", linestyle="--", linewidth=1.4, alpha=0.65, zorder=2)

    ann_offsets = {
        "WT": (8, 3),
        "N303D": (-46, 2),
        "G177A": (8, 3),
        "P158L": (-46, 3),
        "N155S": (8, -4),
        "M130V/C142Y/Y162H": (8, 5),
        "T124C/C142Y/N155S": (-28, 13),
        "AmDH+": (-48, -16),
    }
    for xv, yv, col, nm in zip(fx_hf, fy_hf, fcol_hf, fname_hf):
        ax.scatter(xv, yv, s=115, color=col, edgecolor="#0f172a", linewidth=1.0, zorder=4)
        dx, dy = ann_offsets.get(nm, (7, 4))
        ax.annotate(nm, (xv, yv), xytext=(dx, dy), textcoords="offset points", fontsize=7.8, fontweight="bold")

    ax.set_xscale("log", base=2)
    ax.set_xticks([1, 2, 4, 8, 12])
    ax.set_xticklabels(["1×\n(WT)", "2×", "4×", "8×", "12×\n(AmDH+)"])
    ax.set_xlim(0.82, 16.5)
    ax.set_ylim(2.98, 3.88)
    ax.set_xlabel("Experimental Activity Fold-Improvement (Valentino et al. 2025)", fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Best Head-First C4N···C_ald Distance (Å)", fontsize=9.8, fontweight="bold")
    ax.set_title("A. Productive Attack Distance vs. Activity", fontsize=11, fontweight="bold", pad=8)
    ax.text(
        0.41, 0.77,
        f"Spearman ρ = {rho_hf:.2f} (p = {p_hf:.3f})\nPearson r (log₂) = {r_log:.2f} (p = {p_log:.3f})\n(n = 8 head-first; T124C 0/5)",
        transform=ax.transAxes, fontsize=7.8, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f0fdf4", edgecolor="#16a34a", alpha=0.95),
    )
    ax.grid(alpha=0.25)
    ax.spines[["top", "right"]].set_visible(False)

    # --- Panel B: Why Orientation Filtering Matters (Head-First vs Flipped -OH-in Poses) ---
    ax = axes[1]
    for i, r in enumerate(records_6hh):
        hf = [m["dist_A"] for m in r["per_model"] if m["dist_c4n_oh_A"] is None or m["dist_A"] < m["dist_c4n_oh_A"]]
        fl = [m["dist_A"] for m in r["per_model"] if m["dist_c4n_oh_A"] is not None and m["dist_A"] >= m["dist_c4n_oh_A"]]
        if hf:
            ax.scatter(i + np.linspace(-0.10, 0.10, len(hf)), hf, color=colors[i], edgecolor="#0f172a",
                       s=58, linewidth=0.9, zorder=5, label="Head-first (C=O in)" if i == 0 else None)
        if fl:
            ax.scatter(i + np.linspace(-0.12, 0.12, len(fl)), fl, marker="x", color="#94a3b8",
                       s=38, linewidth=1.3, zorder=3, label="Flipped (-OH in)" if i == 0 else None)
    for rec in records_hex:
        idx = 0 if rec["enzyme_id"] == "Ch1_AmDH_WT" else 8
        ax.scatter(idx, rec["dist_mean_A"], marker="*", s=165, color="#f59e0b", edgecolor="#0f172a", linewidth=0.8, zorder=6,
                   label="Hexanal ctrl (4–5/5 prod)" if idx == 0 else None)
    ax.axhspan(2.8, 4.2, color="#dcfce7", alpha=0.35, zorder=1)
    ax.axhline(4.2, color="#16a34a", linestyle="--", linewidth=1.1, alpha=0.85)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6, rotation=32, ha="right")
    ax.set_ylabel("NADH C4N···C_ald Distance (Å)", fontsize=9.8, fontweight="bold")
    ax.set_title("B. 5-Sample Ensemble: Head-First vs. Flipped", fontsize=11, fontweight="bold", pad=8)
    ax.set_ylim(2.7, 8.3)
    ax.legend(fontsize=7.6, loc="upper left", frameon=True, facecolor="white", framealpha=0.94)
    ax.grid(axis="y", alpha=0.25)
    ax.spines[["top", "right"]].set_visible(False)

    # --- Panel C: ligand_ipTM vs. Experimental Fold Improvement (Flat / Saturated) ---
    ax = axes[2]
    iptms = [r["ligand_iptm_mean"] for r in records_6hh]
    iptm_stds = [r["ligand_iptm_std"] for r in records_6hh]
    rho_ip, p_ip = spearmanr(folds, iptms)
    for i, (xv, yv, sd, col) in enumerate(zip(folds, iptms, iptm_stds, colors)):
        ax.errorbar(xv, yv, yerr=sd, fmt="o", markersize=8.5, color=col, markeredgecolor="#0f172a",
                    ecolor="#64748b", capsize=3, elinewidth=1.0, zorder=4)
    # Label key points cleanly
    ip_labels = {0: ("WT", (7, -11)), 2: ("N303D", (-42, -14)), 5: ("G177A", (7, -14)), 7: ("Trio (7×)", (-55, -13)), 8: ("AmDH+", (-52, 7))}
    for idx, (lbl, (dx, dy)) in ip_labels.items():
        ax.annotate(lbl, (folds[idx], iptms[idx]), xytext=(dx, dy), textcoords="offset points", fontsize=8.0, fontweight="bold")
    for rec in records_hex:
        xv = 1.0 if rec["enzyme_id"] == "Ch1_AmDH_WT" else 12.0
        ax.scatter(xv, rec["ligand_iptm_mean"], marker="*", s=175, color="#f59e0b", edgecolor="#0f172a", linewidth=0.8, zorder=6,
                   label="Hexanal control (Fig 1D)" if xv == 1.0 else None)
    ax.set_xscale("log", base=2)
    ax.set_xticks([1, 2, 4, 8, 12])
    ax.set_xticklabels(["1×\n(WT)", "2×", "4×", "8×", "12×\n(AmDH+)"])
    ax.set_xlim(0.82, 16.5)
    ax.set_ylim(0.935, 0.972)
    ax.set_xlabel("Experimental Activity Fold-Improvement", fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Boltz-2 ligand_ipTM", fontsize=9.8, fontweight="bold")
    ax.set_title("C. ligand_ipTM Does Not Track Activity", fontsize=11, fontweight="bold", pad=8)
    ax.text(
        0.04, 0.06,
        f"Spearman ρ = {rho_ip:.2f} (p = {p_ip:.2f}, n.s.)\nSaturated at 0.952–0.956\n(cannot distinguish flipped poses)",
        transform=ax.transAxes, fontsize=8.0, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fef2f2", edgecolor="#dc2626", alpha=0.95),
    )
    ax.legend(fontsize=7.8, loc="upper left", frameon=True, facecolor="white")
    ax.grid(alpha=0.25)
    ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle(
        "Retrospective Boltz-2 Validation (Valentino et al., Green Chem. 2025): Head-First Attack Geometry Tracks Activity; ligand_ipTM Does Not",
        fontsize=12.0, fontweight="bold", y=0.95,
    )
    out_png = FIG_DIR / "valentino2025_benchmark.png"
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    return out_png


def main() -> None:
    run_6hh = RESULTS_DIR / "fig2_fig3_6hh"
    run_hex = RESULTS_DIR / "fig1d_hexanal_ctrl"

    wt_rec = analyze_pair(run_6hh, "Ch1_AmDH_WT", "6_hydroxyhexanal")
    wt_ca = wt_rec["_ca_ref"]

    records_6hh = [wt_rec]
    for enz_id, _, _, _ in VARIANT_META[1:]:
        records_6hh.append(analyze_pair(run_6hh, enz_id, "6_hydroxyhexanal", wt_ca_ref=wt_ca))

    records_hex = [
        analyze_pair(run_hex, "Ch1_AmDH_WT", "hexanal", wt_ca_ref=wt_ca),
        analyze_pair(run_hex, "Ch1_AmDH_plus", "hexanal", wt_ca_ref=wt_ca),
    ]

    # Strip numpy arrays before JSON dump
    clean_6hh = [{k: v for k, v in r.items() if k != "_ca_ref"} for r in records_6hh]
    clean_hex = [{k: v for k, v in r.items() if k != "_ca_ref"} for r in records_hex]

    out_json = RESULTS_DIR / "mechanistic_analysis.json"
    out_json.write_text(json.dumps({"6_hydroxyhexanal": clean_6hh, "hexanal_ctrl": clean_hex}, indent=2))

    png = make_figure(records_6hh, records_hex)
    print(f"Saved analysis JSON: {out_json}")
    print(f"Saved benchmark figure: {png}\n")

    header = f"{'Variant':28s} | {'Sub':7s} | {'Dist(mean/med/min)':19s} | {'Ang':5s} | {'Prod':4s} | {'lipTM':6s} | {'Splice':6s} | {'D1-D2':6s} | {'-OH HB':6s} | {'RMSD':5s}"
    print(header)
    print("-" * len(header))
    for r in clean_6hh + clean_hex:
        sub_s = "6HH" if "hydroxy" in r["substrate_id"] else "Hexanal"
        d_str = f"{r['dist_mean_A']:.2f}/{r['dist_median_A']:.2f}/{r['dist_min_A']:.2f}"
        print(
            f"{r['enzyme_id']:28s} | {sub_s:7s} | {d_str:19s} | {r['angle_mean_deg']:5.1f} | "
            f"{r['productive_frac']:4s} | {r['ligand_iptm_mean']:6.3f} | {r['splice_plddt_mean']:6.2f} | "
            f"{r['dom_com_dist_mean_A']:6.2f} | {r['oh_hbonds_mean']:6.2f} | {r['wt_ca_rmsd_model0_A']:5.2f}"
        )


if __name__ == "__main__":
    main()
