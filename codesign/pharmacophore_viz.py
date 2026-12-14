"""Generalizable, publication-grade (300 DPI, 18 pt, minimal text) pharmacophore visualizer.

Works out-of-the-box for ANY enzyme-substrate system (linear oligomers, cyclic
amines, aromatics, esters, etc.) with zero hardcoded molecules or mutations:
  - Panel A: Auto-generated RDKit 2D chemical structure overlaid with typed
    3D-derived pharmacophore halos (+, -, A, D, Ar, HYD), ensemble satisfaction
    status (solid = satisfied, dashed = missing polarity, red = Zone 1-2 trap),
    and top data-driven co-design proposals.
  - Panel B: Continuous 2D Gaussian S_NAC(d, theta) bar strip paired with an
    auto-derived Feature-Group x Variant complementarity heatmap.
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
from rdkit import Chem
from rdkit.Chem import AllChem

from .pharmacophore import (
    EnsemblePharmacophoreReport,
    extract_ligand_pharmacophore,
)


# Colorblind-safe Okabe-Ito inspired palette
COLORS = {
    "PosIonizable": "#0072B2",   # Blue (+)
    "NegIonizable": "#D55E00",   # Vermilion (-)
    "Acceptor":     "#E69F00",   # Amber (HBA)
    "Donor":        "#009E73",   # Teal (HBD)
    "Hydrophobe":   "#94A3B8",   # Slate (HYD)
    "Aromatic":     "#CC79A7",   # Magenta (Ar)
    "Trap":         "#DC2626",   # Red
    "Satisfied":    "#0F766E",   # Deep teal
    "Ink":          "#1E293B",   # Dark slate
    "Muted":        "#64748B",
}

FAMILY_GLYPH = {
    "PosIonizable": "+",
    "NegIonizable": "−",
    "Acceptor":     "A",
    "Donor":        "D",
    "Aromatic":     "Ar",
}

PRETTY_GROUP_LABEL = {
    ("terminal_amine", "PosIonizable"):    "Terminal Amine (+)",
    ("terminal_amine", "Donor"):           "Terminal Amine (D)",
    ("terminal_aldehyde", "Acceptor"):     "Aldehyde C=O (A)",
    ("internal_amide_co", "Acceptor"):     "Amide C=O (HBA)",
    ("internal_amide_nh", "Donor"):        "Amide N-H (HBD)",
    ("aliphatic_spacer", "Hydrophobe"):    "Aliphatic (HYD)",
    ("aromatic_ring", "Aromatic"):         "Aromatic (Ar)",
    ("distal_carboxylate", "NegIonizable"):"Distal -COO-",
    ("distal_carboxylate", "Acceptor"):    "Distal -COO-",
    ("generic", "Donor"):                  "Polar Donor (D)",
    ("generic", "Acceptor"):               "Polar Acceptor (A)",
    ("generic", "PosIonizable"):           "Cationic (+)",
    ("generic", "NegIonizable"):           "Anionic (-)",
    ("generic", "Hydrophobe"):             "Hydrophobe (HYD)",
    ("generic", "Aromatic"):               "Aromatic (Ar)",
}


def _derive_heatmap_rows(reports: Sequence[EnsemblePharmacophoreReport]) -> tuple[list[str], np.ndarray]:
    """Automatically derive clean functional-group rows from the input reports."""
    order_priority = [
        "Terminal Amine (+)", "Terminal Amine (D)", "Aldehyde C=O (A)",
        "Amide C=O (HBA)", "Amide N-H (HBD)", "Polar Donor (D)", "Polar Acceptor (A)",
        "Aromatic (Ar)", "Aliphatic (HYD)", "Hydrophobe (HYD)",
        "Cationic (+)", "Anionic (-)", "Distal -COO-",
    ]
    per_report_buckets: list[dict[str, list[float]]] = []
    present_rows: set[str] = set()

    for rep in reports:
        buckets: dict[str, list[float]] = {}
        for fo in rep.feature_occupancy:
            key = (fo["group_label"], fo["family"])
            pretty = PRETTY_GROUP_LABEL.get(key, f"{fo['group_label']} ({fo['family']})")
            # Collapse terminal_amine Pos/Donor into one clean Reactive Head row when both present
            if pretty in ("Terminal Amine (+)", "Terminal Amine (D)", "Aldehyde C=O (A)"):
                pretty = "Reactive Head"
            buckets.setdefault(pretty, []).append(float(fo["satisfaction_rate"]))
            present_rows.add(pretty)
        per_report_buckets.append(buckets)

    full_order = ["Reactive Head"] + order_priority
    rows = [r for r in full_order if r in present_rows] + sorted(present_rows - set(full_order))
    mat = np.zeros((len(rows), len(reports)), dtype=float)
    for j, b in enumerate(per_report_buckets):
        for i, rn in enumerate(rows):
            vals = b.get(rn, [])
            mat[i, j] = float(np.mean(vals)) if vals else np.nan
    return rows, mat


def _draw_rdkit_pharmacophore_2d(
    ax: plt.Axes,
    smiles: str,
    focal_report: EnsemblePharmacophoreReport | None = None,
    trap_report: EnsemblePharmacophoreReport | None = None,
    substrate_title: str = "Substrate",
) -> None:
    """Draw a publication-grade 2D RDKit structure with pharmacophore halos & auto-annotations."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    AllChem.Compute2DCoords(mol)
    conf = mol.GetConformer()
    n = mol.GetNumAtoms()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(n)], dtype=float)

    # Rotate principal axis horizontally via SVD so linear molecules always lay flat & clean
    centered = pts - pts.mean(axis=0)
    if n >= 3:
        _, _, vh = np.linalg.svd(centered)
        pts_rot = centered @ vh.T
        # Keep terminal amine (if present) on the LEFT for consistent left->right reading
        term_n = [i for i in range(n) if mol.GetAtomWithIdx(i).GetSymbol() == "N" and mol.GetAtomWithIdx(i).GetDegree() == 1]
        if term_n and pts_rot[term_n[0], 0] > 0:
            pts_rot[:, 0] *= -1.0
    else:
        pts_rot = centered

    # Normalize coordinates to a clean visual span
    span_x = max(1e-3, float(pts_rot[:, 0].max() - pts_rot[:, 0].min()))
    span_y = max(1e-3, float(pts_rot[:, 1].max() - pts_rot[:, 1].min()))
    scale = 11.0 / max(span_x, span_y * 1.8, 3.5)
    xy = pts_rot * scale
    xy[:, 0] -= xy[:, 0].mean()
    xy[:, 1] -= xy[:, 1].mean()

    # Extract typed features directly from RDKit
    feats = extract_ligand_pharmacophore(mol)
    # Build atom -> satisfaction lookup from focal_report if supplied
    feat_sat_map: dict[tuple[str, str], float] = {}
    if focal_report is not None:
        for fo in focal_report.feature_occupancy:
            feat_sat_map[(fo["group_label"], fo["family"])] = fo["satisfaction_rate"]

    # 1. Draw subtle Hydrophobe clouds behind covalent skeleton
    hyd_pts = [xy[list(f.atom_indices)].mean(axis=0) for f in feats if f.family == "Hydrophobe"]
    for hp in hyd_pts:
        ax.add_patch(patches.Circle((hp[0], hp[1]), 0.44, facecolor=COLORS["Hydrophobe"], alpha=0.22, edgecolor="none", zorder=1))

    # 2. Draw covalent bonds (single, double, aromatic)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        p1, p2 = xy[i], xy[j]
        bt = b.GetBondType()
        if bt == Chem.BondType.DOUBLE:
            v = p2 - p1
            perp = np.array([-v[1], v[0]])
            perp = perp / (np.linalg.norm(perp) + 1e-9) * 0.085
            ax.plot([p1[0] + perp[0], p2[0] + perp[0]], [p1[1] + perp[1], p2[1] + perp[1]], color=COLORS["Ink"], lw=2.8, zorder=2)
            ax.plot([p1[0] - perp[0], p2[0] - perp[0]], [p1[1] - perp[1], p2[1] - perp[1]], color=COLORS["Ink"], lw=2.8, zorder=2)
        elif bt == Chem.BondType.AROMATIC:
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=COLORS["Ink"], lw=3.0, zorder=2)
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=COLORS["Aromatic"], lw=1.4, ls="--", zorder=2.5)
        else:
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=COLORS["Ink"], lw=2.8, zorder=2)

    # 3. Overlay crisp circular halos for polar / charged / aromatic features
    covered_atoms: set[int] = set()
    # Prioritize charged > aromatic > donor/acceptor so carboxylate doesn't double-stamp '-' and 'A'
    fam_order = {"PosIonizable": 0, "NegIonizable": 1, "Aromatic": 2, "Acceptor": 3, "Donor": 4}
    non_hyd = sorted([f for f in feats if f.family in FAMILY_GLYPH], key=lambda f: fam_order.get(f.family, 9))

    present_fams: set[str] = set()
    if hyd_pts:
        present_fams.add("Hydrophobe")

    unsat_coords: list[np.ndarray] = []
    neg_coords: list[np.ndarray] = []

    for f in non_hyd:
        if any(ai in covered_atoms for ai in f.atom_indices):
            continue
        covered_atoms.update(f.atom_indices)
        present_fams.add(f.family)
        c = xy[list(f.atom_indices)].mean(axis=0)
        col = COLORS[f.family]
        rad = 0.42 if f.family in ("PosIonizable", "NegIonizable", "Aromatic") else 0.34
        sat = feat_sat_map.get((f.group_label, f.family), 0.5)
        is_unsat = focal_report is not None and sat < 0.35 and f.family in ("Donor", "Acceptor")
        if is_unsat:
            unsat_coords.append(c)
        if f.family == "NegIonizable":
            neg_coords.append(c)

        # Outer halo (dashed if unsatisfied in focal_report)
        ax.add_patch(patches.Circle(
            (c[0], c[1]), rad + 0.14, facecolor=col, alpha=0.22,
            edgecolor=(col if is_unsat else "none"), lw=(2.2 if is_unsat else 0.0),
            ls=("--" if is_unsat else "-"), zorder=3,
        ))
        ax.add_patch(patches.Circle((c[0], c[1]), rad, facecolor=col, edgecolor="white", lw=2.2, zorder=4))
        ax.text(c[0], c[1], FAMILY_GLYPH[f.family], ha="center", va="center", fontsize=16, fontweight="bold", color="white", zorder=5)

    # 4. Auto-generate minimal callout boxes + connector arrows directly from report proposals
    y_min, y_max = float(xy[:, 1].min()), float(xy[:, 1].max())
    x_min, x_max = float(xy[:, 0].min()), float(xy[:, 0].max())
    pad_x = max(1.6, 0.14 * (x_max - x_min + 2.0))
    top_y = max(y_max + 2.1, 2.3)
    bot_y = min(y_min - 2.2, -2.5)

    if focal_report is not None:
        pos_props = [p for p in focal_report.proposals if p.mode == "UNSATISFIED_POLARITY"]
        if pos_props:
            top_p = pos_props[0]
            muts = " / ".join(top_p.suggested_mutations[:2])
            bx = patches.FancyBboxPatch(
                (-2.8, top_y - 0.55), 5.6, 1.15,
                boxstyle="round,pad=0.10,rounding_size=0.22",
                facecolor="#FFFBEB", edgecolor=COLORS["Acceptor"], lw=2.4, ls="--",
            )
            ax.add_patch(bx)
            ax.text(0.0, top_y + 0.02, f"Missing Polarity\n{muts}", ha="center", va="center", fontsize=18, fontweight="bold", color="#B45309")
            if unsat_coords:
                tgt = min(unsat_coords, key=lambda p: abs(p[0]))
                ax.annotate(
                    "", xy=(tgt[0], tgt[1] + 0.52), xytext=(0.0, top_y - 0.58),
                    arrowprops=dict(arrowstyle="-|>", color=COLORS["Acceptor"], lw=2.4, ls="--", mutation_scale=16),
                )

    if trap_report is not None:
        trap_props = [p for p in trap_report.proposals if p.mode == "COMPETING_TRAP"]
        if trap_props:
            muts = " / ".join(p.suggested_mutations[0] for p in trap_props[:2] if p.suggested_mutations)
            bx = patches.FancyBboxPatch(
                (0.6, bot_y - 0.55), 5.2, 1.15,
                boxstyle="round,pad=0.10,rounding_size=0.22",
                facecolor="#FEF2F2", edgecolor=COLORS["Trap"], lw=2.4,
            )
            ax.add_patch(bx)
            ax.text(3.2, bot_y + 0.02, f"Zone 1–2 Trap\n{muts}", ha="center", va="center", fontsize=18, fontweight="bold", color=COLORS["Trap"])
            if neg_coords:
                tgt = neg_coords[0]
                ax.annotate(
                    "", xy=(tgt[0], tgt[1] - 0.58), xytext=(4.2, bot_y + 0.62),
                    arrowprops=dict(arrowstyle="-|>", color=COLORS["Trap"], lw=2.6, mutation_scale=16),
                )

    # Clean compact legend at bottom-left (only features present in this molecule!)
    leg_defs = [
        ("PosIonizable", "+ Pos"),
        ("Acceptor",     "A HBA"),
        ("Donor",        "D HBD"),
        ("Aromatic",     "Ar"),
        ("Hydrophobe",   "HYD"),
        ("NegIonizable", "− Neg"),
    ]
    active_leg = [(k, lbl) for k, lbl in leg_defs if k in present_fams]
    lx = x_min - pad_x + 0.5
    ly = bot_y - 0.05 if not (trap_report and any(p.mode == "COMPETING_TRAP" for p in trap_report.proposals)) else bot_y - 1.35
    for k, lbl in active_leg:
        ax.add_patch(patches.Circle((lx, ly), 0.21, facecolor=COLORS[k], edgecolor="none"))
        ax.text(lx + 0.32, ly, lbl, ha="left", va="center", fontsize=17, color=COLORS["Ink"])
        lx += 1.95

    ax.set_xlim(x_min - pad_x, x_max + pad_x)
    ax.set_ylim(min(bot_y, ly) - 0.9, top_y + 1.0)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    ax.set_title(f"A.  Substrate Pharmacophore ({substrate_title})", loc="left", fontweight="bold", pad=14, color=COLORS["Ink"])


def plot_pharmacophore_codesign_map(
    reports: Sequence[EnsemblePharmacophoreReport],
    short_labels: Sequence[str],
    out_path: str | Path,
    *,
    substrate_smiles: str,
    substrate_title: str = "Target Substrate",
    focal_index: int | None = None,
    trap_index: int | None = None,
    figure_title: str = "Pharmacophore-Guided Enzyme–Substrate Co-Design",
    dpi: int = 300,
) -> Path:
    """Render a generalizable 300-DPI, 18 pt, minimal-text 2-panel pharmacophore figure.

    Works for ANY substrate SMILES and ANY sequence of EnsemblePharmacophoreReport objects.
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
        width_ratios=[1.22, 1.0],
        height_ratios=[0.30, 1.0],
        wspace=0.24,
        hspace=0.14,
        left=0.03, right=0.97, top=0.845, bottom=0.10,
    )

    fig.suptitle(figure_title, fontsize=25, fontweight="bold", color=COLORS["Ink"], y=0.95)

    # Panel A: 100% auto-generated RDKit 2D pharmacophore map
    ax_a = fig.add_subplot(gs[:, 0])
    focal_rep = reports[focal_index] if (focal_index is not None and 0 <= focal_index < len(reports)) else None
    trap_rep = reports[trap_index] if (trap_index is not None and 0 <= trap_index < len(reports)) else None
    _draw_rdkit_pharmacophore_2d(
        ax_a, substrate_smiles, focal_report=focal_rep, trap_report=trap_rep, substrate_title=substrate_title,
    )

    # Panel B Top: Continuous 2D Gaussian S_NAC(d, theta)
    ax_b_top = fig.add_subplot(gs[0, 1])
    n_var = len(reports)
    nac_vals = [float(r.mean_nac_cf or 0.0) for r in reports]
    x_pos = np.arange(n_var)
    bar_colors = [COLORS["Satisfied"] if v >= 0.30 else ("#F59E0B" if v > 0 else "#CBD5E1") for v in nac_vals]
    bars = ax_b_top.bar(x_pos, nac_vals, width=0.55, color=bar_colors, edgecolor=COLORS["Ink"], linewidth=1.8)
    ax_b_top.set_ylim(0, 1.10)
    ax_b_top.set_xlim(-0.5, n_var - 0.5)
    ax_b_top.set_xticks([])
    ax_b_top.set_yticks([0.0, 0.5, 1.0])
    ax_b_top.set_ylabel("S_NAC", fontweight="bold")
    ax_b_top.spines["top"].set_visible(False)
    ax_b_top.spines["right"].set_visible(False)
    ax_b_top.set_title("B.  Ensemble Complementarity & Preorganization", loc="left", fontweight="bold", pad=12, color=COLORS["Ink"])
    for b, v in zip(bars, nac_vals):
        ax_b_top.text(b.get_x() + b.get_width() / 2, v + 0.05, f"{v:.2f}", ha="center", va="bottom", fontsize=18, fontweight="bold", color=COLORS["Ink"])

    # Panel B Bottom: Auto-derived Feature-Group x Variant Heatmap
    ax_b = fig.add_subplot(gs[1, 1])
    row_names, mat = _derive_heatmap_rows(reports)
    im = ax_b.imshow(np.nan_to_num(mat, nan=0.0), cmap="YlGnBu", vmin=0.0, vmax=1.0, aspect="auto")
    ax_b.set_xticks(np.arange(n_var))
    ax_b.set_xticklabels(short_labels, fontweight="bold")
    ax_b.set_yticks(np.arange(len(row_names)))
    ax_b.set_yticklabels(row_names, fontweight="bold")

    for i in range(len(row_names)):
        for j in range(n_var):
            val = mat[i, j]
            if np.isnan(val):
                ax_b.text(j, i, "—", ha="center", va="center", fontsize=18, color=COLORS["Muted"])
                continue
            is_trap = (row_names[i] == "Distal -COO-" and len(reports[j].trap_contacts) > 0 and (reports[j].mean_nac_cf or 0.0) < 0.1)
            txt_col = "white" if val >= 0.62 else COLORS["Ink"]
            lbl = f"{int(round(val * 100))}%"
            if is_trap:
                lbl = f"TRAP\n{int(round(val * 100))}%"
                ax_b.add_patch(patches.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, edgecolor=COLORS["Trap"], linewidth=3.5))
                txt_col = COLORS["Trap"] if val < 0.62 else "#FEE2E2"
            ax_b.text(j, i, lbl, ha="center", va="center", fontsize=18, fontweight="bold", color=txt_col)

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
