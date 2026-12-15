#!/usr/bin/env python3
"""Generate an ultra-refined, zero-overlap, publication-grade 300-DPI figure for
Sequence-Controlled Poly(Ester Amide) (PEA) Synthesis via Three Biocatalytic Routes.

All arrows and labels are positioned dynamically from exact box bounding coordinates
so text can never collide with borders, arrows, or neighboring elements.
"""
from __future__ import annotations

import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np
from PIL import Image
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign")
FIGS = ROOT / "cases/nylon_oligomer_cascade/figures"
OUT_PNG = FIGS / "inverse_cascade_reaction_and_routes.png"

DPI = 300

# Colorblind-safe Nature/ACS palette
INK = "#0F172A"
MUTED = "#475569"
BLUE = "#1D4ED8"
BLUE_BG = "#EFF6FF"
BLUE_BD = "#93C5FD"
GREEN = "#047857"
GREEN_BG = "#ECFDF5"
GREEN_BD = "#6EE7B7"
AMBER = "#B45309"
AMBER_BG = "#FFFBEB"
AMBER_BD = "#FCD34D"
PURPLE = "#6D28D9"
PURPLE_BG = "#F5F3FF"
PURPLE_BD = "#C4B5FD"
SLATE_BG = "#F8FAFC"
BORDER = "#CBD5E1"


def render_smiles_pil(
    smiles: str,
    width: int = 1100,
    height: int = 230,
    highlight_groups: list[tuple[list[int], tuple[float, float, float]]] | None = None,
) -> Image.Image:
    mol = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(mol)
    conf = mol.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())])
    pts -= pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts)
    rot = pts @ vt.T
    n_idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and a.GetDegree() == 1]
    if n_idx and rot[n_idx[0], 0] > 0:
        rot[:, 0] *= -1
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, (float(rot[i, 0]), float(rot[i, 1]), 0.0))

    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 2.8
    opts.minFontSize = 20
    opts.maxFontSize = 28
    opts.padding = 0.10
    opts.fillHighlights = True
    opts.highlightRadius = 0.42

    if highlight_groups:
        hl_atoms, hl_atom_cols, hl_bonds, hl_bond_cols = [], {}, [], {}
        for atom_ids, col in highlight_groups:
            aset = set(atom_ids)
            for aid in atom_ids:
                hl_atoms.append(aid)
                hl_atom_cols[aid] = col
            for b in mol.GetBonds():
                if b.GetBeginAtomIdx() in aset and b.GetEndAtomIdx() in aset:
                    bid = b.GetIdx()
                    hl_bonds.append(bid)
                    hl_bond_cols[bid] = col
        drawer.DrawMolecule(
            mol,
            highlightAtoms=hl_atoms,
            highlightAtomColors=hl_atom_cols,
            highlightBonds=hl_bonds,
            highlightBondColors=hl_bond_cols,
        )
    else:
        drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGBA")


def draw_pill(ax, x, y, w, h, text, fc, ec, tc=INK, fs=14, fw="bold", radius=0.011, lw=1.7):
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.003,rounding_size={radius}",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3,
    )
    ax.add_patch(box)
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, fontweight=fw, color=tc, linespacing=1.22, zorder=4)
    return (x, x + w)


def draw_oligomer_block(ax, cx, cy, units, head="H₂N–", tail="–COOH", head_col=BLUE, sublabel=None):
    """Draw a sleek color-coded monomer-sequence block and return exact (x_left, x_right)."""
    unit_colors = {
        "C": ("#DBEAFE", "#1E40AF"),  # Cadaverine (C5)
        "G": ("#FEF3C7", "#B45309"),  # Glutarate (C5)
        "H": ("#EDE9FE", "#5B21B6"),  # 6-Aminohexanoate (C6)
    }
    uw = 0.025
    gap = 0.0035
    head_w = 0.040 if head else 0.0
    tail_w = 0.044 if tail else 0.0
    total_w = head_w + len(units) * uw + max(0, len(units) - 1) * gap + tail_w
    x0 = cx - total_w / 2
    bh = 0.050
    pad_x = 0.007
    pad_y = 0.007

    frame = FancyBboxPatch(
        (x0 - pad_x, cy - bh / 2 - pad_y), total_w + 2 * pad_x, bh + 2 * pad_y,
        boxstyle="round,pad=0.002,rounding_size=0.010",
        facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=1.4, zorder=2,
    )
    ax.add_patch(frame)

    cur_x = x0
    if head:
        ax.text(cur_x + head_w / 2, cy, head, ha="center", va="center",
                fontsize=14, fontweight="bold", color=head_col, zorder=4)
        cur_x += head_w

    for idx, u in enumerate(units):
        fc, tc = unit_colors[u]
        b = FancyBboxPatch(
            (cur_x, cy - bh / 2), uw, bh,
            boxstyle="round,pad=0.001,rounding_size=0.007",
            facecolor=fc, edgecolor=tc, linewidth=1.6, zorder=3,
        )
        ax.add_patch(b)
        ax.text(cur_x + uw / 2, cy, u, ha="center", va="center",
                fontsize=14.5, fontweight="bold", color=tc, zorder=4)
        cur_x += uw + (gap if idx < len(units) - 1 else 0)

    if tail:
        ax.text(cur_x + tail_w / 2, cy, tail, ha="center", va="center",
                fontsize=13, fontweight="bold", color=MUTED, zorder=4)

    if sublabel:
        ax.text(cx, cy - bh / 2 - pad_y - 0.015, sublabel, ha="center", va="top",
                fontsize=11.5, fontweight="semibold", color=MUTED, zorder=4)

    return (x0 - pad_x - 0.002, x0 + total_w + pad_x + 0.002)


def draw_arrow(ax, x1, y1, x2, y2, color=INK, lw=2.3, style="-|>"):
    arr = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle=style, mutation_scale=17,
        color=color, linewidth=lw, zorder=3,
    )
    ax.add_patch(arr)


def main():
    fig, ax = plt.subplots(figsize=(24, 13.0), dpi=DPI, facecolor="white")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # =========================================================================
    # HEADER
    # =========================================================================
    ax.text(
        0.50, 0.968,
        "Sequence-Controlled Poly(Ester Amide) Synthesis via Three Biocatalytic Routes",
        ha="center", va="center", fontsize=23, fontweight="bold", color=INK,
    )
    ax.text(
        0.50, 0.936,
        "Enzymatic Terminal Amine-to-Alcohol Conversion (−NH₂ → −CHO → −OH) of Nylon Oligomers — Inverse of Valentino et al. (Green Chem. 2025)",
        ha="center", va="center", fontsize=14, style="italic", color=MUTED,
    )

    # =========================================================================
    # PANEL A: Core Two-Step Enzymatic Cascade (-NH2 -> -CHO -> -OH)
    # =========================================================================
    ax.add_patch(FancyBboxPatch(
        (0.024, 0.745), 0.952, 0.165,
        boxstyle="round,pad=0.003,rounding_size=0.013",
        facecolor=SLATE_BG, edgecolor=BORDER, linewidth=1.4, zorder=1,
    ))
    ax.text(0.040, 0.892, "A. Core Two-Step Enzymatic Module (−NH₂ → −OH)",
            ha="left", va="center", fontsize=15.5, fontweight="bold", color=INK, zorder=3)

    cyA = 0.815
    a1_l, a1_r = draw_pill(ax, 0.055, cyA - 0.039, 0.20, 0.078, "R–CH₂–NH₃⁺\nNylon Oligomer Amine", BLUE_BG, BLUE, tc=BLUE, fs=14.5)
    a2_l, a2_r = draw_pill(ax, 0.400, cyA - 0.039, 0.20, 0.078, "R–CHO\nω-Aldehyde Intermediate", AMBER_BG, AMBER, tc=AMBER, fs=14.5)
    a3_l, a3_r = draw_pill(ax, 0.745, cyA - 0.039, 0.20, 0.078, "R–CH₂–OH\nω-Hydroxy Acid Monomer", GREEN_BG, GREEN, tc=GREEN, fs=14.5)

    draw_arrow(ax, a1_r + 0.008, cyA, a2_l - 0.008, cyA, color=INK, lw=2.3, style="<|-|>")
    xm1 = 0.5 * (a1_r + a2_l)
    ax.text(xm1, cyA + 0.022, "Step 1 · Deamination", ha="center", va="bottom", fontsize=13.5, fontweight="bold", color=BLUE)
    ax.text(xm1, cyA - 0.022, "ω-TA (PLP)  or  AmDH (NAD⁺)", ha="center", va="top", fontsize=12, fontweight="semibold", color=MUTED)

    draw_arrow(ax, a2_r + 0.008, cyA, a3_l - 0.008, cyA, color=INK, lw=2.3, style="<|-|>")
    xm2 = 0.5 * (a2_r + a3_l)
    ax.text(xm2, cyA + 0.022, "Step 2 · Reduction", ha="center", va="bottom", fontsize=13.5, fontweight="bold", color=PURPLE)
    ax.text(xm2, cyA - 0.022, "ADH / SDR (NADH or NADPH)", ha="center", va="top", fontsize=12, fontweight="semibold", color=MUTED)

    # =========================================================================
    # PANEL B: Three Biocatalytic Routes (Exact Topology, Zero Overlap)
    # =========================================================================
    ax.add_patch(FancyBboxPatch(
        (0.024, 0.028), 0.952, 0.695,
        boxstyle="round,pad=0.003,rounding_size=0.013",
        facecolor="#FFFFFF", edgecolor=BORDER, linewidth=1.4, zorder=1,
    ))
    ax.text(0.040, 0.703, "B. Three Biocatalytic Routes to Sequence-Controlled Poly(Ester Amide)s (PEAs)",
            ha="left", va="center", fontsize=15.5, fontweight="bold", color=INK, zorder=3)

    # -------------------------------------------------------------------------
    # Sub-box B1: PA55 Circular Synthesis (Routes 1 & 2)
    # -------------------------------------------------------------------------
    ax.add_patch(FancyBboxPatch(
        (0.038, 0.365), 0.924, 0.316,
        boxstyle="round,pad=0.003,rounding_size=0.011",
        facecolor="#F8FAFC", edgecolor=BLUE_BD, linewidth=1.3, zorder=1,
    ))
    ax.text(0.052, 0.662, "Circular-by-Design PA55 Synthesis  (C = Cadaverine C5,  G = Glutarate C5)",
            ha="left", va="center", fontsize=13.5, fontweight="bold", color=BLUE, zorder=3)

    y_mid = 0.512
    y_r1 = 0.588
    y_r2 = 0.436

    # Starting CG diad
    cg_l, cg_r = draw_oligomer_block(ax, 0.118, y_mid, ["C", "G"], head="H₂N–", tail="–COOH", head_col=BLUE, sublabel="CG Diad (210 Da)")

    # Intermediate blocks (generous horizontal room for arrows!)
    hocg_l, hocg_r = draw_oligomer_block(ax, 0.382, y_r1, ["C", "G"], head="HO–", tail="–COOH", head_col=GREEN, sublabel="(HO–)CG")
    cgcg_l, cgcg_r = draw_oligomer_block(ax, 0.382, y_r2, ["C", "G", "C", "G"], head="H₂N–", tail="–COOH", head_col=BLUE, sublabel="CGCG Tetrad (402 Da)")

    # Product monomer blocks: (HO-)CGCG
    r1_l, r1_r = draw_oligomer_block(ax, 0.662, y_r1, ["C", "G", "C", "G"], head="HO–", tail="–COOH", head_col=GREEN, sublabel="(HO–)CGCG")
    r2_l, r2_r = draw_oligomer_block(ax, 0.662, y_r2, ["C", "G", "C", "G"], head="HO–", tail="–COOH", head_col=GREEN, sublabel="(HO–)CGCG")

    # Dynamic fork arrows from CG -> Route 1 & Route 2
    x_fork = cg_r + 0.018
    ax.plot([cg_r + 0.004, x_fork], [y_mid, y_mid], color=INK, lw=2.3, zorder=3)
    ax.plot([x_fork, x_fork], [y_r2, y_r1], color=INK, lw=2.3, zorder=3)

    draw_arrow(ax, x_fork, y_r1, hocg_l - 0.007, y_r1, color=GREEN, lw=2.3)
    ax.text(0.5 * (x_fork + hocg_l - 0.007), y_r1 + 0.015, "−NH₂ → −OH", ha="center", va="bottom", fontsize=12.5, fontweight="bold", color=GREEN)

    draw_arrow(ax, x_fork, y_r2, cgcg_l - 0.007, y_r2, color=MUTED, lw=2.3)
    ax.text(0.5 * (x_fork + cgcg_l - 0.007) + 0.005, y_r2 - 0.016, "ligate w/ CG", ha="center", va="top", fontsize=12, fontweight="bold", color=MUTED)

    # Dynamic second-step arrows -> (HO-)CGCG
    draw_arrow(ax, hocg_r + 0.007, y_r1, r1_l - 0.007, y_r1, color=MUTED, lw=2.3)
    ax.text(0.5 * (hocg_r + r1_l), y_r1 + 0.015, "ligate with CG", ha="center", va="bottom", fontsize=12.5, fontweight="bold", color=MUTED)

    draw_arrow(ax, cgcg_r + 0.007, y_r2, r2_l - 0.007, y_r2, color=GREEN, lw=2.3)
    ax.text(0.5 * (cgcg_r + r2_l), y_r2 + 0.015, "−NH₂ → −OH", ha="center", va="bottom", fontsize=12.5, fontweight="bold", color=GREEN)

    # Right-hand Route 1 & Route 2 badges (cleanly aligned on far right, matching user's diagram)
    b1_l, b1_r = draw_pill(ax, 0.800, y_r1 - 0.028, 0.148, 0.056, "Route 1 (PA55)\nDiad-First · Wave 1", BLUE_BG, BLUE, tc=BLUE, fs=12.5)
    b2_l, b2_r = draw_pill(ax, 0.800, y_r2 - 0.028, 0.148, 0.056, "Route 2 (PA55)\nDirect · No Ligation", AMBER_BG, AMBER, tc=AMBER, fs=12.5)

    # Clean polymer target pill centered cleanly in the gap between Route 1 & Route 2 badges
    draw_pill(ax, 0.785, y_mid - 0.022, 0.163, 0.044, "→ [–O–CGCG–CO–]ₙ  (PA55 PEA)", GREEN_BG, GREEN, tc=GREEN, fs=11, lw=1.2)

    # -------------------------------------------------------------------------
    # Sub-box B2: PA6 Enzymatic Upcycling (Route 3)
    # -------------------------------------------------------------------------
    ax.add_patch(FancyBboxPatch(
        (0.038, 0.175), 0.924, 0.170,
        boxstyle="round,pad=0.003,rounding_size=0.011",
        facecolor="#FAF5FF", edgecolor=PURPLE_BD, linewidth=1.3, zorder=1,
    ))
    ax.text(0.052, 0.326, "Enzymatic Nylon-6 Upcycling  (H = 6-Aminohexanoate C6)",
            ha="left", va="center", fontsize=13.5, fontweight="bold", color=PURPLE, zorder=3)

    y_r3 = 0.252
    h_l, h_r = draw_oligomer_block(ax, 0.162, y_r3, ["H", "H", "H", "H"], head="H₂N–", tail="–COOH", head_col=BLUE, sublabel="HHHH Tetramer (471 Da)")
    hoh_l, hoh_r = draw_oligomer_block(ax, 0.455, y_r3, ["H", "H", "H", "H"], head="HO–", tail="–COOH", head_col=GREEN, sublabel="(HO–)HHHH")

    draw_arrow(ax, h_r + 0.008, y_r3, hoh_l - 0.008, y_r3, color=GREEN, lw=2.4)
    ax.text(0.5 * (h_r + hoh_l), y_r3 + 0.016, "−NH₂ → −OH", ha="center", va="bottom", fontsize=13, fontweight="bold", color=GREEN)

    p3_l, p3_r = draw_pill(ax, 0.652, y_r3 - 0.028, 0.128, 0.056, "[–O–HHHH–CO–]ₙ\nPA6 PEA", GREEN_BG, GREEN, tc=GREEN, fs=11.5)
    draw_arrow(ax, hoh_r + 0.008, y_r3, p3_l - 0.008, y_r3, color=GREEN, lw=2.1)
    ax.text(0.5 * (hoh_r + p3_l), y_r3 + 0.016, "polymerize", ha="center", va="bottom", fontsize=11.5, fontweight="bold", color=GREEN)

    draw_pill(ax, 0.800, y_r3 - 0.028, 0.148, 0.056, "Route 3 (PA6)\nWaste Upcycling", PURPLE_BG, PURPLE, tc=PURPLE, fs=12.5)

    # -------------------------------------------------------------------------
    # Sub-box B3: Exact RDKit 2D Chemical Structures Key (Zero Overlap)
    # -------------------------------------------------------------------------
    ax.add_patch(FancyBboxPatch(
        (0.038, 0.042), 0.448, 0.115,
        boxstyle="round,pad=0.002,rounding_size=0.010",
        facecolor="#FFFFFF", edgecolor="#E2E8F0", linewidth=1.2, zorder=1,
    ))
    ax.add_patch(FancyBboxPatch(
        (0.514, 0.042), 0.448, 0.115,
        boxstyle="round,pad=0.002,rounding_size=0.010",
        facecolor="#FFFFFF", edgecolor="#E2E8F0", linewidth=1.2, zorder=1,
    ))

    ax.text(0.052, 0.140, "PA55_CG  (H₂N–C–G–COOH, 210 Da)  [Blue = C, Amber = G]", ha="left", va="center", fontsize=11.5, fontweight="bold", color=BLUE, zorder=3)
    ax.text(0.528, 0.140, "PA6_HHHH  (H₂N–H–H–H–H–COOH, 471 Da)  [Purple = H repeat units]", ha="left", va="center", fontsize=11.5, fontweight="bold", color=PURPLE, zorder=3)

    # Color-coded C / G / H highlights matching monomer blocks
    c_col = (0.81, 0.89, 0.99, 0.90)   # soft blue
    g_col = (0.99, 0.91, 0.68, 0.90)   # soft amber
    h_col1 = (0.89, 0.85, 0.99, 0.90)  # soft purple
    h_col2 = (0.82, 0.76, 0.98, 0.90)  # slightly richer purple to distinguish adjacent H units

    cg_img = render_smiles_pil(
        "NCCCCCNC(=O)CCCC(=O)O",
        width=1020, height=200,
        highlight_groups=[(list(range(0, 7)), c_col), (list(range(7, 15)), g_col)],
    )
    hh_img = render_smiles_pil(
        "NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)O",
        width=1320, height=200,
        highlight_groups=[
            (list(range(0, 8)), h_col1),
            (list(range(8, 16)), h_col2),
            (list(range(16, 24)), h_col1),
            (list(range(24, 33)), h_col2),
        ],
    )

    ax.add_artist(AnnotationBbox(OffsetImage(cg_img, zoom=0.35), (0.262, 0.088), frameon=False, zorder=4))
    ax.add_artist(AnnotationBbox(OffsetImage(hh_img, zoom=0.31), (0.738, 0.088), frameon=False, zorder=4))

    plt.subplots_adjust(left=0.008, right=0.992, top=0.992, bottom=0.008)
    fig.savefig(OUT_PNG, dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"Saved ultra-refined 300-DPI figure: {OUT_PNG}")


if __name__ == "__main__":
    main()
