#!/usr/bin/env python3
"""Generate a publication-grade 300-DPI figure for the Target Reaction & Three Routes
for Sequence-Controlled Poly(Ester Amide) (PEA) Synthesis:
  - Panel A: Two-step enzymatic -NH2 -> -CHO -> -OH cascade module
  - Panel B: Exact branching synthesis topology (Route 1 & Route 2 PA55 -> HO-CGCG -> PEA;
             Route 3 PA6 HHHH -> HO-HHHH -> PEA) with color-coded monomer blocks and
             crisp RDKit 2D chemical structures.
"""
from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.offsetbox import OffsetImage, AnnotationBbox
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D
from PIL import Image
import io

ROOT = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign")
FIGS = ROOT / "cases/nylon_oligomer_cascade/figures"
OUT_PNG = FIGS / "inverse_cascade_reaction_and_routes.png"

DPI = 300

# Color palette (colorblind-safe, clean Nature/ACS style)
INK = "#0F172A"
MUTED = "#475569"
BLUE = "#1D4ED8"
BLUE_BG = "#EFF6FF"
GREEN = "#059669"
GREEN_BG = "#ECFDF5"
AMBER = "#D97706"
AMBER_BG = "#FFFBEB"
PURPLE = "#7C3AED"
PURPLE_BG = "#F5F3FF"
SLATE_BG = "#F8FAFC"
BORDER = "#CBD5E1"


def render_smiles_pil(smiles: str, width: int = 920, height: int = 210) -> Image.Image:
    mol = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(mol)
    # Align horizontally along principal axis
    conf = mol.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())])
    pts -= pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts)
    rot = pts @ vt.T
    # Ensure terminal N is on the left
    n_idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and a.GetDegree() == 1]
    if n_idx and rot[n_idx[0], 0] > 0:
        rot[:, 0] *= -1
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, (float(rot[i, 0]), float(rot[i, 1]), 0.0))

    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 2.6
    opts.minFontSize = 18
    opts.maxFontSize = 26
    opts.padding = 0.08
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGBA")


def draw_pill(ax, x, y, w, h, text, fc, ec, tc=INK, fs=16, fw="bold", radius=0.012, lw=1.8):
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=f"round,pad=0.004,rounding_size={radius}",
        facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3,
    )
    ax.add_patch(box)
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, fontweight=fw, color=tc, zorder=4)


def draw_oligomer_block(ax, cx, cy, units, head="H₂N–", tail="–COOH", head_col=BLUE, sublabel=None):
    """Draw a sleek color-coded monomer-sequence block (e.g., H2N-[C]-[G]-COOH)."""
    unit_colors = {
        "C": ("#DBEAFE", "#1E40AF"),  # Cadaverine (C5 diamine)
        "G": ("#FEF3C7", "#B45309"),  # Glutarate (C5 diacid)
        "H": ("#EDE9FE", "#5B21B6"),  # 6-Aminohexanoate (PA6)
    }
    uw = 0.029
    gap = 0.004
    head_w = 0.044 if head else 0.0
    tail_w = 0.046 if tail else 0.0
    total_w = head_w + len(units) * uw + max(0, len(units) - 1) * gap + tail_w
    x0 = cx - total_w / 2
    bh = 0.058

    # Outer subtle pill frame
    frame = FancyBboxPatch(
        (x0 - 0.008, cy - bh / 2 - 0.008), total_w + 0.016, bh + 0.016,
        boxstyle="round,pad=0.002,rounding_size=0.012",
        facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=1.4, zorder=2,
    )
    ax.add_patch(frame)

    cur_x = x0
    if head:
        ax.text(cur_x + head_w / 2, cy, head, ha="center", va="center",
                fontsize=15.5, fontweight="bold", color=head_col, zorder=4)
        cur_x += head_w

    for idx, u in enumerate(units):
        fc, tc = unit_colors[u]
        b = FancyBboxPatch(
            (cur_x, cy - bh / 2), uw, bh,
            boxstyle="round,pad=0.001,rounding_size=0.008",
            facecolor=fc, edgecolor=tc, linewidth=1.6, zorder=3,
        )
        ax.add_patch(b)
        ax.text(cur_x + uw / 2, cy, u, ha="center", va="center",
                fontsize=16, fontweight="bold", color=tc, zorder=4)
        cur_x += uw + (gap if idx < len(units) - 1 else 0)

    if tail:
        ax.text(cur_x + tail_w / 2, cy, tail, ha="center", va="center",
                fontsize=14.5, fontweight="bold", color=MUTED, zorder=4)

    if sublabel:
        ax.text(cx, cy - bh / 2 - 0.028, sublabel, ha="center", va="top",
                fontsize=12.5, fontweight="semibold", color=MUTED, zorder=4)

    return (x0 - 0.008, x0 + total_w + 0.008)


def arrow(ax, x1, y1, x2, y2, color=INK, lw=2.3, style="-|>", rad=0.0):
    arr = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle=style, mutation_scale=18,
        color=color, linewidth=lw,
        connectionstyle=f"arc3,rad={rad}", zorder=3,
    )
    ax.add_patch(arr)


def main():
    fig, ax = plt.subplots(figsize=(22, 12.2), dpi=DPI, facecolor="white")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # Main Title
    ax.text(
        0.50, 0.968,
        "Target Chemistry: Sequence-Controlled Poly(Ester Amide) Synthesis via Three Biocatalytic Routes",
        ha="center", va="center", fontsize=22, fontweight="bold", color=INK,
    )
    ax.text(
        0.50, 0.935,
        "Terminal Amine-to-Alcohol Conversion (−NH₂ → −OH) of Nylon Oligomers — Inverse of Valentino et al. (Green Chem. 2025)",
        ha="center", va="center", fontsize=14.5, style="italic", color=MUTED,
    )

    # =========================================================================
    # PANEL A (TOP): Two-Step Biocatalytic -NH2 -> -CHO -> -OH Module
    # =========================================================================
    panelA = FancyBboxPatch(
        (0.025, 0.725), 0.95, 0.185,
        boxstyle="round,pad=0.004,rounding_size=0.014",
        facecolor=SLATE_BG, edgecolor=BORDER, linewidth=1.4, zorder=1,
    )
    ax.add_patch(panelA)
    ax.text(0.042, 0.888, "A. Core Two-Step Enzymatic Module (−NH₂ → −OH)",
            ha="left", va="center", fontsize=16, fontweight="bold", color=INK, zorder=3)

    cyA = 0.805
    draw_pill(ax, 0.055, cyA - 0.042, 0.19, 0.084, "R–CH₂–NH₃⁺\nNylon Oligomer Amine", BLUE_BG, BLUE, tc=BLUE, fs=15.5)
    draw_pill(ax, 0.405, cyA - 0.042, 0.19, 0.084, "R–CHO\nω-Aldehyde Interm.", AMBER_BG, AMBER, tc="#92400E", fs=15.5)
    draw_pill(ax, 0.755, cyA - 0.042, 0.19, 0.084, "R–CH₂–OH\nω-Hydroxy Acid Monomer", GREEN_BG, GREEN, tc="#065F46", fs=15.5)

    arrow(ax, 0.252, cyA, 0.398, cyA, color=INK, lw=2.4, style="<|-|>")
    ax.text(0.325, cyA + 0.032, "Step 1 · Deamination", ha="center", va="bottom", fontsize=14, fontweight="bold", color=BLUE)
    ax.text(0.325, cyA - 0.028, "ω-TA (PLP)  or  AmDH (NAD⁺)", ha="center", va="top", fontsize=12.5, fontweight="semibold", color=MUTED)

    arrow(ax, 0.602, cyA, 0.748, cyA, color=INK, lw=2.4, style="<|-|>")
    ax.text(0.675, cyA + 0.032, "Step 2 · Reduction", ha="center", va="bottom", fontsize=14, fontweight="bold", color=PURPLE)
    ax.text(0.675, cyA - 0.028, "ADH / SDR (NADH or NADPH)", ha="center", va="top", fontsize=12.5, fontweight="semibold", color=MUTED)

    # =========================================================================
    # PANEL B (MAIN): Exact 3-Route Branching Topology -> Sequence-Controlled PEA
    # =========================================================================
    panelB = FancyBboxPatch(
        (0.025, 0.040), 0.95, 0.660,
        boxstyle="round,pad=0.004,rounding_size=0.014",
        facecolor="#FFFFFF", edgecolor=BORDER, linewidth=1.4, zorder=1,
    )
    ax.add_patch(panelB)
    ax.text(0.042, 0.676, "B. Three Biocatalytic Routes to Sequence-Controlled Poly(Ester Amide)s (PEAs)",
            ha="left", va="center", fontsize=16, fontweight="bold", color=INK, zorder=3)

    # --- PA55 Circular Synthesis Section (Routes 1 & 2) ---
    pa55_bg = FancyBboxPatch(
        (0.040, 0.325), 0.92, 0.325,
        boxstyle="round,pad=0.003,rounding_size=0.012",
        facecolor="#F8FAFC", edgecolor="#DBEAFE", linewidth=1.3, zorder=1,
    )
    ax.add_patch(pa55_bg)
    ax.text(0.055, 0.628, "Circular-by-Design PA55 Synthesis  (C = Cadaverine C5,  G = Glutarate C5)",
            ha="left", va="center", fontsize=13.5, fontweight="bold", color=BLUE, zorder=3)

    y_mid = 0.475
    y_r1 = 0.555
    y_r2 = 0.395

    # Starting CG block
    cg_l, cg_r = draw_oligomer_block(ax, 0.120, y_mid, ["C", "G"], head="H₂N–", tail="–COOH", head_col=BLUE, sublabel="CG Diad (210 Da)")

    # Orthogonal branching fork (matches user's schematic cleanly!)
    x_fork = 0.220
    ax.plot([cg_r + 0.005, x_fork], [y_mid, y_mid], color=INK, lw=2.4, zorder=3)
    ax.plot([x_fork, x_fork], [y_r2, y_r1], color=INK, lw=2.4, zorder=3)
    arrow(ax, x_fork, y_r1, 0.305, y_r1, color=GREEN, lw=2.4)
    arrow(ax, x_fork, y_r2, 0.275, y_r2, color=MUTED, lw=2.4)

    # Branch labels
    ax.text(0.262, y_r1 + 0.018, "−NH₂ → −OH", ha="center", va="bottom", fontsize=13, fontweight="bold", color=GREEN)
    ax.text(0.248, y_r2 - 0.022, "ligate with CG", ha="center", va="top", fontsize=12.5, fontweight="bold", color=MUTED)

    # Route 1 intermediate: (HO-)CG
    hocg_l, hocg_r = draw_oligomer_block(ax, 0.388, y_r1, ["C", "G"], head="HO–", tail="–COOH", head_col=GREEN, sublabel="(HO–)CG")
    # Route 2 intermediate: CGCG
    cgcg_l, cgcg_r = draw_oligomer_block(ax, 0.388, y_r2, ["C", "G", "C", "G"], head="H₂N–", tail="–COOH", head_col=BLUE, sublabel="CGCG Tetrad (402 Da)")

    # Second arrows -> (HO-)CGCG
    arrow(ax, hocg_r + 0.008, y_r1, 0.562, y_r1, color=MUTED, lw=2.4)
    ax.text(0.517, y_r1 + 0.018, "ligate with CG", ha="center", va="bottom", fontsize=12.5, fontweight="bold", color=MUTED)

    arrow(ax, cgcg_r + 0.008, y_r2, 0.562, y_r2, color=GREEN, lw=2.4)
    ax.text(0.532, y_r2 + 0.018, "−NH₂ → −OH", ha="center", va="bottom", fontsize=13, fontweight="bold", color=GREEN)

    # Target monomer: (HO-)CGCG (shared target shown for both routes cleanly)
    r1_l, r1_r = draw_oligomer_block(ax, 0.678, y_r1, ["C", "G", "C", "G"], head="HO–", tail="–COOH", head_col=GREEN, sublabel="(HO–)CGCG")
    r2_l, r2_r = draw_oligomer_block(ax, 0.678, y_r2, ["C", "G", "C", "G"], head="HO–", tail="–COOH", head_col=GREEN, sublabel="(HO–)CGCG")

    # Route badges + polymerization to PEA
    draw_pill(ax, 0.812, y_r1 - 0.028, 0.135, 0.056, "Route 1 (PA55)\nWave-1 Primary", BLUE_BG, BLUE, tc=BLUE, fs=13)
    draw_pill(ax, 0.812, y_r2 - 0.028, 0.135, 0.056, "Route 2 (PA55)\nNo Ligation Step", AMBER_BG, AMBER, tc="#92400E", fs=13)

    # Small polymer target note linking right side
    ax.text(0.879, 0.475, "↓ polycondensation\n[–O–CGCG–CO–]ₙ  (PA55 PEA)", ha="center", va="center",
            fontsize=11.5, fontweight="bold", color=GREEN,
            bbox=dict(boxstyle="round,pad=0.25", fc=GREEN_BG, ec=GREEN, lw=1.0), zorder=4)

    # --- PA6 Upcycling Section (Route 3) ---
    pa6_bg = FancyBboxPatch(
        (0.040, 0.168), 0.92, 0.145,
        boxstyle="round,pad=0.003,rounding_size=0.012",
        facecolor="#FAF5FF", edgecolor="#DDD6FE", linewidth=1.3, zorder=1,
    )
    ax.add_patch(pa6_bg)
    ax.text(0.055, 0.294, "Enzymatic Nylon-6 Upcycling  (H = 6-Aminohexanoate C6)",
            ha="left", va="center", fontsize=13.5, fontweight="bold", color=PURPLE, zorder=3)

    y_r3 = 0.230
    h_l, h_r = draw_oligomer_block(ax, 0.172, y_r3, ["H", "H", "H", "H"], head="H₂N–", tail="–COOH", head_col=BLUE, sublabel="HHHH Tetramer (471 Da)")
    arrow(ax, h_r + 0.010, y_r3, 0.372, y_r3, color=GREEN, lw=2.5)
    ax.text(0.328, y_r3 + 0.020, "−NH₂ → −OH", ha="center", va="bottom", fontsize=13.5, fontweight="bold", color=GREEN)
    hoh_l, hoh_r = draw_oligomer_block(ax, 0.490, y_r3, ["H", "H", "H", "H"], head="HO–", tail="–COOH", head_col=GREEN, sublabel="(HO–)HHHH")

    arrow(ax, hoh_r + 0.010, y_r3, 0.684, y_r3, color=GREEN, lw=2.2, style="-|>")
    ax.text(0.646, y_r3 + 0.020, "polymerize", ha="center", va="bottom", fontsize=12, fontweight="bold", color=GREEN)
    draw_pill(ax, 0.690, y_r3 - 0.028, 0.110, 0.056, "[–O–HHHH–CO–]ₙ\nPA6 PEA", GREEN_BG, GREEN, tc="#065F46", fs=11.5)
    draw_pill(ax, 0.812, y_r3 - 0.028, 0.135, 0.056, "Route 3 (PA6)\nWaste Upcycling", PURPLE_BG, PURPLE, tc=PURPLE, fs=13)

    # --- Bottom Strip: Exact RDKit Chemical Structures of CG and HHHH ---
    cg_img = render_smiles_pil("NCCCCCNC(=O)CCCC(=O)O", width=960, height=200)
    hh_img = render_smiles_pil("NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)O", width=1280, height=200)

    ab1 = AnnotationBbox(OffsetImage(cg_img, zoom=0.39), (0.285, 0.095), frameon=False, zorder=4)
    ab2 = AnnotationBbox(OffsetImage(hh_img, zoom=0.35), (0.745, 0.095), frameon=False, zorder=4)
    ax.add_artist(ab1)
    ax.add_artist(ab2)

    ax.text(0.055, 0.132, "PA55_CG  (H₂N–C–G–COOH):", ha="left", va="center", fontsize=12.5, fontweight="bold", color=BLUE)
    ax.text(0.505, 0.132, "PA6_HHHH  (H₂N–H–H–H–H–COOH):", ha="left", va="center", fontsize=12.5, fontweight="bold", color=PURPLE)

    plt.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    fig.savefig(OUT_PNG, dpi=DPI, facecolor="white")
    plt.close(fig)
    print(f"Saved 300-DPI target routes figure: {OUT_PNG}")


if __name__ == "__main__":
    main()
