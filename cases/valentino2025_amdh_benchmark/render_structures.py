#!/usr/bin/env python3
"""Render uniform, superposed, ray-traced PyMOL 3D active-site figures for all 9 Valentino et al. (2025) variants.

Outputs:
  - figures/structures/<variant_id>.png (9 individual 300 DPI publication renders with title & legend)
  - figures/valentino2025_all9_structures.png (3x3 side-by-side comparison montage)
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from attack_geometry.structure import load_structure

PYMOL = "/nfs/lambda_stor_01/homes/rzhu/miniforge3/envs/pymol/bin/pymol"
BASE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BASE_DIR / "results" / "fig2_fig3_6hh_iminium"
OUT_DIR = BASE_DIR / "figures" / "structures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

VARIANTS = [
    ("Ch1_AmDH_WT", "WT (1.0× | 0/5 NAC)", []),
    ("Ch1_AmDH_T124C", "T124C (~2× | 0/5 NAC)", [124]),
    ("Ch1_AmDH_N303D", "N303D (~2× | 0/5 NAC)", [303]),
    ("Ch1_AmDH_N155S", "N155S (>2× | 2/5 NAC)", [155]),
    ("Ch1_AmDH_P158L", "P158L (>2× | 2/5 NAC)", [158]),
    ("Ch1_AmDH_G177A", "G177A (>2× | 3/5 NAC)", [177]),
    ("Ch1_AmDH_M130V_C142Y_Y162H", "M130V/C142Y/Y162H (>2× | 5/5 NAC)", [130, 142, 162]),
    ("Ch1_AmDH_T124C_C142Y_N155S", "T124C/C142Y/N155S (6–8× | 4/5 NAC)", [124, 142, 155]),
    ("Ch1_AmDH_plus", "AmDH+ (12× / 22× kcat | 2/5 ≤4.0 Å)", [124, 130, 142, 146, 155]),
]


def pick_best_model(enzyme_id: str):
    pair_id = f"{enzyme_id}__6_hydroxyhexanal_iminium"
    pred_dir = next(RESULTS_DIR.glob(f"boltz_results/**/predictions/{pair_id}"))
    candidates = []
    for m in range(5):
        pdb = pred_dir / f"{pair_id}_model_{m}.pdb"
        s = load_structure(pdb)
        c4n = next(a for a in s.atoms if a.chain == "C" and a.name == "C4N")
        sub = [a for a in s.atoms if a.chain == "S" and a.record_type == "HETATM"]
        n_atom = next(a for a in sub if a.element.upper() == "N")
        o_atom = next(a for a in sub if a.element.upper() == "O")
        c_im = min([a for a in sub if a.element.upper() == "C"], key=lambda a: float(np.linalg.norm(a.xyz - n_atom.xyz)))
        d = float(np.linalg.norm(c4n.xyz - c_im.xyz))
        v1, v2 = c4n.xyz - c_im.xyz, n_atom.xyz - c_im.xyz
        ang = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)), -1, 1))))
        valid_ang = 75.0 <= ang <= 135.0
        # Prefer valid angle, then shortest distance
        candidates.append((0 if valid_ang else 1, d, ang, pdb, c_im.name, n_atom.name, o_atom.name, s))
    candidates.sort(key=lambda x: (x[0], x[1]))
    _, d, ang, pdb, c_name, n_name, o_name, s = candidates[0]

    # Find up to 3 strongest polar contacts (<= 3.6 A) to =NH2+ and -OH
    prot = [a for a in s.atoms if a.chain == "A" and a.record_type == "ATOM" and a.element.upper() in ("N", "O", "S")]
    n_atom = next(a for a in s.atoms if a.chain == "S" and a.name == n_name)
    o_atom = next(a for a in s.atoms if a.chain == "S" and a.name == o_name)
    polar_dashes = []
    for tag, satom in [("nh", n_atom), ("oh", o_atom)]:
        hits = sorted(
            [(float(np.linalg.norm(pa.xyz - satom.xyz)), pa) for pa in prot if float(np.linalg.norm(pa.xyz - satom.xyz)) <= 3.6],
            key=lambda x: x[0],
        )
        seen_res = set()
        for dist_hb, pa in hits:
            if pa.resnum in seen_res:
                continue
            seen_res.add(pa.resnum)
            polar_dashes.append((tag, satom.name, pa.resnum, pa.name, dist_hb))
            if len([x for x in polar_dashes if x[0] == tag]) >= 2:
                break
    return pdb, d, ang, c_name, polar_dashes


def decorate_panel(png_path: Path, title: str, subtitle: str, add_legend: bool = True) -> None:
    im = Image.open(png_path).convert("RGB")
    w, h = im.size
    top_h = 68
    bot_h = 48 if add_legend else 0
    out = Image.new("RGB", (w, h + top_h + bot_h), (255, 255, 255))
    out.paste(im, (0, top_h))
    draw = ImageDraw.Draw(out)

    font_t = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 24)
    font_s = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 18)
    font_l = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 17)

    # Top title banner
    draw.rectangle([0, 0, w, top_h], fill=(248, 250, 252))
    draw.line([(0, top_h), (w, top_h)], fill=(203, 213, 225), width=2)
    draw.text((20, 10), title, fill=(15, 23, 42), font=font_t)
    draw.text((20, 40), subtitle, fill=(71, 85, 105), font=font_s)

    if add_legend:
        y0 = top_h + h
        draw.line([(0, y0), (w, y0)], fill=(220, 224, 232), width=2)
        items = [
            ((30, 110, 210), "+1 Iminium"),
            ((240, 140, 30), "NADH (NAI)"),
            ((35, 145, 65), "Mutated / D125"),
            ((13, 148, 136), "Local H-bonds"),
            ((234, 88, 12), "Hydride vector"),
        ]
        sw, gin, gitem = 18, 8, 22
        widths = [sw + gin + (draw.textbbox((0, 0), lbl, font=font_l)[2] - draw.textbbox((0, 0), lbl, font=font_l)[0]) for _, lbl in items]
        x = (w - (sum(widths) + gitem * (len(items) - 1))) // 2
        yc = y0 + bot_h // 2
        for (rgb, lbl), iw in zip(items, widths):
            draw.rounded_rectangle([x, yc - 8, x + sw, yc + 8], radius=3, fill=rgb, outline=(60, 60, 60), width=1)
            bb = draw.textbbox((0, 0), lbl, font=font_l)
            draw.text((x + sw + gin, yc - (bb[3] - bb[1]) // 2 - 2), lbl, fill=(25, 30, 40), font=font_l)
            x += iw + gitem

    out.save(png_path, dpi=(300, 300))


def main() -> None:
    wt_pdb, _, _, _, _ = pick_best_model("Ch1_AmDH_WT")
    rendered_paths = []

    for enz_id, title, muts in VARIANTS:
        pdb, d, ang, c_name, dashes = pick_best_model(enz_id)
        out_png = OUT_DIR / f"{enz_id}.png"
        # Highlight mutated residues + catalytic Asp125
        hl_res = sorted(set(muts + [125]))
        hl_sel = "+".join(str(r) for r in hl_res)
        contact_res = sorted({r for _, _, r, _, _ in dashes})
        extra_sel = "+".join(str(r) for r in contact_res) if contact_res else "124"

        dash_cmds = []
        for idx, (tag, sname, resnum, pname, _) in enumerate(dashes):
            dname = f"hb_{tag}_{idx}"
            dash_cmds.append(f"distance {dname}, (obj and chain S and name {sname}), (obj and chain A and resi {resnum} and name {pname})")
            dash_cmds.append(f"color teal, {dname}")
            dash_cmds.append(f"hide labels, {dname}")

        pml = f"""
load {wt_pdb}, ref
load {pdb}, obj
align obj and chain A and name CA, ref and chain A and name CA
delete ref
bg_color white
set ray_opaque_background, on
set antialias, 2
set ray_shadows, 0
set ray_trace_mode, 1
set ray_trace_gain, 0.08
set depth_cue, 0
set dash_gap, 0.22
set dash_radius, 0.085
set label_size, 22
set label_color, black
set label_outline_color, white
set label_font_id, 7
hide everything
show cartoon, obj and chain A
color slate, obj and chain A
set cartoon_transparency, 0.65, obj and chain A
select sub, obj and chain S
show sticks, sub
color marine, sub and elem C
util.cnc sub
select cof, obj and chain C
show sticks, cof
color tv_orange, cof and elem C
util.cnc cof
select hl, obj and chain A and resi {hl_sel}
show sticks, hl and sidechain
color forest, hl and elem C
util.cnc hl
select pocket, (byres (obj and polymer within 4.0 of sub)) or (obj and chain A and resi {extra_sel})
show sticks, pocket and sidechain and not hl
color gray80, pocket and elem C and not hl
util.cnc pocket and not hl
distance rxn, (obj and chain C and name C4N), (obj and chain S and name {c_name})
color brightorange, rxn
set label_position, [0.0, 1.1, 2.5], rxn
{chr(10).join(dash_cmds)}
orient (sub or (cof within 5 of sub))
zoom (sub or (cof within 5 of sub)), 3.8
ray 1100, 780
png {out_png}, dpi=300
quit
"""
        pml_file = Path(f"/tmp/render_{enz_id}.pml")
        pml_file.write_text(pml)
        subprocess.run([PYMOL, "-cq", str(pml_file)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        hb_summary = ", ".join(f"{r}" for r in contact_res[:4]) if contact_res else "none ≤3.6 Å"
        subtitle = f"Best pose: C4N···C_im = {d:.2f} Å | Angle = {ang:.1f}° | Polar contacts: res {hb_summary}"
        decorate_panel(out_png, title, subtitle, add_legend=True)
        rendered_paths.append(out_png)
        print(f"Rendered: {out_png.name} ({d:.2f} A, {ang:.1f} deg)")

    # Stitch 3x3 montage (without repeating legend on each tile; add one shared legend at bottom)
    imgs = [Image.open(p).convert("RGB") for p in rendered_paths]
    tw, th = imgs[0].size
    # Crop off individual bottom legend bars (48px) for montage, add one crisp shared legend bar at bottom
    crop_h = th - 48
    pad = 14
    bot_bar = 64
    mw = 3 * tw + 4 * pad
    mh = 3 * crop_h + 4 * pad + bot_bar
    montage = Image.new("RGB", (mw, mh), (241, 245, 249))
    for idx, im in enumerate(imgs):
        r, c = divmod(idx, 3)
        tile = im.crop((0, 0, tw, crop_h))
        x0 = pad + c * (tw + pad)
        y0 = pad + r * (crop_h + pad)
        montage.paste(tile, (x0, y0))

    draw = ImageDraw.Draw(montage)
    y_bar = mh - bot_bar
    draw.rectangle([0, y_bar, mw, mh], fill=(255, 255, 255))
    draw.line([(0, y_bar), (mw, y_bar)], fill=(203, 213, 225), width=3)
    font_l = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 26)
    items = [
        ((30, 110, 210), "+1 Iminium ([NH2+]=CCCCCCO)"),
        ((240, 140, 30), "NADH (NAI)"),
        ((35, 145, 65), "Mutated site(s) & Catalytic Asp125"),
        ((13, 148, 136), "Local Polar Contacts (≤ 3.6 Å)"),
        ((234, 88, 12), "Hydride-Transfer Vector (C4N···C_im)"),
    ]
    sw, gin, gitem = 26, 12, 42
    widths = [sw + gin + (draw.textbbox((0, 0), lbl, font=font_l)[2] - draw.textbbox((0, 0), lbl, font=font_l)[0]) for _, lbl in items]
    x = (mw - (sum(widths) + gitem * (len(items) - 1))) // 2
    yc = y_bar + bot_bar // 2
    for (rgb, lbl), iw in zip(items, widths):
        draw.rounded_rectangle([x, yc - 12, x + sw, yc + 12], radius=5, fill=rgb, outline=(60, 60, 60), width=2)
        bb = draw.textbbox((0, 0), lbl, font=font_l)
        draw.text((x + sw + gin, yc - (bb[3] - bb[1]) // 2 - 2), lbl, fill=(15, 23, 42), font=font_l)
        x += iw + gitem

    montage_path = BASE_DIR / "figures" / "valentino2025_all9_structures.png"
    # Resize slightly to crisp 2400px wide for fast viewing while staying razor-sharp
    scale = 2400 / mw
    montage.resize((2400, int(mh * scale)), Image.Resampling.LANCZOS).save(montage_path, dpi=(300, 300))
    print(f"\nSaved 3x3 montage: {montage_path}")


if __name__ == "__main__":
    main()
