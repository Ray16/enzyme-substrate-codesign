"""Publication-grade PyMOL 3D active-site visualization utilities for ``codesign``.

Design principles (journal-ready):
  - Dim, unobtrusive background ribbon (``gray85``, transparency 0.85) so contacts pop.
  - Zero irrelevant bystander sticks: show ONLY substrate, cofactor, catalytic residue(s),
    local polar-contacting residues (<= 3.6 A), and nearby mutated residues (<= 6.0 A).
  - Automatic backbone display for mainchain H-bonds (no floating dashes).
  - Locked canonical active-site camera across aligned variants (cofactor stays fixed in place).
  - Crisp, non-overlapping white-haloed residue labels + auto-fitted bottom color-key bar.
"""

from __future__ import annotations

import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from PIL import Image, ImageDraw, ImageFont

DEFAULT_PYMOL = "/nfs/lambda_stor_01/homes/rzhu/miniforge3/envs/pymol/bin/pymol"

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


@dataclass
class PolarContact:
    """A single local polar contact (H-bond / salt bridge / metal coordination) to draw."""

    sub_atom: str
    prot_chain: str
    prot_resnum: int
    prot_resname: str
    prot_atom: str
    distance_A: float
    color: str = "teal"


@dataclass
class ActiveSiteRenderSpec:
    """Inputs for a single publication-grade active-site 3D render."""

    pdb_path: Path
    out_png: Path
    title: str
    subtitle: str
    sub_chain: str = "S"
    cof_chain: str = "C"
    prot_chain: str = "A"
    partner_chains: Sequence[str] = ()
    rxn_donor_chain: str = "C"
    rxn_donor_atom: str = "C4N"
    rxn_target_chain: str = "S"
    rxn_target_atom: str = "C1"
    mutated_resnums: Sequence[int] = ()
    catalytic_resnums: Sequence[int] = ()
    catalytic_labels: dict[int, str] = field(default_factory=dict)
    polar_contacts: Sequence[PolarContact] = ()
    show_metals: bool = True
    ref_pdb_for_align: Path | None = None
    zoom_buffer: float = 2.6
    camera_rotations: Sequence[tuple[str, float]] = (("y", -26.0), ("x", 14.0))
    width: int = 1200
    height: int = 860
    legend_items: Sequence[tuple[tuple[int, int, int], str]] = field(
        default_factory=lambda: [
            ((29, 112, 209), "Substrate"),
            ((238, 138, 28), "Cofactor"),
            ((34, 139, 68), "Catalytic / Mutated"),
            ((13, 148, 136), "H-bonds (≤3.6 Å)"),
            ((234, 88, 12), "Hydride Vector"),
        ]
    )


def decorate_png(
    png_path: Path,
    title: str,
    subtitle: str,
    legend_items: Sequence[tuple[tuple[int, int, int], str]] | None = None,
) -> None:
    """Add a clean journal-style header and auto-fitted bottom color-key bar."""
    im = Image.open(png_path).convert("RGB")
    w, h = im.size
    top_h = 70
    bot_h = 46 if legend_items else 0
    out = Image.new("RGB", (w, h + top_h + bot_h), (255, 255, 255))
    out.paste(im, (0, top_h))
    draw = ImageDraw.Draw(out)

    font_t = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 23)
    font_s = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 16)

    draw.rectangle([0, 0, w, top_h], fill=(248, 250, 252))
    draw.line([(0, top_h), (w, top_h)], fill=(203, 213, 225), width=2)
    draw.text((18, 10), title, fill=(15, 23, 42), font=font_t)
    draw.text((18, 41), subtitle, fill=(71, 85, 105), font=font_s)

    if legend_items:
        y0 = top_h + h
        draw.line([(0, y0), (w, y0)], fill=(220, 224, 232), width=2)
        # Auto-fit legend font size so it never clips horizontally
        for fsize in (16, 15, 14, 13, 12):
            font_l = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", fsize)
            sw, gin, gitem = 15, 7, 18
            widths = [
                sw + gin + (draw.textbbox((0, 0), lbl, font=font_l)[2] - draw.textbbox((0, 0), lbl, font=font_l)[0])
                for _, lbl in legend_items
            ]
            total_w = sum(widths) + gitem * (len(legend_items) - 1)
            if total_w <= w - 32:
                break
        x = max(16, (w - total_w) // 2)
        yc = y0 + bot_h // 2
        for (rgb, lbl), iw in zip(legend_items, widths):
            draw.rounded_rectangle([x, yc - 7, x + sw, yc + 7], radius=3, fill=rgb, outline=(60, 60, 60), width=1)
            bb = draw.textbbox((0, 0), lbl, font=font_l)
            draw.text((x + sw + gin, yc - (bb[3] - bb[1]) // 2 - 2), lbl, fill=(25, 30, 40), font=font_l)
            x += iw + gitem

    out.save(png_path, dpi=(300, 300))


def render_active_site_png(
    spec: ActiveSiteRenderSpec,
    *,
    pymol_bin: str = DEFAULT_PYMOL,
    add_legend: bool = True,
) -> Path:
    """Render a clean, uncluttered, publication-grade active-site PNG via PyMOL."""
    spec.out_png.parent.mkdir(parents=True, exist_ok=True)

    # Highlight ONLY catalytic + nearby mutated residues (mutated residues within 6 A of sub)
    cat_sel = "+".join(str(r) for r in spec.catalytic_resnums) if spec.catalytic_resnums else "none"
    mut_sel = "+".join(str(r) for r in spec.mutated_resnums) if spec.mutated_resnums else "none"

    bb_atoms = {"N", "CA", "C", "O"}
    contact_res_all = sorted({c.prot_resnum for c in spec.polar_contacts})
    contact_res_bb = sorted({c.prot_resnum for c in spec.polar_contacts if c.prot_atom in bb_atoms})
    contact_sel = "+".join(str(r) for r in contact_res_all) if contact_res_all else "none"
    bb_sel = "+".join(str(r) for r in contact_res_bb) if contact_res_bb else "none"

    dash_cmds = []
    label_res: dict[int, str] = {}
    for c in spec.polar_contacts:
        aa1 = AA3_TO_1.get(c.prot_resname.upper(), c.prot_resname[:1])
        label_res[c.prot_resnum] = f"{aa1}{c.prot_resnum}"
    for r, lbl in spec.catalytic_labels.items():
        label_res.setdefault(r, lbl)

    for idx, c in enumerate(spec.polar_contacts):
        dname = f"hb_{idx}"
        dash_cmds.append(
            f"distance {dname}, (obj and chain {spec.sub_chain} and name {c.sub_atom}), "
            f"(obj and chain {c.prot_chain} and resi {c.prot_resnum} and name {c.prot_atom})"
        )
        dash_cmds.append(f"color {c.color}, {dname}")
        dash_cmds.append(f"hide labels, {dname}")

    # Place clean small residue labels on CA (or CB/O) — skip labeling if >4 labels to avoid clutter
    label_cmds = []
    for resnum, txt in sorted(label_res.items()):
        label_cmds.append(f'label (obj and chain {spec.prot_chain} and resi {resnum} and name CA), "{txt}"')

    rot_cmds = "\n".join(f"turn {axis}, {deg:.1f}" for axis, deg in spec.camera_rotations)
    # Align to ref AND orient/zoom tightly on ref's active site BEFORE deleting ref (locks identical camera!)
    if spec.ref_pdb_for_align is not None:
        align_and_cam = f"""
load {spec.ref_pdb_for_align}, ref
align obj and chain {spec.prot_chain} and name CA, ref and chain {spec.prot_chain} and name CA
select ref_focus, (ref and chain {spec.sub_chain}) or ((ref and chain {spec.cof_chain}) within 5.5 of (ref and chain {spec.sub_chain}))
orient ref_focus
{rot_cmds}
zoom ref_focus, {spec.zoom_buffer}
delete ref
"""
    else:
        align_and_cam = f"""
select focus, (obj and chain {spec.sub_chain}) or ((obj and chain {spec.cof_chain}) within 5.5 of (obj and chain {spec.sub_chain}))
orient focus
{rot_cmds}
zoom focus, {spec.zoom_buffer}
"""

    partner_block = ""
    for pch in spec.partner_chains:
        partner_block += (
            f"show cartoon, obj and chain {pch}\n"
            f"color wheat, obj and chain {pch}\n"
            f"set cartoon_transparency, 0.82, obj and chain {pch}\n"
        )

    metal_block = ""
    if spec.show_metals:
        metal_block = (
            "select metals, obj and (elem ZN+MG+FE+MN+CA or resn ZN+MG+FE+MN+CA) within 6 of sub\n"
            "show spheres, metals\n"
            "set sphere_scale, 0.50, metals\n"
            "color magenta, metals\n"
        )

    pml = f"""
load {spec.pdb_path}, obj
bg_color white
set ray_opaque_background, on
set antialias, 2
set ray_shadows, 0
set ray_trace_mode, 1
set ray_trace_gain, 0.05
set depth_cue, 0
set ambient, 0.45
set direct, 0.55
set spec_reflect, 0.22
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set stick_radius, 0.16
set dash_gap, 0.22
set dash_radius, 0.08
set label_size, 16
set label_color, gray15
set label_outline_color, white
set label_font_id, 7
set label_connector, on
set label_connector_mode, 1
set label_connector_color, gray60
set label_connector_width, 1.4
hide everything

# Very dim, ghostly light-gray background ribbon so active-site contacts pop
show cartoon, obj and chain {spec.prot_chain}
color gray85, obj and chain {spec.prot_chain}
set cartoon_transparency, 0.84, obj and chain {spec.prot_chain}
{partner_block}

# Substrate (bold marine blue)
select sub, obj and chain {spec.sub_chain}
show sticks, sub
set stick_radius, 0.20, sub
color marine, sub and elem C
util.cnc sub

# Cofactor (clean orange)
select cof, obj and chain {spec.cof_chain}
show sticks, cof
set stick_radius, 0.18, cof
color tv_orange, cof and elem C
util.cnc cof

{metal_block}

# ONLY catalytic residues + mutated residues within 6 A of substrate (forest green)
select hl_cat, obj and chain {spec.prot_chain} and resi {cat_sel}
select hl_mut, byres ((obj and chain {spec.prot_chain} and resi {mut_sel}) within 6.5 of sub)
select hl, hl_cat or hl_mut
show sticks, hl and (sidechain or name CA)
color forest, hl and elem C
util.cnc hl

# ONLY residues making direct polar H-bonds (<= 3.6 A) to substrate — zero random bystander sticks!
select key_hb, obj and chain {spec.prot_chain} and resi {contact_sel}
show sticks, key_hb and (sidechain or name CA) and not hl
color gray70, key_hb and elem C and not hl
util.cnc key_hb and not hl

# Show backbone atoms for any residue making a mainchain N/O H-bond (no floating dashes!)
select bb_hb, obj and chain {spec.prot_chain} and resi {bb_sel}
show sticks, bb_hb and (name N+CA+C+O)
color gray70, bb_hb and name C+CA and not hl
color forest, bb_hb and name C+CA and hl
util.cnc bb_hb

# Hydride-transfer reaction vector
distance rxn, (obj and chain {spec.rxn_donor_chain} and name {spec.rxn_donor_atom}), (obj and chain {spec.rxn_target_chain} and name {spec.rxn_target_atom})
color brightorange, rxn
set label_size, 21, rxn
set label_color, black, rxn
set label_connector, off, rxn
set label_position, [1.3, 0.1, 3.0], rxn

{chr(10).join(dash_cmds)}
{chr(10).join(label_cmds)}

{align_and_cam}

python
import math
v = cmd.get_view()
# Row-major 3x3 world->camera rotation matrix from get_view()
R = [[v[0], v[3], v[6]], [v[1], v[4], v[7]], [v[2], v[5], v[8]]]
sub_coords = cmd.get_coords("obj and (chain {spec.sub_chain} or (chain {spec.cof_chain} within 6 of chain {spec.sub_chain}))", 1)
if sub_coords is not None and len(sub_coords) > 0:
    cx, cy, cz = sub_coords.mean(axis=0)
    for resnum in {sorted(label_res.keys())!r}:
        sel = f"obj and chain {spec.prot_chain} and resi {{resnum}} and name CA"
        pts = cmd.get_coords(sel, 1)
        if pts is None or len(pts) == 0:
            continue
        dx, dy, dz = float(pts[0][0] - cx), float(pts[0][1] - cy), float(pts[0][2] - cz)
        vx = R[0][0]*dx + R[0][1]*dy + R[0][2]*dz
        vy = R[1][0]*dx + R[1][1]*dy + R[1][2]*dz
        norm = math.hypot(vx, vy) + 1e-6
        push = 3.3
        cmd.set("label_position", [push * vx / norm, push * vy / norm, 3.0], sel)
python end

ray {spec.width}, {spec.height}
png {spec.out_png}, dpi=300
quit
"""
    pml_file = Path(f"/tmp/_codesign_viz_{spec.out_png.stem}.pml")
    pml_file.write_text(pml)
    subprocess.run([pymol_bin, "-cq", str(pml_file)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    decorate_png(spec.out_png, spec.title, spec.subtitle, spec.legend_items if add_legend else None)
    return spec.out_png


def build_montage(
    png_paths: Sequence[Path],
    out_path: Path,
    *,
    ncols: int = 3,
    legend_items: Sequence[tuple[tuple[int, int, int], str]] = (),
    strip_tile_legend_px: int = 46,
    target_width: int = 2400,
) -> Path:
    """Stitch individual decorated active-site PNGs into a uniform publication grid with one shared legend."""
    imgs = [Image.open(p).convert("RGB") for p in png_paths]
    tw, th = imgs[0].size
    crop_h = th - strip_tile_legend_px
    nrows = (len(imgs) + ncols - 1) // ncols
    pad = 16
    bot_bar = 64 if legend_items else 0
    mw = ncols * tw + (ncols + 1) * pad
    mh = nrows * crop_h + (nrows + 1) * pad + bot_bar

    montage = Image.new("RGB", (mw, mh), (241, 245, 249))
    for idx, im in enumerate(imgs):
        r, c = divmod(idx, ncols)
        tile = im.crop((0, 0, tw, crop_h))
        montage.paste(tile, (pad + c * (tw + pad), pad + r * (crop_h + pad)))

    if legend_items:
        draw = ImageDraw.Draw(montage)
        y_bar = mh - bot_bar
        draw.rectangle([0, y_bar, mw, mh], fill=(255, 255, 255))
        draw.line([(0, y_bar), (mw, y_bar)], fill=(203, 213, 225), width=3)
        font_l = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 26)
        sw, gin, gitem = 26, 12, 42
        widths = [
            sw + gin + (draw.textbbox((0, 0), lbl, font=font_l)[2] - draw.textbbox((0, 0), lbl, font=font_l)[0])
            for _, lbl in legend_items
        ]
        x = (mw - (sum(widths) + gitem * (len(legend_items) - 1))) // 2
        yc = y_bar + bot_bar // 2
        for (rgb, lbl), iw in zip(legend_items, widths):
            draw.rounded_rectangle([x, yc - 12, x + sw, yc + 12], radius=5, fill=rgb, outline=(60, 60, 60), width=2)
            bb = draw.textbbox((0, 0), lbl, font=font_l)
            draw.text((x + sw + gin, yc - (bb[3] - bb[1]) // 2 - 2), lbl, fill=(15, 23, 42), font=font_l)
            x += iw + gitem

    scale = target_width / mw
    montage.resize((target_width, int(mh * scale)), Image.Resampling.LANCZOS).save(out_path, dpi=(300, 300))
    return out_path
