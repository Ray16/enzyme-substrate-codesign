#!/usr/bin/env python3
"""Render publication-grade, locked-camera PyMOL 3D active-site figures for all 9 Valentino et al. (2025) variants.

Uses the general reusable ``codesign.viz`` module so identical journal-quality formatting
is applied consistently across all current and future campaigns.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from attack_geometry.structure import load_structure
from codesign.viz import (
    ActiveSiteRenderSpec,
    PolarContact,
    build_montage,
    render_active_site_png,
)

BASE_DIR = Path(__file__).resolve().parent
RESULTS_DIR = BASE_DIR / "results" / "fig2_fig3_6hh_iminium"
OUT_DIR = BASE_DIR / "figures" / "structures"

VARIANTS = [
    ("Ch1_AmDH_WT", "WT (1.0× | 0/5 NAC)", []),
    ("Ch1_AmDH_T124C", "T124C (~2× | 0/5 NAC)", [124]),
    ("Ch1_AmDH_N303D", "N303D (~2× | 0/5 NAC)", [303]),
    ("Ch1_AmDH_N155S", "N155S (>2× | 2/5 NAC)", [155]),
    ("Ch1_AmDH_P158L", "P158L (>2× | 2/5 NAC)", [158]),
    ("Ch1_AmDH_G177A", "G177A (>2× | 3/5 NAC)", [177]),
    ("Ch1_AmDH_M130V_C142Y_Y162H", "M130V/C142Y/Y162H (>2× | 5/5 NAC)", [130, 142, 162]),
    ("Ch1_AmDH_T124C_C142Y_N155S", "T124C/C142Y/N155S (6–8× | 4/5 NAC)", [124, 142, 155]),
    ("Ch1_AmDH_plus", "AmDH+ (12× / 22× kcat | 2/5 NAC)", [124, 130, 142, 146, 155]),
]

LEGEND = [
    ((29, 112, 209), "+1 Iminium ([NH2+]=CCCCCCO)"),
    ((238, 138, 28), "NADH (NAI)"),
    ((34, 139, 68), "Mutated / Catalytic Asp125"),
    ((13, 148, 136), "Local H-bonds (≤3.6 Å)"),
    ((234, 88, 12), "Hydride Vector (C4N···C_im)"),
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
        candidates.append((0 if valid_ang else 1, d, ang, pdb, c_im.name, n_atom.name, o_atom.name, s))
    candidates.sort(key=lambda x: (x[0], x[1]))
    _, d, ang, pdb, c_name, n_name, o_name, s = candidates[0]

    prot = [a for a in s.atoms if a.chain == "A" and a.record_type == "ATOM" and a.element.upper() in ("N", "O", "S")]
    n_atom = next(a for a in s.atoms if a.chain == "S" and a.name == n_name)
    o_atom = next(a for a in s.atoms if a.chain == "S" and a.name == o_name)
    contacts: list[PolarContact] = []
    for satom in (n_atom, o_atom):
        hits = sorted(
            [(float(np.linalg.norm(pa.xyz - satom.xyz)), pa) for pa in prot if float(np.linalg.norm(pa.xyz - satom.xyz)) <= 3.6],
            key=lambda x: x[0],
        )
        seen_res = set()
        added = 0
        for dist_hb, pa in hits:
            if pa.resnum in seen_res:
                continue
            seen_res.add(pa.resnum)
            contacts.append(
                PolarContact(
                    sub_atom=satom.name,
                    prot_chain="A",
                    prot_resnum=pa.resnum,
                    prot_resname=pa.resname,
                    prot_atom=pa.name,
                    distance_A=dist_hb,
                )
            )
            added += 1
            if added >= 2:
                break
    return pdb, d, ang, c_name, contacts


def main() -> None:
    # Align all 9 variants to AmDH+ and lock camera tightly on AmDH+ active site!
    ref_pdb, _, _, _, _ = pick_best_model("Ch1_AmDH_plus")

    rendered_paths = []
    for enz_id, title, muts in VARIANTS:
        pdb, d, ang, c_name, contacts = pick_best_model(enz_id)
        out_png = OUT_DIR / f"{enz_id}.png"
        hb_str = ", ".join(f"{c.prot_resname[:3]}{c.prot_resnum}:{c.prot_atom}" for c in contacts[:4]) or "none ≤3.6 Å"
        spec = ActiveSiteRenderSpec(
            pdb_path=pdb,
            out_png=out_png,
            title=title,
            subtitle=f"Best pose: C4N···C_im = {d:.2f} Å | Angle = {ang:.1f}° | Polar: {hb_str}",
            rxn_donor_chain="C",
            rxn_donor_atom="C4N",
            rxn_target_chain="S",
            rxn_target_atom=c_name,
            mutated_resnums=muts,
            catalytic_resnums=[125],
            catalytic_labels={125: "D125"},
            polar_contacts=contacts,
            show_metals=False,
            ref_pdb_for_align=ref_pdb,
            zoom_buffer=2.8,
            width=1160,
            height=820,
            legend_items=LEGEND,
        )
        render_active_site_png(spec, add_legend=True)
        rendered_paths.append(out_png)
        print(f"Rendered: {out_png.name} ({d:.2f} A, {ang:.1f} deg)")

    montage_path = BASE_DIR / "figures" / "valentino2025_all9_structures.png"
    build_montage(rendered_paths, montage_path, ncols=3, legend_items=LEGEND, target_width=2400)
    print(f"\nSaved locked-camera 3x3 montage: {montage_path}")


if __name__ == "__main__":
    main()
