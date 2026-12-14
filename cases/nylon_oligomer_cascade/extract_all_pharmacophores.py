#!/usr/bin/env python3
"""Parallel extraction & strict 6-invariant validity audit of 3D pharmacophores
across ALL co-folded structures in cases/nylon_oligomer_cascade (all 3 routes,
both Boltz-2 and Mol-1).
"""
from __future__ import annotations

import collections
import json
import pathlib
import time
import yaml

from codesign.pharmacophore import analyze_many_ensembles_parallel

ROOT = pathlib.Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign")
CASE = ROOT / "cases/nylon_oligomer_cascade"
OUT_JSON = CASE / "data/all_cofold_pharmacophores.json"


def _smiles_from_boltz_yaml(yp: pathlib.Path) -> str | None:
    try:
        d = yaml.safe_load(yp.read_text())
        for s in d.get("sequences", []):
            lig = s.get("ligand")
            if isinstance(lig, dict) and lig.get("smiles"):
                return lig["smiles"]
    except Exception:
        pass
    return None


def _smiles_from_mol1_json(jp: pathlib.Path) -> str | None:
    try:
        arr = json.loads(jp.read_text())
        if isinstance(arr, list) and arr:
            for s in arr[0].get("sequences", []):
                lig = s.get("ligand")
                if isinstance(lig, dict):
                    val = lig.get("ligand", "")
                    if isinstance(val, str) and not val.startswith("CCD_"):
                        return val
    except Exception:
        pass
    return None


def _infer_reaction_mode(name: str, smi: str | None) -> str | None:
    nl = name.lower()
    if "extald" in nl:
        return None  # Covalent external aldimine (scored via Lys NZ separately)
    if any(k in nl for k in ("_ald", "adh", "sdr", "chnd", "ahr", "yqhd", "ygha", "htadh", "lbadh", "gkadh", "gksdr", "ssadh", "adha")):
        return "step2_adh"
    if any(k in nl for k in ("mao", "fms1", "puo", "repuo")):
        return "step1_fad"
    if any(k in nl for k in ("amdh", "lysedh")):
        return "step1_amdh"
    if any(k in nl for k in ("ta", "aac_", "lat_", "spuc", "ata117", "pata", "gabt")):
        return "step1_ta"
    if smi and smi.startswith("O=C"):
        return "step2_adh"
    return "step1_ta"


def _infer_route(name: str) -> str:
    nl = name.lower()
    if "pa55_cgcg" in nl:
        return "Route2_PA55_CGCG"
    if "pa55_cg" in nl:
        return "Route1_PA55_CG"
    if "pa6_hhhh" in nl:
        return "Route3_PA6_HHHH"
    if "pa66_mama" in nl:
        return "Ref_PA66_MAMA"
    if "pa66_ma" in nl or "pa66_cg" in nl:
        return "Ref_PA66_MA"
    if "pa6_hh" in nl:
        return "Ref_PA6_HH"
    return "Other"


def collect_all_ensembles() -> list[dict]:
    specs: list[dict] = []
    seen_labels: set[str] = set()

    def add_spec(label: str, files: list[pathlib.Path], smi: str | None, model: str, dataset: str):
        if not files or label in seen_labels:
            return
        seen_labels.add(label)
        specs.append({
            "structure_paths": [str(f) for f in sorted(files)[:5]],
            "label": label,
            "template_smiles": smi,
            "reaction_mode": _infer_reaction_mode(label, smi),
            "_meta": {"model": model, "dataset": dataset, "route": _infer_route(label)},
        })

    # 1. Main 67-system dual-model panel (Boltz-2 + Mol-1)
    m1_manifest = CASE / "results/mol1_crosscheck/queue/manifest.json"
    if m1_manifest.exists():
        for it in json.loads(m1_manifest.read_text()):
            name = it["name"]
            jp = pathlib.Path(it["input_json"])
            smi = _smiles_from_mol1_json(jp)
            # Mol-1 outputs
            m1_files = list((CASE / "results/mol1_crosscheck/outputs" / name).rglob("*.cif"))
            if m1_files:
                add_spec(f"MAIN_M1::{name}", m1_files, smi, "Mol-1", "main_67")
            # Matching Boltz-2 outputs (from source_yaml if recorded)
            src_y = it.get("source_yaml")
            if src_y:
                yp = pathlib.Path(src_y)
                b_root = yp.parent.parent / "boltz_results"
                b_files = list(b_root.rglob(f"{yp.stem}_model_*.pdb"))
                if not b_files:
                    b_files = list(yp.parent.parent.rglob(f"{yp.stem}_model_*.pdb"))
                if b_files:
                    add_spec(f"MAIN_B2::{name}", b_files, smi or _smiles_from_boltz_yaml(yp), "Boltz-2", "main_67")

    # 2. Step 1 Tetramer Expansion (16 complexes x Boltz-2 + Mol-1)
    for ds_name, rel_dir in [
        ("step1_expansion_16", "results/step1_tetramer_expansion"),
        ("step1_dec8_probes_20", "results/step1_tetramer_dec8_and_probes"),
        ("step1_v2_rolling_10", "results/step1_tetramer_v2_rolling"),
    ]:
        base = CASE / rel_dir
        mp = base / "panel_manifest.json"
        if not mp.exists():
            continue
        for it in json.loads(mp.read_text()):
            name = it["name"]
            yp = pathlib.Path(it["boltz_yaml"])
            smi = _smiles_from_boltz_yaml(yp)
            b_files = list((base / "boltz_outputs" / name).rglob("*_model_*.pdb"))
            m_files = list((base / "mol1_outputs" / name).rglob("*.cif"))
            if b_files:
                add_spec(f"{ds_name}_B2::{name}", b_files, smi, "Boltz-2", ds_name)
            if m_files:
                add_spec(f"{ds_name}_M1::{name}", m_files, smi, "Mol-1", ds_name)

    return specs


def main():
    specs = collect_all_ensembles()
    meta_by_label = {s["label"]: s.pop("_meta") for s in specs}
    print(f"Discovered {len(specs)} co-folded ensembles across all routes/datasets", flush=True)

    t0 = time.perf_counter()
    reports = analyze_many_ensembles_parallel(specs, max_workers=16)
    dt = time.perf_counter() - t0

    tot_poses = sum(r.n_poses for r in reports)
    val_poses = sum(r.n_valid_extractions for r in reports)
    print(f"Extracted {len(reports)} ensembles ({tot_poses} poses) in {dt:.2f}s ({tot_poses/dt:.1f} poses/s)")
    print(f"Strict 6-invariant validity: {val_poses}/{tot_poses} ({100.0*val_poses/max(1,tot_poses):.2f}%)")

    by_route = collections.defaultdict(lambda: [0, 0, 0])  # ensembles, valid_poses, total_poses
    by_model = collections.defaultdict(lambda: [0, 0, 0])
    invalid_details = []
    compact_rows = []

    for r in reports:
        m = meta_by_label[r.label]
        by_route[m["route"]][0] += 1
        by_route[m["route"]][1] += r.n_valid_extractions
        by_route[m["route"]][2] += r.n_poses
        by_model[m["model"]][0] += 1
        by_model[m["model"]][1] += r.n_valid_extractions
        by_model[m["model"]][2] += r.n_poses
        if r.extraction_issues:
            invalid_details.append((r.label, r.n_valid_extractions, r.n_poses, r.extraction_issues))
        compact_rows.append({
            "label": r.label,
            "model": m["model"],
            "dataset": m["dataset"],
            "route": m["route"],
            "n_poses": r.n_poses,
            "n_valid_extractions": r.n_valid_extractions,
            "n_clash_free": r.n_clash_free,
            "mean_nac_cf": r.mean_nac_cf,
            "mean_nac_raw": r.mean_nac_raw,
            "min_distance_A": r.min_distance_A,
            "mean_angle_deg": r.mean_angle_deg,
            "angle_std_deg": r.angle_std_deg,
            "mean_polar_satisfaction": r.mean_polar_satisfaction,
            "mean_total_satisfaction": r.mean_total_satisfaction,
            "feature_occupancy": r.feature_occupancy,
            "trap_contacts": r.trap_contacts,
            "proposals": [p.__dict__ for p in r.proposals],
            "extraction_issues": r.extraction_issues,
        })

    print("\n=== Coverage & Validity by Route ===")
    for rt, (ne, vp, tp) in sorted(by_route.items()):
        print(f"  {rt:20s}: {ne:3d} ensembles | {vp:4d}/{tp:4d} valid poses ({100.0*vp/max(1,tp):5.1f}%)")

    print("\n=== Coverage & Validity by Model ===")
    for md, (ne, vp, tp) in sorted(by_model.items()):
        print(f"  {md:10s}: {ne:3d} ensembles | {vp:4d}/{tp:4d} valid poses ({100.0*vp/max(1,tp):5.1f}%)")

    print(f"\nInvalid pose count: {tot_poses - val_poses} across {len(invalid_details)} ensemble(s):")
    for lbl, vp, tp, iss in invalid_details[:15]:
        print(f"  - {lbl} ({vp}/{tp}): {iss[0][:140]}")

    OUT_JSON.write_text(json.dumps({
        "summary": {
            "n_ensembles": len(reports),
            "n_poses": tot_poses,
            "n_valid_poses": val_poses,
            "valid_pct": round(100.0 * val_poses / max(1, tot_poses), 2),
            "elapsed_sec": round(dt, 2),
        },
        "ensembles": compact_rows,
    }, indent=2))
    print(f"\nSaved full pharmacophore dataset -> {OUT_JSON} ({OUT_JSON.stat().st_size/1024:.1f} KB)")


if __name__ == "__main__":
    main()
