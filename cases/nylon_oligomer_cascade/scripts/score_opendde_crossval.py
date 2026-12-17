#!/usr/bin/env python3
"""Score OpenDDE v2 cross-validation CIFs with the clash-free S_NAC metric
and join side-by-side with Boltz-2 results."""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import numpy as np

from score_expanded_boltz_campaign import (
    CLASH_CUTOFF_A,
    HYDRIDE_ALT_PARAMS,
    HYDRIDE_PARAMS,
    N_REQUESTED,
    build_validated_sub_graph,
    hydride_score,
    infer_mechanism,
    ta_score,
)
import math

ROOT = Path(__file__).resolve().parents[3]
CASE = ROOT / "cases/nylon_oligomer_cascade"
OD_ROOT = CASE / "results/opendde_v2_crossval"
DATA_DIR = CASE / "data"


def parse_cif_heavy_atoms(cif_path: Path) -> list[dict[str, Any]]:
    lines = cif_path.read_text().splitlines()
    cols: list[str] = []
    atoms: list[dict[str, Any]] = []
    in_atom_loop = False
    for line in lines:
        s = line.strip()
        if s == "loop_":
            in_atom_loop = False
            cols = []
            continue
        if s.startswith("_atom_site."):
            in_atom_loop = True
            cols.append(s.split(".")[1].strip())
            continue
        if in_atom_loop and s and not s.startswith(("_", "#")):
            parts = s.split()
            if len(parts) < len(cols):
                in_atom_loop = False
                continue
            row = dict(zip(cols, parts))
            el = row.get("type_symbol", "").upper()
            if el == "H":
                continue
            try:
                xyz = np.array([
                    float(row["Cartn_x"]),
                    float(row["Cartn_y"]),
                    float(row["Cartn_z"]),
                ], dtype=float)
            except (KeyError, ValueError):
                continue
            resnum_raw = row.get("auth_seq_id", row.get("label_seq_id", "0"))
            try:
                resnum = int(resnum_raw)
            except ValueError:
                resnum = 0
            atoms.append({
                "rec": row.get("group_PDB", "ATOM"),
                "chain": row.get("auth_asym_id", row.get("label_asym_id", "")),
                "resname": row.get("label_comp_id", row.get("auth_comp_id", "")).strip('"'),
                "resnum": resnum,
                "atom": row.get("label_atom_id", row.get("auth_atom_id", "")).strip('"'),
                "elem": el,
                "xyz": xyz,
            })
        elif in_atom_loop and s.startswith(("_", "#")):
            in_atom_loop = False
    return atoms


def compute_clash(atoms: list[dict[str, Any]], sub: list[dict[str, Any]], sub_chain: str) -> tuple[float, str]:
    sub_xyz = np.array([a["xyz"] for a in sub])
    env = [a for a in atoms if a["chain"] != sub_chain]
    if not env:
        return 99.0, "none"
    env_xyz = np.array([a["xyz"] for a in env])
    dmat = np.linalg.norm(sub_xyz[:, None, :] - env_xyz[None, :, :], axis=2)
    idx_min = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
    min_all = float(dmat[idx_min])
    s_a, e_a = sub[idx_min[0]], env[idx_min[1]]
    pair = f"S.{s_a['atom']}--{e_a['chain']}:{e_a['resname']}{e_a['resnum']}.{e_a['atom']}"
    return min_all, pair


def score_cif_pose(cif_path: Path, mechanism: str) -> dict[str, Any]:
    atoms = parse_cif_heavy_atoms(cif_path)
    sub = [a for a in atoms if a["resname"].lower().startswith("l0") or a["resname"] == "LIG"]
    sub_chain = sub[0]["chain"] if sub else ""
    adj, qc_err = build_validated_sub_graph(sub)
    min_all, pair_all = compute_clash(atoms, sub, sub_chain) if sub else (99.0, "none")

    base: dict[str, Any] = {
        "cif_file": str(cif_path.relative_to(ROOT)),
        "mechanism": mechanism,
        "qc_status": qc_err or "OK",
        "reactive_dist_A": None,
        "reactive_angle_deg": None,
        "distal_coo_dist_A": None,
        "head_first": None,
        "min_nonbonded_A": round(min_all, 3),
        "worst_clash_pair": pair_all,
        "clash_flag": min_all < CLASH_CUTOFF_A,
        "raw_p_nac": 0.0,
        "clash_filtered_p_nac": 0.0,
    }

    if qc_err is not None:
        return base

    if mechanism == "step1_plp":
        c4as = [
            a["xyz"] for a in atoms
            if a["chain"] != sub_chain
            and a["atom"] in ("C4A", "C4'")
            and (a["resname"] == "LLP" or a["rec"] == "HETATM")
        ]
        term_n = [i for i, a in enumerate(sub) if a["elem"] == "N" and len(adj[i]) == 1]
        coo_o = [
            i for i, a in enumerate(sub)
            if a["elem"] == "O" and len(adj[i]) == 1
            and any(sub[nb]["elem"] == "C" and sum(1 for k in adj[nb] if sub[k]["elem"] == "O") == 2 for nb in adj[i])
        ]
        if not c4as or not term_n:
            base["qc_status"] = "UNRESOLVED_REACTIVE_ATOMS"
            return base
        best = None
        for c4a in c4as:
            for ni in term_n:
                d = float(np.linalg.norm(c4a - sub[ni]["xyz"]))
                if best is None or d < best[0]:
                    d_coo = min((float(np.linalg.norm(c4a - sub[oi]["xyz"])) for oi in coo_o), default=None)
                    best = (d, d_coo)
        d, d_coo = best
        hf = (d < d_coo) if d_coo is not None else None
        raw = ta_score(d, hf)
        base.update({
            "reactive_dist_A": round(d, 3),
            "distal_coo_dist_A": round(d_coo, 3) if d_coo is not None else None,
            "head_first": hf,
            "raw_p_nac": round(raw, 4),
            "clash_filtered_p_nac": round(0.0 if base["clash_flag"] else raw, 4),
        })
        return base

    if mechanism == "step2_adh":
        c4ns = [a["xyz"] for a in atoms if a["rec"] == "HETATM" and a["chain"] != sub_chain and a["atom"] == "C4N"]
        ald_pairs = []
        for i, a in enumerate(sub):
            if a["elem"] == "C" and len(adj[i]) == 2:
                os_ = [nb for nb in adj[i] if sub[nb]["elem"] == "O" and len(adj[nb]) == 1]
                cs_ = [nb for nb in adj[i] if sub[nb]["elem"] == "C"]
                if len(os_) == 1 and len(cs_) == 1:
                    ald_pairs.append((i, os_[0]))
        if not c4ns or not ald_pairs:
            base["qc_status"] = "UNRESOLVED_REACTIVE_ATOMS"
            return base
        best = None
        for c4n in c4ns:
            for ci, oi in ald_pairs:
                d = float(np.linalg.norm(c4n - sub[ci]["xyz"]))
                v1 = c4n - sub[ci]["xyz"]
                v2 = sub[oi]["xyz"] - sub[ci]["xyz"]
                ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9))))))
                if best is None or d < best[0]:
                    best = (d, ang)
        d, ang = best
        raw = hydride_score(d, ang, HYDRIDE_PARAMS)
        base.update({
            "reactive_dist_A": round(d, 3),
            "reactive_angle_deg": round(ang, 1),
            "raw_p_nac": round(raw, 4),
            "clash_filtered_p_nac": round(0.0 if base["clash_flag"] else raw, 4),
        })
        return base

    raise ValueError(f"Unsupported mechanism: {mechanism}")


def load_boltz_lookup() -> dict[str, dict[str, Any]]:
    boltz_map: dict[str, dict[str, Any]] = {}
    bsum = DATA_DIR / "expanded_candidates_boltz2_summary.json"
    if bsum.exists():
        for r in json.loads(bsum.read_text()):
            boltz_map[r["job_id"]] = {"mean": r.get("mean_s_nac"), "max": r.get("max_s_nac")}
    usum = DATA_DIR / "unified_summary.json"
    if usum.exists():
        raw_u = json.loads(usum.read_text())
        entries = raw_u.get("rows", []) if isinstance(raw_u, dict) else raw_u
        route_alias = {"PA66_MA": "PA55_CG", "PA66_MAMA": "PA55_CGCG"}
        for r in entries:
            cand = r.get("enzyme", "")
            rt = r.get("substrate", "")
            val = {"mean": r.get("clash_filtered_p_nac_mean"),
                   "max": r.get("clash_filtered_p_nac_max")}
            boltz_map.setdefault(f"{cand}__{rt}", val)
            if rt in route_alias:
                boltz_map.setdefault(f"{cand}__{route_alias[rt]}", val)
    return boltz_map


def main() -> None:
    boltz_map = load_boltz_lookup()
    waves = [
        ("wave1", OD_ROOT / "wave1_manifest.json", OD_ROOT / "wave1_out"),
        ("wave2", OD_ROOT / "wave2_manifest.json", OD_ROOT / "wave2_out"),
        ("wave3", OD_ROOT / "wave3_manifest.json", OD_ROOT / "wave3_out"),
    ]
    rows = []
    total_jobs = 0
    for wname, mpath, out_dir in waves:
        if not mpath.exists():
            continue
        manifest = json.loads(mpath.read_text())
        total_jobs += len(manifest)
        for job in manifest:
            jid = job["job_id"]
            mech = infer_mechanism(job)
            cifs = sorted((out_dir / jid).glob("seed_*/predictions/*_sample_*.cif"))
            if len(cifs) < N_REQUESTED:
                continue
            scored = [score_cif_pose(c, mech) for c in cifs[:N_REQUESTED]]
            cf = [r["clash_filtered_p_nac"] for r in scored]
            raw = [r["raw_p_nac"] for r in scored]
            dists = [r["reactive_dist_A"] for r in scored if r["reactive_dist_A"] is not None]
            n_cf = sum(1 for r in scored if not r["clash_flag"])
            n_ok = sum(1 for r in scored if r["qc_status"] == "OK")
            b = boltz_map.get(jid, {})
            rows.append({
                "wave": wname,
                "job_id": jid,
                "step": job["step"],
                "candidate_id": job["candidate_id"],
                "source_stage": job.get("source_stage", ""),
                "route": job["route"],
                "boltz2_mean_snac": b.get("mean"),
                "boltz2_max_snac": b.get("max"),
                "opendde_mean_snac": round(sum(cf) / N_REQUESTED, 4),
                "opendde_max_snac": round(max(cf), 4),
                "opendde_raw_mean": round(sum(raw) / N_REQUESTED, 4),
                "opendde_min_d_A": round(min(dists), 3) if dists else None,
                "opendde_cf": f"{n_cf}/{N_REQUESTED}",
                "opendde_ok": f"{n_ok}/{N_REQUESTED}",
            })

    if rows:
        out_csv = DATA_DIR / "opendde_v2_all_crossval.csv"
        with out_csv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        (DATA_DIR / "opendde_v2_all_crossval.json").write_text(json.dumps(rows, indent=2))

    print(f"Scored {len(rows)} / {total_jobs} OpenDDE v2 systems (Wave-1 + Wave-2):")
    for r in rows:
        print(
            f"  [{r['wave']}] {r['candidate_id']:22s} | {r['route']:9s} | "
            f"Boltz2={str(r['boltz2_mean_snac']):>6s} (max {str(r['boltz2_max_snac']):>6s}) | "
            f"OpenDDE={r['opendde_mean_snac']:.3f} (max {r['opendde_max_snac']:.3f}, min_d={r['opendde_min_d_A']}A, CF={r['opendde_cf']})"
        )


if __name__ == "__main__":
    main()
