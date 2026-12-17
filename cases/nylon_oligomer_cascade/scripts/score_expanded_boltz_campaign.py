#!/usr/bin/env python3
"""Score the expanded Boltz-2 candidate campaign using the clash-free S_NAC metric.

Mirrors cases/nylon_oligomer_cascade/rescore_unified.py equations, clash cutoff
(< 2.0 A heavy-atom overlap), intraligand bond QC, and honest n_requested=5
denominators. Supports:
  - step1_plp: PLP C4A to terminal primary amine N (head_first check vs -COO-)
  - step1_fad: FAD N5 to substrate alpha-C (bonded to terminal primary amine N),
               hydride-transfer geometry + head_first check
  - step2_adh: NAD(P)H C4N to substrate aldehyde carbonyl C=O, hydride-transfer geometry
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
CASE = ROOT / "cases/nylon_oligomer_cascade"
BASE = CASE / "results/expanded_candidates_boltz2"
OUT_ROOT = BASE / "predictions_out"
DATA_DIR = CASE / "data"

HYDRIDE_PARAMS = {"d0": 3.5, "sd": 0.5, "a0": 107.0, "sa": 18.0}
HYDRIDE_ALT_PARAMS = {"d0": 3.2, "sd": 0.6, "a0": 110.0, "sa": 27.5}
TA_PARAMS = {"d0": 3.2, "sd": 0.6}
CLASH_CUTOFF_A = 2.0
N_REQUESTED = 5


def parse_pdb_heavy_atoms(pdb_path: Path) -> list[dict[str, Any]]:
    atoms: list[dict[str, Any]] = []
    for line in pdb_path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        rec = line[:6].strip()
        ch = line[21]
        rn = line[17:20].strip()
        try:
            ri = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
        except ValueError:
            continue
        an = line[12:16].strip()
        el = (line[76:78].strip() or an[0]).upper()
        if el == "H":
            continue
        atoms.append({
            "rec": rec,
            "chain": ch,
            "resname": rn,
            "resnum": ri,
            "atom": an,
            "elem": el,
            "xyz": xyz,
        })
    return atoms


def build_validated_sub_graph(sub: list[dict[str, Any]]) -> tuple[list[list[int]], str | None]:
    n = len(sub)
    if n < 5:
        return [], "MISSING_OR_TRUNCATED_SUBSTRATE"
    adj: list[list[int]] = [[] for _ in range(n)]
    min_intra = 999.0
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(sub[i]["xyz"] - sub[j]["xyz"]))
            if d < min_intra:
                min_intra = d
            if d < 1.85:
                adj[i].append(j)
                adj[j].append(i)
    if min_intra < 1.05:
        return adj, f"INTRALIGAND_COLLAPSE({min_intra:.2f}A)"
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    if len(seen) != n:
        return adj, f"DISCONNECTED_SUBSTRATE({len(seen)}/{n})"
    return adj, None


def compute_worst_nonbonded_clash(
    atoms: list[dict[str, Any]], sub: list[dict[str, Any]]
) -> tuple[float, str, float, str]:
    sub_xyz = np.array([a["xyz"] for a in sub])
    env = [a for a in atoms if a["chain"] != "S"]
    if not env:
        return 99.0, "none", 99.0, "none"
    env_xyz = np.array([a["xyz"] for a in env])
    dmat = np.linalg.norm(sub_xyz[:, None, :] - env_xyz[None, :, :], axis=2)

    idx_min = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
    min_all = float(dmat[idx_min])
    s_a, e_a = sub[idx_min[0]], env[idx_min[1]]
    pair_all = f"S.{s_a['atom']}--{e_a['chain']}:{e_a['resname']}{e_a['resnum']}.{e_a['atom']}"

    cof_idx = [k for k, a in enumerate(env) if a["rec"] == "HETATM"]
    if cof_idx:
        d_cof = dmat[:, cof_idx]
        c_min_idx = np.unravel_index(int(np.argmin(d_cof)), d_cof.shape)
        min_cof = float(d_cof[c_min_idx])
        sc_a, ec_a = sub[c_min_idx[0]], env[cof_idx[c_min_idx[1]]]
        pair_cof = f"S.{sc_a['atom']}--{ec_a['chain']}:{ec_a['resname']}{ec_a['resnum']}.{ec_a['atom']}"
    else:
        min_cof, pair_cof = 99.0, "none"

    return min_all, pair_all, min_cof, pair_cof


def hydride_score(dist: float, angle: float, params: dict[str, float]) -> float:
    p_d = math.exp(-0.5 * (max(0.0, dist - params["d0"]) / params["sd"]) ** 2)
    p_a = math.exp(-0.5 * ((angle - params["a0"]) / params["sa"]) ** 2)
    return float(p_d * p_a)


def ta_score(dist: float, head_first: bool | None) -> float:
    if head_first is False:
        return 0.0
    if dist < 2.0:
        return float(math.exp(-0.5 * ((2.0 - dist) / 0.4) ** 2))
    return float(math.exp(-0.5 * (max(0.0, dist - TA_PARAMS["d0"]) / TA_PARAMS["sd"]) ** 2))


def infer_mechanism(job: dict[str, Any]) -> str:
    step = job["step"]
    cof = job.get("cofactor", "").upper()
    if step == "step1":
        if "FAD" in cof:
            return "step1_fad"
        return "step1_plp"
    return "step2_adh"


def score_pose(pdb_path: Path, mechanism: str) -> dict[str, Any]:
    atoms = parse_pdb_heavy_atoms(pdb_path)
    sub = [a for a in atoms if a["chain"] == "S"]
    adj, qc_err = build_validated_sub_graph(sub)
    min_all, pair_all, min_cof, pair_cof = (
        compute_worst_nonbonded_clash(atoms, sub) if sub else (99.0, "none", 99.0, "none")
    )

    base: dict[str, Any] = {
        "pdb_file": str(pdb_path.relative_to(ROOT)),
        "mechanism": mechanism,
        "qc_status": qc_err or "OK",
        "reactive_dist_A": None,
        "reactive_angle_deg": None,
        "distal_coo_dist_A": None,
        "head_first": None,
        "min_nonbonded_A": round(min_all, 3),
        "worst_clash_pair": pair_all,
        "min_cof_A": round(min_cof, 3),
        "worst_cof_pair": pair_cof,
        "clash_flag": min_all < CLASH_CUTOFF_A,
        "raw_p_nac": 0.0,
        "clash_filtered_p_nac": 0.0,
        "alt_p_nac": 0.0,
        "ligand_iptm": None,
    }

    cj = pdb_path.parent / ("confidence_" + pdb_path.name.replace(".pdb", ".json"))
    if cj.exists():
        try:
            base["ligand_iptm"] = round(float(json.loads(cj.read_text()).get("ligand_iptm", 0.0)), 3)
        except Exception:
            pass

    if qc_err is not None:
        return base

    if mechanism == "step1_plp":
        c4as = [a["xyz"] for a in atoms if a["rec"] == "HETATM" and a["chain"] != "S" and a["atom"] in ("C4A", "C4'")]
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
            "alt_p_nac": round(0.0 if base["clash_flag"] else (1.0 if (d <= 3.0 and hf is not False) else raw), 4),
        })
        return base

    if mechanism == "step1_fad":
        n5s = [a["xyz"] for a in atoms if a["rec"] == "HETATM" and a["chain"] != "S" and a["atom"] == "N5"]
        term_n = [i for i, a in enumerate(sub) if a["elem"] == "N" and len(adj[i]) == 1]
        coo_o = [
            i for i, a in enumerate(sub)
            if a["elem"] == "O" and len(adj[i]) == 1
            and any(sub[nb]["elem"] == "C" and sum(1 for k in adj[nb] if sub[k]["elem"] == "O") == 2 for nb in adj[i])
        ]
        if not n5s or not term_n:
            base["qc_status"] = "UNRESOLVED_REACTIVE_ATOMS"
            return base
        best = None
        for n5 in n5s:
            for ni in term_n:
                ca = adj[ni][0]
                d = float(np.linalg.norm(n5 - sub[ca]["xyz"]))
                v1 = n5 - sub[ca]["xyz"]
                v2 = sub[ni]["xyz"] - sub[ca]["xyz"]
                ang = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9))))))
                d_n = float(np.linalg.norm(n5 - sub[ni]["xyz"]))
                d_coo = min((float(np.linalg.norm(n5 - sub[oi]["xyz"])) for oi in coo_o), default=None)
                if best is None or d < best[0]:
                    best = (d, ang, d_n, d_coo)
        d, ang, d_n, d_coo = best
        hf = (d_n < d_coo) if d_coo is not None else None
        raw = 0.0 if hf is False else hydride_score(d, ang, HYDRIDE_PARAMS)
        alt = 0.0 if hf is False else hydride_score(d, ang, HYDRIDE_ALT_PARAMS)
        base.update({
            "reactive_dist_A": round(d, 3),
            "reactive_angle_deg": round(ang, 1),
            "distal_coo_dist_A": round(d_coo, 3) if d_coo is not None else None,
            "head_first": hf,
            "raw_p_nac": round(raw, 4),
            "clash_filtered_p_nac": round(0.0 if base["clash_flag"] else raw, 4),
            "alt_p_nac": round(0.0 if base["clash_flag"] else alt, 4),
        })
        return base

    if mechanism == "step2_adh":
        c4ns = [a["xyz"] for a in atoms if a["rec"] == "HETATM" and a["chain"] != "S" and a["atom"] == "C4N"]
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
        alt = hydride_score(d, ang, HYDRIDE_ALT_PARAMS)
        base.update({
            "reactive_dist_A": round(d, 3),
            "reactive_angle_deg": round(ang, 1),
            "raw_p_nac": round(raw, 4),
            "clash_filtered_p_nac": round(0.0 if base["clash_flag"] else raw, 4),
            "alt_p_nac": round(0.0 if base["clash_flag"] else alt, 4),
        })
        return base

    raise ValueError(f"Unknown mechanism: {mechanism}")


def main() -> None:
    manifest = json.loads((BASE / "manifest.json").read_text())
    reg = {r["candidate_id"]: r for r in json.loads((DATA_DIR / "unified_candidate_registry.json").read_text())}

    pose_rows: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []

    n_complete = 0
    for job in manifest:
        jid = job["job_id"]
        mech = infer_mechanism(job)
        pred_dir = OUT_ROOT / f"boltz_results_{jid}" / "predictions" / jid
        pdbs = sorted(pred_dir.glob("*_model_*.pdb")) if pred_dir.exists() else []
        if len(pdbs) < N_REQUESTED:
            continue
        n_complete += 1

        meta = reg.get(job["candidate_id"], {})
        scored = []
        for p in pdbs[:N_REQUESTED]:
            row = score_pose(p, mech)
            row.update({
                "job_id": jid,
                "candidate_id": job["candidate_id"],
                "step": job["step"],
                "family": job["family"],
                "source_stage": job["source_stage"],
                "route": job["route"],
                "cofactor": job["cofactor"],
                "organism": meta.get("organism", ""),
                "seed_parent": meta.get("seed_parent", ""),
            })
            pose_rows.append(row)
            scored.append(row)

        cf_scores = [r["clash_filtered_p_nac"] for r in scored]
        raw_scores = [r["raw_p_nac"] for r in scored]
        dists = [r["reactive_dist_A"] for r in scored if r["reactive_dist_A"] is not None]
        iptms = [r["ligand_iptm"] for r in scored if r["ligand_iptm"] is not None]
        n_clashes = sum(1 for r in scored if r["clash_flag"])
        n_hf = sum(1 for r in scored if r["head_first"] is True)
        summary_rows.append({
            "job_id": jid,
            "candidate_id": job["candidate_id"],
            "step": job["step"],
            "family": job["family"],
            "source_stage": job["source_stage"],
            "seed_parent": meta.get("seed_parent", ""),
            "organism": meta.get("organism", ""),
            "route": job["route"],
            "cofactor": job["cofactor"],
            "mechanism": mech,
            "n_poses": len(scored),
            "n_clash_free": N_REQUESTED - n_clashes,
            "n_head_first": n_hf,
            "mean_s_nac": round(sum(cf_scores) / N_REQUESTED, 4),
            "max_s_nac": round(max(cf_scores), 4),
            "mean_raw_s_nac": round(sum(raw_scores) / N_REQUESTED, 4),
            "min_reactive_dist_A": round(min(dists), 3) if dists else None,
            "mean_ligand_iptm": round(sum(iptms) / len(iptms), 3) if iptms else None,
        })

    summary_rows.sort(key=lambda r: (r["step"], r["route"], -r["mean_s_nac"], -r["max_s_nac"]))

    if pose_rows:
        pose_csv = DATA_DIR / "expanded_candidates_boltz2_poses.csv"
        with pose_csv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(pose_rows[0].keys()))
            w.writeheader()
            w.writerows(pose_rows)

    if summary_rows:
        sum_csv = DATA_DIR / "expanded_candidates_boltz2_summary.csv"
        with sum_csv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
            w.writeheader()
            w.writerows(summary_rows)
        (DATA_DIR / "expanded_candidates_boltz2_summary.json").write_text(json.dumps(summary_rows, indent=2))

    print(f"Scored {n_complete} / {len(manifest)} completed complexes ({len(pose_rows)} poses).")
    for step in ("step1", "step2"):
        print(f"\n=== TOP {step.upper()} HITS SO FAR (by mean clash-free S_NAC) ===")
        sub = [r for r in summary_rows if r["step"] == step]
        sub.sort(key=lambda r: (-r["mean_s_nac"], -r["max_s_nac"]))
        for r in sub[:12]:
            print(
                f"  {r['candidate_id']:26s} | {r['route']:9s} | {r['source_stage']:17s} | "
                f"mean={r['mean_s_nac']:.3f} max={r['max_s_nac']:.3f} | "
                f"min_d={str(r['min_reactive_dist_A']):>5s}A | CF={r['n_clash_free']}/5 | ipTM={r['mean_ligand_iptm']}"
            )


if __name__ == "__main__":
    main()
