#!/usr/bin/env python3
"""Unified v2.0 rolling scorer for ALL completed Mol-1-constraint predictions
across Step1_TA, Step1_AmDH, and Step2_ADH.

Applies the exact same unified_v2.0 equations, <2.0 A heavy-atom clash cutoff,
and input-graph QC checks as rescore_unified.py, then computes Joint Boltz-2 x Mol-1
consensus tiers and writes cases/nylon_oligomer_cascade/data/mol1_crosscheck_summary.json.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser

ROOT = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign")
CASE = ROOT / "cases/nylon_oligomer_cascade"
DATA = CASE / "data"
MOL1_BASE = CASE / "results/mol1_crosscheck"
OUT_DIR = MOL1_BASE / "outputs"
CLAIMS_DIR = MOL1_BASE / "queue/claims"
FAIL_DIR = MOL1_BASE / "queue/failed"

HYDRIDE_PARAMS = {"d0": 3.5, "sd": 0.5, "a0": 107.0, "sa": 18.0}
TA_PARAMS = {"d0": 3.2, "sd": 0.6}
CLASH_CUTOFF_A = 2.0

STD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "LLP",
}
COF_RES = {"NAD", "NAI", "NDP", "NAP", "FAD", "PLP", "LLP", "ZN", "MG"}

parser = MMCIFParser(QUIET=True)


def parse_cif_heavy(cif_path: Path) -> list[dict]:
    st = parser.get_structure("m", str(cif_path))
    atoms = []
    for model in st:
        for ch in model:
            for res in ch:
                rn = res.get_resname().strip()
                ri = res.get_id()[1]
                for a in res:
                    el = (a.element or a.get_name()[0]).upper().strip()
                    if el == "H":
                        continue
                    atoms.append({
                        "chain": ch.id, "resname": rn, "resnum": ri,
                        "atom": a.get_name().strip(), "elem": el,
                        "xyz": np.array(a.get_coord(), dtype=float),
                    })
        break
    return atoms


def build_sub_graph(sub: list[dict]) -> tuple[list[list[int]], str]:
    n = len(sub)
    if n < 5:
        return [], "MISSING_SUBSTRATE"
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
        return adj, f"DISCONNECTED({len(seen)}/{n})"
    return adj, "OK"


def angle_deg(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1 = a - b
    v2 = c - b
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 < 1e-6 or n2 < 1e-6:
        return 0.0
    cos_t = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
    return float(math.degrees(math.acos(cos_t)))


def hydride_score(d: float, ang: float) -> float:
    p_d = math.exp(-0.5 * (max(0.0, d - HYDRIDE_PARAMS["d0"]) / HYDRIDE_PARAMS["sd"]) ** 2)
    p_a = math.exp(-0.5 * ((ang - HYDRIDE_PARAMS["a0"]) / HYDRIDE_PARAMS["sa"]) ** 2)
    return float(p_d * p_a)


def ta_score(d: float, head_first: bool) -> float:
    if not head_first:
        return 0.0
    if d < 2.0:
        return float(math.exp(-0.5 * ((2.0 - d) / 0.4) ** 2))
    return float(math.exp(-0.5 * (max(0.0, d - TA_PARAMS["d0"]) / TA_PARAMS["sd"]) ** 2))


def find_substrate_chain(atoms: list[dict]) -> str:
    by_ch: dict[str, list[dict]] = {}
    for a in atoms:
        by_ch.setdefault(a["chain"], []).append(a)
    # Substrate is the non-protein, non-cofactor/metal ligand chain (usually 'S' or last non-AA chain)
    if "S" in by_ch and all(x["resname"] not in STD_AA for x in by_ch["S"]):
        return "S"
    cands = [
        ch for ch, lst in by_ch.items()
        if all(x["resname"] not in STD_AA and x["resname"] not in COF_RES for x in lst)
    ]
    if not cands:
        raise ValueError(f"Could not identify substrate chain among {list(by_ch.keys())}")
    # Pick largest non-cofactor ligand chain
    return max(cands, key=lambda c: len(by_ch[c]))


def score_cif(cif_path: Path, group: str) -> dict:
    atoms = parse_cif_heavy(cif_path)
    sub_ch = find_substrate_chain(atoms)
    sub = [a for a in atoms if a["chain"] == sub_ch]
    env = [a for a in atoms if a["chain"] != sub_ch]
    adj, qc = build_sub_graph(sub)

    s_xyz = np.array([a["xyz"] for a in sub])
    e_xyz = np.array([a["xyz"] for a in env])
    dmat = np.linalg.norm(s_xyz[:, None, :] - e_xyz[None, :, :], axis=2)
    idx = np.unravel_index(int(np.argmin(dmat)), dmat.shape)
    min_nb = float(dmat[idx])
    sa, ea = sub[idx[0]], env[idx[1]]
    pair = f"S.{sa['atom']}--{ea['chain']}:{ea['resname']}{ea['resnum']}.{ea['atom']}"

    cof_idx = [k for k, a in enumerate(env) if a["resname"] in ("LLP", "NAD", "NAI", "NDP", "NAP", "FAD", "PLP")]
    min_cof = float(np.min(dmat[:, cof_idx])) if cof_idx else 99.0

    rec = {
        "model": cif_path.name, "qc": qc,
        "reactive_dist_A": None, "reactive_angle_deg": None, "head_first": None,
        "min_nb": round(min_nb, 3), "min_cof_A": round(min_cof, 3),
        "worst_pair": pair, "raw": 0.0, "cf": 0.0,
    }
    if qc != "OK":
        return rec

    if group == "Step1_TA":
        llps = [a for a in env if a["resname"] == "LLP"]
        c4ps = [a for a in llps if a["atom"] in ("C4'", "C4A")] or [a for a in llps if "C4" in a["atom"]]
        term_ns = [i for i, a in enumerate(sub) if a["elem"] == "N" and len(adj[i]) == 1]
        coo_os = []
        for i, a in enumerate(sub):
            if a["elem"] == "C":
                os1 = [j for j in adj[i] if sub[j]["elem"] == "O" and len(adj[j]) == 1]
                if len(os1) >= 2:
                    coo_os.extend(os1)
        best_d, best_c4 = 999.0, None
        for ni in term_ns:
            for c4 in c4ps:
                d = float(np.linalg.norm(sub[ni]["xyz"] - c4["xyz"]))
                if d < best_d:
                    best_d, best_c4 = d, c4
        d_coo = min((float(np.linalg.norm(sub[oi]["xyz"] - best_c4["xyz"])) for oi in coo_os), default=99.0) if best_c4 else 99.0
        hf = best_d < d_coo
        raw = ta_score(best_d, hf)
        rec.update({
            "reactive_dist_A": round(best_d, 3), "head_first": hf,
            "raw": round(raw, 4), "cf": round(0.0 if min_nb < CLASH_CUTOFF_A else raw, 4),
        })
    elif group == "Step1_AmDH":
        c4ns = [a for a in env if a["atom"] == "C4N" and a["resname"] in ("NAD", "NAI", "NDP", "NAP")]
        # Terminal amine N (deg 1) -> adjacent C_alpha
        pairs = []
        for i, a in enumerate(sub):
            if a["elem"] == "N" and len(adj[i]) == 1:
                c_idx = adj[i][0]
                if sub[c_idx]["elem"] == "C":
                    pairs.append((c_idx, i))
        best_s, best_d, best_ang = -1.0, 999.0, 0.0
        for ci, ni in pairs:
            for c4 in c4ns:
                d = float(np.linalg.norm(c4["xyz"] - sub[ci]["xyz"]))
                ang = angle_deg(c4["xyz"], sub[ci]["xyz"], sub[ni]["xyz"])
                sc = hydride_score(d, ang)
                if sc > best_s or (sc == best_s and d < best_d):
                    best_s, best_d, best_ang = sc, d, ang
        raw = max(0.0, best_s)
        rec.update({
            "reactive_dist_A": round(best_d, 3), "reactive_angle_deg": round(best_ang, 1),
            "raw": round(raw, 4), "cf": round(0.0 if min_nb < CLASH_CUTOFF_A else raw, 4),
        })
    elif group == "Step2_ADH":
        c4ns = [a for a in env if a["atom"] == "C4N" and a["resname"] in ("NAD", "NAI", "NDP", "NAP")]
        # Aldehyde carbonyl C: degree 2 (bonded to 1 C and 1 terminal O)
        pairs = []
        for i, a in enumerate(sub):
            if a["elem"] == "C" and len(adj[i]) == 2:
                nbs = adj[i]
                o_nbs = [j for j in nbs if sub[j]["elem"] == "O" and len(adj[j]) == 1]
                c_nbs = [j for j in nbs if sub[j]["elem"] == "C"]
                if len(o_nbs) == 1 and len(c_nbs) == 1:
                    pairs.append((i, o_nbs[0]))
        best_s, best_d, best_ang = -1.0, 999.0, 0.0
        for ci, oi in pairs:
            for c4 in c4ns:
                d = float(np.linalg.norm(c4["xyz"] - sub[ci]["xyz"]))
                ang = angle_deg(c4["xyz"], sub[ci]["xyz"], sub[oi]["xyz"])
                sc = hydride_score(d, ang)
                if sc > best_s or (sc == best_s and d < best_d):
                    best_s, best_d, best_ang = sc, d, ang
        raw = max(0.0, best_s)
        rec.update({
            "reactive_dist_A": round(best_d, 3), "reactive_angle_deg": round(best_ang, 1),
            "raw": round(raw, 4), "cf": round(0.0 if min_nb < CLASH_CUTOFF_A else raw, 4),
        })
    return rec


def consensus_tier(b2_cf: float, m1_cf: float) -> str:
    if b2_cf >= 0.30 and m1_cf >= 0.30:
        return "Tier 1 · Consensus Hit"
    if b2_cf >= 0.30 or m1_cf >= 0.30:
        return "Tier 2 · Divergent"
    return "Tier 3 · Consensus Neg"


def main():
    summary = json.loads((DATA / "unified_summary.json").read_text())
    lk = {(r["enzyme"], r["substrate"]): r for r in summary["rows"]}

    completed_rows = []
    running = sorted(p.name for p in CLAIMS_DIR.iterdir()) if CLAIMS_DIR.exists() else []
    failed = sorted(p.stem for p in FAIL_DIR.iterdir()) if FAIL_DIR.exists() else []

    for r in summary["rows"]:
        enz, sub, grp = r["enzyme"], r["substrate"], r["group"]
        name = f"{enz}__{sub}"
        pdir = OUT_DIR / name / name / "seed_42" / "predictions"
        if not pdir.exists():
            continue
        cifs = sorted(pdir.glob("*.cif"))
        if len(cifs) < 5:
            continue
        poses = [score_cif(c, grp) for c in cifs]
        m1_raw = float(np.mean([p["raw"] for p in poses]))
        m1_cf = float(np.mean([p["cf"] for p in poses]))
        b2_cf = float(r["clash_filtered_p_nac_mean"])
        dists = [p["reactive_dist_A"] for p in poses if p["reactive_dist_A"] is not None]
        rec = {
            "enzyme": enz, "substrate": sub, "group": grp, "complex": name,
            "n_models": len(poses),
            "n_qc_ok": sum(1 for p in poses if p["qc"] == "OK"),
            "n_clash_free": sum(1 for p in poses if p["qc"] == "OK" and p["min_nb"] >= CLASH_CUTOFF_A),
            "n_cof_clashes": sum(1 for p in poses if p["min_cof_A"] < CLASH_CUTOFF_A),
            "d_min_A": round(min(dists), 2) if dists else 99.0,
            "d_mean_A": round(float(np.mean(dists)), 2) if dists else 99.0,
            "min_nb_A": round(min(p["min_nb"] for p in poses), 2),
            "min_cof_A": round(min(p["min_cof_A"] for p in poses), 2),
            "raw_p_nac_mean": round(m1_raw, 3),
            "clash_filtered_p_nac_mean": round(m1_cf, 3),
            "boltz2_cf": round(b2_cf, 3),
            "joint_min_cf": round(min(b2_cf, m1_cf), 3),
            "joint_mean_cf": round(0.5 * (b2_cf + m1_cf), 3),
            "tier": consensus_tier(b2_cf, m1_cf),
            "poses": poses,
        }
        completed_rows.append(rec)

    out_obj = {
        "model": "mol-1-constraint",
        "scorer_version": "unified_v2.0",
        "total_systems": len(summary["rows"]),
        "n_completed": len(completed_rows),
        "n_running": len(running),
        "n_failed_oom": len(failed),
        "running_names": running,
        "failed_names": failed,
        "rows": completed_rows,
    }
    out_p = DATA / "mol1_crosscheck_summary.json"
    out_p.write_text(json.dumps(out_obj, indent=2))
    print(f"[SCORE_MOL1] Completed: {len(completed_rows)}/{len(summary['rows'])} | Running: {len(running)} | Failed/OOM: {len(failed)}")
    for x in sorted(completed_rows, key=lambda z: (-z["joint_mean_cf"], z["substrate"])):
        print(f"  {x['tier']:22s} | {x['substrate']:9s} | {x['enzyme']:28s} | B2={x['boltz2_cf']:.3f} | M1={x['clash_filtered_p_nac_mean']:.3f} (cf {x['n_clash_free']}/5, dmin {x['d_min_A']:.2f}A)")


if __name__ == "__main__":
    main()
