"""Compare the five Step 1 challengers with three earlier hits, by route."""
import argparse
import csv
import time
import json
from collections import Counter
from pathlib import Path

from score_expanded_boltz_campaign import parse_pdb_heavy_atoms, score_pose
from score_opendde_crossval import parse_cif_heavy_atoms, score_cif_pose

CASE = Path(__file__).resolve().parents[1]
RUN = CASE / "results/step1_reviewed_check"
DATA = CASE / "data"
REFERENCES = {"AAC_hom_A0A5J6MI13", "OaTA_hom_A0A7V7E4Z7", "PjTA_hom_A0A127ESN6"}
ROUTES = ("PA55_CG", "PA55_CGCG", "PA6_HHHH")


def gate(b, o):
    if b is None or o is None:
        return "pending"
    return "pass" if b >= 0.12 and o >= 0.10 else "below"


def paths(job, model):
    if model == "boltz2":
        folder = RUN / "boltz2_out" / f"boltz_results_{job}" / "predictions" / job
        return [folder / f"{job}_model_{i}.pdb" for i in range(5)]
    folder = RUN / "opendde_out" / job / "seed_24367" / "predictions"
    return [folder / f"{job}_sample_{i}.cif" for i in range(5)]


def evaluate(path, n, length):
    pdb = path.suffix == ".pdb"
    atoms = (parse_pdb_heavy_atoms if pdb else parse_cif_heavy_atoms)(path)
    chains = Counter(a["chain"] for a in atoms if a["rec"] == "ATOM" and a["atom"] == "CA")
    plp = {a["chain"] for a in atoms if a["rec"] == "HETATM" and a["atom"] == "C4A"}
    if sorted(chains.values()) != [length] * n or len(plp) != n:
        raise ValueError(f"Unexpected protein or cofactor copies in {path}: {chains}, {plp}")
    return (score_pose if pdb else score_cif_pose)(path, "step1_plp")


def write_csv(path, rows):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def report(rows):
    lines = ["# Step 1 model comparison", "",
             "Scores are mean clash-free S_NAC over five requested poses per model. "
             "Clashes and failed ligand geometry contribute zero. A dash means the full set is unavailable. "
             "QC counts poses with resolved geometry before clash filtering.", "",
             "The same-route screen requires Boltz-2 ≥ 0.12 and OpenDDE v2 ≥ 0.10. "
             "Annotation and prior literature carry no weight. Passing is a modeling result, "
             "not evidence of measured turnover. The five challengers were selected deliberately, "
             "so this comparison cannot establish an optimal search strategy.", "",
             "Assembly sizes are modeling inputs. The earlier two-chain P28269 prediction is excluded. "
             "Each substrate can score against any modeled PLP site, so different copy counts can affect the comparison."]
    for route in ROUTES:
        group = [r for r in rows if r["route"] == route]
        lines.extend(["", f"## {route}", "",
                      "| Candidate | Panel | Chains | Boltz-2 | OpenDDE v2 | OpenDDE QC | Screen |",
                      "|---|---|---:|---:|---:|---:|---|"])
        for r in group:
            panel = "Earlier" if r["candidate"] in REFERENCES else "Follow-up"
            values = ["—" if r[m] is None else f"{r[m]:.4f}" for m in ("boltz2", "opendde")]
            lines.append(f"| {r['candidate']} | {panel} | {r['chains']} | {values[0]} | "
                         f"{values[1]} | {r.get('opendde_qc', '—')} | {r['gate']} |")
    dest = CASE / "STEP1_COMPARISON.md"
    tmp = dest.with_suffix(".tmp")
    tmp.write_text("\n".join(lines) + "\n")
    tmp.replace(dest)


def main():
    rows, poses = [], []
    with (DATA / "opendde_v2_all_crossval.csv").open() as f:
        for r in csv.DictReader(f):
            if r["candidate_id"] in REFERENCES:
                rows.append(dict(candidate=r["candidate_id"], route=r["route"], chains=2,
                                 boltz2=float(r["boltz2_mean_snac"]), opendde=float(r["opendde_mean_snac"]),
                                 opendde_qc=r["opendde_ok"]))
    if {(r["candidate"], r["route"]) for r in rows} != {(c, t) for c in REFERENCES for t in ROUTES}:
        raise ValueError("Incomplete historical panel")
    inputs = {x["name"]: x["sequences"] for x in json.loads((RUN / "opendde_input.json").read_text())}
    jobs = json.loads((RUN / "manifest.json").read_text())
    if len(jobs) != 15 or len(inputs) != 15 or set(inputs) != {j["job_id"] for j in jobs}:
        raise ValueError("Inconsistent manifests")
    for j in jobs:
        job, n = j["job_id"], j["n_chains"]
        seq = inputs[job][0]["proteinChain"]["sequence"]
        row = dict(candidate=j["candidate_id"], route=j["route"], chains=n)
        for model in ("boltz2", "opendde"):
            files = paths(job, model)
            row[model] = None
            if not all(p.exists() and p.stat().st_size for p in files):
                continue
            scores = [evaluate(p, n, len(seq)) for p in files]
            row[model] = round(sum(s["clash_filtered_p_nac"] for s in scores) / 5, 4)
            if model == "opendde":
                row["opendde_qc"] = f"{sum(s['qc_status']=='OK' for s in scores)}/5"
            for i, s in enumerate(scores):
                poses.append(dict(job=job, model=model, sample=i, **{k: s[k] for k in
                    ("qc_status", "clash_flag", "reactive_dist_A", "head_first", "clash_filtered_p_nac")}))
        rows.append(row)
    for row in rows:
        row["gate"] = gate(row["boltz2"], row["opendde"])
    rows.sort(key=lambda r: (ROUTES.index(r["route"]), r["candidate"]))
    if poses:
        write_csv(DATA / "step1_check_poses.csv", poses)
    write_csv(DATA / "step1_comparison.csv", rows)
    report(rows)
    print(f"{len(poses)}/150 new poses scored, {sum(r['gate']!='pending' for r in rows)-9}/15 paired")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--watch", action="store_true", help="Refresh on new complete sets for up to six hours")
    args = parser.parse_args()
    jobs = json.loads((RUN / "manifest.json").read_text())
    last = None
    deadline = time.monotonic() + 6 * 3600
    while True:
        ready = {(j["job_id"], m) for j in jobs for m in ("boltz2", "opendde")
                 if all(p.is_file() and p.stat().st_size for p in paths(j["job_id"], m))}
        if last != ready:
            if args.watch:
                time.sleep(5)  # Allow the last file to close on shared storage.
            main()
            last = ready
        if not args.watch or len(ready) == 30:
            break
        if time.monotonic() >= deadline:
            raise SystemExit("Incomplete model sets after six hours")
        time.sleep(30)
