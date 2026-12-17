#!/usr/bin/env python3
"""Prepare batched MSAs, native-oligomer Boltz-2 YAMLs, and OpenDDE v2 JSONs
for the 5 newly surfaced crystal-structure / Swiss-Prot Step 1 omega-TAs."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile

from boltz.data import const
from boltz.data.msa.mmseqs2 import run_mmseqs2

REPO = Path(__file__).resolve().parents[3]
CASE = REPO / "cases/nylon_oligomer_cascade"
DATA = CASE / "data"
MSA_CSV_DIR = DATA / "expanded_msas"
OUT = CASE / "results/step1_reviewed_check"
MSA_A3M_DIR = OUT / "msas_a3m"

SUBSTRATES = {
    "PA55_CG": "[NH3+]CCCCCNC(=O)CCCC(=O)[O-]",
    "PA55_CGCG": "[NH3+]CCCCCNC(=O)CCCC(=O)NCCCCCNC(=O)CCCC(=O)[O-]",
    "PA6_HHHH": "[NH3+]CCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)[O-]",
}

TARGETS = [
    ("VfTA_3NUI_F2XBU9", "F2XBU9", 2, "Homo 2-mer (A2, PDB 3NUI)"),
    ("PutTA_5TI8_A0AAQ1KFH7", "A0AAQ1KFH7", 2, "Homo 2-mer (A2, PDB 5TI8)"),
    ("SpuC_Q9I6J2", "Q9I6J2", 2, "Homo 2-mer (A2, Swiss-Prot)"),
    ("TR2_7QYG_A0A3G5BC54", "A0A3G5BC54", 4, "Homo 4-mer (A4, PDB 7QYG)"),
    ("PpTA_P28269_A4", "P28269", 4, "Homo 4-mer (A4, Swiss-Prot)"),
]


def seq_hash(seq: str) -> str:
    return hashlib.sha256(seq.encode("utf-8")).hexdigest()[:16]


def a3m_to_boltz_csv(a3m_str: str) -> str:
    lines = a3m_str.strip().splitlines()
    seqs = lines[1::2][: const.max_msa_seqs]
    return "\n".join(["key,sequence"] + [f"-1,{s}" for s in seqs]) + "\n"


def ensure_a3m_from_csv(seq: str, csv_path: Path) -> Path:
    h = seq_hash(seq)
    d = MSA_A3M_DIR / h
    non_pair = d / "non_pairing.a3m"
    pair = d / "pairing.a3m"
    if non_pair.exists() and pair.exists():
        return d
    d.mkdir(parents=True, exist_ok=True)
    lines = csv_path.read_text().splitlines()
    seqs = [l.split(",", 1)[1].strip() for l in lines[1:] if "," in l]
    a3m_lines = []
    for idx, s in enumerate(seqs):
        a3m_lines.append(">query" if idx == 0 else f">seq_{idx}")
        a3m_lines.append(s)
    non_pair.write_text("\n".join(a3m_lines) + "\n")
    pair.write_text(f">query\n{seq}\n")
    return d


def build_boltz_yaml(seq: str, n_chains: int, msa_csv: Path, smi: str) -> str:
    prot_ids = [chr(ord("A") + i) for i in range(n_chains)]
    cof_ids = [chr(ord("A") + n_chains + i) for i in range(n_chains)]
    lines = [
        "version: 1",
        "sequences:",
        "  - protein:",
        f"      id: [{', '.join(prot_ids)}]",
        f"      sequence: {seq}",
        f"      msa: {msa_csv}",
        "  - ligand:",
        f"      id: [{', '.join(cof_ids)}]",
        "      ccd: PLP",
        "  - ligand:",
        "      id: S",
        f"      smiles: '{smi}'",
    ]
    return "\n".join(lines) + "\n"


def main() -> None:
    bench = json.loads((DATA / "step1_refined_homolog_benchmark.json").read_text())
    by_uid = {}
    for r in bench:
        uid = r.get("uniprot_id")
        if uid and uid not in by_uid:
            by_uid[uid] = r

    MSA_CSV_DIR.mkdir(parents=True, exist_ok=True)
    to_fetch: list[tuple[str, str]] = []
    seqs_by_cid: dict[str, str] = {}
    for cid, uid, _, _ in TARGETS:
        seq = by_uid[uid]["sequence"]
        seqs_by_cid[cid] = seq
        h = seq_hash(seq)
        if not (MSA_CSV_DIR / f"{h}.csv").exists():
            to_fetch.append((h, seq))

    if to_fetch:
        print(f"Fetching batched ColabFold/MMseqs2 MSAs for {len(to_fetch)} sequences in 1 batch...", flush=True)
        with tempfile.TemporaryDirectory() as tmpd:
            msas = run_mmseqs2(
                [s for _, s in to_fetch],
                tmpd,
                use_env=True,
                use_filter=True,
                use_pairing=False,
                host_url="https://api.colabfold.com",
            )
            a3ms = msas[0] if isinstance(msas, tuple) else msas
            for (h, _), a3m in zip(to_fetch, a3ms):
                (MSA_CSV_DIR / f"{h}.csv").write_text(a3m_to_boltz_csv(a3m))
        print(f"Cached {len(to_fetch)} fresh MSA CSVs.", flush=True)

    yaml_dir = OUT / "boltz2_yamls"
    yaml_dir.mkdir(parents=True, exist_ok=True)
    manifest = []
    od_entries = []
    for cid, uid, n_chains, olig_desc in TARGETS:
        seq = seqs_by_cid[cid]
        h = seq_hash(seq)
        msa_csv = MSA_CSV_DIR / f"{h}.csv"
        msa_a3m_dir = ensure_a3m_from_csv(seq, msa_csv)
        for route, smi in SUBSTRATES.items():
            jid = f"{cid}__{route}"
            ypath = yaml_dir / f"{jid}.yaml"
            ypath.write_text(build_boltz_yaml(seq, n_chains, msa_csv, smi))
            manifest.append({
                "job_id": jid,
                "candidate_id": cid,
                "uniprot_id": uid,
                "step": "step1",
                "oligomer": olig_desc,
                "n_chains": n_chains,
                "cofactor": "PLP",
                "route": route,
                "yaml_path": str(ypath),
            })
            od_entries.append({
                "name": jid,
                "covalent_bonds": [],
                "sequences": [
                    {
                        "proteinChain": {
                            "sequence": seq,
                            "count": n_chains,
                            "msa": {"precomputed_msa_dir": str(msa_a3m_dir), "pairing_db": "uniref100"},
                        }
                    },
                    {"ligand": {"ligand": "CCD_PLP", "count": n_chains}},
                    {"ligand": {"ligand": smi, "count": 1}},
                ],
            })

    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2))
    (OUT / "opendde_input.json").write_text(json.dumps(od_entries, indent=2))
    print(f"Prepared {len(manifest)} Boltz-2 YAMLs and {len(od_entries)} OpenDDE v2 entries in {OUT}", flush=True)


if __name__ == "__main__":
    main()
