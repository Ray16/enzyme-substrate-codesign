#!/usr/bin/env python3
"""Retrospective Boltz-2 co-folding benchmark on Valentino et al. (Green Chem. 2025, 27, 6283-6292).

Tests whether high-precision Boltz-2 co-folding (200 steps x 5 diffusion samples)
captures the experimentally measured activity progression of Ch1-AmDH (Bommarius 2014)
variants from Fig. 2B and Fig. 3A on 6-hydroxyhexanal (+ WT & AmDH+ on hexanal control).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from attack_geometry.boltz import BoltzConfig
from codesign.loop import make_sharded_boltz_predictor, run_codesign_round
from codesign.models import EnzymeSpec, SubstrateSpec

# Exact Ch1-AmDH (cFL1-AmDH, Bommarius et al., Chem. Commun. 2014, 50, 14953)
# Verified 9/9 against Valentino et al. (2025) mutation positions:
# T124, M130, C142, V146, N155, P158, Y162, G177, N303 (+ K78S, N271L already in parent).
CH1_AMDH_WT = (
    "MSLVEKTSIIKDFTLFEKMSEHEQVVFCNDPATGLRAIIAIHDTTLGPALGGCRMQPYNSV"
    "EEALEDALRLSKGMTYSCAASDVDFGGGKAVIIGDPQKDKSPELFRAFGQFVDSLGGRFY"
    "TGTDMGTNMEDFIHAMKETNCIVGVPEAYGSSGNPSPATAYGVYRGMKAAAKEAFGSDSL"
    "EGKVVAVQGVGNVAYHLCRHLHEEGAKLIVTDINKEAVARAVEEFGAKAVDPNDIYGVEC"
    "DIFAPCALGGIINDQTIPQLKAKVIAGSALNQLKEPRHGDMIHEMGIVYAPDYVINAGGCI"
    "NVADELYGYNRERAMKKIEQIYDNIEKVFAIAKRDNIPTYVAADRMAEERIETMRKARSQ"
    "FLQNGHHILSRRRAR"
)


def mutate(seq: str, muts: list[str]) -> str:
    arr = list(seq)
    for m in muts:
        wt, pos, aa = m[0], int(m[1:-1]), m[-1]
        if arr[pos - 1] != wt:
            raise ValueError(f"Expected {wt} at {pos}, got {arr[pos - 1]}")
        arr[pos - 1] = aa
    return "".join(arr)


# Panel from Valentino et al. (2025) Fig. 2B & Fig. 3A
VARIANTS = [
    ("Ch1_AmDH_WT", [], "1.0x (Parent)"),
    ("Ch1_AmDH_T124C", ["T124C"], "~2x (Fig 2B, SSM)"),
    ("Ch1_AmDH_N303D", ["N303D"], "~2x (Fig 2B, SSM)"),
    ("Ch1_AmDH_N155S", ["N155S"], ">2x (Fig 2B, random)"),
    ("Ch1_AmDH_P158L", ["P158L"], ">2x (Fig 2B, random)"),
    ("Ch1_AmDH_G177A", ["G177A"], ">2x (Fig 2B, random)"),
    ("Ch1_AmDH_M130V_C142Y_Y162H", ["M130V", "C142Y", "Y162H"], ">2x (Fig 2B, random)"),
    ("Ch1_AmDH_T124C_C142Y_N155S", ["T124C", "C142Y", "N155S"], "6.0-7.8x (Fig 3A)"),
    ("Ch1_AmDH_plus", ["T124C", "M130V", "C142Y", "V146L", "N155S"], "~12x / 22x kcat (Fig 3A, AmDH+)"),
]


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    out_dir = base_dir / "results"
    msa_dir = base_dir / "msa_cache"
    out_dir.mkdir(parents=True, exist_ok=True)
    msa_dir.mkdir(parents=True, exist_ok=True)

    # Reduced NADH (CCD: NAI) for reductive amination of aldehyde -> amine
    enzymes = [
        EnzymeSpec.from_dict(
            {
                "id": name,
                "sequence": mutate(CH1_AMDH_WT, muts),
                "mechanism": "hydride_transfer",
                "protein_chain": "A",
                "cofactors": [{"id": "C", "ccd": "NAI"}],
                "geometry": {
                    "donor": {"chain": "C", "atom": "C4N"},
                    "electrophile": {"chain": "S", "atom": "AUTO"},
                    "leaving": {"chain": "S", "atom": "AUTO"},
                },
                "thresholds": {"distance_max_A": 4.0, "angle_min_deg": 75.0, "angle_max_deg": 135.0},
                "target_angle_deg": 107.0,
                "protected_residues": [78, 114, 141, 271],
                "parent_id": "Ch1_AmDH_WT" if muts else None,
                "mutations": muts,
                "metadata": {"paper_fold_improvement": label},
            }
        )
        for name, muts, label in VARIANTS
    ]

    sub_6hh = SubstrateSpec.from_dict(
        {
            "id": "6_hydroxyhexanal_iminium",
            "smiles": "[NH2+]=CCCCCCO",
            "chain": "S",
            "reactive_group": "imine",
            "distal_groups": ["hydroxyl"],
            "metadata": {"role": "True catalytic +1 iminium intermediate for Fig 2B / 3A"},
        }
    )
    sub_hex = SubstrateSpec.from_dict(
        {
            "id": "hexanal",
            "smiles": "O=CCCCCC",
            "chain": "S",
            "reactive_group": "aldehyde",
            "distal_groups": [],
            "metadata": {"role": "Fig 1D high-activity control"},
        }
    )

    gpus = [1, 2, 3, 4]
    boltz_cfg = BoltzConfig(
        executable="boltz",
        sampling_steps=200,
        diffusion_samples=5,
        recycling_steps=3,
        max_parallel_samples=1,
        output_format="pdb",
        accelerator="gpu",
        devices=1,
        fp32=True,
        seed=42,
    )
    predictor = make_sharded_boltz_predictor(
        gpu_ids=gpus,
        label_prefix="val2025",
    )

    print("Running Fig 2B / 3A panel (9 variants x +1 iminium intermediate, 200 steps x 5 samples) on GPUs", gpus, flush=True)
    round_state = run_codesign_round(
        round_idx=0,
        enzymes=enzymes,
        substrates=[sub_6hh],
        round_dir=out_dir / "fig2_fig3_6hh_iminium",
        boltz_config=boltz_cfg,
        msa_dir=msa_dir,
        msa_cache_dir=msa_dir,
        run_msa=True,
        run_boltz=True,
        eval_workers=8,
        predict_fn=predictor,
    )

    print("Running Fig 1D hexanal control (WT & AmDH+ x hexanal, 200 steps x 5 samples)...", flush=True)
    ctrl_state = run_codesign_round(
        round_idx=0,
        enzymes=[enzymes[0], enzymes[-1]],
        substrates=[sub_hex],
        round_dir=out_dir / "fig1d_hexanal_ctrl",
        boltz_config=boltz_cfg,
        msa_dir=msa_dir,
        msa_cache_dir=msa_dir,
        run_msa=True,
        run_boltz=True,
        eval_workers=4,
        predict_fn=predictor,
    )

    summary = []
    for rep in round_state.reports + ctrl_state.reports:
        enz = next(e for e in enzymes if e.id == rep.enzyme_id)
        iptm = rep.confidence_metrics.get("ligand_iptm", rep.confidence_metrics.get("iptm"))
        summary.append(
            {
                "enzyme": rep.enzyme_id,
                "substrate": rep.substrate_id,
                "paper_activity": enz.metadata["paper_fold_improvement"],
                "compatible": rep.compatible,
                "dist_mean_A": round(rep.mean_distance_A, 3) if rep.mean_distance_A is not None else None,
                "dist_median_A": round(rep.median_distance_A, 3) if rep.median_distance_A is not None else None,
                "angle_mean_deg": round(rep.mean_angle_deg, 1) if rep.mean_angle_deg is not None else None,
                "clash_fraction": round(rep.mean_clash_fraction, 4) if rep.mean_clash_fraction is not None else None,
                "ligand_iptm": round(iptm, 3) if iptm is not None else None,
                "failure_modes": rep.failure_modes,
            }
        )

    out_json = out_dir / "valentino2025_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print("\n=== VALENTINO ET AL. (2025) BENCHMARK SUMMARY ===", flush=True)
    for row in summary:
        print(
            f"{row['enzyme']:28s} | {row['substrate']:16s} | {row['paper_activity']:28s} | "
            f"Dist={row['dist_mean_A']} (med {row['dist_median_A']}) A | "
            f"Ang={row['angle_mean_deg']} deg | ipTM={row['ligand_iptm']} | "
            f"Pass={row['compatible']}",
            flush=True,
        )


if __name__ == "__main__":
    main()
