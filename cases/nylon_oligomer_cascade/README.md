# Case Study: Nylon Oligomer $\omega$-Amine $\to$ $\omega$-Hydroxyl Cascade

This case study tests the end-to-end **iterative enzyme–substrate co-design pipeline** (`codesign`) on the enzymatic conversion of primary amines on **PA6** (`H`, `HH`, `HHHH`) and **PA66** (`CG`, `CGCG`) nylon oligomers into $\omega$-hydroxy acid precursors for sequence-controlled **poly(esteramide)** polymerization.

## Reaction Cascade

$$\text{H}_2\text{N}-(\text{nylon oligomer})-\text{COOH} \xrightarrow{\text{Step 1: AmDH or }\omega\text{-TA}} \text{O}=\text{CH}-(\text{nylon oligomer})-\text{COOH} \xrightarrow{\text{Step 2: ADH}} \text{HO}-\text{CH}_2-(\text{nylon oligomer})-\text{COOH}$$

- **Step 1 (Deamination / Transamination)**:
  - **CfusAmDH** (`PDB: 6IAU`, *Cystobacter fuscus*, NADP⁺-dependent, `hydride_transfer`) — hydrogen-borrowing redox-neutral partner for ADH (cf. Valentino et al., *Green Chem.* 2025, 27, 6283).
  - **Cv-$\omega$-TA** (`PDB: 4A6T`, *Chromobacterium violaceum*, PLP-dependent, `covalent_catalysis`) — transaminase alternative.
- **Step 2 (Aldehyde Reduction)**:
  - **Ht-ADH** (`PDB: 1RJW`, *Geobacillus stearothermophilus*, NAD⁺ + Zn²⁺-dependent, `hydride_transfer`).

## Substrate Panel

| Substrate ID | Nylon Class | Oligomer | Role | SMILES |
|---|---|---|---|---|
| `PA6_H_amine` / `_ald` | PA6 | H (monomer) | Positive control | `NCCCCCC(=O)O` / `O=CCCCCC(=O)O` |
| `PA6_HH_amine` / `_ald` | PA6 | HH (dimer) | Short oligomer | `NCCCCCC(=O)NCCCCCC(=O)O` / `O=CCCCCC(=O)NCCCCCC(=O)O` |
| `PA66_CG_amine` / `_ald` | PA66 | CG (diad) | Target PA66 diad | `NCCCCCCNC(=O)CCCCC(=O)O` / `O=CCCCCCNC(=O)CCCCC(=O)O` |
| `PA6_HHHH_amine` / `_ald` | PA6 | HHHH (tetramer) | Target PA6 tetramer | `NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)O` / `O=CCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)O` |

## Running the Co-Design Campaign

```bash
# Dry-run input preparation (CPU only)
python cases/nylon_oligomer_cascade/run_nylon_codesign.py --step both --round-only 0

# Live GPU co-folding + Round 0 -> Round 1 iterative co-design
python cases/nylon_oligomer_cascade/run_nylon_codesign.py --step step1 --run-msa --run-boltz
python cases/nylon_oligomer_cascade/run_nylon_codesign.py --step step2 --run-msa --run-boltz
```

Each round writes:
- `round_<k>/compatibility_summary.csv` & `compatibility_report.md`
- `round_<k>/state.json` (full per-pair compatibility, spatial functional-group roles, steric bottlenecks)
- `round_<k>/next_round_enzyme_proposals.json` (automatically proposed tunnel-widening & distal polar-anchoring mutations)
- `round_<k>/substrate_feedback.json` (structured feedback contract for external small-molecule generators)

## Live Boltz-2 Co-Design Benchmark Results (Round 0 $\to$ Round 1)

### Step 1: $\omega$-Amine $\to$ $\omega$-Aldehyde (`CfusAmDH` & `Cv-ω-TA`)

| Round | Pair | Overall | Geom | Anchor | Conf | Dist (Å) | Key Auto-Proposed Mutations |
|---|---|---:|---:|---:|---:|---:|---|
| R0 (WT) | `CvTA_WT__PA6_H_amine` | 0.906 | 0.971 | 0.625 | 0.953 | 4.42 | `W60A/G`, `L59D/E` |
| R0 (WT) | `CvTA_WT__PA6_HH_amine` | 0.838 | 0.997 | 0.250 | 0.925 | 4.13 | `W60A/G`, `Y168A/G` |
| R0 (WT) | `CvTA_WT__PA66_CG_amine` | 0.822 | 0.997 | 0.167 | 0.934 | 4.14 | `W60A/G`, `Y168A/G` |
| R0 (WT) | `CvTA_WT__PA6_HHHH_amine` | 0.666 | 0.450 | 0.525 | 0.875 | 13.52 | `W60A/G`, `E122A/G` |
| R0 (WT) | `CfusAmDH_WT__PA6_H_amine` | 0.828 | 0.579 | 1.000 | 0.975 | 5.24 | `T309A/G` |
| R0 (WT) | `CfusAmDH_WT__PA66_CG_amine` | 0.643 | 0.386 | 0.500 | 0.922 | 22.26 | `T119R/K`, `Q122R/K` |
| R0 (WT) | `CfusAmDH_WT__PA6_HHHH_amine` | 0.612 | 0.439 | 0.225 | 0.947 | 21.99 | `I89A/G`, `S203Q/N` |
| **R1** | `CvTA_WT_W60A__PA6_HHHH_amine` | 0.668 | 0.450 | 0.525 | 0.890 | **10.62** (-2.90 Å) | `F22A/G`, `Y153A/G` |
| **R1** | `CvTA_WT_W60G__PA6_HHHH_amine` | 0.617 | 0.450 | 0.250 | 0.914 | **10.19** (-3.33 Å) | `Y168A/G`, `L59Q/N` |

### Step 2: $\omega$-Aldehyde $\to$ $\omega$-Hydroxyl (`Ht-ADH`)

| Round | Pair | Overall | Geom | Anchor | Conf | Dist (Å) | Angle (°) | Key Auto-Proposed Mutations |
|---|---|---:|---:|---:|---:|---:|---:|---|
| R0 (WT) | `HtADH_WT__PA6_H_ald` | 0.839 | 0.792 | 0.625 | 0.980 | 3.46 | 86.8 | `I285R/K`, `W49R/K` |
| R0 (WT) | `HtADH_WT__PA6_HH_ald` | 0.814 | 0.795 | 0.500 | 0.975 | 3.40 | 87.8 | `I285Q/N`, `N111Q/S` |
| R0 (WT) | `HtADH_WT__PA66_CG_ald` | 0.806 | 0.776 | 0.500 | 0.972 | 3.54 | 80.5 | `V51R/K`, `W49Q/N` |
| R0 (WT) | `HtADH_WT__PA6_HHHH_ald` | 0.789 | 0.804 | 0.375 | 0.948 | 3.35 | 91.4 | `I285Q/N`, `L262Q/N` |
| **R1** | **`HtADH_WT_I285R__PA66_CG_ald`** | **0.851** (+0.045) | **0.783** | **0.708** (+0.208) | **0.975** | **3.45** | **83.2** | `W49Q/N` |
| **R1** | `HtADH_WT_I285R__PA6_HHHH_ald` | 0.768 | 0.814 | 0.250 | 0.947 | **3.30** | **95.8** | `R285Q/N` |
| **R1** | `HtADH_WT_W49R__PA6_HHHH_ald` | 0.769 | 0.818 | 0.250 | 0.947 | 3.42 | **97.1** | `L262Q/N` |

**Takeaways for experimental prioritization:**
1. **Route choice (`CG` diad vs. `HHHH` tetramer):** `Cv-ω-TA` + `Ht-ADH` is immediately compatible with the **PA66 `CG` diad** (`CvTA_WT` 4.14 Å + `HtADH_I285R` 3.45 Å, `Overall = 0.851`), making the collaborator's *"convert half of CG into an $\omega$-hydroxy acid, then ligate with unmodified CG"* route the most immediately viable experimental path.
2. **Direct `HHHH` tetramer conversion:** `Ht-ADH` already accommodates the `HHHH` aldehyde (`3.30–3.42 Å`), whereas Step 1 requires multi-site tunnel opening in `Cv-ω-TA` (`W60A/G` + `Y168A`/`F22A`/`Y153A`) or engineered AmDH variants.

