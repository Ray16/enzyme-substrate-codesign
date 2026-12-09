# Experimental Shortlist: Nylon Oligomer $\omega$-Amine $\to$ $\omega$-Hydroxyl Cascade

**Campaign Summary (Phase 1 + Stages 1–3 + Systematic Discovery Batches 1–8 & Step 2 Track B Batches 1–4):**
- **Step 1 (`-NH₂ → -CHO`) — Literature-Driven `enzyme_discovery_agent` (3M tokens, 457 candidates across 9 mechanism families) + Phase 1/Stage 2:** Modeled **22+ distinct enzymes/variants across 7 mechanism families** in exact covalent `LLP` internal-aldimine homodimers, `2×NAD` homodimers, `FAD`, and `NAP`.
- **Step 2 (`-CHO → -OH`) — Two Cleanly Separated Discovery Tracks:**
  - **Phase 1 / Stage 2 (In-house & Benchmark Engineered MDRs):** `HtADH` (`1RJW`), `ADHA` (`3WNQ`), `TbADH`, `LkADH`.
  - **Track A (Database/Structure-Driven <40%-ID Screen):** `Ahr_WT` (`7BU2`), `SsADH_WT` (`1JVB`), `YqhD_WT` (`1OJ7`), `YahK_WT` (`1UUF`), `DkgA_WT` (`1MZR`).
  - **Track B (Literature-Driven `enzyme_discovery_agent`, 3M tokens, 46 ranked leads across 7 families):** Modeled 11 distinct scaffolds (25 holo-oligomer complexes) including `LbADH_WT` (`1ZK4`), `ArChnD_WT` (`Q84H90`), `ChnD_WT` (`C0STX5`), `TmFeADH_WT` (`Q9X022`), `ToSDR_WT` (`K7QXK4`), `LaSDR_WT` (`A0A0F4LR65`), `YghA_WT` (`P0AG84`), `ThADH_WT` (`O54309`), `TmBDH_WT` (`Q9WZS7`), `RrSDR_WT` (`A0ABY1ME57`), and `TpAKR_WT` (`D2C517`).
- **Rigorous Physical Validation:** Parameter-free continuous `p_NAC` (retrospectively validated on Valentino et al. *Green Chem.* 2025, Spearman $\rho = +0.84, p = 0.0043$), native **holo-homodimer verification** (PDB Assembly 1 + UniProt `SUBUNIT`), 3D local-contact rationalization, RDKit pH 8.0 solubility, and 8,090-homolog MSA PSSM conservation.

---

## 1. Final Diverse, Holo-Oligomer-Verified Champion Panel

### Step 1 (`-NH₂ → -CHO`) Champions
| Priority / Role | Candidate | Discovery Track | Native Assembly / Modeled | Cofactor | Target Substrate | Holo-Dimer `p_NAC` | Structural Rationale & Literature / Risk |
|---|---|---|---|---|---|---:|---|
| **#1 Engineered ω-TA** | **`PjTA W58A`** (`6TB1`) | Phase 1 + Stage 2 | Homo 2-mer / `2×LLP287` | PLP (+ pyr) | **`PA66_CG`** | **0.798** (4/5, `3.29 Å`) | Deletes Trp58.NE1 H-bond trap (`2.32 Å` to `-COO⁻`) so `PA66_CG` flips 180° head-first; `LLR −2.81` |
| **#1 Wild-Type ω-TA** | **`OaTA_WT`** (`A6WVC6`, `5GHF`) | **Step 1 Discovery Agent (#4)** | Homo 2-mer / `2×LLP287` | PLP (+ pyr) | **`PA66_CG`** | **0.907** (5/5 head-first, 2/5 clash-free at `2.69–2.89 Å`) | **Zero mutations!** *Ochrobactrum/Brucella anthropi* Class-III ω-TA |
| **#1 Redox-Self-Sufficient AmDH** | **`LE-AmDH-v11 + M329A/Y238A`** (`Q9AJC6` `V130A/F173A/M329A/Y238A`) | **Step 1 Discovery Agent + 3D Codesign** | Homo 2-mer (`6G1M`) / `2×NAD` | **NAD⁺** *(zero pyruvate!)* | **`PA66_CG_zwit`** | **0.601** (4/5, `101.4°`, max `0.866`) | Thermophilic *G. stearothermophilus*; `V130A/F173A` wet-lab proven (Tseliou et al., *Nat. Commun.* 2019, 3-for-3 match); `M329A` (`−1.26`) & `Y238A` (`−1.70`) unlock native `Arg242···COO⁻` salt bridge |
| **Non-Ala Polar AmDH Backup** | **`LE-AmDH-v11 + M329S/Y238S`** | 3D Codesign + MSA | Homo 2-mer / `2×NAD` | **NAD⁺** | **`PA66_CG_zwit`** | **0.416** (3/5, `3.92 Å`, max `0.753`) | Avoids 4× Ala; `M329S` has `LLR = −0.05` (virtually zero conservation penalty) |
| **Tetramer ω-TA** | **`PjTA_WT`** (`6TB1`) | Phase 1 + Stage 2 | Homo 2-mer / `2×LLP287` | PLP (+ pyr) | **`PA66_CGCG`** | **0.517** (3/5) | Retains canonical `Arg417` carboxylate anchor |

### Step 2 (`-CHO → -OH`) Champions (Tracks Cleanly Separated)
| Priority / Role | Candidate | Discovery Track | Fold & Cofactor | Target Substrate(s) | Holo-Dimer `p_NAC` | Structural Rationale & Practical Edge |
|---|---|---|---|---|---:|---|
| **#1 Overall WT (Metal-Free SDR)** | **`LbADH_WT`** (`Q84EX5`, `1ZK4`) | **Step 2 Track B** (`enzyme_discovery_agent`) | **Metal-free SDR** (NADPH) | **`PA66_CG_ald`** & **`PA6_HHHH_ald`** | **0.975** (5/5, `108.5°`) & **0.798** (5/5) | **Zero mutations, metal-free, industrial g/L *E. coli* workhorse!** Canonical `Ser143/Tyr156` triad + native `Asn96` amide/COO⁻ H-bond (`2.86 Å`) |
| **#1 WT NADH (`PA6_HHHH`)** | **`ArChnD_WT`** (`Q84H90`) | **Step 2 Track B** (`enzyme_discovery_agent`) | Zn-MDR (**NADH**) | **`PA6_HHHH_ald`** | **0.816** (5/5, `3.17 Å`, `92.6°`) | **Zero mutations!** Native *Arthrobacter* 6-hydroxyhexanoate DH (native `PA6_H_ald` enzyme) |
| **#1 Engineered NADH (`PA66_CG` & `CGCG`)** | **`HtADH W49R/I285R`** / **`W49R/V51Q`** (`1RJW`) | Phase 1 + Stage 2 | Thermophilic Zn-MDR (**NADH**) | **`PA66_CG_ald`** & **`PA66_CGCG_ald`** | **0.751** / **0.722** (`CGCG`: **0.724**) | Built on Josh's in-house plasmid; bidentate `Arg49`/`Arg285` polar clamp; **pairs redox-neutrally with `LE-AmDH-v11 + M329A/Y238A`** (same host *G. stearothermophilus*, $p_{\text{cascade}} = 0.451$) |
| **#1 WT Pan-Tetramer NADH** | **`SsADH_WT`** (`P39462`, `1JVB`) | **Step 2 Track A** (DB <40% ID) | Hyperthermophilic Archaeal Zn-ADH (**NADH**, Tm > 85 °C) | **`PA66_CGCG_ald`** & **`PA6_HHHH_ald`** | **0.768** (5/5) & **0.676** (5/5) | **Zero mutations!** Wide hydrophobic cleft (`Ser40`/`His68` + Zn²⁺); pan-tetramer NADH champion |
| **#1 WT Diad Specialist** | **`Ahr_WT`** (`P27250`, `7BU2`) | **Step 2 Track A** (DB <40% ID) | *E. coli* Zn-MDR (NADPH) | **`PA66_CG_ald`** | **0.735** (4/5, max `0.987`) | **Zero mutations!** `Ser43`/`His63` + native `Trp91.NE1` amide H-bond (`3.25 Å`) |
| **#1 Engineered `PA6_HHHH` (Low Risk)** | **`ADHA Y54S/A273R`** (`3WNQ`) | Phase 1 + Stage 2 | Bacterial Zn-MDR (**NADH**) | **`PA6_HHHH_ald`** | **0.836** | Lowest conservation risk (`−2.41 / −0.68`); fails on `PA66_CGCG` in dimer |
| **WT Pan-Tetramer NADH Backup** | **`ChnD_WT`** (`C0STX5`) | **Step 2 Track B** (`enzyme_discovery_agent`) | Zn-MDR (**NADH**) | **`PA6_HHHH_ald`** & **`PA66_CGCG_ald`** | **0.672** (5/5) & **0.601** (5/5) | **Zero mutations!** *Rhodococcus* 6-hydroxyhexanoate DH |
| **WT Thermophilic NADH Group III** | **`TmFeADH_WT`** (`Q9X022`) | **Step 2 Track B** (`enzyme_discovery_agent`) | Group III Fe/Zn-ADH (**NADH**) | **`PA6_HHHH_ald`** & **`PA66_CG_ald`** | **0.719** (4/5) & **0.476** (5/5) | **Zero mutations!** Hyperthermophilic *T. maritima* (O₂-sensitive Fe²⁺ caveat) |

---

## 2. Recommended Cascade Pairings (Stacked Holo-Homodimer $p_{\text{cascade}}$)

| Cascade Strategy | Target Route | Step 1 (`-NH₂ → -CHO`) | Step 2 (`-CHO → -OH`) | Stacked $p_{\text{cascade}}$ | Thermodynamic / Practical Edge |
|---|---|---|---|---:|---|
| **#1 Highest-Geometry (ω-TA + Metal-Free SDR)** | **Route 1: `PA66_CG` Diad** | **`OaTA_WT`** (`0.907`) or **`PjTA W58A`** (`0.798`) | **`LbADH_WT`** (`0.975`, zero mutations, metal-free!) | **`0.884` / `0.778`** | Best solubility (MW 244, cLogP −0.78); zero-mutation WT option (`OaTA_WT × LbADH_WT`)! |
| **#1 In-House Plasmid (ω-TA + NADH-ADH)** | **Route 1: `PA66_CG` Diad** | **`PjTA W58A`** (`0.798`) | **`HtADH W49R/I285R`** (`0.751`) or **`Ahr_WT`** (`0.735`) | **`0.599` / `0.587`** | Direct extension of Josh's in-house `HtADH` plasmid |
| **#1 True Redox-Self-Sufficient (Zero Pyruvate!)** | **Route 1: `PA66_CG` Diad** | **`LE-AmDH-v11 + M329A/Y238A`** (`0.601`, NAD⁺) | **`HtADH W49R/I285R`** (`0.751`, NADH) | **`0.451`** | **Closed NAD⁺/NADH loop, zero pyruvate co-substrate**, both thermophilic *G. stearothermophilus*! |
| **#1 Direct Tetrad (`PA66_CGCG`)** | **Route 2B: `PA66_CGCG`** | **`PjTA_WT`** (`0.517`) | **`SsADH_WT`** (`0.768`, WT!) or **`HtADH W49R/V51Q`** (`0.724`) | **`0.397` / `0.374`** | Zero-mutation hyperthermophilic NADH `SsADH_WT` |
| **#1 Direct PA6 Tetramer (`PA6_HHHH`)** | **Route 2A: `PA6_HHHH`** | **`PjTA M419Q`** (`0.229`, LLP287) | **`ADHA Y54S/A273R`** (`0.836`), **`ArChnD_WT`** (`0.816`), or **`LbADH_WT`** (`0.798`) | **`0.191` / `0.187` / `0.183`** | Multiple zero-mutation Step 2 winners; Step 1 is the bottleneck on `PA6_HHHH` |

---

## 3. Publication-Grade 3D Local-Contact Figures (All Visually Verified)
- **Step 1 ω-TA (`PjTA WT` vs `W58A`, `LLP287` dimer):** [pjta_wt_vs_w58a_contacts.png](figures/pjta_wt_vs_w58a_contacts.png)
- **Step 1 AmDH Discovery (`LysEDH WT` vs `LE-AmDH-v11`):** [lysedh_wt_vs_le_amdh_v11_contacts.png](figures/lysedh_wt_vs_le_amdh_v11_contacts.png)
- **Step 1 AmDH 3D Bottleneck Relief (`LE-AmDH-v11` vs `+M329A`):** [le_amdh_v11_vs_m329a_contacts.png](figures/le_amdh_v11_vs_m329a_contacts.png)
- **Step 2 Engineered NADH-ADH (`HtADH WT` vs `W49R/I285R` dimer):** [htadh_wt_vs_w49r_i285r_contacts.png](figures/htadh_wt_vs_w49r_i285r_contacts.png)
- **Step 2 Track A WT Holo-Dimers (`Ahr_WT` & `SsADH_WT`):** [step2_wt_holo_dimers_ahr_ssadh.png](figures/step2_wt_holo_dimers_ahr_ssadh.png)
- **Step 2 Track B WT Metal-Free SDR (`LbADH_WT` on `PA66_CG` & `PA6_HHHH`):** [step2_trackB_lbadh_wt_contacts.png](figures/step2_trackB_lbadh_wt_contacts.png)
- **Self-Contained Interactive Report:** [nylon_codesign_report.html](nylon_codesign_report.html)
