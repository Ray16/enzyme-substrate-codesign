# Experimental Shortlist: Nylon Oligomer $\omega$-Amine $\to$ $\omega$-Hydroxyl Cascade

**Campaign Summary:** Screened **12 diverse wild-type scaffolds** (4 AmDHs, 4 homodimeric $\omega$-TAs, 4 ADHs) across 5 PA6/PA66 oligomers (`PA6_H`, `PA6_HH`, `PA66_CG`, `PA6_HHHH`, `PA66_CGCG`) in Round 0 (60 complexes), followed by Round 1 single-site tunnel/anchor engineering (54 complexes) and **Round 2 full-precision validation (`sampling_steps = 200`, `diffusion_samples = 5`, 165 models)** with deprotonated carboxylates (`-COO⁻`), exact cofactor redox states (`NAI`/`NDP`/`NAD`/`NAP`/`PLP`), 2×Zn²⁺ for 2-Zn ADHs, and holo 2×`PLP` obligate homodimers for $\omega$-TAs.

All rankings below use **hard physical gates** (structural validity, metal-excluded clash fraction `≤ 0.05`, catalytic distance/angle, Zn²⁺/PLP/proton-relay coordination, head-first orientation, and ensemble `trans`-amide planarity) and **native physical units** — no arbitrary composite scores.

---

## Recommended Cascade Pairings by Synthetic Route

| Target Route | Step 1 ($\omega$-Amine $\to$ $\omega$-Aldehyde) | Step 2 ($\omega$-Aldehyde $\to$ $\omega$-Hydroxyl) | Thermodynamic Driver |
|---|---|---|---|
| **Route 1: PA66 `CG` Diad** *(convert half of CG, then ligate to CGCG)* | **`PjTA_WT_W58A`** (`6TB1`, `3.20 Å`, `K287 3.50 Å`, `ipTM 0.961`, `0/5 cis`) | **`HtADH_WT_W49R_I285R`** (`1RJW`, `3.34 Å`, `86.7°`, `Zn 2.30 Å`, `ipTM 0.979`, `0/5 cis`) or **`HtADH_WT_W49R_V51Q`** (`3.58 Å`, `81.9°`, `ipTM 0.974`, `0/5 cis`) | Pyruvate $\to$ L-Ala + NADH regen (FDH/GDH) |
| **Route 2A: PA6 `HHHH` Tetramer** *(direct conversion of hydrolyzed PA6)* | **`PjTA_WT_M419Q`** (`6TB1`, `3.48 Å`, `K287 3.51 Å`, `ipTM 0.934`, `0/5 cis`) or **`PjTA_WT`** (`3.78 Å`, `ipTM 0.933`, `0/5 cis`) | **`ADHA_WT_Y54S_A273R`** (`2XAA`, `3.25 Å`, `84.6°`, `Zn 2.28 Å`, `ipTM 0.945`, `0/5 cis`) or **`HtADH_WT_W49R_V51Q`** (`3.44 Å`, `87.2°`, `ipTM 0.941`) | Pyruvate $\to$ L-Ala + NADH regen (FDH/GDH) |
| **Route 2B: PA66 `CGCG` Tetrad** *(direct conversion)* | **`PjTA_WT`** (`6TB1`, `3.76 Å`, `K287 3.49 Å`, `ipTM 0.945`, `0/5 cis`) | **`HtADH_WT_W49R_V51Q`** (`1RJW`, **homodimer-verified**: `3.42 Å`, `88.2°`, `Zn 2.39 Å`, `0/3 cis`) or **`HtADH_WT_W49R_I285R`** (**homodimer-verified**: `3.49 Å`, `83.0°`, `0/3 cis`) | Pyruvate $\to$ L-Ala + NADH regen (FDH/GDH) |

---

## Round 2 Validated Gene-Order Shortlist (Top 7 Constructs)

### Step 1 ($\omega$-Transaminase — *Pseudomonas jessenii* `Pj-ω-TA`, PDB `6TB1`)
1. **`PjTA_WT`** (WT): Directly accepts both full tetramers — **`PA66_CGCG_amine`** (`3.76 Å`, `0.945`) and **`PA6_HHHH_amine`** (`3.78 Å`, `0.933`, `4/8` polar anchors, `0/5 cis`). Retain canonical carboxylate-binding `Arg417` intact (mutating `R417A` abolished tetramer binding).
2. **`PjTA_WT_W58A`**: Single gatekeeper truncation unlocks **`PA66_CG_amine`** (`3.20 Å`, `ipTM 0.961`, `0/5 cis` vs. WT `15.89 Å`).
3. **`PjTA_WT_M419Q`**: Tightens **`PA6_HHHH_amine`** catalytic approach (`3.48 Å` vs. WT `3.78 Å`, `ipTM 0.934`, `0/5 cis`).

*(Backup Redox-Neutral AmDH for future engineering: **`MsmeAmDH_WT`** [`6IAQ`] was clearly the best AmDH scaffold across oligomers — `3.67 Å` on `PA6_H`, `4.46 Å` on `PA6_HH`, `4.56 Å / 104.0°` on `PA6_HHHH` — and `W141A` pulled `PA66_CG` to `4.98 Å`; requires further pocket mutagenesis or distal ester capping to match `PjTA`.)*

### Step 2 (Alcohol Dehydrogenase — *G. stearothermophilus* `Ht-ADH` `1RJW` & *R. ruber* `ADH-A` `2XAA`, Holo Homodimer-Verified)
4. **`HtADH_WT_W49R_V51Q`** *(sole pan-oligomer champion across homodimer check)*: Passes **3/3 target oligomers** in both monomer (`200 steps × 5 samples`) AND **holo homodimer (`A+B`, 2×`NAI`, 4×`ZN`)**: `PA6_HHHH` (`3.39 Å / 90.4°`, `0/3 cis`), `PA66_CG` (`3.39 Å / 88.2°`, `0/3 cis`), and `PA66_CGCG` (`3.42 Å / 88.2°`, `Zn 2.39 Å`, `Anchors 3/8`, `0/3 cis`).
5. **`HtADH_WT_W49R_I285R`** *(PA66 `CG` & `CGCG` specialist)*: Homodimer-verified on both `PA66_CG_ald` (`3.41 Å / 90.6°`, `Zn 2.31 Å`, `ipTM 0.956`, `0/3 cis`) and `PA66_CGCG_ald` (`3.49 Å / 83.0°`, `0/3 cis`).
6. **`ADHA_WT_Y54S_I271Q`** *(PA6 `HHHH` specialist)*: Homodimer-verified on `PA6_HHHH_ald` (`3.24 Å / 93.8°`, `Zn 2.12 Å`, `S40 2.80 Å`, `Anchors 4/8`, `0/3 cis`) and `PA66_CG_ald` (`3.29 Å / 83.6°`), **but excluded `PA66_CGCG_ald` (`13.05 Å`) in the homodimer**.
7. **`ADHA_WT_Y54S_A273R`** *(PA6 `HHHH` & PA66 `CG`)*: Homodimer-verified on `PA6_HHHH_ald` (`3.25 Å / 92.6°`, `Zn 2.20 Å`, `0/3 cis`) and `PA66_CG_ald` (`3.35 Å / 81.6°`, `ipTM 0.962`, `0/3 cis`), **but excluded `PA66_CGCG_ald` (`12.84 Å`) in the homodimer**.

---

## Key Figures
- Step 1 WT 8-Enzyme Panel: [step1_r0_panel.png](figures/step1_r0_panel.png)
- Step 1 Round 2 Holo 2×`PLP` `PjTA` Validation: [step1_r2_pjta_validation.png](figures/step1_r2_pjta_validation.png)
- Step 2 WT 4-ADH Panel: [step2_r0_adh_panel.png](figures/step2_r0_adh_panel.png)
- Step 2 Round 2 Progression (WT $\to$ R1 $\to$ R2 Double Mutants): [step2_r2_progression.png](figures/step2_r2_progression.png)
- 3D Active-Site PyMOL Renders: [mech_ta_PjTA_W58A_CG.png](figures/mech_ta_PjTA_W58A_CG.png), [mech_ta_PjTA_HHHH.png](figures/mech_ta_PjTA_HHHH.png), [mech_adh_HtADH_W49R_V51Q_CGCG.png](figures/mech_adh_HtADH_W49R_V51Q_CGCG.png), [mech_adh_ADHA_CG.png](figures/mech_adh_ADHA_CG.png), [mech_amdh_MsmeAmDH_CG.png](figures/mech_amdh_MsmeAmDH_CG.png)
