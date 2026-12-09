# Experimental Shortlist: Nylon Oligomer $\omega$-Amine $\to$ $\omega$-Hydroxyl Cascade

**Campaign Summary:** Screened **14 diverse wild-type/benchmark scaffolds** (4 AmDHs + Josh's `Ch1-AmDH WT` & `AmDH+`, 4 homodimeric $\omega$-TAs, 4 ADHs) across PA6/PA66 oligomers (`PA6_H`, `PA6_HH`, `PA66_CG`, `PA6_HHHH`, `PA66_CGCG`) in Round 0 (60 complexes), Round 1 single-site tunnel/anchor engineering (54 complexes), Round 2 full-precision validation (`200 steps × 5 samples`), and **Stages 1–3 retrospective-validated refinement**:
- **Continuous NAC (`p_NAC`) & stacked 2-step holo-homodimer ranking** ($p_{\text{cascade}} = p_{\text{Step 1}} \times p_{\text{Step 2}}$), using the exact `p_NAC` metric retrospectively validated on Valentino et al. (*Green Chem.* 2025, Spearman $\rho = +0.84, p = 0.0043$).
- **Chemically exact `LLP287` covalent internal-aldimine homodimer verification** for Step 1 `PjTA` (`Lys287 → CCD: LLP` on both subunits `A` and `B`, eliminating the spurious `O4A` of free `PLP`).
- **Direct `Ch1-AmDH WT` & `AmDH+` (`+ NAD⁺`) negative control** across `HH`, `CG` (zwitterion & neutral), `HHHH`, and `CGCG` (`p_NAC = 0.000` on all target substrates, confirming $\omega$-TA is required for Step 1).
- **Orthogonal de-risking (Stage 3):** RDKit pH 8.0 aqueous solubility/flexibility profiling and MSA PSSM evolutionary conservation check (`~1,900–2,940` homologs per scaffold).

All rankings below use **hard physical gates** (structural validity, metal-excluded clash fraction `≤ 0.05`, catalytic distance/angle, Zn²⁺/PLP/proton-relay coordination, head-first orientation, and ensemble `trans`-amide planarity), **native physical units**, and the parameter-free **`p_NAC` / stacked $p_{\text{cascade}}$** — no arbitrary weighted composite scores.

---

## Stage 1–3 Refined Route Ranking (Holo-Homodimer + Covalent `LLP287` + Solubility + Conservation)

| Priority | Target Route | Step 1 (`PjTA` `LLP287` covalent dimer) | Step 2 (`ADH` holo dimer) | Stacked $p_{\text{cascade}}$ | Solubility / Flexibility (RDKit, pH 8) | Mutation Risk (MSA PSSM) |
|---|---|---|---|---:|---|---|
| **1 (Top Pick)** | **Route 1: PA66 `CG` Diad** *(convert half of CG, then ligate to CGCG)* | **`PjTA_WT_W58A`** (`3.29 Å`, `4/5` NAC, `min_O 11.24 Å`, `p_NAC = 0.798`) | **`HtADH W49R/I285R`** (`0.751`) or **`W49R/V51Q`** (`0.722`) | **`0.599` / `0.576`** | **Best:** MW 244, `cLogP = −0.78 / +0.17`, 11 rot. bonds, 1 amide | `PjTA W58A` moderate (`−2.81`); `HtADH` thermophilic scaffold buffers `V51Q` (`−4.28`) / `I285R` (`−4.88`) |
| **2 (Runner-up)** | **Route 2B: PA66 `CGCG` Tetrad** *(direct conversion)* | **`PjTA_WT`** (`4.85 Å`, `3/5` NAC, `p_NAC = 0.517`) | **`HtADH W49R/V51Q`** (`0.724`); `ADHA` fails (`0.000`) | **`0.374`** | Harder: MW 471, `cLogP = +0.57 / +1.53`, 23 rot. bonds, 3 amides | Only `HtADH` survives homodimer exit-rim check |
| **3 (Harder)** | **Route 2A: PA6 `HHHH` Tetramer** *(direct conversion)* | **`PjTA_WT_M419Q`** (`5.34 Å`, `1/5` NAC, `p_NAC = 0.229`, down from `0.853` non-cov.) | **`ADHA Y54S/A273R`** (`0.836`) or **`HtADH W49R/V51Q`** (`0.776`) | **`0.191` / `0.178`** | Harder: MW 471, `cLogP = +0.57 / +1.53`, 23 rot. bonds, 3 amides | **Lowest conservation risk:** `ADHA Y54S/A273R` (`−2.41 / −0.68`) & `PjTA M419Q` (`−2.01`) |
| **Excluded** | **In-house AmDH Control (`Ch1-AmDH WT / AmDH+` + `NAD⁺`)** | `PA66_CG` (zwit & neut), `HHHH`, `CGCG`: **`0.000`** (`PA6_HH`: `0.232 / 0.050`) | `HtADH W49R/I285R` (`0.751`) | **`0.000`** | — | C6-evolved `AmDH+` narrows pocket further; cannot accept nylon oligomers out-of-the-box |

---

## Recommended Cascade Pairings by Synthetic Route (Round 2 Native Geometry Details)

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
- **Stage 1–3 Stacked Holo-Homodimer Route Comparison & Covalent `LLP287` Check:** [nylon_stacked_cascade_routes.png](figures/nylon_stacked_cascade_routes.png)
- Step 1 WT 8-Enzyme Panel: [step1_r0_panel.png](figures/step1_r0_panel.png)
- Step 1 Round 2 Holo 2×`PLP` `PjTA` Validation: [step1_r2_pjta_validation.png](figures/step1_r2_pjta_validation.png)
- Step 2 WT 4-ADH Panel: [step2_r0_adh_panel.png](figures/step2_r0_adh_panel.png)
- Step 2 Round 2 Progression (WT $\to$ R1 $\to$ R2 Double Mutants): [step2_r2_progression.png](figures/step2_r2_progression.png)
- 3D Active-Site PyMOL Renders: [mech_ta_PjTA_W58A_CG.png](figures/mech_ta_PjTA_W58A_CG.png), [mech_ta_PjTA_HHHH.png](figures/mech_ta_PjTA_HHHH.png), [mech_adh_HtADH_W49R_V51Q_CGCG.png](figures/mech_adh_HtADH_W49R_V51Q_CGCG.png), [mech_adh_ADHA_CG.png](figures/mech_adh_ADHA_CG.png), [mech_amdh_MsmeAmDH_CG.png](figures/mech_amdh_MsmeAmDH_CG.png)
