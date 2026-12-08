# Retrospective Boltz-2 Benchmark: Valentino et al. (*Green Chem.* 2025)

Independent retrospective validation of the `codesign` Boltz-2 co-folding workflow against the experimental directed-evolution dataset of **Valentino et al., *Green Chemistry*, 2025, 27(21), 6283–6292** (DOI: `10.1039/d4gc02141j`, *"Engineered enzymatic cascade converts diols to amino alcohols"*).

![Valentino et al. (2025) Retrospective Benchmark](figures/valentino2025_benchmark.png)

---

## 1. Enzyme Identity & Sequence Verification

- **Enzyme:** **Ch1-AmDH** (also called `cFL1-AmDH`, Bommarius et al., *Chem. Commun.* 2014, 50, 14953–14955), a 377-aa domain-shuffled chimera combining the N-terminal substrate-binding domain of *Bacillus badius* PheDH (residues 1–149, carrying `K78S`) with the C-terminal cofactor-binding domain of *Geobacillus stearothermophilus* LeuDH (carrying `N271L`).
- **Note on PDB `6ACH`:** `6ACH` (*G. stearothermophilus* LeuDH) is **not** the enzyme assayed in Figures 2–3; Valentino et al. only used `6ACH` as the closest PDB structural homolog to superimpose NADH into their ColabFold monomer models.
- **9/9 Mutation Checksum Verified:** Every mutation position reported in Figures 2B and 3A matches the 377-aa `Ch1-AmDH` parent sequence exactly: `T124`, `M130`, `C142`, `V146`, `N155` (domain splice junction), `P158`, `Y162`, `G177`, and `N303`.

---

## 2. Modeling Rationale & Chemical Fidelity

### Why We Model the Protonated `+1` Iminium Intermediate (`[NH2+]=CCCCCCO`) + Reduced `NADH` (`NAI`)
1. **True Catalytic Hydride-Transfer Step:** In AmDH reductive amination (`aldehyde + NH3 + NADH + H+ -> amine + NAD+ + H2O`), hydride transfer from `NADH C4N` does **not** occur on the neutral aldehyde (`O=CCCCCCO`). Instead, `NH3` first attacks the aldehyde to form the **protonated `+1` iminium intermediate (`[NH2+]=CCCCCCO`, achiral)**, which then accepts `H⁻` from `NADH C4N`.
2. **Why the Neutral Aldehyde Fails in Unfiltered Co-Folding:** Neutral `6-hydroxyhexanal` (`O=CCCCCCO`) is electrostatically pseudo-symmetric (`=O` at C1 vs. `-OH` at C6). Because the distal pocket of `Ch1-AmDH` evolved for the hydrophobic phenyl ring of phenylalanine (*B. badius* PheDH), Boltz-2 frequently flips the polar `-OH` into the polar nicotinamide/catalytic site (`60–80%` inverted poses), masking activity differences unless head-first filtering is applied.
3. **Why the `+1` Iminium Resolves This:** The positively charged `=NH2+` head is electrostatically anchored by the catalytic pocket (`Asp115` / nicotinamide site), breaking the artificial head/tail symmetry and cleanly separating low-activity (`0/5` NAC poses) from high-activity variants (`2–5/5` NAC poses) across the **unfiltered 5-sample ensemble**. The superseded neutral `6-hydroxyhexanal` run was removed to avoid confusion.

### Oligomeric State Check (`6ACH` Biological Octamer)
- Running `codesign.validation.assess_oligomeric_interface` on the `6ACH` octamer (`Chains A–H`) showed the **catalytic core (`K68, K80, D115, N262, V294`) sits `8.07 Å` from the nearest partner subunit (`Chain G: ARG367`)** (`monomer_screen_dimer_verify`, `6–12 Å` exit-rim zone). Because `6-hydroxyhexanal` is a compact C6 substrate (unlike 33-atom nylon tetramers), monomer modeling is appropriate and matches Valentino et al.'s monomer ColabFold setup.

### Physical Threshold Justification (No Arbitrary Tuning)
- We use our toolkit's standard **Near-Attack Conformation (NAC) hydride-transfer threshold** (`C4N···C_iminium ≤ 4.0 Å`, Bürgi–Dunitz angle `75°–135°`, head-first `d(C4N, C_im) < d(C4N, O_OH)`), matching `codesign/mechanisms.py` and the literature heavy-atom donor–acceptor window for NAD(P)H hydride transfer (`3.2–4.0 Å`).
- **Cutoff Sensitivity Check (`n = 9`, unfiltered):** Correlation with experimental fold-improvement is robust across the entire physical NAC window:
  - `≤ 3.8 Å`: Spearman $\rho = +0.730$ (`p = 0.025`)
  - `≤ 4.0 Å` (**standard NAC**): **Spearman $\rho = +0.775$ (`p = 0.014`)**
  - `≤ 4.2 Å`: Spearman $\rho = +0.846$ (`p = 0.004`)

---

## 3. Results Summary (`200 sampling steps × 5 diffusion samples`, Fresh Batched MSAs)

### 9-Variant Panel on `+1` Iminium (`[NH2+]=CCCCCCO` + `NADH`)

| Variant (`Ch1-AmDH`) | Paper Activity (Fig 2B/3A) | Head-First / 5 | NAC Poses (`≤ 4.0 Å`) | Ensemble Mean `C4N···C_im` | Best `C4N···C_im` | `ligand_ipTM` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Ch1_AmDH_WT` | `1.0×` (Parent) | 2 / 5 | **0 / 5** | `5.08 Å` | `4.39 Å` | `0.953` |
| `T124C` | `~2×` (Pocket SSM) | 4 / 5 | **0 / 5** | `4.66 Å` | `4.49 Å` | `0.954` |
| `N303D` | `~2×` (Pocket SSM) | 1 / 5 | **0 / 5** | `5.35 Å` | `4.49 Å` | `0.954` |
| `N155S` | `>2×` (Domain) | 4 / 5 | **2 / 5** | `3.86 Å` | `3.08 Å` | `0.952` |
| `P158L` | `>2×` (Domain) | 3 / 5 | **2 / 5** | `4.85 Å` | `3.69 Å` | `0.955` |
| `G177A` | `>2×` (Domain) | 4 / 5 | **3 / 5** | `4.28 Å` | `3.14 Å` | `0.951` |
| `M130V/C142Y/Y162H` | `>2×` (Domain) | **5 / 5** | **5 / 5** | **`3.10 Å`** | `2.99 Å` | `0.952` |
| `T124C/C142Y/N155S` | `6.0–7.8×` (Recomb.) | **5 / 5** | **4 / 5** | **`3.53 Å`** | **`2.98 Å`** | `0.948` |
| **`AmDH+` (5-mut)** | **`~12×` / `22× kcat`** | **4 / 5** | **2 / 5** *(3/5 ≤ 4.2 Å)* | **`4.06 Å`** | **`3.18 Å`** | **`0.958`** |

### Positive Control: `hexanal` (`O=CCCCCC`, Fig. 1D)
In Valentino et al. Fig. 1D, WT `Ch1-AmDH` already has high activity on `hexanal` (no terminal `-OH`). Boltz-2 captures this selectivity cleanly:
- `Ch1_AmDH_WT + hexanal`: **`3.35 Å`** mean (`3.23 Å` min), **`4/5` NAC poses**, `ligand_ipTM = 0.958`.
- `AmDH+ + hexanal`: **`3.25 Å`** mean (`3.19 Å` min), **`5/5` NAC poses**, `ligand_ipTM = 0.963`.

---

## 4. Key Takeaways for the `codesign/` Pipeline

1. **Catalytic Geometry Predicts Activity; `ligand_ipTM` Does Not:** Across all 9 variants, **unfiltered ensemble mean `C4N···C_im` distance ($\rho = -0.77, p = 0.014$)** and **NAC pose fraction ($\rho = +0.78, p = 0.014$)** correlate significantly with experimental fold-improvement, whereas **`ligand_ipTM` ($\rho = -0.11, p = 0.78$)** is saturated (`0.948–0.958`) and cannot distinguish productive from non-productive binding.
2. **Always Model the True Catalytic Intermediate:** Representing the actual protonated/reactive species directly undergoing bond making/breaking (`+1` iminium for AmDH reductive amination, deprotonated carboxylate for nylon oligomers, reduced `NAI` for ADH reduction) is essential for accurate Boltz-2 pose orientation.
3. **Thermostability Is Orthogonal:** `AmDH+` also gained $+5\,^\circ\text{C}$ in $T_m$ (largely from `N155S` at the chimera splice junction), which ground-state co-folding does not directly quantify—reinforcing why stability/expression scoring should complement catalytic geometry in final wet-lab selection.

---

## 5. Reproducing This Benchmark

```bash
python cases/valentino2025_amdh_benchmark/run_benchmark.py
python cases/valentino2025_amdh_benchmark/analyze_benchmark.py
```
