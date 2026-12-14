# Presentation Slide Deck Template: Enzyme–Substrate Co-Design for the Inverse Nylon Oligomer Cascade

> **How to use this template:** Each slide below gives you the exact **Title**, **1-Sentence Headline Takeaway**, **3–4 Speaking Bullets**, **Key Data / Citations**, and a direct link to the corresponding **300-DPI / 18 pt figure** ready to drop straight into PowerPoint, Keynote, or Google Slides. All numbers are verified directly against `data/unified_summary.json`, `data/mol1_crosscheck_summary.json` (67/67 completed), `data/step1_expansion_summary.json`, `data/step1_dec8_and_probes_summary.json`, `data/all_cofold_modality_match.json` (216 ensembles / 1,068 poses), and `cases/valentino2025_amdh_benchmark/data/*.csv`.

---

## Slide 1 · Title Slide
- **Title:** Computational Enzyme–Substrate Co-Design for the Inverse Nylon Oligomer Cascade (`−NH₃⁺ ⇌ −OH`)
- **Subtitle:** Identifying & Engineering Biocatalysts Across Three Poly(Ester Amide) Routes
- **Metadata:** *[Your Name] · [Affiliation / ORNL–UT-ORII Collaboration] · [Date]*
- **Visual suggestion:** Clean title layout with the net reversible equation `R–CH₂–NH₃⁺ ⇌ R–CHO ⇌ R–CH₂–OH` as a subtle accent strip.

---

## Slide 2 · Motivation, Target Chemistry & Three Biocatalytic Routes
- **Headline Takeaway:** Converting the terminal primary amine of nylon oligomers into a terminal alcohol yields ω-hydroxy acid monomers for **sequence-controlled poly(ester amide)s (PEAs)** — running the exact inverse of Valentino et al. (*Green Chem.* 2025).
- **Drop-In Figure (300 DPI / 18 pt):** `cases/nylon_oligomer_cascade/figures/inverse_cascade_reaction_and_routes.png`
- **Speaking Bullets:**
  - **Step 1 (`−NH₃⁺ ⇌ −CHO`):** Oxidative deamination via PLP-dependent **ω-TA** (pyruvate acceptor) or NAD⁺-dependent **AmDH** (redox-closed with Step 2).
  - **Step 2 (`−CHO ⇌ −OH`):** Aldehyde reduction via **SDR** (e.g., `LbADH`, NADPH + Mg²⁺) or Zn²⁺-dependent **MDR** (e.g., `HtADH`/`ChnD`, NADH).
  - **Three target routes:** **Route 1 (`PA55_CG` diad → ligate)** is highest-solubility and Wave-1 ready; **Route 2 (`PA55_CGCG`)** eliminates ligation; **Route 3 (`PA6_HHHH`)** directly upcycles enzymatic PA6 hydrolysis tetramers.
- **Citation:** Valentino et al., *Green Chem.* **2025** (forward `−OH → −NH₂` precedent on monads).

---

## Slide 3 · End-to-End Systematic Co-Design Pipeline
- **Headline Takeaway:** Instead of hand-picking enzymes from memory, we combine dual-track discovery, objective `< 40%`-ID diversity filtering, dual-model holo-oligomer co-folding (Boltz-2 + Mol-1), and chemistry-reasoned Zone 1–4 redesign.
- **Drop-In Figure (300 DPI / 18 pt):** `cases/nylon_oligomer_cascade/figures/codesign_workflow_pipeline.png`
- **Speaking Bullets:**
  - **Stages 1–2 (Zero memory bias):** Automated PDB/UniProt EC+cofactor queries + 3M-token literature agent (catching EC crossovers like `LysEDH` EC 1.4.1.15), clustered at `< 40%` seq ID with crystal-structure tunnel & native-assembly audits.
  - **Stages 3–4 (Dual-model rigor):** Native assemblies (`A2+2×LLP`, `LbADH` `A4+4×NDP+2×Mg²⁺`, `A2+2×NAD`) co-folded in **both Boltz-2 and Mol-1-constraint** and scored with one versioned clash-filtered equation (`unified_v2.0`, `< 2.0 Å` zeroed, full `n` denominator).
  - **Stage 5 (Closed-loop):** Chemistry-reasoned Zone 1–4 mutations + gated wet-lab validation (Gate 0 analytical standards → Gate 1 isolated half-reactions).

---

## Slide 4 · Retrospective Validation: Why Catalytic Geometry (`p_NAC`), Not `ipTM`
- **Headline Takeaway:** On the Valentino et al. (*Green Chem.* 2025) benchmark, continuous Near-Attack Conformation (`p_NAC`) strongly ranks evolved `Ch1-AmDH` variants (**Spearman ρ = +0.84, p = 0.0043**), whereas generic Boltz-2 confidence (`ligand_ipTM`) is completely flat (**ρ = −0.11, p = 0.78**).
- **Drop-In Figure (300 DPI / 18 pt):** `cases/valentino2025_amdh_benchmark/figures/valentino2025_benchmark.png`
- **Speaking Bullets:**
  - Generic binding confidence (`ipTM = 0.948–0.958`) cannot distinguish WT from 12×-improved `Ch1-AmDH+` because both bind the ligand tightly — only **catalytic attack geometry** (`C4N···C_im` distance & angle) tracks evolution.
  - Stacking `HtADH × Ch1-AmDH+` NAC with aqueous ring–chain hemiacetal equilibrium (`f_open`, Hurd & Saunders, *JACS* 1952) also reproduces the experimental C6 diol optimum (*Backup Slide B1*).
  - **Honest scope:** Validates `p_NAC` for *prioritization*, not as a calibrated predictor of absolute $k_{\text{cat}}$ or cascade flux.

---

## Slide 5 · Candidate Discovery Funnel & Enzyme-Family Performance
- **Headline Takeaway:** Narrowing **814 harvested candidates across 16 families** down to **326 Boltz-2 holo-complexes** (`67` unified pairs) cleanly separates productive folds from sterically blocked ones.
- **Drop-In Figure (300 DPI / 18 pt):** `cases/nylon_oligomer_cascade/figures/fig_funnel_and_families.png`
- **Speaking Bullets:**
  - **Step 1 winners:** Class-III ω-TAs (`OaTA_WT`, `PjTA W58A`) and literature-mined **LysEDH-derived AmDHs** (`LE-AmDH-v11` + `M329A/V156A|Y238A`), whereas canonical/nat-AmDHs (`Ch1+`, `CfusAmDH`, `AmDH4`), Fold-Type IV `(R)`-TAs (`ATA-117`), and putrescine oxidase (`2YG3`) fail (`CF ≤ 0.002`).
  - **Step 2 winners:** `Mg²⁺`/metal-free **SDRs** (`LbADH_WT`, `GkSDR287_WT`) and Zn²⁺-dependent **MDRs** (`HtADH W49R/V51Q`, `ChnD_WT`, `ArChnD_WT`, `GkADH368_WT`), whereas TIM-barrel **AKRs** failed `0/2` sentinels (`18` triaged).

---

## Slide 6 · Executive Overview: Top Candidates Across All Three Routes
- **Headline Takeaway:** **Route 1 (`PA55_CG`)** is ready for a 4-construct purified screen across both steps; **Routes 2 (`PA55_CGCG`) & 3 (`PA6_HHHH`)** already have multiple clash-free Step 2 enzymes while Step 1 is the central challenge.
- **Drop-In Figure (300 DPI / 18 pt):** `cases/nylon_oligomer_cascade/figures/fig0_three_routes_top_candidates.png`
- **Speaking Bullets:**
  - **Route 1 (`PA55_CG`):** Step 1 `OaTA_WT` (`0.40`), `PjTA W58A` (`0.38`), `LE-AmDH +M329A/V156A` (`0.32`, 5/5 cf) × Step 2 `LbADH_WT` (`0.74`, 5/5 cf), `HtADH W49R/V51Q` (`0.53`, 5/5 cf).
  - **Route 2 (`PA55_CGCG`):** Step 2 solved (`HtADH W49R/V51Q` `0.71`, `ChnD_WT` `0.48`, both 5/5 cf); pre-reaction Step 1 LLP was `0.00` prior to our expansion screen.
  - **Route 3 (`PA6_HHHH`):** Step 2 solved (`LbADH_WT` `0.67`, `GkADH368_WT` `0.59`, `ArChnD_WT` `0.55`, `ChnD_WT` `0.52`); Step 1 required new scaffolds & polar-track design (Slide 9).

---

## Slide 7 · Chain-Length Co-Design: C5+C5 (`PA55`) vs. C6+C6 (`PA66`) Molecular-Ruler Effect
- **Headline Takeaway:** A 2-carbon (~2.5 Å) chain-length shift between `PA55_CG` (216 Da) and `PA66_MA` (244 Da) breaks rigid exit-rim clamps (`HtADH W49R/I285R`: `0.64 → 0.19`) — solved by the flexible pan-oligomer variant **`HtADH W49R/V51Q`** (`0.53–0.71`, 100% clash-free across all 4 PA55/PA66 substrates).
- **Drop-In Figure (300 DPI / 18 pt):** `cases/nylon_oligomer_cascade/figures/fig1_fair_route_matrix.png`
- **Speaking Bullets:**
  - **Step 2 ruler effect:** `HtADH W49R/I285R` locks C6 `PA66_MA` cleanly (`0.64`), but `Arg49` clashes (`1.52 Å`) with the shorter C5 amide; replacing `I285R` with neutral `V51Q` yields a pan-oligomer NADH winner on the existing in-house plasmid.
  - **Step 1 AmDH ruler effect:** `LE-AmDH-v11 + M329A/V156A` beats `+M329A/Y238A` by **4.3×** on true C5 `PA55_CG` (`0.32` vs. `0.07`), while `Y238A` leads on C6 `PA66_MA` (`0.71` vs. `0.61`).

---

## Slide 8 · Independent Dual-Model Cross-Check: Joint Boltz-2 × Mol-1 Concordance
- **Headline Takeaway:** Cross-checking **all 67 / 67 systems** with **Mol-1-constraint** (`100%` complete, 0 failures) elevates **5 Tier 1 Consensus Hits** (`Ahr_WT × MA`, `ChnD_WT × CGCG`, `HtADH W49R/I285R × MA`, `ChnD_WT × HHHH`, `ArChnD_WT × HHHH`), proves Boltz-2's `LLP.NZ` overlap is a model artifact (`0/20` clashes), and flags single-model false positives ($\rho = +0.231, p = 0.060$).
- **Drop-In Figure (300 DPI / 18 pt):** `cases/nylon_oligomer_cascade/figures/fig_boltz2_vs_mol1.png`
- **Speaking Bullets:**
  - **Tier 1 Consensus Hits (Both models ≥ 0.30, 5 total):** Wild-type **`ChnD_WT`** is a **double tetramer hit** (`PA55_CGCG`: B2 `0.48`, M1 `0.69`; `PA6_HHHH`: B2 `0.52`, M1 `0.37`), alongside **`ArChnD_WT`** (`PA6_HHHH`: `0.55 / 0.32`), **`Ahr_WT`** (`PA66_MA`: `0.70 / 0.60`), and **`HtADH W49R/I285R`** (`PA66_MA`: `0.64 / 0.34`).
  - **Near-Consensus (`< 3.8 Å`, `5/5` cf in BOTH):** **`HtADH W49R/V51Q`** (`CGCG 0.71/0.24`, `CG 0.53/0.19`) and **`LE-AmDH-v11 + M329A/V156A`** (`MA 0.61/0.13`, `CG 0.32/0.13` — **only Step 1 enzyme hitting `< 3.8 Å` in both models**).
  - **Divergence catches real risks:** `ADHA Y54S/A273R` drops (`0.72 → 0.00`) in Mol-1; and on `PA55_CG`, Mol-1 reveals a **`Trp58.NE1/Arg417.NH2` `−COO⁻` trapping risk in `OaTA_WT`** (while confirming covalent external aldimines `ExtAld` fit `5/5` clash-free).
  - **Consensus Negatives:** Both models agree `Ch1-AmDH+`, `LE-AmDH-v11` parent, and unmodified ω-TAs on tetramers score `0.00`.

---

## Slide 9 · Cracking the Step 1 Tetramer Bottleneck (Routes 2 & 3)
- **Headline Takeaway:** Bypassing the empty-pyruvate-pocket `−COO⁻` inversion artifact via covalent external aldimines (`PLP=N–tetramer`) proves **wild-type `AAC_4UHO`** (`10/10` cf on `PA6_HHHH`, `8/10` cf on `PA55_CGCG`) and **`PjTA W58A/L164Q/F86Y`** (`8/10` cf on `PA55_CGCG`) are **Tier 1 dual-model consensus Step 1 hits across BOTH tetramer routes**!
- **Drop-In Figure (300 DPI / 18 pt):** `cases/nylon_oligomer_cascade/figures/step1_tetramer_expansion_breakthrough.png`
- **Speaking Bullets:**
  - **Root cause diagnosed (58/60 Mol-1 poses):** Empty-pocket pre-reaction ω-TAs suffer universal zwitterion inversion (`−COO⁻` trapped at `Arg417`/`Trp58` `3.9–7.5 Å` from PLP, reactive `−NH₃⁺` flung `12–22 Å` out).
  - **Dual-model breakthrough (Covalent ExtAld, Boltz-2 + Mol-1):** Wild-type nylon-12 ω-TA **`AAC_4UHO`** hits **`1.000 / 0.998` (`10/10` cf, `2.96–3.01 Å`)** on `PA6_HHHH` and **`0.600 / 1.000` (`8/10` cf)** on `PA55_CGCG`; **`PjTA W58A/L164Q/F86Y`** hits **`0.599 / 0.999` (`8/10` cf)** on `PA55_CGCG` and **`0.400 / 0.400`** on `PA6_HHHH`.
  - **Non-trapping FAD-oxidase backup:** **`RePuO_B0F9F6`** (*R. erythropolis* Putrescine Oxidase) binds `HEAD-IN` with zero `−COO⁻` inversion (`3.42 Å` in Boltz-2 / `4.64 Å` in Mol-1), joined by 5 v2 bacterial Putrescine Oxidases from our bottleneck-guided `Enzyme_agent` run.

---

## Slide 10 · Active-Site–Substrate Pharmacophore Co-Design & 6-Category Playbook
- **Headline Takeaway:** Our generalizable **Active-Site–Substrate Pharmacophore** engine (`codesign/pharmacophore.py` + `codesign/pocket_pharmacophore.py`, `99.53%` valid across `1,068` poses at `107.6 poses/s`) separates high-$S_{\text{NAC}}$ hits from failed poses by **12.4×** on Zone 1–2 traps and automatically generates chemistry-reasoned mutations across 6 general categories.
- **Drop-In Figures (300 DPI / 18 pt):**
  - Primary pharmacophore figure: `cases/nylon_oligomer_cascade/figures/pharmacophore_codesign_map.png`
  - 6-category mutation playbook: `cases/nylon_oligomer_cascade/figures/nac_mutation_framework_6categories.png`
  - Supporting 3D contact proof (optional insets): `cases/nylon_oligomer_cascade/figures/pymol_3d/pjta_wt_vs_w58a_contacts.png` and `cases/nylon_oligomer_cascade/figures/pymol_3d/htadh_wt_vs_w49r_i285r_contacts.png`
- **Speaking Bullets:**
  - **Cofactors & metals are critical:** Across 1,068 poses, cofactors (`1,061` matches across `NAD/NAI/NDP/FAD/LLP`) and metals (`253` catalytic `Zn²⁺/Mg²⁺` locks) contribute more direct recognition than protein backbone (`1,019`).
  - **WT → Engineered proof:** Comparing `HtADH WT` vs. `HtADH W49R/V51Q` shows internal-amide HBA jumping **`0% → 33%`** and HBD **`0% → 20%`**, matching native Tier 1 `ChnD WT`.
  - **Dual-model prospective convergence:** Both Boltz-2 and Mol-1 independently pinpoint **`RePuO L206Q / L206N`** to satisfy buried amide-1 polarity (`L206` $C_\alpha\!\to\!C_\beta$ aimed directly at amide-1 `C=O`).

---

## Slide 11 · Cascade Architectures, Wave-1 Shortlist & Critical Assay Guardrails
- **Headline Takeaway:** **Conditional Go** for a 4-construct purified `PA55_CG` feasibility screen testing two mechanistically distinct Step 1 hypotheses and two cofactor-distinct Step 2 arms side-by-side.
- **Drop-In Figure (300 DPI / 18 pt):** `cases/nylon_oligomer_cascade/figures/fig2_cascade_architectures_and_process.png`
- **Compact Wave-1 Construct Table (for slide):**

| Wave / Step | Construct | Mut. | Native Assembly | Cofactor / Critical Assay Rule |
|---|---|---|---|---|
| **Wave 1 · Step 1** | `OaTA_WT` (`5GHF`) | 0 | `A2` dimer | `PLP + Pyruvate` (test vs. `PjTA W58A` for `Trp58` trap) |
| **Wave 1 · Step 1** | `PjTA W58A` (`6TB1`) | 1 | `A2` dimer | `PLP + Pyruvate` (+ `PjTA_WT` parent) |
| **Wave 1 · Step 2** | `LbADH_WT` (`1ZK4`) | 0 | **`A4` tetramer** | **`NADPH` + `1–2 mM Mg²⁺/Mn²⁺` REQUIRED; N-term His-tag ONLY!** |
| **Wave 1 · Step 2** | `HtADH W49R/V51Q` (`1RJW`) | 2 | `A4` tetramer | **`NADH` + `Zn²⁺`** (pan-oligomer on existing in-house plasmid) |
| **Tetramer Backup** | `ChnD_WT` / `ArChnD_WT` | 0 | `A2`/`A4` | **`NADH` + `Zn²⁺`** (Tier 1 Boltz-2 × Mol-1 Consensus Hits!) |
| **Stage 2 · AmDH** | `LE-AmDH-v11 + M329A/V156A` | 4 | `A2` dimer | **`NAD⁺`** (redox-closed; defer until Step 2 NADH assay passes) |

---

## Slide 12 · Gated Experimental Roadmap & Next Steps
- **Headline Takeaway:** Gate every scale-up on product-specific analytical proof before attempting one-pot coupling, cofactor regeneration, or hot tetramer runs.
- **Structured 4-Gate Timeline (clean horizontal boxes on slide):**
  - **Gate 0 (Analytical Qualification):** Confirm authentic `PA55_CG` (216 Da) / `PA66_MA` (244 Da) amine, aldehyde, and alcohol standards by **RT + MS/MS** (`MA` & `HH` share mass 244 Da); verify aldehyde recovery & stability in amine buffer.
  - **Gate 1 (Isolated Half-Reactions):** Run Step 1 (`OaTA_WT` vs. `PjTA W58A`, quantify aldehyde + alanine) and Step 2 (`LbADH_WT + Mg²⁺` vs. `HtADH W49R/V51Q`, quantify alcohol + acid) independently with parent controls, `Ch1-AmDH+` comparator, and true no-enzyme blank.
  - **Gate 2 (Coupling & Regeneration):** Couple only after isolated steps clear blanks; verify `> 1` turnover beyond limiting cofactor pool (`AlaDH` or `iPrOH`).
  - **Gate 3 (Routes 2 & 3 Tetramer Advancement):** Complete Mol-1 cross-check on `AAC_4UHO` & `PjTA W58A/L164Q/F86Y`, expand systematic `< 40%`-ID Step 1 screen, and measure clarified tetramer supernatant concentrations at assay temperature.

---

## Backup Slides (For Q&A)
- **Backup B1 · Valentino 2025 Linear Diol Scope (Why Nylon Avoids the Lactol Trap):**
  - Figure: `cases/valentino2025_amdh_benchmark/fig6a_linear_scope/figures/valentino2025_fig6a_cascade_model.png` (300 DPI / 18 pt)
  - Point: C4/C5 ω-hydroxyaldehydes cyclize to lactols (`f_open = 6–11%`); nylon oligomers terminate in `−COO⁻` (no free `−OH`), avoiding intramolecular lactol trapping.
- **Backup B2 · Additional 3D Active-Site Contact Panels:**
  - Figures: `cases/nylon_oligomer_cascade/figures/pymol_3d/step2_trackB_lbadh_wt_contacts.png`, `cases/nylon_oligomer_cascade/figures/pymol_3d/step1_oata_wt_and_le_amdh_y238a_contacts.png`, `cases/nylon_oligomer_cascade/figures/pymol_3d/step2_trackB_gkadh368_gksdr287_contacts.png`.
