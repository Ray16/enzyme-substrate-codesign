# Experimental Shortlist: Inverse Nylon Oligomer Cascade ($\omega$-Amine $\to$ $\omega$-Hydroxyl)

**Campaign Summary (Phase 1 + Stages 1–3 + Systematic Discovery Batches 1–9 & Step 2 Track B Batches 1–5):**
- **Step 1 (`-NH₂ → -CHO`):** Literature-driven `enzyme_discovery_agent` (3M tokens, 457 candidates across 9 mechanism families) + Phase 1/Stage 2 — modeled **22+ distinct enzymes/variants across 7 mechanism families** in exact covalent `LLP` internal-aldimine homodimers, `2×NAD` homodimers, `FAD`, and `NAP`.
- **Step 2 (`-CHO → -OH`) — Cleanly Separated Discovery Tracks:**
  - **Phase 1 / Stage 2 (In-house & Engineered MDRs):** `HtADH` (`1RJW`), `ADHA` (`3WNQ`), `TbADH`, `LkADH`.
  - **Track A (Database/Structure <40%-ID Screen):** `Ahr_WT` (`7BU2`), `SsADH_WT` (`1JVB`), `YqhD_WT` (`1OJ7`), `YahK_WT` (`1UUF`), `DkgA_WT` (`1MZR`).
  - **Track B (Literature-Driven `enzyme_discovery_agent`, 3M tokens, 46 ranked leads — full disposition in [CANDIDATE_SELECTION_AUDIT.md](CANDIDATE_SELECTION_AUDIT.md)):** Modeled all distinct non-AKR folds/clades including `LbADH_WT` (`1ZK4`), `GkADH368_WT` (`Q5KW77`), `GkSDR287_WT` (`Q5L232`), `ArChnD_WT` (`Q84H90`), `ChnD_WT` (`C0STX5`), `TmFeADH_WT` (`Q9X022`), `ToSDR_WT` (`K7QXK4`), `LaSDR_WT` (`A0A0F4LR65`), `YghA_WT` (`P0AG84`), `ThADH_WT` (`O54309`), `TmBDH_WT` (`Q9WZS7`), `RrSDR_WT` (`A0ABY1ME57`), and `TpAKR_WT` (`D2C517`).
- **Validation:** Continuous `p_NAC` benchmarked on Valentino et al. (*Green Chem.* 2025, Spearman $\rho = +0.84, p = 0.0043$); 3-for-3 wet-lab convergence on Tseliou et al. (*Nat. Commun.* 2019) for LysEDH; native holo-homodimer verification (PDB Assembly 1 + UniProt `SUBUNIT`); 3D local-contact rationalization; RDKit pH 8.0 solubility; MSA PSSM conservation.

---

## 1. Fair 4-Route Comparison & Recommended Cascade Pairings

| Cascade Strategy / Architecture | Target Route & Framing | Step 1 (`-NH₂ → -CHO`) | Step 2 (`-CHO → -OH`) | Stacked $p_{\text{cascade}}$ | Practical / Process Edge |
|---|---|---|---|---:|---|
| **#1 Zero-Mutation WT (`ω-TA + Metal-Free SDR`)** | **PA66 `CG` Diad** *(Circular-by-design, in vivo–ready)* | **`OaTA_WT`** (`0.907`, 0 mut) | **`LbADH_WT`** (`0.975`, 0 mut, NADPH) | **`0.884`** | Zero mutations; metal-free industrial workhorse (iPrOH/GDH NADPH recycling) |
| **#1 Closed-Loop `ω-TA + AlaDH + NADH-ADH`** | **PA66 `CG` Diad** *(Circular-by-design, in vivo–ready)* | **`OaTA_WT`** (`0.907`) or **`PjTA W58A`** (`0.798`) | **`HtADH W49R/I285R`** (`0.751`) or **`GkSDR287_WT`** (`0.608`, 0 mut) | **`0.681` / `0.599` / `0.551`** | **Catalytic pyruvate + catalytic NAD⁺/NADH** (AlaDH regenerates both!); `HtADH` builds on Josh's in-house plasmid |
| **#1 True 2-Enzyme Redox-Self-Sufficient (`AmDH + ADH`)** | **PA66 `CG` Diad** *(Circular-by-design, in vivo–ready)* | **`LE-AmDH-v11 + M329A/Y238A`** (`0.601`, NAD⁺) | **`HtADH W49R/I285R`** (`0.751`) or **`GkSDR287_WT`** (`0.608`) | **`0.451` / `0.365`** | **Zero pyruvate co-substrate**, closed NAD⁺/NADH loop, same *Geobacillus* thermophilic host! (Non-Ala polar backup `M329S/Y238S` = `0.416`) |
| **#1 Direct PA66 Tetrad (`CGCG`)** | **PA66 `CGCG`** *(Circular-by-design, 50–65 °C in vitro)* | **`PjTA_WT`** (`0.517`, 0 mut) | **`SsADH_WT`** (`0.768`, 0 mut, Tm > 85 °C) or **`HtADH W49R/V51Q`** (`0.724`) | **`0.397` / `0.374`** | **Zero mutations on BOTH steps** (`PjTA_WT × SsADH_WT`); hyperthermophilic NADH-ADH solves tetrad solubility |
| **PA6 Diad (`HH` → ligate to `HO-HHHH`)** | **PA6 `HH` Diad** *(In vivo–ready PA6 alternative)* | **`PjTA W58A`** (`0.687`) or **`OaTA_WT`** (`0.656`, 0 mut) | **`LbADH_WT`** (`0.499`, max `0.999`) or **`HtADH W49R/I285R`** (`0.487`) | **`0.343` / `0.335`** | Soluble diad (MW 244, cLogP −0.78); analogous to `CG` → ligate |
| **Direct PA6 Upcycling Tetramer (`HHHH`)** | **PA6 `HHHH`** *(Nylon upcycling, 50–65 °C in vitro)* | **`PjTA M419Q`** (`0.229`) or **`OaTA_WT`** (`0.201`, 0 mut) | **`GkADH368_WT`** (`0.850`, 0 mut, **#1 overall!**), **`ADHA Y54S/A273R`** (`0.836`), **`ArChnD_WT`** (`0.816`), **`LbADH_WT`** (`0.798`) | **`0.195` / `0.191` / `0.187`** | Step 2 completely solved by zero-mutation thermophilic WT ADHs; Step 1 is the clear bottleneck |
| **In-House Negative Control** | **All oligomers** | **`Ch1-AmDH WT / AmDH+`** (`0.000`) | `HtADH W49R/I285R` (`0.751`) | **`0.000`** | Confirms Josh's Green Chem. 2025 AmDHs have negligible activity on oligomers |

---

## 2. Staged Experimental Assay Ladder (Recommended for January Postbac)

1. **Stage 0 (Negative Control & Monomer Benchmark):** Run Josh's existing `Ch1-AmDH+` + `HtADH WT` on `PA6_H` (6-aminohexanoic acid) vs. `PA66_CG` to confirm oligomer drop-off experimentally.
2. **Stage 1 (Fastest Proof-of-Concept on `PA66_CG` Diad — 0–2 Mutations):**
   - Test Step 1: `OaTA_WT` (0 mut) & `PjTA W58A` (1 mut) on `PA66_CG` + pyruvate.
   - Test Step 2: `LbADH_WT` (0 mut, metal-free SDR), `HtADH W49R/I285R` (in-house plasmid), `GkSDR287_WT` (0 mut, thermophilic NADH-SDR), and `Ahr_WT` (0 mut) on `PA66_CG_ald` (or coupled directly with Step 1 + AlaDH!).
3. **Stage 2 (True Redox-Self-Sufficient `AmDH + ADH` on `PA66_CG`):**
   - Test `LE-AmDH-v11 + M329A/Y238A` (and polar backup `+M329S/Y238S`) coupled with `HtADH W49R/I285R` or `GkSDR287_WT` (closed NAD⁺/NADH loop, zero pyruvate).
4. **Stage 3 (50–65 °C *In Vitro* Tetramer Screen on `PA66_CGCG` / `PA6_HHHH`):**
   - Test `PjTA_WT × SsADH_WT` on `PA66_CGCG` and `GkADH368_WT` / `ArChnD_WT` / `ADHA Y54S/A273R` on `PA6_HHHH_ald` at elevated temperature to overcome 3-amide tetramer insolubility.

---

## 3. Publication-Grade Visual Deliverables (All 9 Figures Visually Verified)
- **Fig. 1 (Fair 4-Route Comparison & Substrate-Scope Heatmap):** [fig1_fair_route_matrix.png](figures/fig1_fair_route_matrix.png)
- **Fig. 2 (Closed-Loop Cascade Architectures & Process Co-Design):** [fig2_cascade_architectures_and_process.png](figures/fig2_cascade_architectures_and_process.png)
- **Figs. 3–9 (3D Active-Site Local-Contact Gallery):** [pjta_wt_vs_w58a_contacts.png](figures/pjta_wt_vs_w58a_contacts.png), [step1_oata_wt_and_le_amdh_y238a_contacts.png](figures/step1_oata_wt_and_le_amdh_y238a_contacts.png), [le_amdh_v11_vs_m329a_contacts.png](figures/le_amdh_v11_vs_m329a_contacts.png), [htadh_wt_vs_w49r_i285r_contacts.png](figures/htadh_wt_vs_w49r_i285r_contacts.png), [step2_trackB_lbadh_wt_contacts.png](figures/step2_trackB_lbadh_wt_contacts.png), [step2_trackB_gkadh368_gksdr287_contacts.png](figures/step2_trackB_gkadh368_gksdr287_contacts.png), [step2_wt_holo_dimers_ahr_ssadh.png](figures/step2_wt_holo_dimers_ahr_ssadh.png).
- **Concise, Figure-Driven Self-Contained HTML Report:** [nylon_codesign_report.html](nylon_codesign_report.html)
