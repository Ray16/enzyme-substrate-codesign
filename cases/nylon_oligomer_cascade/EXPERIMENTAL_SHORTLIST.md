# Experimental Shortlist: Inverse Nylon Oligomer Cascade ($\omega$-Amine $\to$ $\omega$-Hydroxyl)

**Verdict: Conditional Go for a 4-Construct, Purified-Enzyme `PA66_CG` Feasibility Screen.**
Hold the full construct order, the 50–65 °C hot cascade, and *in vivo* readiness claims until isolated half-reactions and analytical standards are qualified.

All scores below come strictly from our clash-aware $S_{\text{NAC}}$ rescorer (`rescore_unified.py`, heavy-atom overlap cutoff `< 2.0 Å` zeroed, full `n` in denominator) stored in [`data/unified_summary.json`](data/unified_summary.json), [`data/unified_pose_table.csv`](data/unified_pose_table.csv), and [`data/unified_candidate_registry.csv`](data/unified_candidate_registry.csv). Curated database and literature evidence are logged in [`LITERATURE_EVIDENCE_LOG.md`](LITERATURE_EVIDENCE_LOG.md) and [`DARK_MATTER_EVIDENCE.md`](DARK_MATTER_EVIDENCE.md).

---

## 1. First-Wave Core Constructs (Purified-Enzyme `PA66_CG` Feasibility Screen)

| Wave / Role | Construct | Mut. | Cofactor / Metal | Clash-Free $S_{\text{NAC}}$ `PA66_CG` (CF / Raw / cf / LOO) | Key Assay & Structural Notes |
|---|---|---|---|---|---|
| **First Wave · Step 1 ω-TA** | **`OaTA_WT`** (`A6WVC6`, `5GHF`) | 0 | PLP | **0.40** (raw 0.93, cf 2/5, LOO 0.25–0.50) | 3/5 models clash with `LLP.NZ` (min `0.79 Å`); 2/5 clash-free NACs (`2.69–2.89 Å`). Test side-by-side with `PjTA W58A`. |
| **First Wave · Step 1 ω-TA** | **`PjTA W58A`** (`A0A2W0F5X5`, `6TB1` background) | 1 | PLP | **0.17** (raw 0.77, cf 2/5, LOO 0.01–0.21) | 3/5 models also clash with `LLP.NZ` (`1.36–1.97 Å`; only 1/5 clash-free ≤4 Å). Include **`PjTA_WT`** parent comparator (`A0A2W0F5X5` is mapped accession only; modeled sequence is `6TB1`). |
| **First Wave · Step 2 SDR** | **`LbADH_WT`** (`Q84EX5`, `1ZK4`) | 0 | NADPH + **`Mg²⁺/Mn²⁺`** | **0.88** (raw 0.88, cf 5/5, LOO 0.84–0.97) | **Upgraded to exact native `A4 + 4×NDP + 2×Mg²⁺` homotetramer (`1ZK4`)** (`MG···Gln252 = 1.85–1.96 Å`, 10/10 models; old dimer approx deleted). **Do NOT add a C-terminal tag**; supply 1–2 mM `Mg²⁺/Mn²⁺`. |
| **First Wave · Step 2 MDR** | **`HtADH W49R/I285R`** (`P42328`, `1RJW`) | 2 | **NADH** + `Zn²⁺` | **0.64** (raw 0.64, cf 3/3, LOO 0.49–0.77) | Built on in-house plasmid; 3/3 clash-free. Include **`HtADH_WT`** parent comparator. |
| **Low-Scoring Comparator** | **`Ch1-AmDH+`** (*Green Chem.* 2025) | Ctrl | `NAD⁺` | **0.002** (matched `2×NAD` dimer; `PA6_HH` = 0.002) | Use existing stock as a low-scoring comparator — **NOT** a substitute for a true no-enzyme blank. |

---

## 2. Stage 2 Deferred Candidates (After Isolated Step 1 & Step 2 Pass on `PA66_CG`)

- **Step 1 Redox-Self-Sufficient AmDHs (`PA66_CG`, 5/5 clash-free in `2×NAD` homodimers):**
  - **`LE-AmDH-v11 + M329A/Y238A`** (CF **0.71**, alt 0.60, minNB `2.25 Å`) AND tied **`LE-AmDH-v11 + M329A/V156A`** (CF **0.61**, alt 0.60, minNB `2.29 Å`), giving a **24–28× jump** over the matched **`LE-AmDH-v11` parent homodimer** (`V130A/F173A`, CF **`0.025`**). Add polar backup **`+ M329S/Y238S`** (CF `0.49`, `M329S` LLR `−0.05`) if expression/solubility warrants a fourth construct.
- **Step 2 NADH Tetramer / Substrate-Analogy Candidates (5/5 or 4/5 clash-free):**
  - **`ChnD_WT`** (`C0STX5`, native 6-hydroxyhexanoate DH): 5/5 clash-free on `PA6_HHHH` (CF **0.52**) AND `PA66_CGCG` (CF **0.45**) — also check its 93.2%-ID homolog `Q84H78` (24 positional diffs) before dismissing.
  - **`GkADH368_WT`** (`Q5KW77`): `PA6_HHHH` CF **0.60** (raw `0.78`, 4/5 clash-free; statistically tied with `LbADH` raw `0.79` — drop exclusive-winner label).
  - **`HtADH W49R/V51Q`** (`1RJW`): 3/3 clash-free on `PA66_CG` (CF **0.58**) and `PA66_CGCG` (CF **0.58**).
  - **`ADHA Y54S/A273R`** (`3WNQ`): 3/3 clash-free on `PA6_HHHH` (CF **0.72**).
  - **`SsADH_WT`** (`1JVB`): 5/5 clash-free on `PA6_HHHH` (CF **0.58**), but drops to CF **0.19** on `PA66_CGCG` (4/5 clashes at `1.69 Å`).

---

## 2B. Stage 2 Expanded & Bottleneck-Guided Dual-Model Champions (Boltz-2 + OpenDDE v2)

Generated via our sequential 3-stage funnel (**Multi-Family Discovery → Foldseek Structural Homolog Expansion + 3D Exit-Tunnel Filter → Dual-Architecture Boltz-2 + OpenDDE v2 Co-Folding**, `132/132` expanded Boltz-2 complexes + `55/55` OpenDDE v2 cross-architecture systems; full data in [`data/unified_candidate_registry.csv`](data/unified_candidate_registry.csv) and [`data/opendde_v2_all_crossval.csv`](data/opendde_v2_all_crossval.csv)). Same-route screen requires Boltz-2 ≥ 0.12 and OpenDDE v2 ≥ 0.10 (`10` new dual-model hits: `3` Step 1 + `7` Step 2). External sequence/family evidence for the four uncharacterized dark-matter leads is tracked in [`DARK_MATTER_EVIDENCE.md`](DARK_MATTER_EVIDENCE.md); the separate, incomplete 5-enzyme Step 1 follow-up is tracked in [`STEP1_COMPARISON.md`](STEP1_COMPARISON.md). All scores remain computational predictions pending experimental assays.

| Role | Construct (UniProt / PDB) | Origin / Stage | Boltz-2 Mean $S_{\text{NAC}}$ (`CG` / `CGCG` / `HHHH`) | OpenDDE v2 Mean $S_{\text{NAC}}$ (`CG` / `CGCG` / `HHHH`) | External Evidence & Key Takeaway |
|---|---|---|---|---|---|
| **Step 1 Pan-Route ω-TA** | **`AAC_hom_A0A5J6MI13`** (*Hypericibacter terrae*) | `homolog_expansion` | **0.99** / **0.38** / **0.20** | **0.72** / **0.14** / **0.39** | **Only Step 1 scaffold passing both models across ALL 3 routes.** Exact GenBank `QEX15880.1`; RefSeq `WP_151176299.1` (AptA ω-TA) & KEGG `K00822` (EC 2.6.1.18). No direct assay. |
| **Step 1 PA5,5 Tetramer ω-TA** | **`OaTA_hom_A0A7V7E4Z7`** (*Rhodospirillaceae* MAG) | `homolog_expansion` | 0.37 / **0.16** (max 0.82) / 0.00 | 0.00 / **0.52** (max 0.94) / 0.00 | Strongest OpenDDE v2 Step 1 `PA55_CGCG` hit (`ipTM 0.943`). Exact GenBank `HIJ61642.1`; class-III TA signature `cd00610` / `IPR005814` (archived PANTHER also notes BioA-like). No direct assay. |
| **Step 1 Diad + PA6 Tetramer ω-TA** | **`PjTA_hom_A0A127ESN6`** (*Rugositalea oryzae* YC6860, formerly *Rhodoplanes* sp. Z2-YC6860) | `homolog_expansion` | **0.99** / 0.17 / **0.13** | **0.20** (max 1.00) / 0.00 / **0.14** (max 0.69) | Passes both models on `PA55_CG` and `PA6_HHHH`. Exact GenBank `AMN40311.1`; KEGG `K16871` (EC 2.6.1.96, 4-aminobutyrate–pyruvate TA). No direct assay. |
| **Step 2 Pan-Route Champion** | **`ChnD_WT`** (`C0STX5`, *Rhodococcus* sp. HI-31) | `broad_discovery` | 0.08 / **0.45** / **0.52** | **0.77** / **0.75** / **0.65** | **Top Step 2 tetramer scaffold** (5/5 clash-free on all 3 routes in OpenDDE v2; passes both models on `CGCG` and `HHHH`). |
| **Step 2 Expanded Zn-MDR** | **`ChnD_hom_A0A522VZB4`** (*Betaproteobacteria* MAG) | `homolog_expansion` | **0.76** / 0.00 / **0.87** | **0.32** / **0.34** / **0.33** | Passes both models on `PA55_CG` and `PA6_HHHH` (Boltz-2 scored `PA55_CGCG` 0.00). Exact GenBank `TAN55721.1` with 6-hydroxyhexanoate DH-like domain `cd08240`. No direct assay. |
| **Step 2 Thermostable MDR** | **`ChnD_hom_P42327`** (*G. stearothermophilus*, Swiss-Prot, `6IQD`) | `homolog_expansion` | **0.88** / **0.78** / **0.60** | **0.12** / 0.05 / 0.07 (5/5 CF) | Reviewed Swiss-Prot thermostable primary ADH (EC 1.1.1.1, PMID `8049268`); passes both models on `PA55_CG`. |
| **Step 2 Bacterial MDR** | **`ChnD_hom_Q9HTD9`** (*P. aeruginosa* PAO1, `1LLU`) | `homolog_expansion` | **0.53** / **0.46** / **0.72** | 0.06 / **0.12** / 0.10 | Crystallized ternary NADH complex (EC 1.1.1.1, PMID `15152088`); passes both models on `PA55_CGCG`. |
| **Step 2 Group-III ADH** | **`Ahr_hom_A0A1E3MC83`** (*A. baumannii*, PDB `6C49`) | `homolog_expansion` | **0.65** / **0.54** / **0.30** | 0.08 / **0.31** / **0.38** | Crystal-structure NADP⁺-ADH (EC 1.1.1.2) passing both models on BOTH tetramer routes (`CGCG` + `HHHH`). |
| **Step 2 Group-III ADH** | **`Ahr_hom_P74721`** (*Synechocystis* AdhA, Swiss-Prot) | `homolog_expansion` | **0.62** / 0.18 / **0.38** | **0.24** / 0.10 / **0.12** | Reviewed Swiss-Prot NADPH primary aldehyde reductase (EC 1.1.1.2, PMID `19411329`, active on C1–C5 linear aldehydes); passes both models on `CG` and `HHHH`. |
| **Step 2 *E. coli* Group-III ADHs** | **`YqhD_Q46856`** (`1OJ7`, `4QGS`) & **`FucO_P0A9S1`** (`1RRM`, `5BR4`) | `bottleneck_guided` | `YqhD`: **0.56** (`CGCG`) · `FucO`: **0.20** / **0.30** | `YqhD`: **0.20** (`CGCG`) · `FucO`: **0.21** / **0.17** (`CGCG` / `HHHH`) | Native *E. coli* K12 Swiss-Prot aldehyde reductases (PMIDs `18211903`, `2661535`); pass both models on tetramers. |

---

## 3. Gated Experimental Workflow (Blocking Prerequisites First)

1. **Gate 0 — Analytical Qualification (Blocking):** Qualify authentic `PA66_CG` amine, aldehyde, and alcohol standards by RT + MS/MS (`CG` and `HH` share nominal mass 244 Da). Spike authentic aldehyde into buffer, amine-containing buffer, and enzyme matrix to measure recovery, hydration/imine loss, and over-oxidation to acid.
2. **Gate 1 — Isolated Half-Reactions on `PA66_CG`:**
   - **Step 1 alone:** `OaTA_WT` and `PjTA W58A` (+ `PjTA_WT` parent) with `CG`, PLP, and pyruvate; quantify BOTH aldehyde and alanine over time (with no-enzyme, no-pyruvate, and cognate-substrate controls).
   - **Step 2 alone:** `LbADH_WT` (with validated `Mg²⁺/Mn²⁺` buffer and intact C-terminus) and `HtADH W49R/I285R` (+ `HtADH_WT` parent) fed authentic `CG` aldehyde + direct NADPH/NADH; quantify alcohol and acid directly (not NAD(P)H absorbance alone).
3. **Gate 2 — Stoichiometric Rescue → Coupled Regeneration:** Only after both isolated steps show time-dependent product above blanks, test stoichiometric-cofactor coupling, then catalytic-pool regeneration (`AlaDH` or `AmDH` Stage 2) proving product exceeds initial limiting pools by multiple turnovers.
4. **Gate 3 — Matched `PA6_HH` Comparator & Tetramers (`PA66_CGCG` / `PA6_HHHH`):** Measure clarified supernatant solubility at assay temperature and thermal stability of every cascade component before testing hot *in vitro* tetramer routes.
