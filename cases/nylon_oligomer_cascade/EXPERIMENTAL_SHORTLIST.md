# Experimental Shortlist: Inverse Nylon Oligomer Cascade ($\omega$-Amine $\to$ $\omega$-Hydroxyl)

**Verdict: Conditional Go for a 4-Construct, Purified-Enzyme `PA66_CG` Feasibility Screen.**
Hold the full construct order, the 50–65 °C hot cascade, and *in vivo* readiness claims until isolated half-reactions and analytical standards are qualified.

All scores below come strictly from the single versioned, clash-aware rescorer (`rescore_unified.py`, **v2.0**, heavy-atom overlap cutoff `< 2.0 Å` zeroed, full `n` in denominator) stored in [`data/unified_summary.json`](data/unified_summary.json) and [`data/unified_pose_table.csv`](data/unified_pose_table.csv).

---

## 1. First-Wave Core Constructs (Purified-Enzyme `PA66_CG` Feasibility Screen)

| Wave / Role | Construct | Mut. | Cofactor / Metal | Unified v2.0 `PA66_CG` (CF / Raw / cf / LOO) | Key Assay & Structural Notes |
|---|---|---|---|---|---|
| **First Wave · Step 1 ω-TA** | **`OaTA_WT`** (`A6WVC6`, `5GHF`) | 0 | PLP | **0.40** (raw 0.93, cf 2/5, LOO 0.25–0.50) | 3/5 models clash with `LLP.NZ` (min `0.79 Å`); 2/5 clash-free NACs (`2.69–2.89 Å`). Test side-by-side with `PjTA W58A`. |
| **First Wave · Step 1 ω-TA** | **`PjTA W58A`** (`Q88Q98`, `6TB1`) | 1 | PLP | **0.17** (raw 0.77, cf 2/5, LOO 0.01–0.21) | 3/5 models also clash with `LLP.NZ` (`1.36–1.97 Å`; only 1/5 clash-free ≤4 Å). Include **`PjTA_WT`** parent comparator. |
| **First Wave · Step 2 SDR** | **`LbADH_WT`** (`Q84EX5`, `1ZK4`) | 0 | NADPH + **`Mg²⁺/Mn²⁺`** | **0.96** (raw 0.96, cf 5/5, LOO 0.95–0.97) | **CRITICAL:** Native enzyme is a solution homotetramer requiring **`Mg²⁺` or `Mn²⁺`** coordinated by C-terminal carboxylates — **do NOT add a C-terminal tag**, and supply validated `Mg²⁺/Mn²⁺` buffer! (Modeled here as dimer approx without `Mg²⁺`.) |
| **First Wave · Step 2 MDR** | **`HtADH W49R/I285R`** (`P42328`, `1RJW`) | 2 | **NADH** + `Zn²⁺` | **0.64** (raw 0.64, cf 3/3, LOO 0.49–0.77) | Built on in-house plasmid; 3/3 clash-free. Include **`HtADH_WT`** parent comparator. |
| **Low-Scoring Comparator** | **`Ch1-AmDH+`** (*Green Chem.* 2025) | Ctrl | `NAD⁺` | **0.00** (monomer; `PA6_HH` = 0.01) | Use existing stock as a low-scoring comparator — **NOT** a substitute for a true no-enzyme blank. |

---

## 2. Stage 2 Deferred Candidates (After Isolated Step 1 & Step 2 Pass on `PA66_CG`)

- **Step 1 Redox-Self-Sufficient AmDHs (`PA66_CG`, 5/5 clash-free in `2×NAD` homodimers):**
  - **`LE-AmDH-v11 + M329A/Y238A`** (CF **0.71**, alt 0.60, minNB `2.25 Å`) AND tied **`LE-AmDH-v11 + M329A/V156A`** (CF **0.61**, alt 0.60, minNB `2.29 Å`), benchmarked directly against the **`LE-AmDH-v11` parent** (`V130A/F173A`, CF `0.17` monomer). Add polar backup **`+ M329S/Y238S`** (CF `0.49`, `M329S` LLR `−0.05`) if expression/solubility warrants a fourth construct.
- **Step 2 NADH Tetramer / Substrate-Analogy Candidates (5/5 or 4/5 clash-free):**
  - **`ChnD_WT`** (`C0STX5`, native 6-hydroxyhexanoate DH): 5/5 clash-free on `PA6_HHHH` (CF **0.52**) AND `PA66_CGCG` (CF **0.45**) — also check its 93.2%-ID homolog `Q84H78` (24 positional diffs) before dismissing.
  - **`GkADH368_WT`** (`Q5KW77`): `PA6_HHHH` CF **0.60** (raw `0.78`, 4/5 clash-free; statistically tied with `LbADH` raw `0.79` — drop exclusive-winner label).
  - **`HtADH W49R/V51Q`** (`1RJW`): 3/3 clash-free on `PA66_CG` (CF **0.58**) and `PA66_CGCG` (CF **0.58**).
  - **`ADHA Y54S/A273R`** (`3WNQ`): 3/3 clash-free on `PA6_HHHH` (CF **0.72**).
  - **`SsADH_WT`** (`1JVB`): 5/5 clash-free on `PA6_HHHH` (CF **0.58**), but drops to CF **0.19** on `PA66_CGCG` (4/5 clashes at `1.69 Å`).

---

## 3. Gated Experimental Workflow (Blocking Prerequisites First)

1. **Gate 0 — Analytical Qualification (Blocking):** Qualify authentic `PA66_CG` amine, aldehyde, and alcohol standards by RT + MS/MS (`CG` and `HH` share nominal mass 244 Da). Spike authentic aldehyde into buffer, amine-containing buffer, and enzyme matrix to measure recovery, hydration/imine loss, and over-oxidation to acid.
2. **Gate 1 — Isolated Half-Reactions on `PA66_CG`:**
   - **Step 1 alone:** `OaTA_WT` and `PjTA W58A` (+ `PjTA_WT` parent) with `CG`, PLP, and pyruvate; quantify BOTH aldehyde and alanine over time (with no-enzyme, no-pyruvate, and cognate-substrate controls).
   - **Step 2 alone:** `LbADH_WT` (with validated `Mg²⁺/Mn²⁺` buffer and intact C-terminus) and `HtADH W49R/I285R` (+ `HtADH_WT` parent) fed authentic `CG` aldehyde + direct NADPH/NADH; quantify alcohol and acid directly (not NAD(P)H absorbance alone).
3. **Gate 2 — Stoichiometric Rescue → Coupled Regeneration:** Only after both isolated steps show time-dependent product above blanks, test stoichiometric-cofactor coupling, then catalytic-pool regeneration (`AlaDH` or `AmDH` Stage 2) proving product exceeds initial limiting pools by multiple turnovers.
4. **Gate 3 — Matched `PA6_HH` Comparator & Tetramers (`PA66_CGCG` / `PA6_HHHH`):** Measure clarified supernatant solubility at assay temperature and thermal stability of every cascade component before testing hot *in vitro* tetramer routes.
