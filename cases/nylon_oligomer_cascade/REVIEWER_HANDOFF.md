# Reviewer Handoff Guide: Inverse Nylon Oligomer Cascade ($\omega$-Amine $\to$ $\omega$-Hydroxyl)

This guide points you directly to the key deliverables, figures, and specific scientific questions where we would value your feedback before ordering constructs for wet-lab testing.

---

## 1. Start Here (5-Minute Overview)

1. **Open the Self-Contained Interactive Report:** [`nylon_codesign_report.html`](nylon_codesign_report.html) *(7.5 MB, opens offline in any browser; all 9 figures embedded, full screening tables tucked in collapsible appendices).*
   - **Look at Fig. 1 first:** Fair apples-to-apples comparison across all 4 routes (`PA66_CG`, `PA6_HH`, `PA66_CGCG`, `PA6_HHHH`) + the Enzyme × Oligomer holo-homodimer `p_NAC` heatmap.
   - **Look at Fig. 2 second:** Side-by-side comparison of the 3 closed-loop regeneration architectures (2-enzyme `AmDH + ADH`, 3-enzyme `ω-TA + AlaDH + NADH-ADH`, and `ω-TA + LbADH_WT` NADPH/iPrOH), why nylon oligomer aldehydes avoid the C4/C5 lactol trap, and why thermophilic ADHs enable 50–65 °C *in vitro* tetramer runs.
   - **Skim Figs. 3–9:** Side-by-side 3D active-site local-contact visualizations rationalizing every top engineered and wild-type hit.

---

## 2. Where Everything Lives (Repository File Map)

| File | Purpose | When to Look |
|---|---|---|
| [`nylon_codesign_report.html`](nylon_codesign_report.html) | **Primary visual summary** (executive KPIs, Figs. 1–9, compact champion shortlist, collapsible Batch 9 & Track B appendices) | **Start here** (5–10 min) |
| [`EXPERIMENTAL_SHORTLIST.md`](EXPERIMENTAL_SHORTLIST.md) | Ranked cascade pairings + **4-stage wet-lab assay ladder** (Stage 0 negative control → Stage 1 `PA66_CG` → Stage 2 redox-neutral AmDH → Stage 3 50–65 °C tetramers) | Selecting constructs to order |
| [`CANDIDATE_SELECTION_AUDIT.md`](CANDIDATE_SELECTION_AUDIT.md) | Complete disposition & rationale for **all 7 Step 1 + all 46 Step 2 Track B** literature-discovered leads (modeled vs. sequence-redundant vs. fold-excluded) | Checking thoroughness / selection bias |
| [`figures/`](figures/) | Standalone publication-grade PNGs (`fig1_fair_route_matrix.png`, `fig2_cascade_architectures_and_process.png`, and 7 verified 3D PyMOL contact panels) | Pulling figures into slides/proposals |
| [`build_publication_report.py`](build_publication_report.py) | Reproducible script that builds `nylon_codesign_report.html` directly from the JSON summaries and figures | Re-generating or customizing the report |
| [`../../codesign/`](../../codesign/) & [`../../attack_geometry/`](../../attack_geometry/) | Core `p_NAC` scoring engine (retrospectively validated on Valentino et al., *Green Chem.* 2025: Spearman $\rho = +0.84, p = 0.0043$; 40/40 pytest passing) and PyMOL renderer (`viz.py`) | Reviewing methodology & scoring math |

---

## 3. Core Scientific Takeaways to Review

1. **In-House Baseline Confirmed as Negative Control:**
   - `Ch1-AmDH WT` and `Ch1-AmDH+` (*Green Chem.* 2025) scored **`p_NAC = 0.000`** across `PA66_CG`, `PA6_HHHH`, and `PA66_CGCG`. `HtADH WT` showed an apolar `Trp49/Ile285` pinch with zero polar tail contacts.
2. **Clean Split Between Bioprospecting and *De Novo* Design:**
   - **Step 1 AmDHs:** All 8 bioprospected wild-type AmDHs scored `0.000` on `PA66_CG` — confirming AmDHs as the prime target for deeper pocket redesign / *de novo* design. Our single AmDH breakthrough (`LE-AmDH-v11` `V130A/F173A` from Tseliou et al., *Nat. Commun.* 2019 + structure-guided `M329A/Y238A` → `0.601` homodimer; polar backup `M329S/Y238S` → `0.416`) works specifically on `PA66_CG` by engaging a native `Arg242···COO⁻` salt bridge and `Gly158.N···amide` H-bond.
   - **Step 1 ω-TAs & Step 2 ADHs:** Bioprospecting + 1–2 targeted mutations yielded strong **zero-mutation wild-type** hits across distinct folds (`OaTA_WT` `0.907`, `LbADH_WT` `0.975`, `GkADH368_WT` `0.850`, `ArChnD_WT` `0.816`, `SsADH_WT` `0.768`, `Ahr_WT` `0.735`, `GkSDR287_WT` `0.608`).
3. **Route Comparison (*In Vivo* Circular-by-Design vs. *In Vitro* Upcycling):**
   - **`PA66_CG` (and `PA6_HH`) diads** (MW 244, cLogP −0.78 at pH 8.0) are the strongest, most soluble, *in vivo*–ready routes (`OaTA_WT × LbADH_WT` = `0.884`; `OaTA_WT × HtADH W49R/I285R` + AlaDH closed loop = `0.681`; `LE-AmDH-v11+M329A/Y238A × HtADH W49R/I285R` zero-pyruvate loop = `0.451`).
   - **Tetramers (`PA66_CGCG`, `PA6_HHHH`)** (MW 471, 3 amides): Step 2 is solved by zero-mutation thermophilic NADH-ADHs (`GkADH368_WT` `0.850`, `SsADH_WT` `0.768` at Tm > 85 °C — enabling 50–65 °C *in vitro* reactions to overcome tetramer insolubility), while **Step 1 is the true bottleneck** (`PjTA_WT` `0.517` on `CGCG`; `PjTA M419Q` `0.229` / `OaTA_WT` `0.201` on `HHHH`).

---

## 4. Specific Questions for Your Review

1. **Modeling Caveats & Failure Modes:**
   - `p_NAC` evaluates catalytic pre-organization in Boltz-2 holo-homodimers, not $k_{\text{cat}}/K_M$, substrate/product inhibition, or inverse-direction $\text{NH}_4^+$ equilibrium shift.
   - In `OaTA_WT × PA66_CG`, 2/5 models are clash-free NACs (`2.69–2.89 Å`) while 3/5 sit overly tight against `LLP287` (`<1.8 Å`). Does that change how you'd weight `OaTA_WT` vs. `PjTA W58A` (`4/5` clash-free at `3.29 Å`)?
   - `LE-AmDH-v11 + M329A/Y238A` stacks 2 new mutations onto wet-lab-validated `V130A/F173A` (4× Ala total); we included the evolutionarily conservative polar backup `M329S/Y238S` (`M329S` LLR = `−0.05`). Would you test both?
2. **Route & Downstream Ligation Trade-Off:**
   - Functionalizing `PA66_CG` → `HO-CG` is cleanest for `-NH₂ → -OH`, but shifts selectivity to the downstream `HO-CG + H₂N-CG` ligation step (avoiding `CG + CG` self-condensation). Is that preferable to tackling Step 1 directly on `PA66_CGCG` / `PA6_HHHH`?
3. **Priority Construct List for Wet-Lab Validation:**
   - Which 4–6 enzymes from [`EXPERIMENTAL_SHORTLIST.md`](EXPERIMENTAL_SHORTLIST.md) make the best first wave for initial expression and activity screening?
