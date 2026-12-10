# Reviewer Handoff & Peer-Review Remediation Guide

This document summarizes our peer-review remediation (Unified v2.0 rescoring, annotation corrections, and data-driven reporting) and points reviewers directly to the updated deliverables.

---

## 1. Point-by-Point Remediation of Peer-Review Findings

| Review Finding | Action Taken | Tracked Artifact |
|---|---|---|
| **Inconsistent scoring equations across batches** (`3.2/0.6/110°±27.5°` vs. `3.5/0.5/107°±18°`) | Replaced with single versioned equation per mechanism (`rescore_unified.py`, **v2.0**) + alt-scorer sensitivity + leave-one-out (`LOO`) range across all 243 saved poses | [`rescore_unified.py`](rescore_unified.py), [`data/unified_summary.json`](data/unified_summary.json) |
| **Unreported steric clashes in `PjTA W58A` & `OaTA_WT` (and `SsADH` on `CGCG`)** | Added full heavy-atom nonbonded clash audit (`< 2.0 Å` zeroed, exact worst pair logged, full `n` in denominator). Confirmed both `OaTA_WT` (CF `0.40`, 2/5 cf) and `PjTA W58A` (CF `0.17`, 2/5 cf, 1/5 ≤4 Å) clash with `LLP.NZ` in 3/5 poses → test both side-by-side; caught `SsADH` on `CGCG` dropping from raw `0.75` to CF `0.19` (4/5 clashes) | [`data/unified_pose_table.csv`](data/unified_pose_table.csv), Fig. 1A |
| **`LbADH` mislabeled as "metal-free" & native dimer** | Corrected everywhere: `LbADH` (`Q84EX5`, `1ZK4`) is a **solution homotetramer requiring `Mg²⁺` or `Mn²⁺`** (coordinated by C-terminal carboxylates; do not add a C-terminal tag). Current Boltz-2 model explicitly labeled as dimer approx lacking `Mg²⁺` | [`EXPERIMENTAL_SHORTLIST.md`](EXPERIMENTAL_SHORTLIST.md), Fig. 1, Fig. 2, HTML |
| **`GkADH368` vs `LbADH` rank reversal under unified scorer** | Dropped exclusive `#1 HHHH winner` label (`GkADH368` raw `0.781` / CF `0.595` vs. `LbADH` CF `0.785`). Restored 5/5 clash-free **`ChnD_WT`** (`C0STX5`, `PA6_HHHH` CF `0.52`, `CGCG` CF `0.45`) and flagged `Q84H78` (24 diffs) for pocket check | [`EXPERIMENTAL_SHORTLIST.md`](EXPERIMENTAL_SHORTLIST.md) |
| **Tied `LE-AmDH-v11 + M329A/V156A` omitted & `Ch1-AmDH+` overclaimed** | Restored `M329A/V156A` (CF `0.61`, 5/5 cf) alongside `M329A/Y238A` (CF `0.71`, 5/5 cf) and `LE-AmDH-v11` parent (`0.17`); narrowed `Ch1-AmDH+` to low-scoring comparator (monomer `PA6_HH` = `0.01`, not a blank replacement) | Fig. 1A, HTML, Shortlist |
| **Hardcoded stale KPIs & uncalibrated `p_cascade` products** | Removed multiplied `p_cascade` scores; rebuilt Fig. 1 and `nylon_codesign_report.html` strictly from tracked `data/unified_summary.json` & `unified_pose_table.csv` (fails fast if missing); narrowed Valentino 2025 benchmark and Fig. 2 process claims | [`make_publication_figures.py`](make_publication_figures.py), [`build_publication_report.py`](build_publication_report.py) |

---

## 2. Key Deliverables to Inspect

1. **Data-Driven Self-Contained HTML Report (v2.0):** [`nylon_codesign_report.html`](nylon_codesign_report.html) *(Conditional Go verdict, Figs. 1–9, full 51-pair unified summary in Appendix A, per-pose clash audit in Appendix B).*
2. **Tracked Pose-Level & Summary Data:** [`data/unified_pose_table.csv`](data/unified_pose_table.csv) (243 poses) & [`data/unified_summary.json`](data/unified_summary.json) (51 pairs).
3. **Updated Shortlist & Gated Assay Plan:** [`EXPERIMENTAL_SHORTLIST.md`](EXPERIMENTAL_SHORTLIST.md) (4-construct purified `PA66_CG` first wave + Gate 0–3 analytical/assay plan).
4. **Full Discovery Bookkeeping Audit:** [`CANDIDATE_SELECTION_AUDIT.md`](CANDIDATE_SELECTION_AUDIT.md) (all 7 Step 1 + 46 Step 2 Track B ranked leads).
