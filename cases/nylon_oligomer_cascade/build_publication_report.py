#!/usr/bin/env python3
"""Build a concise, publication-grade, figure-driven self-contained HTML report
for the Inverse Nylon Oligomer Cascade (-NH2 -> -OH) co-design campaign.

Design principle: Let the 10 visually verified figures speak for themselves.
Keep main-body prose minimal (scannable executive cards + compact champion table),
and tuck full screening/audit tables into collapsible <details> appendices.
"""
from __future__ import annotations

import base64
import datetime
import json
from pathlib import Path

ROOT = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign")
CASE = ROOT / "cases/nylon_oligomer_cascade"
FIGS = CASE / "figures"
RES = CASE / "results"
OUT_HTML = CASE / "nylon_codesign_report.html"


def img_uri(fname: str) -> str:
    p = FIGS / fname
    if not p.exists():
        raise FileNotFoundError(f"Missing figure: {p}")
    return "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode("ascii")


def load_json(rel: str) -> list[dict]:
    p = RES / rel
    return json.loads(p.read_text()) if p.exists() else []


def build_html() -> str:
    now = datetime.datetime.now().strftime("%Y-%m-%d")

    # Load Track B + Batch 9 tables for collapsible appendix
    trackB_rows = []
    for p in sorted(RES.glob("rolling_step2_trackB_batch*/*summary.json")):
        for r in json.loads(p.read_text()):
            r["_batch"] = p.parent.name.replace("rolling_step2_trackB_", "")
            trackB_rows.append(r)

    b9_rows = load_json("rolling_batch9_fair_route_matrix/rolling_batch9_fair_routes_summary.json")

    tb_trs = "\n".join(
        f"<tr><td><code>{r.get('pair_id','')}</code></td><td>{r.get('cofactor','')}</td>"
        f"<td>{r.get('dist_mean_A','—')} Å (min {r.get('dist_min_A','—')}, {r.get('n_nac_4A',0)}/5)</td>"
        f"<td>{r.get('angle_mean_deg','—')}°</td>"
        f"<td><b>{r.get('p_nac_mean','—')}</b> (max {r.get('p_nac_max','—')})</td>"
        f"<td>{r.get('ligand_iptm','—')}</td></tr>"
        for r in trackB_rows
    )

    b9_trs = "\n".join(
        f"<tr><td><code>{r['enzyme']}</code></td><td><code>{r['substrate']}</code></td>"
        f"<td>{r['mean_dist']} Å (min {r['min_dist']}, {r['n_le_4A']}/5)</td>"
        f"<td>{r.get('mean_angle', str(r.get('n_head_first','—')) + '/5 HF')}</td>"
        f"<td><b>{r['mean_p_nac']}</b> (max {r['max_p_nac']})</td>"
        f"<td>{r.get('mean_ligand_iptm','—')}</td></tr>"
        for r in b9_rows
    )

    gallery = [
        (
            "Fig. 3 · Step 1 ω-TA Gatekeeper Relief (PjTA WT vs. W58A, LLP287 Dimer)",
            "pjta_wt_vs_w58a_contacts.png",
            "W58A deletes the Trp58.NE1 H-bond trap (2.32 Å to −COO⁻), flipping PA66_CG 180° head-first to 3.29 Å from LLP287 C4' (p_NAC = 0.798, LLR −2.81).",
        ),
        (
            "Fig. 4 · Step 1 Newest Champions (OaTA_WT Zero-Mutation & LE-AmDH-v11 + M329A/Y238A Dimer)",
            "step1_oata_wt_and_le_amdh_y238a_contacts.png",
            "Left: OaTA_WT (5GHF, 0 mutations) binds PA66_CG head-first (2.69 Å, p_NAC = 0.907) via partner Thr324/Leu57. Right: LE-AmDH-v11 + M329A/Y238A locks all 4 anchors (His181, Ala131, Gly158, native Arg242···COO⁻) for a 16× dimer jump (p_NAC = 0.601).",
        ),
        (
            "Fig. 5 · Step 1 AmDH Discovery & Bottleneck Progression (LysEDH WT → LE-AmDH-v11 → +M329A)",
            "le_amdh_v11_vs_m329a_contacts.png",
            "Structure-guided M329A (LLR −1.26, lowest risk) clears the Met329 thioether wall on top of wet-lab-proven V130A/F173A (Tseliou et al., Nat. Commun. 2019 — 3-for-3 convergence on Arg242, V130A, and V130G).",
        ),
        (
            "Fig. 6 · Step 2 Engineered NADH-ADH (HtADH WT vs. W49R/I285R Dimer, In-House Plasmid)",
            "htadh_wt_vs_w49r_i285r_contacts.png",
            "W49R/I285R replaces the apolar Trp49/Ile285 pinch with a bidentate positive clamp (Arg285···COO⁻ 2.41 Å, Arg49···amide 2.30 Å; p_NAC = 0.751).",
        ),
        (
            "Fig. 7 · Step 2 Track B Metal-Free SDR Champion (LbADH_WT, 1ZK4, Zero Mutations)",
            "step2_trackB_lbadh_wt_contacts.png",
            "Industrial metal-free SDR workhorse hits p_NAC = 0.975 (PA66_CG_ald, 108.5°) and 0.798 (PA6_HHHH_ald) out-of-the-box via Ser143/Tyr156 triad + native Asn96 amide/COO⁻ H-bond.",
        ),
        (
            "Fig. 8 · Step 2 Track B Thermophilic NADH Champions (GkADH368_WT & GkSDR287_WT, Zero Mutations)",
            "step2_trackB_gkadh368_gksdr287_contacts.png",
            "Left: G. kaustophilus GkADH368_WT (Q5KW77) is #1 overall on PA6_HHHH_ald (p_NAC = 0.850, 5/5). Right: GkSDR287_WT (Q5L232) is our first thermophilic metal-free NADH-SDR (0.608 on PA66_CG_ald).",
        ),
        (
            "Fig. 9 · Step 2 Track A Wild-Type Holo-Dimers (Ahr_WT & Hyperthermophilic SsADH_WT)",
            "step2_wt_holo_dimers_ahr_ssadh.png",
            "Left: E. coli Ahr_WT (7BU2, 0.735 on PA66_CG_ald). Right: Hyperthermophilic archaeal SsADH_WT (1JVB, Tm > 85 °C, NADH) — pan-tetramer WT champion (PA66_CGCG = 0.768, PA6_HHHH = 0.676).",
        ),
    ]

    gallery_html = "\n".join(
        f"""<figure class="fig-card">
          <div class="fig-title">{title}</div>
          <img src="{img_uri(fname)}" alt="{title}" loading="lazy"/>
          <figcaption>{cap}</figcaption>
        </figure>"""
        for title, fname, cap in gallery
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Enzyme–Substrate Co-Design: Inverse Nylon Oligomer Cascade (−NH₂ → −OH)</title>
<style>
  :root {{
    --bg: #ffffff; --ink: #0f172a; --muted: #475569; --line: #e2e8f0;
    --accent: #1d4ed8; --green: #059669; --purple: #7c3aed; --soft: #f8fafc;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    color: var(--ink); background: var(--bg); margin: 0; padding: 0; line-height: 1.5;
  }}
  .wrap {{ max-width: 1240px; margin: 0 auto; padding: 28px 24px 64px; }}
  header {{
    border-bottom: 2px solid var(--ink); padding-bottom: 16px; margin-bottom: 24px;
    display: flex; justify-content: space-between; align-items: flex-end; flex-wrap: wrap; gap: 12px;
  }}
  header h1 {{ margin: 0; font-size: 1.75rem; letter-spacing: -0.02em; }}
  header .sub {{ color: var(--muted); font-size: 0.95rem; margin-top: 4px; }}
  .pill {{ display: inline-block; padding: 3px 10px; border-radius: 999px; font-size: 0.78rem; font-weight: 700; background: #eff6ff; color: var(--accent); border: 1px solid #bfdbfe; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 14px; margin: 20px 0 26px; }}
  @media (max-width: 900px) {{ .kpi-grid {{ grid-template-columns: repeat(2, 1fr); }} }}
  .kpi {{
    background: var(--soft); border: 1px solid var(--line); border-radius: 10px; padding: 14px 16px;
    border-top: 3px solid var(--accent);
  }}
  .kpi.g {{ border-top-color: var(--green); }}
  .kpi.p {{ border-top-color: var(--purple); }}
  .kpi.o {{ border-top-color: #d97706; }}
  .kpi .k {{ font-size: 0.76rem; text-transform: uppercase; letter-spacing: 0.05em; color: var(--muted); font-weight: 700; }}
  .kpi .v {{ font-size: 1.35rem; font-weight: 800; margin: 4px 0; }}
  .kpi .d {{ font-size: 0.82rem; color: var(--muted); }}
  h2 {{ font-size: 1.28rem; margin: 34px 0 12px; padding-bottom: 6px; border-bottom: 1px solid var(--line); color: var(--ink); }}
  .fig-card {{
    margin: 18px 0 24px; padding: 14px; border: 1px solid var(--line); border-radius: 10px; background: #fff;
    box-shadow: 0 1px 3px rgba(15, 23, 42, 0.04);
  }}
  .fig-title {{ font-weight: 700; font-size: 0.98rem; margin-bottom: 10px; color: var(--ink); }}
  .fig-card img {{ width: 100%; height: auto; display: block; border-radius: 6px; border: 1px solid #f1f5f9; }}
  figcaption {{ font-size: 0.88rem; color: var(--muted); margin-top: 9px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.86rem; margin: 12px 0 20px; }}
  th, td {{ padding: 8px 10px; border-bottom: 1px solid var(--line); text-align: left; vertical-align: top; }}
  th {{ background: var(--soft); font-weight: 700; color: var(--ink); border-top: 1px solid var(--line); }}
  tr:hover td {{ background: #f8fafc; }}
  code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 4px; font-size: 0.84em; }}
  .tag {{ display: inline-block; padding: 1px 7px; border-radius: 4px; font-size: 0.75rem; font-weight: 700; }}
  .tag-wt {{ background: #dcfce7; color: #166534; }}
  .tag-eng {{ background: #dbeafe; color: #1e40af; }}
  .tag-ctrl {{ background: #f1f5f9; color: #475569; }}
  details {{ margin: 14px 0; border: 1px solid var(--line); border-radius: 8px; padding: 10px 14px; background: var(--soft); }}
  summary {{ cursor: pointer; font-weight: 700; font-size: 0.94rem; color: var(--accent); }}
  .two-col {{ display: grid; grid-template-columns: 1fr 1fr; gap: 18px; }}
  @media (max-width: 900px) {{ .two-col {{ grid-template-columns: 1fr; }} }}
  .callout {{ background: #fffbeb; border-left: 4px solid #d97706; padding: 12px 16px; border-radius: 6px; font-size: 0.9rem; margin: 16px 0; }}
</style>
</head>
<body>
<div class="wrap">

<header>
  <div>
    <h1>Inverse Nylon Oligomer Cascade (−NH₂ → −OH): Enzyme–Substrate Co-Design</h1>
    <div class="sub">Holo-Homodimer Boltz-2 Structural Campaign · Systematic Discovery + 3D Contact Engineering · {now}</div>
  </div>
  <div><span class="pill">p_NAC Benchmark: ρ = +0.84 (p = 0.0043)</span></div>
</header>

<!-- Executive KPIs -->
<div class="kpi-grid">
  <div class="kpi p">
    <div class="k">#1 Zero-Mutation WT (PA66_CG)</div>
    <div class="v">p<sub>cascade</sub> = 0.884</div>
    <div class="d"><code>OaTA_WT</code> (0.907) × <code>LbADH_WT</code> (0.975, metal-free SDR)</div>
  </div>
  <div class="kpi">
    <div class="k">#1 Closed-Loop ω-TA + AlaDH</div>
    <div class="v">p<sub>cascade</sub> = 0.681 / 0.599</div>
    <div class="d"><code>OaTA_WT</code> / <code>PjTA W58A</code> × <code>HtADH W49R/I285R</code> (NADH)</div>
  </div>
  <div class="kpi g">
    <div class="k">#1 Redox-Self-Sufficient AmDH</div>
    <div class="v">p<sub>cascade</sub> = 0.451</div>
    <div class="d"><code>LE-AmDH-v11+M329A/Y238A</code> (0.601) × <code>HtADH</code> (zero pyruvate)</div>
  </div>
  <div class="kpi o">
    <div class="k">In-House Neg. Control Confirmed</div>
    <div class="v">p<sub>NAC</sub> = 0.000</div>
    <div class="d"><code>Ch1-AmDH WT/+</code> &amp; all 8 WT AmDHs fail on oligomers</div>
  </div>
</div>

<!-- Figure 1 -->
<h2>1. Fair 4-Route Comparison &amp; Substrate Scope</h2>
<figure class="fig-card">
  <div class="fig-title">Fig. 1 · Stacked Holo-Homodimer Cascade Ranking Across All 4 Routes &amp; Enzyme × Oligomer Matrix</div>
  <img src="{img_uri('fig1_fair_route_matrix.png')}" alt="Fair 4-Route Comparison and Heatmap"/>
  <figcaption><b>Takeaway:</b> <code>PA66_CG</code> (circular-by-design diad, MW 244, cLogP −0.78, <i>in vivo</i>–ready) dominates all three cascade architectures. On tetramers (<code>PA66_CGCG</code>, <code>PA6_HHHH</code>, <i>in vitro</i> 50–65 °C), Step 2 is solved by zero-mutation thermophilic WT ADHs (<code>GkADH368_WT</code> 0.850, <code>ArChnD_WT</code> 0.816, <code>SsADH_WT</code> 0.768), while Step 1 is the true bottleneck. All scores: Boltz-2 (200 steps × 5 samples) in native holo-homodimers with covalent <code>LLP</code> / exact cofactors.</figcaption>
</figure>

<!-- Figure 2 -->
<h2>2. Cascade Regeneration Architectures &amp; Process Co-Design</h2>
<figure class="fig-card">
  <div class="fig-title">Fig. 2 · Three Closed-Loop Cascade Architectures, Hemiacetal Avoidance &amp; Process Trade-Offs</div>
  <img src="{img_uri('fig2_cascade_architectures_and_process.png')}" alt="Cascade Architectures and Process Co-Design"/>
  <figcaption><b>Key biochemical distinction:</b> Coupling ω-TA with <b>L-alanine dehydrogenase (AlaDH)</b> closes BOTH the pyruvate and NADH loops (Architecture B), directly favoring our NADH Step 2 champions. Unlike small C4/C5 diols (Green Chem. 2025), nylon oligomer ω-aldehydes terminate in −COO⁻ and cannot cyclize into unreactive lactols.</figcaption>
</figure>

<!-- Compact Champion Table -->
<h2>3. Ready-to-Test Experimental Shortlist (Diverse, Holo-Oligomer-Verified)</h2>
<table>
  <thead>
    <tr><th>Step / Role</th><th>Enzyme (Source)</th><th>Status</th><th>Discovery Track</th><th>Cofactor</th><th>Best Substrate(s) &amp; Holo-Dimer p<sub>NAC</sub></th></tr>
  </thead>
  <tbody>
    <tr><td><b>Step 1 · #1 WT ω-TA</b></td><td><b><code>OaTA_WT</code></b> (<i>O. anthropi</i>, 5GHF)</td><td><span class="tag tag-wt">0 mut</span></td><td>Step 1 Discovery (#4)</td><td>PLP (LLP287)</td><td><code>PA66_CG</code> <b>0.907</b> · <code>PA6_HH</code> <b>0.656</b></td></tr>
    <tr><td><b>Step 1 · #1 Eng. ω-TA</b></td><td><b><code>PjTA W58A</code></b> (<i>P. jessenii</i>, 6TB1)</td><td><span class="tag tag-eng">1 mut</span></td><td>Phase 1 + 3D Codesign</td><td>PLP (LLP287)</td><td><code>PA66_CG</code> <b>0.798</b> · <code>PA6_HH</code> <b>0.687</b></td></tr>
    <tr><td><b>Step 1 · Redox-Neutral AmDH</b></td><td><b><code>LE-AmDH-v11 + M329A/Y238A</code></b> (<i>G. stearotherm.</i>)</td><td><span class="tag tag-eng">4 mut</span></td><td>Step 1 Discovery + 3D</td><td><b>NAD⁺</b> (0 pyr)</td><td><code>PA66_CG</code> <b>0.601</b> (polar backup <code>M329S/Y238S</code> 0.416)</td></tr>
    <tr><td><b>Step 1 · Tetrad ω-TA</b></td><td><b><code>PjTA_WT</code></b> (<i>P. jessenii</i>, 6TB1)</td><td><span class="tag tag-wt">0 mut</span></td><td>Phase 1 + Stage 2</td><td>PLP (LLP287)</td><td><code>PA66_CGCG</code> <b>0.517</b></td></tr>
    <tr><td><b>Step 2 · #1 WT Metal-Free SDR</b></td><td><b><code>LbADH_WT</code></b> (<i>L. brevis</i>, 1ZK4)</td><td><span class="tag tag-wt">0 mut</span></td><td>Step 2 Track B</td><td>NADPH</td><td><code>PA66_CG</code> <b>0.975</b> · <code>PA6_HHHH</code> <b>0.798</b> · <code>PA6_HH</code> <b>0.499</b></td></tr>
    <tr><td><b>Step 2 · #1 WT PA6_HHHH</b></td><td><b><code>GkADH368_WT</code></b> (<i>G. kaustophilus</i>, Q5KW77)</td><td><span class="tag tag-wt">0 mut</span></td><td>Step 2 Track B</td><td><b>NADH</b></td><td><code>PA6_HHHH</code> <b>0.850</b> (Tm thermophilic)</td></tr>
    <tr><td><b>Step 2 · In-House Plasmid</b></td><td><b><code>HtADH W49R/I285R</code></b> / <b><code>W49R/V51Q</code></b> (1RJW)</td><td><span class="tag tag-eng">2 mut</span></td><td>Phase 1 + 3D Codesign</td><td><b>NADH</b></td><td><code>PA66_CG</code> <b>0.751</b> · <code>PA66_CGCG</code> <b>0.724</b> · <code>PA6_HH</code> <b>0.487</b></td></tr>
    <tr><td><b>Step 2 · WT Pan-Tetramer</b></td><td><b><code>SsADH_WT</code></b> (<i>S. solfataricus</i>, 1JVB, Tm &gt; 85 °C)</td><td><span class="tag tag-wt">0 mut</span></td><td>Step 2 Track A</td><td><b>NADH</b></td><td><code>PA66_CGCG</code> <b>0.768</b> · <code>PA6_HHHH</code> <b>0.676</b></td></tr>
    <tr><td><b>Step 2 · WT Native 6-OH-Hex</b></td><td><b><code>ArChnD_WT</code></b> (Q84H90) / <b><code>ChnD_WT</code></b> (C0STX5)</td><td><span class="tag tag-wt">0 mut</span></td><td>Step 2 Track B</td><td><b>NADH</b></td><td><code>PA6_HHHH</code> <b>0.816</b> / <code>CGCG</code> <b>0.601</b></td></tr>
    <tr><td><b>Step 2 · WT Thermophilic SDR</b></td><td><b><code>GkSDR287_WT</code></b> (<i>G. kaustophilus</i>, Q5L232)</td><td><span class="tag tag-wt">0 mut</span></td><td>Step 2 Track B</td><td><b>NADH</b></td><td><code>PA66_CG</code> <b>0.608</b> · <code>PA6_HHHH</code> <b>0.554</b> (metal-free!)</td></tr>
    <tr><td><b>Step 2 · WT Diad Specialist</b></td><td><b><code>Ahr_WT</code></b> (<i>E. coli</i>, 7BU2)</td><td><span class="tag tag-wt">0 mut</span></td><td>Step 2 Track A</td><td>NADPH</td><td><code>PA66_CG</code> <b>0.735</b></td></tr>
    <tr><td><b>Negative Control</b></td><td><code>Ch1-AmDH WT / AmDH+</code> (Green Chem. 2025)</td><td><span class="tag tag-ctrl">Ctrl</span></td><td>In-house baseline</td><td>NAD⁺</td><td><code>PA66_CG</code> / <code>PA6_HHHH</code> / <code>PA66_CGCG</code> <b>0.000</b></td></tr>
  </tbody>
</table>

<div class="callout">
  <b>Honest Caveats &amp; Staged Wet-Lab Assay Ladder (January Postbac):</b>
  (1) <i>Boltz-2 p<sub>NAC</sub> measures catalytic pre-organization, not k<sub>cat</sub>/K<sub>M</sub> or product inhibition</i> — in <code>OaTA_WT</code>, 2/5 models are clash-free NACs (2.69–2.89 Å) while 3/5 push −NH₂ overly close to LLP287.
  (2) <i>Bioprospecting vs. De Novo Design split</i>: all 8 WT AmDHs scored 0.000; <code>LE-AmDH-v11+M329A/Y238A</code> is a 4-mutant pocket redesign specific to <code>PA66_CG</code> (confirming Josh's note that AmDHs are the prime target for de novo design).
  (3) <i>Assay ladder</i>: Start with <code>Ch1-AmDH+</code> (neg. ctrl) + <code>PA6_H</code> monomer → <code>PA66_CG</code> diad (<code>OaTA_WT</code> / <code>PjTA W58A</code> × <code>LbADH_WT</code> / <code>HtADH W49R/I285R</code>) → <code>LE-AmDH-v11+M329A/Y238A</code> redox-neutral test → 50–65 °C <i>in vitro</i> tetramer screen.
</div>

<!-- 3D Structural Gallery -->
<h2>4. Publication-Grade 3D Local-Contact Rationalization (All Visually Verified)</h2>
{gallery_html}

<!-- Collapsible Appendices -->
<h2>5. Appendices &amp; Complete Screening Audit</h2>

<details>
  <summary>Appendix A · Batch 9 Fair 4-Route Matrix (11 Holo-Homodimer Complexes)</summary>
  <table>
    <thead><tr><th>Enzyme (Holo-Dimer)</th><th>Substrate</th><th>Mean Dist (min, ≤4 Å)</th><th>Angle / HF</th><th>Mean p<sub>NAC</sub> (max)</th><th>ligand_ipTM</th></tr></thead>
    <tbody>{b9_trs}</tbody>
  </table>
</details>

<details>
  <summary>Appendix B · Step 2 Track B (<code>enzyme_discovery_agent</code>, 3M Tokens, 46 Ranked Leads — {len(trackB_rows)} Modeled Runs)</summary>
  <table>
    <thead><tr><th>Complex (Native Holo-Homodimer)</th><th>Cofactor</th><th>Mean C4N···C<sub>ald</sub> (min, ≤4 Å)</th><th>Angle</th><th>Mean p<sub>NAC</sub> (max)</th><th>ligand_ipTM</th></tr></thead>
    <tbody>{tb_trs}</tbody>
  </table>
</details>

<details>
  <summary>Appendix C · Validation, Oligomeric States &amp; Conservation Summary</summary>
  <div class="two-col">
    <div>
      <h4>Retrospective &amp; Wet-Lab Convergence</h4>
      <ul>
        <li><b>Valentino et al. (<i>Green Chem.</i> 2025):</b> Continuous <code>p_NAC</code> correlates with 9 Ch1-AmDH variants at <b>Spearman ρ = +0.84 (p = 0.0043)</b> vs. ligand_ipTM ρ = −0.11.</li>
        <li><b>Tseliou et al. (<i>Nat. Commun.</i> 2019):</b> 3-for-3 match on LysEDH: native <code>Arg242···COO⁻</code> anchor, <code>F173A → V130A/F173A</code> progression, and <code>V130G</code> loss of orientational control.</li>
        <li><b>Covalent LLP287 Verification:</b> Replacing non-covalent PLP with exact Lys287→<code>LLP</code> caught the <code>PA6_HHHH</code> drop-off (0.853 → 0.229) while confirming <code>PA66_CG</code> (0.798).</li>
      </ul>
    </div>
    <div>
      <h4>Oligomeric-State &amp; Conservation Audit</h4>
      <ul>
        <li><b>PDB Assembly 1 + UniProt SUBUNIT:</b> All ω-TAs modeled as obligate <code>2×LLP</code> homodimers; all Zn-MDRs, SDRs, Group III ADHs, and LE-AmDH verified in native catalytic holo-homodimers.</li>
        <li><b>MSA PSSM Conservation (1,900–8,090 homologs):</b> <code>PjTA W58A</code> (−2.81), <code>LE-AmDH M329A</code> (−1.26) / <code>Y238A</code> (−1.70) / <code>M329S</code> (−0.05), and <code>ADHA Y54S/A273R</code> (−2.41/−0.68) carry low–moderate risk; <code>HtADH I285R</code> (−4.88) / <code>V51Q</code> (−4.28) are buffered by HtADH's thermophilic scaffold.</li>
      </ul>
    </div>
  </div>
</details>

</div>
</body>
</html>
"""


def main():
    html = build_html()
    OUT_HTML.write_text(html)
    print(f"Wrote publication-grade concise HTML: {OUT_HTML} ({OUT_HTML.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
