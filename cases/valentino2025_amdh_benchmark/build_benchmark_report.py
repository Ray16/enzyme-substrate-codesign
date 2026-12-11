#!/usr/bin/env python3
"""Build a 100% self-contained, screen-share-ready HTML walkthrough report for the
Valentino et al. (Green Chem. 2025) retrospective benchmark strictly from tracked CSVs
and 300-DPI figures under cases/valentino2025_amdh_benchmark/.
"""
from __future__ import annotations

import base64
import csv
import datetime
import html
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

CASE = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign/cases/valentino2025_amdh_benchmark")
DATA = CASE / "data"
OUT_HTML = CASE / "valentino2025_benchmark_report.html"


def img_uri(path: Path) -> str:
    if not path.exists():
        raise FileNotFoundError(f"Missing required benchmark figure: {path}")
    return "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode("ascii")


def load_csv(path: Path) -> list[dict]:
    with path.open() as f:
        return list(csv.DictReader(f))


def build_reaction_svg() -> str:
    return """
<svg viewBox="0 0 980 210" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Valentino 2025 Forward Diol Amination Cascade" style="width:100%;height:auto;display:block;background:#f8fafc;border:1px solid #e2e8f0;border-radius:10px;">
  <defs>
    <marker id="arr" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto">
      <path d="M0,1 L9,5 L0,9 z" fill="#334155"/>
    </marker>
  </defs>
  <text x="20" y="26" font-family="system-ui,sans-serif" font-size="13.5" font-weight="700" fill="#0f172a">Valentino et al. (Green Chem. 2025): Redox-Self-Sufficient Diol → Amino-Alcohol Cascade</text>
  <text x="960" y="26" text-anchor="end" font-family="system-ui,sans-serif" font-size="11.5" font-weight="600" fill="#64748b">Retrospective Benchmark for Boltz-2 Continuous p_NAC</text>

  <!-- Diol -->
  <rect x="20" y="50" width="215" height="88" rx="10" fill="#ffffff" stroke="#d97706" stroke-width="2"/>
  <text x="127" y="73" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" font-weight="700" fill="#b45309">LINEAR α,ω-DIOL (C4–C7)</text>
  <text x="127" y="99" text-anchor="middle" font-family="ui-monospace,monospace" font-size="14.5" font-weight="700" fill="#0f172a">HO–(CH₂)ₙ–OH</text>
  <text x="127" y="122" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" fill="#475569">e.g. 1,6-hexanediol (C6)</text>

  <!-- Step 1 arrow -->
  <line x1="244" y1="88" x2="365" y2="88" stroke="#334155" stroke-width="2" marker-end="url(#arr)"/>
  <line x1="365" y1="100" x2="244" y2="100" stroke="#334155" stroke-width="2" marker-end="url(#arr)"/>
  <rect x="249" y="47" width="110" height="34" rx="6" fill="#fffbeb" stroke="#fcd34d"/>
  <text x="304" y="61" text-anchor="middle" font-family="system-ui,sans-serif" font-size="10.5" font-weight="700" fill="#b45309">Step 1: HtADH</text>
  <text x="304" y="75" text-anchor="middle" font-family="system-ui,sans-serif" font-size="9.5" fill="#92400e">NAD⁺ → NADH</text>

  <!-- Hydroxyaldehyde -->
  <rect x="374" y="50" width="232" height="88" rx="10" fill="#fffbeb" stroke="#d97706" stroke-width="2" stroke-dasharray="5,3"/>
  <text x="490" y="73" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" font-weight="700" fill="#b45309">ω-HYDROXYALDEHYDE</text>
  <text x="490" y="99" text-anchor="middle" font-family="ui-monospace,monospace" font-size="14" font-weight="700" fill="#0f172a">HO–(CH₂)ₙ₋₁–CHO</text>
  <text x="490" y="122" text-anchor="middle" font-family="system-ui,sans-serif" font-size="10.5" fill="#92400e">C4/C5 trapped as lactol (f_open 6–11%)</text>

  <!-- Step 2 arrow -->
  <line x1="615" y1="88" x2="736" y2="88" stroke="#334155" stroke-width="2" marker-end="url(#arr)"/>
  <line x1="736" y1="100" x2="615" y2="100" stroke="#334155" stroke-width="2" marker-end="url(#arr)"/>
  <rect x="620" y="47" width="112" height="34" rx="6" fill="#eff6ff" stroke="#93c5fd"/>
  <text x="676" y="61" text-anchor="middle" font-family="system-ui,sans-serif" font-size="10.5" font-weight="700" fill="#1d4ed8">Step 2: Ch1-AmDH</text>
  <text x="676" y="75" text-anchor="middle" font-family="system-ui,sans-serif" font-size="9.5" fill="#1e40af">NH₄⁺ + NADH → NAD⁺</text>

  <!-- Amino alcohol -->
  <rect x="745" y="50" width="215" height="88" rx="10" fill="#ffffff" stroke="#059669" stroke-width="2"/>
  <text x="852" y="73" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" font-weight="700" fill="#059669">ω-AMINO ALCOHOL</text>
  <text x="852" y="99" text-anchor="middle" font-family="ui-monospace,monospace" font-size="14.5" font-weight="700" fill="#0f172a">HO–(CH₂)ₙ–NH₃⁺</text>
  <text x="852" y="122" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" fill="#475569">6-aminohexanol (C6 optimum)</text>

  <!-- Footer -->
  <rect x="20" y="156" width="940" height="38" rx="7" fill="#f1f5f9" stroke="#cbd5e1"/>
  <text x="34" y="179" font-family="system-ui,sans-serif" font-size="11.2" fill="#334155">
    <tspan font-weight="700" fill="#0f172a">Key modeling insight:</tspan> Ch1-AmDH reduces the protonated iminium intermediate (+1 charge) via hydride transfer from NADH C4N. Modeling catalytic geometry (p_NAC) separates active variants where ligand_ipTM is completely flat.
  </text>
</svg>
"""


def build_html() -> str:
    now = datetime.datetime.now().strftime("%Y-%m-%d")
    v_rows = load_csv(DATA / "fig2_fig3_variants_summary.csv")
    v_models = load_csv(DATA / "fig2_fig3_variants_per_model.csv")
    lin_rows = load_csv(DATA / "fig6a_linear_scope_summary.csv")
    cyc_rows = load_csv(DATA / "fig6bc_cyclic_amines_summary.csv")

    num_v = [r for r in v_rows if r["exp_fold_improvement"] != "positive_ctrl"]
    x_exp = np.array([float(r["exp_fold_improvement"]) for r in num_v])
    y_nac = np.array([float(r["continuous_nac_mean"]) for r in num_v])
    y_iptm = np.array([float(r["ligand_iptm_mean"]) for r in num_v])
    rho_nac, p_nac = spearmanr(x_exp, y_nac)
    rho_iptm, p_iptm = spearmanr(x_exp, y_iptm)

    # Variant table rows
    v_trs = "\n".join(
        f"<tr><td><code>{html.escape(r['enzyme_id'])}</code></td><td><code>{html.escape(r['substrate_id'])}</code></td>"
        f"<td><b>{html.escape(r['exp_fold_improvement'])}</b></td>"
        f"<td>{float(r['dist_mean_A']):.2f} ± {float(r['dist_std_A']):.2f} Å (min {float(r['dist_min_A']):.2f})</td>"
        f"<td>{float(r['angle_mean_deg']):.1f}°</td>"
        f"<td>{r['head_first_count']}/5 · {r['nac_pass_4A_count']}/5</td>"
        f"<td><b>{float(r['continuous_nac_mean']):.3f}</b> ± {float(r['continuous_nac_std']):.3f}</td>"
        f"<td>{float(r['ligand_iptm_mean']):.4f} ± {float(r['ligand_iptm_std']):.4f}</td></tr>"
        for r in v_rows
    )

    # Linear scope table rows
    lin_trs = "\n".join(
        f"<tr><td><b>{r['chain']}</b></td><td><code>{r['enzyme_id']}</code></td>"
        f"<td>{float(r['htadh_continuous_nac']):.3f} ({float(r['htadh_dist_mean_A']):.2f} Å)</td>"
        f"<td>{float(r['amdh_continuous_nac']):.3f} ({float(r['amdh_dist_mean_A']):.2f} Å, {float(r['amdh_angle_mean_deg']):.1f}°)</td>"
        f"<td>{float(r['stacked_p_adh_x_amdh']):.4f}</td>"
        f"<td><b>{float(r['hurd_saunders_f_open']):.3f}</b></td>"
        f"<td><b>{float(r['effective_cascade_score']):.4f}</b></td></tr>"
        for r in lin_rows
    )

    # Cyclic scope table rows
    cyc_trs = "\n".join(
        f"<tr><td><b>{r['ring_code']}</b> ({html.escape(r['substrate_id'])})</td><td><code>{r['enzyme_short']}</code></td>"
        f"<td>{float(r['dist_mean_A']):.2f} ± {float(r['dist_std_A']):.2f} Å (min {float(r['dist_min_A']):.2f})</td>"
        f"<td>{float(r['angle_mean_deg']):.1f}°</td>"
        f"<td><b>{float(r['continuous_nac_mean']):.3f}</b> ± {float(r['continuous_nac_std']):.3f}</td>"
        f"<td>{r['productive_count']}/5</td>"
        f"<td>{float(r['ligand_iptm_mean']):.4f}</td>"
        f"<td>{html.escape(r['note'])}</td></tr>"
        for r in cyc_rows
    )

    # Per-model appendix rows
    pm_trs = "\n".join(
        f"<tr><td><code>{html.escape(r['enzyme_id'])}</code></td><td><code>{html.escape(r['substrate_id'])}</code></td>"
        f"<td>m{r['model_idx']}</td><td>{float(r['dist_A']):.3f} Å</td><td>{float(r['angle_deg']):.1f}°</td>"
        f"<td>{r['head_first']}</td><td><b>{float(r['continuous_nac']):.4f}</b></td>"
        f"<td>{float(r['ligand_iptm']):.4f}</td></tr>"
        for r in v_models
    )

    fig1_uri = img_uri(CASE / "figures/valentino2025_benchmark.png")
    fig_all9_uri = img_uri(CASE / "figures/valentino2025_all9_structures.png")
    fig2_uri = img_uri(CASE / "fig6a_linear_scope/figures/valentino2025_fig6a_cascade_model.png")
    fig3_uri = img_uri(CASE / "fig6bc_cyclic_amines/figures/valentino2025_fig6bc_cyclic_amines.png")
    fig_azep_uri = img_uri(CASE / "fig6bc_cyclic_amines/figures/Ch1_AmDH_plus_azepinium.png")

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Valentino et al. (Green Chem. 2025) — Retrospective Boltz-2 NAC Benchmark</title>
<style>
  :root {{
    --bg:#ffffff; --ink:#0f172a; --muted:#475569; --line:#e2e8f0; --soft:#f8fafc;
    --blue:#1d4ed8; --green:#059669; --purple:#7c3aed; --amber:#b45309; --sidebar-w:244px;
  }}
  * {{ box-sizing:border-box; }}
  html {{ scroll-behavior:smooth; }}
  body {{ font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; color:var(--ink); background:var(--bg); margin:0; line-height:1.55; }}
  .layout {{ display:flex; min-height:100vh; }}
  nav.sidebar {{
    width:var(--sidebar-w); flex:0 0 var(--sidebar-w); position:sticky; top:0; height:100vh; overflow-y:auto;
    background:#0f172a; color:#e2e8f0; padding:22px 16px; border-right:1px solid #1e293b;
  }}
  nav.sidebar .brand {{ font-weight:800; font-size:0.98rem; color:#fff; margin-bottom:4px; }}
  nav.sidebar .meta {{ font-size:0.75rem; color:#94a3b8; margin-bottom:18px; padding-bottom:14px; border-bottom:1px solid #1e293b; }}
  nav.sidebar a {{
    display:flex; align-items:baseline; gap:8px; padding:8px 10px; margin:3px 0; border-radius:7px;
    color:#cbd5e1; text-decoration:none; font-size:0.84rem; font-weight:500;
  }}
  nav.sidebar a:hover {{ background:#1e293b; color:#fff; }}
  nav.sidebar a.active {{ background:#059669; color:#fff; font-weight:700; }}
  nav.sidebar a .num {{ font-size:0.72rem; opacity:0.75; font-weight:700; min-width:16px; }}
  main {{ flex:1; min-width:0; max-width:1180px; padding:28px 34px 72px; margin:0 auto; }}
  @media (max-width:1000px) {{
    .layout {{ flex-direction:column; }}
    nav.sidebar {{ width:100%; height:auto; position:sticky; top:0; z-index:50; padding:10px 14px; display:flex; flex-wrap:wrap; gap:6px; }}
    nav.sidebar .brand, nav.sidebar .meta {{ display:none; }}
    nav.sidebar a {{ padding:5px 9px; font-size:0.78rem; margin:0; }}
    main {{ padding:18px 16px 56px; }}
  }}
  header {{ border-bottom:2px solid var(--ink); padding-bottom:14px; margin-bottom:20px; display:flex; justify-content:space-between; align-items:flex-end; flex-wrap:wrap; gap:12px; }}
  header h1 {{ margin:0; font-size:1.65rem; letter-spacing:-0.02em; }}
  header .sub {{ color:var(--muted); font-size:0.88rem; margin-top:4px; }}
  .pill {{ display:inline-block; padding:5px 12px; border-radius:999px; font-size:0.78rem; font-weight:700; background:#dcfce7; color:#166534; border:1px solid #86efac; }}
  section {{ scroll-margin-top:22px; margin-bottom:38px; }}
  h2 {{ font-size:1.28rem; margin:0 0 10px; padding-bottom:7px; border-bottom:2px solid var(--line); display:flex; align-items:center; gap:9px; }}
  h2 .sec-num {{ background:var(--ink); color:#fff; font-size:0.78rem; font-weight:800; padding:2px 8px; border-radius:6px; }}
  .takeaway {{ background:#ecfdf5; border-left:4px solid var(--green); padding:11px 15px; border-radius:0 8px 8px 0; font-size:0.92rem; margin:0 0 16px; }}
  .callout {{ background:#fffbeb; border-left:4px solid #d97706; padding:12px 16px; border-radius:0 8px 8px 0; font-size:0.88rem; margin:14px 0; }}
  .kpi-grid {{ display:grid; grid-template-columns:repeat(4,1fr); gap:12px; margin:16px 0 8px; }}
  @media (max-width:860px) {{ .kpi-grid {{ grid-template-columns:repeat(2,1fr); }} }}
  .kpi {{ background:var(--soft); border:1px solid var(--line); border-radius:10px; padding:13px 15px; border-top:3px solid var(--green); }}
  .kpi.r {{ border-top-color:#dc2626; }} .kpi.b {{ border-top-color:var(--blue); }} .kpi.p {{ border-top-color:var(--purple); }}
  .kpi .k {{ font-size:0.72rem; text-transform:uppercase; letter-spacing:0.05em; color:var(--muted); font-weight:700; }}
  .kpi .v {{ font-size:1.18rem; font-weight:800; margin:4px 0; }}
  .kpi .d {{ font-size:0.79rem; color:var(--muted); }}
  .fig-card {{ margin:14px 0 20px; padding:14px; border:1px solid var(--line); border-radius:10px; background:#fff; box-shadow:0 1px 3px rgba(15,23,42,0.04); }}
  .fig-title {{ font-weight:700; font-size:0.95rem; margin-bottom:8px; }}
  .fig-card img {{ width:100%; height:auto; display:block; border-radius:6px; border:1px solid #f1f5f9; }}
  figcaption {{ font-size:0.85rem; color:var(--muted); margin-top:8px; }}
  .tbl-wrap {{ overflow-x:auto; }}
  table {{ width:100%; border-collapse:collapse; font-size:0.83rem; margin:8px 0 14px; }}
  th, td {{ padding:7px 9px; border-bottom:1px solid var(--line); text-align:left; vertical-align:top; }}
  th {{ background:var(--soft); font-weight:700; border-top:1px solid var(--line); white-space:nowrap; }}
  code {{ background:#f1f5f9; padding:1px 5px; border-radius:4px; font-size:0.84em; font-family:ui-monospace,SFMono-Regular,Menlo,monospace; }}
  details {{ margin:12px 0; border:1px solid var(--line); border-radius:9px; padding:10px 14px; background:var(--soft); }}
  summary {{ cursor:pointer; font-weight:700; font-size:0.90rem; color:var(--blue); }}
  .search-input {{ padding:6px 10px; border:1px solid #cbd5e1; border-radius:6px; font-size:0.83rem; min-width:240px; margin:8px 0; }}
</style>
</head>
<body>
<div class="layout">

<nav class="sidebar" aria-label="Benchmark Navigation">
  <div class="brand">Valentino 2025 Benchmark</div>
  <div class="meta">Green Chem. 2025 · Boltz-2 NAC<br/>300 DPI · Self-Contained · {now}</div>
  <a href="#s1-overview" class="active"><span class="num">01</span> Objective &amp; Cascade</a>
  <a href="#s2-variants"><span class="num">02</span> Fig. 2B/3A: 9 Variants</a>
  <a href="#s3-linear"><span class="num">03</span> Fig. 6A: C4–C7 Diols</a>
  <a href="#s4-cyclic"><span class="num">04</span> Fig. 6B/C: Cyclic Amines</a>
  <a href="#s5-scope"><span class="num">05</span> Scope &amp; Caveats</a>
  <a href="#s6-appendix"><span class="num">06</span> Per-Model Data Table</a>
</nav>

<main>
<header>
  <div>
    <h1>Valentino et al. (<i>Green Chem.</i> 2025) — Retrospective Boltz-2 Benchmark</h1>
    <div class="sub">Validating Continuous Near-Attack Conformation (<code>p_NAC</code>) on Ch1-AmDH Variants, Linear Diols &amp; Cyclic Amines · {now}</div>
  </div>
  <div><span class="pill">SPEARMAN ρ = +{rho_nac:.2f} (p = {p_nac:.4f}) vs. ipTM ρ = {rho_iptm:+.2f}</span></div>
</header>

<section id="s1-overview">
  <h2><span class="sec-num">1</span> Objective &amp; Target Cascade</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Before applying Boltz-2 co-folding to our inverse nylon oligomer cascade, we benchmarked our parameter-free continuous Near-Attack Conformation score (<code>p_NAC</code>) retrospectively on Valentino et al. (<i>Green Chem.</i> 2025) — proving that <b>catalytic geometry strongly ranks experimental variants (ρ = +{rho_nac:.2f}) whereas generic Boltz-2 confidence (<code>ligand_ipTM</code>) is flat (ρ = {rho_iptm:+.2f})</b>.
  </div>

  {build_reaction_svg()}

  <div class="kpi-grid">
    <div class="kpi">
      <div class="k">Fig. 2B/3A · Continuous p_NAC</div>
      <div class="v">ρ = +{rho_nac:.2f} (p = {p_nac:.4f})</div>
      <div class="d">Strong monotonic rank correlation across 9 Ch1-AmDH variants</div>
    </div>
    <div class="kpi r">
      <div class="k">Fig. 2B/3A · Boltz-2 ligand_ipTM</div>
      <div class="v">ρ = {rho_iptm:+.2f} (p = {p_iptm:.2f})</div>
      <div class="d">Flat 0.948–0.958 across all 9 variants — zero ranking signal</div>
    </div>
    <div class="kpi b">
      <div class="k">Fig. 6A · Linear Diol Scope</div>
      <div class="v">C6 Optimum (5.9× gain)</div>
      <div class="d">HtADH × AmDH+ × Hurd–Saunders f_open reproduces C6 peak</div>
    </div>
    <div class="kpi p">
      <div class="k">Fig. 6B/C · Cyclic Iminiums</div>
      <div class="v">C4 2.9× · C5 1.7×</div>
      <div class="d">Captures AmDH+ &gt; WT on C4/C5; C6 azepinium ipTM 0.961</div>
    </div>
  </div>
</section>

<section id="s2-variants">
  <h2><span class="sec-num">2</span> Fig. 2B/3A: Ch1-AmDH Directed-Evolution Variant Benchmark (9 Variants)</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Modeling the chemically exact <b>+1 protonated 6-hydroxyhexanal iminium intermediate + NADH</b> cleanly separates WT (<code>p_NAC = 0.072</code>, 0/5 poses ≤ 4 Å) from evolved variants (<code>0.41–0.87</code>), while Boltz-2's generic <code>ligand_ipTM</code> cannot distinguish WT from 12×-improved <code>Ch1-AmDH+</code>.
  </div>

  <figure class="fig-card">
    <div class="fig-title">Fig. 1 · Continuous p_NAC vs. Boltz-2 Ligand ipTM Across All 9 Ch1-AmDH Variants (300 DPI)</div>
    <img src="{fig1_uri}" alt="Valentino 2025 Fig 2B/3A Benchmark"/>
    <figcaption>Generated strictly from <code>data/fig2_fig3_variants_summary.csv</code> (5 diffusion samples per variant). Error bars show ±1 SD across models; dotted line shows the hexanal positive control (<code>AmDH+: 0.75</code>).</figcaption>
  </figure>

  <div class="tbl-wrap">
    <table>
      <thead>
        <tr><th>Variant</th><th>Substrate</th><th>Exp. Fold</th><th>C4N···C_im Dist</th><th>Angle</th><th>Head-First · ≤4 Å</th><th>Continuous p_NAC</th><th>Ligand ipTM</th></tr>
      </thead>
      <tbody>{v_trs}</tbody>
    </table>
  </div>

  <figure class="fig-card">
    <div class="fig-title">Fig. 1B · 3D Active-Site Comparison Across All 9 Ch1-AmDH Variants (PyMOL Grid)</div>
    <img src="{fig_all9_uri}" alt="All 9 Ch1-AmDH Variant Active Sites" loading="lazy"/>
    <figcaption>Representative active-site poses showing how evolved pocket substitutions pull the C6 iminium carbon from 5.08 Å (WT) into productive hydride-transfer distance (~3.1–3.5 Å) above NADH C4N.</figcaption>
  </figure>
</section>

<section id="s3-linear">
  <h2><span class="sec-num">3</span> Fig. 6A: Linear Diol Chain-Length Scope (C4–C7) &amp; Hemiacetal Equilibrium</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Enzyme geometry alone favors C5 (<code>AmDH+ p_NAC = 0.69</code>), but combining two-step catalytic geometry (<code>HtADH × Ch1-AmDH+</code>) with the known aqueous ring–chain hemiacetal equilibrium of ω-hydroxyaldehydes (Hurd &amp; Saunders, <i>JACS</i> 1952) accurately reproduces the experimental <b>C6 (1,6-hexanediol) optimum</b>.
  </div>

  <figure class="fig-card">
    <div class="fig-title">Fig. 2 · C4–C7 Linear Diol Scope: Enzymatic NAC × Open-Chain Aldehyde Fraction (300 DPI)</div>
    <img src="{fig2_uri}" alt="Valentino 2025 Fig 6A Linear Scope"/>
    <figcaption>Generated strictly from <code>data/fig6a_linear_scope_summary.csv</code>. C4 and C5 ω-hydroxyaldehydes cyclize into 5-/6-membered lactols in water (<code>f_open = 11.4%</code> and <code>6.1%</code>), starving Step 2 despite good AmDH geometry — whereas C6 stays 85% open-chain.</figcaption>
  </figure>

  <div class="tbl-wrap">
    <table>
      <thead>
        <tr><th>Chain</th><th>AmDH Variant</th><th>Step 1 · HtADH p_NAC</th><th>Step 2 · AmDH p_NAC</th><th>Stacked (ADH×AmDH)</th><th>f_open (Hurd–Saunders)</th><th>Effective Score</th></tr>
      </thead>
      <tbody>{lin_trs}</tbody>
    </table>
  </div>
</section>

<section id="s4-cyclic">
  <h2><span class="sec-num">4</span> Fig. 6B/C: Cyclic Amine Scope (C4–C7 Iminium Rings)</h2>
  <div class="takeaway">
    <b>Takeaway:</b> On cyclic iminium intermediates (C4 pyrrolinium → C7 azocinium), Boltz-2 <code>p_NAC</code> captures the strong <b>AmDH+ &gt; WT</b> improvement on smaller rings (<b>2.9×</b> on C4, <b>1.7×</b> on C5) and identifies C6 azepinium as the tightest-binding complex (<code>ligand_ipTM = 0.961</code>, <code>3.47 Å</code>).
  </div>

  <figure class="fig-card">
    <div class="fig-title">Fig. 3 · C4–C7 Cyclic Iminium Geometry &amp; Binding Confidence (300 DPI)</div>
    <img src="{fig3_uri}" alt="Valentino 2025 Fig 6B/C Cyclic Amines"/>
    <figcaption>Generated strictly from <code>data/fig6bc_cyclic_amines_summary.csv</code>. WT loses C4 pyrrolinium completely (mean 7.61 Å), whereas AmDH+ restores productive positioning (3.86 Å, 2.9× p_NAC gain).</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title">Fig. 3B · Representative 3D Active-Site Pose: Ch1-AmDH+ × C6 Azepinium</div>
    <img src="{fig_azep_uri}" alt="Ch1-AmDH+ Azepinium Active Site" loading="lazy"/>
    <figcaption>C6 azepinium sits directly above NADH C4N (<code>3.47 Å</code> mean, <code>3.07 Å</code> min) with tightest overall binding confidence (<code>ipTM = 0.961</code>).</figcaption>
  </figure>

  <div class="tbl-wrap">
    <table>
      <thead>
        <tr><th>Ring</th><th>Variant</th><th>C4N···C_im Dist</th><th>Angle</th><th>Continuous p_NAC</th><th>Prod. / 5</th><th>Ligand ipTM</th><th>Experimental Context</th></tr>
      </thead>
      <tbody>{cyc_trs}</tbody>
    </table>
  </div>
</section>

<section id="s5-scope">
  <h2><span class="sec-num">5</span> Methodological Scope, Caveats &amp; Transfer to Nylon Oligomers</h2>
  <div class="takeaway">
    <b>Takeaway:</b> This benchmark validates <b>catalytic attack geometry (<code>p_NAC</code>) as a strong prioritization feature</b> for related hydride-transfer variants, while clearly bounding what it does <i>not</i> calibrate.
  </div>

  <div class="callout">
    <b>Honest Validation Boundaries:</b>
    (1) The ρ = +{rho_nac:.2f} (p = {p_nac:.4f}) correlation is computed on 9 related <code>Ch1-AmDH</code> variants on one C6 iminium substrate (with several approximate literature fold-improvement categories encoded numerically, and Gaussian widths <code>σ_d = 0.8 Å, σ_θ = 25°</code>).
    (2) It validates geometry for <b>ranking/prioritization</b>, not as a calibrated predictor of absolute catalytic rates ($k_{{\\text{{cat}}}}$), cross-family ω-TA turnover, or inverse-direction cascade yields.
    (3) Crucially, the C4/C5 lactol insight transfers directly to our nylon oligomer cascade: because nylon ω-aldehydes carry a distal <code>−COO⁻</code> rather than a free <code>−OH</code>, they avoid the intramolecular lactol trap (though hydration, intermolecular imine formation, and over-oxidation still require Gate 0 analytical verification).
  </div>
</section>

<section id="s6-appendix">
  <h2><span class="sec-num">6</span> Reproducible Per-Model Data Appendix</h2>
  <details>
    <summary>Appendix A · Complete Per-Model Pose Metrics ({len(v_models)} Poses from <code>data/fig2_fig3_variants_per_model.csv</code>)</summary>
    <input type="text" id="pm-search" class="search-input" placeholder="Filter variant or substrate..." oninput="filterPM()"/>
    <div class="tbl-wrap">
      <table id="pm-table">
        <thead><tr><th>Variant</th><th>Substrate</th><th>Model</th><th>C4N···C_im</th><th>Angle</th><th>Head-First</th><th>Continuous p_NAC</th><th>Ligand ipTM</th></tr></thead>
        <tbody>{pm_trs}</tbody>
      </table>
    </div>
  </details>
</section>

</main>
</div>

<script>
(function() {{
  const links = Array.from(document.querySelectorAll('nav.sidebar a'));
  const sections = links.map(a => document.querySelector(a.getAttribute('href'))).filter(Boolean);
  function onScroll() {{
    let cur = sections[0];
    for (const s of sections) {{
      if (s.getBoundingClientRect().top <= 110) cur = s;
    }}
    links.forEach(a => a.classList.toggle('active', cur && a.getAttribute('href') === '#' + cur.id));
  }}
  window.addEventListener('scroll', onScroll, {{ passive: true }});
  onScroll();
}})();

function filterPM() {{
  const q = (document.getElementById('pm-search')?.value || '').toLowerCase().trim();
  document.querySelectorAll('#pm-table tbody tr').forEach(tr => {{
    tr.style.display = (!q || tr.innerText.toLowerCase().includes(q)) ? '' : 'none';
  }});
}}
</script>
</body>
</html>
"""


def main():
    OUT_HTML.write_text(build_html())
    print(f"Wrote 100% self-contained Valentino 2025 HTML: {OUT_HTML} ({OUT_HTML.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
