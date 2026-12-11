#!/usr/bin/env python3
"""Build a 100% self-contained, screen-share-ready, 7-section walkthrough HTML report
strictly from tracked repo data:
  - cases/nylon_oligomer_cascade/data/unified_summary.json
  - cases/nylon_oligomer_cascade/data/unified_pose_table.csv
  - cases/nylon_oligomer_cascade/data/FIRST_WAVE_CONSTRUCT_SPECS.csv
  - cases/nylon_oligomer_cascade/figures/*.png

Fails fast if tracked data files or required figures are missing. Zero external CDN dependencies.
"""
from __future__ import annotations

import base64
import csv
import datetime
import html
import json
from pathlib import Path

ROOT = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign")
CASE = ROOT / "cases/nylon_oligomer_cascade"
FIGS = CASE / "figures"
DATA = CASE / "data"
OUT_HTML = CASE / "nylon_codesign_report.html"


def img_uri(fname: str) -> str:
    p = FIGS / fname
    if not p.exists():
        raise FileNotFoundError(f"Missing required figure: {p}")
    return "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode("ascii")


def load_data():
    sum_p = DATA / "unified_summary.json"
    pose_p = DATA / "unified_pose_table.csv"
    spec_p = DATA / "FIRST_WAVE_CONSTRUCT_SPECS.csv"
    for p in (sum_p, pose_p, spec_p):
        if not p.exists():
            raise FileNotFoundError(f"Missing required tracked data file: {p}")
    summary = json.loads(sum_p.read_text())
    with pose_p.open() as f:
        poses = list(csv.DictReader(f))
    with spec_p.open() as f:
        specs = list(csv.DictReader(f))
    lk = {(r["enzyme"], r["substrate"]): r for r in summary["rows"]}

    mol1_p = DATA / "mol1_crosscheck_summary.json"
    mol1_data = json.loads(mol1_p.read_text()) if mol1_p.exists() else None
    exp_p = DATA / "step1_expansion_summary.json"
    exp_data = json.loads(exp_p.read_text()) if exp_p.exists() else None
    return summary, lk, poses, specs, mol1_data, exp_data


def fmt_score(lk: dict, enz: str, sub: str) -> str:
    if (enz, sub) not in lk:
        return "<span class='muted'>—</span>"
    r = lk[(enz, sub)]
    return (
        f"<b>{r['clash_filtered_p_nac_mean']:.2f}</b> "
        f"<span class='muted'>(raw {r['raw_p_nac_mean']:.2f}, cf {r['n_clash_free']}/{r['n_present']}, "
        f"LOO {r['loo_min']:.2f}–{r['loo_max']:.2f})</span>"
    )


def step_badge(group: str) -> str:
    if group == "Step1_TA":
        return "<span class='badge b-ta'>Step 1 · ω-TA</span>"
    if group == "Step1_AmDH":
        return "<span class='badge b-amdh'>Step 1 · AmDH</span>"
    return "<span class='badge b-adh'>Step 2 · ADH/SDR</span>"


def build_reaction_svg() -> str:
    """Crisp inline SVG showing the exact physiological inverse nylon oligomer cascade."""
    return """
<svg viewBox="0 0 980 215" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Inverse Nylon Oligomer Cascade Reaction Schematic" style="width:100%;height:auto;display:block;background:#f8fafc;border:1px solid #e2e8f0;border-radius:10px;">
  <defs>
    <marker id="arrR" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto">
      <path d="M0,1 L9,5 L0,9 z" fill="#334155"/>
    </marker>
    <marker id="arrL" viewBox="0 0 10 10" refX="2" refY="5" markerWidth="6" markerHeight="6" orient="auto">
      <path d="M10,1 L1,5 L10,9 z" fill="#334155"/>
    </marker>
  </defs>
  <!-- Title -->
  <text x="20" y="26" font-family="system-ui,sans-serif" font-size="13" font-weight="700" fill="#0f172a">Target Chemical Transformation (pH 7.5–8.0, Physiological Protonation States)</text>
  <text x="960" y="26" text-anchor="end" font-family="system-ui,sans-serif" font-size="11.5" font-weight="600" fill="#64748b">Inverse of Valentino et al., Green Chem. 2025 (−OH → −NH₂)</text>

  <!-- Substrate Box -->
  <rect x="20" y="52" width="225" height="92" rx="10" fill="#ffffff" stroke="#1d4ed8" stroke-width="2"/>
  <text x="132" y="76" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" font-weight="700" fill="#1d4ed8">NYLON OLIGOMER AMINE</text>
  <text x="132" y="102" text-anchor="middle" font-family="ui-monospace,monospace" font-size="15" font-weight="700" fill="#0f172a">R–CH₂–NH₃⁺</text>
  <text x="132" y="126" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" fill="#475569">PA55_CG (216 Da) · CGCG · HHHH</text>

  <!-- Step 1 Equilibrium Arrows -->
  <line x1="255" y1="92" x2="388" y2="92" stroke="#334155" stroke-width="2" marker-end="url(#arrR)"/>
  <line x1="388" y1="104" x2="255" y2="104" stroke="#334155" stroke-width="2" marker-end="url(#arrR)"/>
  <rect x="262" y="48" width="118" height="36" rx="6" fill="#eff6ff" stroke="#93c5fd"/>
  <text x="321" y="63" text-anchor="middle" font-family="system-ui,sans-serif" font-size="10.5" font-weight="700" fill="#1d4ed8">Step 1: ω-TA (PLP)</text>
  <text x="321" y="77" text-anchor="middle" font-family="system-ui,sans-serif" font-size="9.5" fill="#1e40af">Pyruvate → L-Ala</text>
  <rect x="262" y="114" width="118" height="36" rx="6" fill="#ecfdf5" stroke="#6ee7b7"/>
  <text x="321" y="129" text-anchor="middle" font-family="system-ui,sans-serif" font-size="10.5" font-weight="700" fill="#059669">or AmDH (NAD⁺)</text>
  <text x="321" y="143" text-anchor="middle" font-family="system-ui,sans-serif" font-size="9.5" fill="#065f46">H₂O → NADH + NH₄⁺</text>

  <!-- Intermediate Aldehyde Box -->
  <rect x="398" y="52" width="184" height="92" rx="10" fill="#fffbeb" stroke="#d97706" stroke-width="2" stroke-dasharray="5,3"/>
  <text x="490" y="76" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" font-weight="700" fill="#b45309">ω-ALDEHYDE INTERM.</text>
  <text x="490" y="102" text-anchor="middle" font-family="ui-monospace,monospace" font-size="15" font-weight="700" fill="#0f172a">R–CHO</text>
  <text x="490" y="126" text-anchor="middle" font-family="system-ui,sans-serif" font-size="10.5" fill="#92400e">No lactol trap; test stability!</text>

  <!-- Step 2 Equilibrium Arrows -->
  <line x1="592" y1="92" x2="725" y2="92" stroke="#334155" stroke-width="2" marker-end="url(#arrR)"/>
  <line x1="725" y1="104" x2="592" y2="104" stroke="#334155" stroke-width="2" marker-end="url(#arrR)"/>
  <rect x="598" y="48" width="120" height="36" rx="6" fill="#f5f3ff" stroke="#c4b5fd"/>
  <text x="658" y="63" text-anchor="middle" font-family="system-ui,sans-serif" font-size="10.5" font-weight="700" fill="#7c3aed">Step 2: SDR (LbADH)</text>
  <text x="658" y="77" text-anchor="middle" font-family="system-ui,sans-serif" font-size="9.5" fill="#5b21b6">NADPH + Mg²⁺/Mn²⁺</text>
  <rect x="598" y="114" width="120" height="36" rx="6" fill="#fffbeb" stroke="#fcd34d"/>
  <text x="658" y="129" text-anchor="middle" font-family="system-ui,sans-serif" font-size="10.5" font-weight="700" fill="#b45309">or MDR (HtADH)</text>
  <text x="658" y="143" text-anchor="middle" font-family="system-ui,sans-serif" font-size="9.5" fill="#92400e">NADH + Zn²⁺ (in-house)</text>

  <!-- Product Box -->
  <rect x="735" y="52" width="225" height="92" rx="10" fill="#ffffff" stroke="#059669" stroke-width="2"/>
  <text x="847" y="76" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" font-weight="700" fill="#059669">ω-HYDROXY ACID MONOMER</text>
  <text x="847" y="102" text-anchor="middle" font-family="ui-monospace,monospace" font-size="15" font-weight="700" fill="#0f172a">R–CH₂–OH</text>
  <text x="847" y="126" text-anchor="middle" font-family="system-ui,sans-serif" font-size="11" fill="#475569">Poly(ester amide) (PEA) building block</text>

  <!-- Footer strip -->
  <rect x="20" y="164" width="940" height="36" rx="7" fill="#f1f5f9" stroke="#cbd5e1"/>
  <text x="34" y="186" font-family="system-ui,sans-serif" font-size="11" fill="#334155">
    <tspan font-weight="700" fill="#0f172a">Thermodynamic note:</tspan> Both steps are reversible; net forward conversion requires thermodynamic pull (pyruvate/iPrOH excess, AlaDH recycling, or AmDH+ADH redox coupling) verified experimentally.
  </text>
</svg>
"""


def build_html() -> str:
    now = datetime.datetime.now().strftime("%Y-%m-%d")
    summary, lk, poses, specs, mol1_data, exp_data = load_data()
    ver = summary["scorer_version"]
    cut = summary["clash_cutoff_A"]
    n_pairs = len(summary["rows"])
    n_poses = len(poses)
    n_qc_ok = sum(1 for p in poses if p["qc_status"] == "OK")
    n_cf_poses = sum(1 for p in poses if p["qc_status"] == "OK" and p["clash_flag"] != "True")

    # Top-candidate comparison table (Wave 1 + Stage 2 + Tetramer Backups + Control)
    top_specs = [
        ("Wave 1 · Step 1", "Step1_TA", "<code>OaTA_WT</code> (<i>O. anthropi</i>, 5GHF)", "0 mut", "A2 + 2×LLP287", "PLP + Pyr",
         fmt_score(lk, "OaTA_WT", "PA55_CG"), fmt_score(lk, "OaTA_WT", "PA66_MA"), fmt_score(lk, "OaTA_WT", "PA6_HHHH"),
         "Pre-reaction LLP.NZ clashes (3/5) proven a Boltz-2 diffusion artifact: covalent <b>ExtAld is 5/5 clash-free</b> on PA55_CG, PA66_MA, and PA6_HHHH."),
        ("Wave 1 · Step 1", "Step1_TA", "<code>PjTA W58A</code> (<i>P. jessenii</i>, 6TB1)", "1 mut", "A2 + 2×LLP287", "PLP + Pyr",
         fmt_score(lk, "PjTA_W58A", "PA55_CG"), fmt_score(lk, "PjTA_W58A", "PA66_MA"), fmt_score(lk, "PjTA_W58A", "PA6_HHHH"),
         "W58A deletes Trp58.NE1 −COO⁻ trap; covalent <b>ExtAld is 5/5 cf</b> on PA66_MA &amp; 4/5 cf on PA55_CG. Include <code>PjTA_WT</code> parent."),
        ("Wave 1 · Step 2", "Step2_ADH", "<code>LbADH_WT</code> (<i>L. brevis</i>, 1ZK4)", "0 mut", "<b>A4 + 4×NDP + 2×MG</b>", "NADPH + <b>Mg²⁺/Mn²⁺</b>",
         fmt_score(lk, "LbADH_WT", "PA55_CG"), fmt_score(lk, "LbADH_WT", "PA66_MA"), fmt_score(lk, "LbADH_WT", "PA6_HHHH"),
         "<b>Exact 1ZK4 homotetramer+2×Mg²⁺</b> (MG···Gln252 = 1.85–1.96 Å, 5/5 cf!). <b>N-term His-tag ONLY</b>; supply 1–2 mM Mg²⁺/Mn²⁺."),
        ("Wave 1 · Step 2", "Step2_ADH", "<code>HtADH W49R/V51Q</code> (<i>G. stear.</i>, 1RJW)", "2 mut", "A2 + 2×NAI + 4×ZN", "<b>NADH</b> + Zn²⁺",
         fmt_score(lk, "HtADH_W49R_V51Q", "PA55_CG"), fmt_score(lk, "HtADH_W49R_V51Q", "PA66_MA"), fmt_score(lk, "HtADH_W49R_V51Q", "PA55_CGCG"),
         "<b>Pan-oligomer NADH champion</b> on Josh's in-house plasmid! 100% clash-free across PA55_CG (0.53), PA55_CGCG (<b>0.71</b>), PA66_MA (0.58), PA66_MAMA (0.58). Include <code>HtADH_WT</code>."),
        ("Stage 2 · Step 1", "Step1_AmDH", "<code>LE-AmDH-v11 + M329A/V156A</code>", "4 mut", "A2 + 2×NAD", "<b>NAD⁺</b> (closed-loop)",
         fmt_score(lk, "LE_AmDH_v11_M329A_V156A", "PA55_CG"), fmt_score(lk, "LE_AmDH_v11_M329A_V156A", "PA66_MA"), "<span class='muted'>—</span>",
         "<b>#1 AmDH on true C5 PA55_CG (0.32, 5/5 cf; 4.3× over Y238A)</b> &amp; strong on PA66_MA (0.61). Defer until Step 2 NADH &amp; aldehyde assays pass."),
        ("Stage 2 · Step 1", "Step1_AmDH", "<code>LE-AmDH-v11 + M329A/Y238A</code>", "4 mut", "A2 + 2×NAD", "<b>NAD⁺</b> (closed-loop)",
         fmt_score(lk, "LE_AmDH_v11_M329A_Y238A", "PA55_CG"), fmt_score(lk, "LE_AmDH_v11_M329A_Y238A", "PA66_MA"), fmt_score(lk, "LE_AmDH_v11_M329A_Y238A", "PA6_HHHH"),
         "#1 AmDH on C6 PA66_MA (0.71, 5/5 cf; 28× over <code>v11</code> parent 0.025), but drops to 0.07 on shorter C5 PA55_CG (molecular-ruler effect)."),
        ("Stage 2 · Step 2", "Step2_ADH", "<code>GkADH368_WT</code> (Q5KW77) &amp; <code>ChnD_WT</code> (C0STX5)", "0 mut", "A2 + 2×NAI + 4×ZN", "<b>NADH</b> + Zn²⁺",
         fmt_score(lk, "GkADH368_WT", "PA66_MA"), fmt_score(lk, "ChnD_WT", "PA55_CGCG"), fmt_score(lk, "GkADH368_WT", "PA6_HHHH"),
         "Thermophilic WT NADH backups for tetramers: GkADH368 (HHHH 0.60, raw 0.78), ChnD (6-hydroxyhexanoate DH: CGCG 0.48, HHHH 0.52, 5/5 cf), ADHA Y54S/A273R (HHHH 0.72)."),
        ("Comparator", "Step1_AmDH", "<code>Ch1-AmDH+</code> (Green Chem. 2025)", "Ctrl", "A2 + 2×NAD (matched)", "NAD⁺",
         fmt_score(lk, "Ch1_AmDH_plus_ctrl", "PA55_CG"), fmt_score(lk, "Ch1_AmDH_plus_ctrl", "PA66_MA"), fmt_score(lk, "Ch1_AmDH_plus_ctrl", "PA6_HH"),
         "Matched homodimer CF = 0.000 (CG) / 0.002 (MA &amp; HH). Low-scoring comparator — does NOT replace a true no-enzyme blank."),
    ]

    top_trs = "\n".join(
        f"<tr><td><b>{wave}</b><br/>{step_badge(grp)}</td><td>{name}</td><td><code>{mut}</code></td>"
        f"<td>{asm}</td><td>{cof}</td><td>{s_cg}</td><td>{s_ma}</td><td>{s_tet}</td><td>{note}</td></tr>"
        for wave, grp, name, mut, asm, cof, s_cg, s_ma, s_tet, note in top_specs
    )

    # Full unified summary table rows (for sortable/filterable Appendix A)
    sum_trs = "\n".join(
        f"<tr data-group='{r['group']}' data-sub='{r['substrate']}'>"
        f"<td>{step_badge(r['group'])}</td>"
        f"<td><code>{r['enzyme']}</code></td>"
        f"<td><code>{r['substrate']}</code></td>"
        f"<td>{r['assembly']}</td>"
        f"<td data-num='{r['n_clash_free']}'>{r['n_present']}/{r['n_qc_ok']}/{r['n_clash_free']}/{r['n_clash_free_le4A']}</td>"
        f"<td data-num='{r['min_nonbonded_A']}'>{r['min_nonbonded_A']} Å</td>"
        f"<td data-num='{r['raw_p_nac_mean']:.4f}'>{r['raw_p_nac_mean']:.3f}</td>"
        f"<td data-num='{r['clash_filtered_p_nac_mean']:.4f}'><b>{r['clash_filtered_p_nac_mean']:.3f}</b></td>"
        f"<td data-num='{r['alt_scorer_p_nac_mean']:.4f}'>{r['alt_scorer_p_nac_mean']:.3f}</td>"
        f"<td>[{r['loo_min']:.2f}, {r['loo_max']:.2f}]</td></tr>"
        for r in summary["rows"]
    )

    # First-wave & Stage-2 per-pose audit (Appendix B)
    fw_keys = {
        ("OaTA_WT", "PA55_CG"), ("PjTA_W58A", "PA55_CG"), ("LbADH_WT", "PA55_CG"),
        ("HtADH_W49R_V51Q", "PA55_CG"), ("HtADH_W49R_V51Q", "PA55_CGCG"),
        ("HtADH_W49R_I285R", "PA55_CG"), ("LE_AmDH_v11_M329A_V156A", "PA55_CG"),
        ("OaTA_WT", "PA66_MA"), ("PjTA_W58A", "PA66_MA"), ("LbADH_WT", "PA66_MA"),
        ("HtADH_W49R_I285R", "PA66_MA"), ("LE_AmDH_v11_M329A_Y238A", "PA66_MA"),
        ("LE_AmDH_v11_M329A_V156A", "PA66_MA"),
    }
    fw_poses = [p for p in poses if (p["enzyme"], p["substrate"]) in fw_keys]
    pose_trs = "\n".join(
        f"<tr><td><code>{p['enzyme']}</code></td><td><code>{p['substrate']}</code></td><td>m{p['model_idx']}</td>"
        f"<td>{p['qc_status']}</td><td>{p['reactive_dist_A']} Å</td>"
        f"<td>{p['reactive_angle_deg'] or (str(p['head_first']) + ' (HF)')}</td>"
        f"<td>{p['min_nonbonded_A']} Å (<code>{p['worst_clash_pair']}</code>)</td>"
        f"<td>{'<span class=\"pill-warn\">YES</span>' if p['clash_flag'] == 'True' else 'no'}</td>"
        f"<td>{float(p['raw_p_nac']):.3f} → <b>{float(p['clash_filtered_p_nac']):.3f}</b></td></tr>"
        for p in fw_poses
    )

    # Construct specs table (Appendix C)
    spec_trs = "\n".join(
        f"<tr><td><b>{html.escape(r['construct'])}</b></td><td><code>{html.escape(r['uniprot'])}</code> / <code>{html.escape(r['pdb_ref'])}</code></td>"
        f"<td>{html.escape(r['wave_role'])}</td><td><code>{html.escape(r['mutations'])}</code></td>"
        f"<td>{html.escape(r['tag_rule'])}</td><td>{html.escape(r['solution_oligomer'])}</td>"
        f"<td>{html.escape(r['cofactor'])}</td><td>{html.escape(r['metal_buffer_req'])}</td><td>{html.escape(r['length_aa'])} aa</td></tr>"
        for r in specs
    )

    # 3D Active-Site Gallery
    gallery = [
        (
            "Fig. 6A · Step 1 ω-TA Pose Hypothesis (PjTA WT vs. W58A, LLP287 Dimer)",
            "pjta_wt_vs_w58a_contacts.png",
            f"Single-model pose hypothesis. W58A deletes the Trp58.NE1 H-bond trap (2.32 Å to −COO⁻) that holds the diad backwards. Unified v2.0 CF = {lk[('PjTA_W58A','PA55_CG')]['clash_filtered_p_nac_mean']:.2f} (PA55_CG) / {lk[('PjTA_W58A','PA66_MA')]['clash_filtered_p_nac_mean']:.2f} (PA66_MA); covalent ExtAld is 4–5/5 clash-free.",
        ),
        (
            "Fig. 6B · Step 1 Pose Hypotheses (OaTA_WT & LE-AmDH-v11 + M329A/Y238A)",
            "step1_oata_wt_and_le_amdh_y238a_contacts.png",
            f"Left: OaTA_WT clash-free model (CF = {lk[('OaTA_WT','PA55_CG')]['clash_filtered_p_nac_mean']:.2f} on CG &amp; MA; ExtAld 5/5 cf). Right: LE-AmDH-v11 + M329A/Y238A homodimer (PA66_MA CF = {lk[('LE_AmDH_v11_M329A_Y238A','PA66_MA')]['clash_filtered_p_nac_mean']:.2f}, 5/5 cf; on C5 PA55_CG, M329A/V156A leads at {lk[('LE_AmDH_v11_M329A_V156A','PA55_CG')]['clash_filtered_p_nac_mean']:.2f}).",
        ),
        (
            "Fig. 6C · Step 1 AmDH Steric-Relief Progression (LE-AmDH-v11 vs. +M329A)",
            "le_amdh_v11_vs_m329a_contacts.png",
            "Structure-guided M329A opens the Met329 gate on top of wet-lab-validated V130A/F173A (Tseliou et al., Nat. Commun. 2019), unlocking 5/5 clash-free homodimer poses.",
        ),
        (
            "Fig. 6D · Step 2 Engineered NADH-ADH (HtADH WT vs. W49R/I285R)",
            "htadh_wt_vs_w49r_i285r_contacts.png",
            f"Exit-rim positive clamp on PA66_MA_ald (CF = {lk[('HtADH_W49R_I285R','PA66_MA')]['clash_filtered_p_nac_mean']:.2f}, 3/3 cf). On shorter C5 PA55_CG, I285R causes ruler strain (CF 0.19) — solved by <code>W49R/V51Q</code> (CF {lk[('HtADH_W49R_V51Q','PA55_CG')]['clash_filtered_p_nac_mean']:.2f} CG, {lk[('HtADH_W49R_V51Q','PA55_CGCG')]['clash_filtered_p_nac_mean']:.2f} CGCG, 100% cf).",
        ),
        (
            "Fig. 6E · Step 2 SDR Pose Hypothesis (LbADH_WT, 1ZK4 — Mg²⁺ Required)",
            "step2_trackB_lbadh_wt_contacts.png",
            f"Canonical Ser143/Tyr156 triad + Asn96 amide H-bond. Upgraded to native A4+4×NDP+2×Mg²⁺ homotetramer: PA55_CG CF = {lk[('LbADH_WT','PA55_CG')]['clash_filtered_p_nac_mean']:.2f}, PA66_MA CF = {lk[('LbADH_WT','PA66_MA')]['clash_filtered_p_nac_mean']:.2f}, PA6_HHHH CF = {lk[('LbADH_WT','PA6_HHHH')]['clash_filtered_p_nac_mean']:.2f} (all 5/5 cf).",
        ),
        (
            "Fig. 6F · Step 2 Thermophilic NADH Backups (GkADH368_WT & GkSDR287_WT)",
            "step2_trackB_gkadh368_gksdr287_contacts.png",
            f"Left: GkADH368_WT on PA6_HHHH_ald (CF = {lk[('GkADH368_WT','PA6_HHHH')]['clash_filtered_p_nac_mean']:.2f}, raw {lk[('GkADH368_WT','PA6_HHHH')]['raw_p_nac_mean']:.2f}). Right: GkSDR287_WT on PA66_MA_ald (CF = {lk[('GkSDR287_WT','PA66_MA')]['clash_filtered_p_nac_mean']:.2f} MA / {lk[('GkSDR287_WT','PA55_CG')]['clash_filtered_p_nac_mean']:.2f} CG, 5/5 cf).",
        ),
        (
            "Fig. 6G · Step 2 Track A Wild-Type Pose Hypotheses (Ahr_WT & SsADH_WT)",
            "step2_wt_holo_dimers_ahr_ssadh.png",
            f"Left: Ahr_WT on PA66_MA_ald (CF = {lk[('Ahr_WT','PA66_MA')]['clash_filtered_p_nac_mean']:.2f}, 5/5 cf; 0.00 on tetramers). Right: SsADH_WT on PA6_HHHH_ald (CF = {lk[('SsADH_WT','PA6_HHHH')]['clash_filtered_p_nac_mean']:.2f}, 5/5 cf).",
        ),
    ]

    gallery_html = "\n".join(
        f"""<figure class="fig-card">
          <div class="fig-title">{title}</div>
          <img src="{img_uri(fname)}" alt="{html.escape(title)}" loading="lazy"/>
          <figcaption>{cap}</figcaption>
        </figure>"""
        for title, fname, cap in gallery
    )

    # Mol-1 run status & Joint Boltz-2 x Mol-1 Consensus Table (rolling updates)
    if mol1_data is None:
        mol1_status_row = """
        <tr class="row-pending">
          <td><span class="pill-pending">SUBMITTED / PENDING</span></td>
          <td><b>Mol-1-constraint Full-Panel Cross-Check</b></td>
          <td>67 systems queued</td>
          <td>Pending initial completions.</td>
        </tr>"""
        mol1_section6_html = ""
    else:
        n_m1_done = mol1_data.get("n_completed", len(mol1_data["rows"]))
        n_m1_tot = mol1_data.get("total_systems", n_pairs)
        n_m1_run = mol1_data.get("n_running", 0)
        n_m1_fail = mol1_data.get("n_failed_oom", 0)
        pct = int(round(100 * n_m1_done / max(1, n_m1_tot)))

        def tier_badge(t: str) -> str:
            if "Tier 1" in t:
                return "<span class='pill-done'>Tier 1 · Consensus Hit</span>"
            if "Tier 2" in t:
                return "<span class='pill-pending'>Tier 2 · Divergent</span>"
            return "<span class='badge' style='background:#f1f5f9;color:#475569'>Tier 3 · Consensus Neg</span>"

        m1_rows_sorted = sorted(
            mol1_data["rows"],
            key=lambda m: (-m.get("joint_mean_cf", 0.0), m["substrate"], m["enzyme"]),
        )
        mol1_trs = []
        for m in m1_rows_sorted:
            b2 = lk[(m["enzyme"], m["substrate"])]
            d_min = m.get("d_min_A", m.get("d_c4p_min_A", 99.0))
            d_mean = m.get("d_mean_A", m.get("d_c4p_mean_A", 99.0))
            min_cof = m.get("min_cof_A", m.get("min_llp_A", 99.0))
            n_cof_cl = m.get("n_cof_clashes", m.get("n_llp_clashes", 0))
            tier = m.get("tier", "Tier 2 · Divergent")
            j_mean = m.get("joint_mean_cf", 0.5 * (b2["clash_filtered_p_nac_mean"] + m["clash_filtered_p_nac_mean"]))
            mol1_trs.append(
                f"<tr><td>{tier_badge(tier)}</td>"
                f"<td>{step_badge(m.get('group', b2['group']))}</td>"
                f"<td><code>{m['enzyme']}</code> × <code>{m['substrate']}</code></td>"
                f"<td><b>{b2['clash_filtered_p_nac_mean']:.2f}</b> <span class='muted'>(raw {b2['raw_p_nac_mean']:.2f}, cf {b2['n_clash_free']}/{b2['n_present']})</span></td>"
                f"<td><b>{m['clash_filtered_p_nac_mean']:.2f}</b> <span class='muted'>(raw {m['raw_p_nac_mean']:.2f}, cf {m['n_clash_free']}/5, cof-clash {n_cof_cl}/5)</span></td>"
                f"<td><b>{j_mean:.2f}</b></td>"
                f"<td>min {d_min:.2f} Å (mean {d_mean:.2f} Å) · minCof {min_cof:.2f} Å</td></tr>"
            )

        mol1_fig_html = ""
        if (FIGS / "fig_boltz2_vs_mol1.png").exists():
            mol1_fig_html = f"""
  <figure class="fig-card">
    <div class="fig-title">Fig. 5 · Joint Boltz-2 × Mol-1-constraint Concordance (Rolling: {n_m1_done}/{n_m1_tot} Completed · {n_m1_run} Running)</div>
    <img src="{img_uri('fig_boltz2_vs_mol1.png')}" alt="Joint Boltz-2 vs Mol-1 Concordance"/>
    <figcaption>Auto-updated as Mol-1 fleet results complete. Top-right green quadrant = <b>Tier 1 Consensus Hits</b> (CF ≥ 0.30 in both independent models); off-diagonal = <b>Tier 2 Divergent</b> (flags competing traps or model sensitivity); bottom-left = <b>Tier 3 Consensus Negatives</b>.</figcaption>
  </figure>"""

        mol1_section6_html = f"""
  <h3>Joint Boltz-2 × Mol-1-constraint Consensus Ranking (Rolling: {n_m1_done}/{n_m1_tot} Completed · {n_m1_run} Running)</h3>
  {mol1_fig_html}
  <p class="muted" style="margin:0 0 8px;">
    Candidates are evaluated <b>jointly</b> across both independent structure predictors under <code>{ver}</code>:
    <b>Tier 1 (Consensus Hit)</b> = CF ≥ 0.30 in <i>both</i> Boltz-2 &amp; Mol-1;
    <b>Tier 2 (Divergent)</b> = CF ≥ 0.30 in one model only (flags competing non-productive traps or model sensitivity);
    <b>Tier 3 (Consensus Neg)</b> = CF &lt; 0.30 in both models.
  </p>
  <div class="tbl-wrap">
    <table>
      <thead>
        <tr><th>Consensus Tier</th><th>Step</th><th>Complex</th><th>Boltz-2 (CF / raw / cf)</th><th>Mol-1 (CF / raw / cf)</th><th>Joint Mean</th><th>Mol-1 Geometry</th></tr>
      </thead>
      <tbody>{"".join(mol1_trs)}</tbody>
    </table>
  </div>"""

        if exp_data and exp_data.get("rows"):
            exp_trs = []
            for er in sorted(exp_data["rows"], key=lambda z: (-z["b2_cf"], -z["b2_raw"], z["substrate"])):
                m1_cell = (
                    f"<b>{er['m1_cf']:.2f}</b> <span class='muted'>(cf {er['m1_ncf']}/5, dmin {er['m1_dmin']:.2f} Å)</span>"
                    if er["m1_cf"] is not None
                    else "<span class='pill-pending'>IN-FLIGHT</span>"
                )
                exp_trs.append(
                    f"<tr><td><code>{er['enzyme']}</code> ({er['mech']})</td><td><code>{er['substrate']}</code></td>"
                    f"<td><b>{er['b2_cf']:.3f}</b> <span class='muted'>(raw {er['b2_raw']:.3f}, cf {er['b2_ncf']}/5, HF {er['b2_hf']}/5)</span></td>"
                    f"<td>{er['b2_dmin']:.2f} Å</td><td>{m1_cell}</td></tr>"
                )
            mol1_section6_html += f"""
  <h3>Step 1 Route 2 (<code>PA55_CGCG</code>) &amp; Route 3 (<code>PA6_HHHH</code>) Expansion Panel (16/16 Boltz-2 Done · Mol-1 In-Flight)</h3>
  <p class="muted" style="margin:0 0 8px;">
    Targets the tetramer Step 1 bottleneck via 5 long-chain/internal-amide natural scaffolds (<code>AAC_4UHO</code> nylon-12 ω-TA, <code>Lat_2CJG</code>, <code>SpuC</code>, <code>Fms1</code>, <code>MAO-N D5</code>) and 3 Zone 3 polar-track redesigns (<code>W58A</code> + <code>L164Q</code> / <code>F86Y</code>). Wild-type <code>AAC_4UHO</code> (<code>CF 0.163</code>, 5/5 cf) and <code>PjTA W58A/L164Q/F86Y</code> (<code>CF 0.200</code>, 4/5 cf on HHHH; <code>raw 0.641</code> on CGCG) break the 0.00 tetramer barrier!
  </p>
  <div class="tbl-wrap">
    <table>
      <thead><tr><th>Candidate (Class)</th><th>Target</th><th>Boltz-2 (CF / raw / cf / HF)</th><th>Boltz-2 d_min</th><th>Mol-1 Cross-Check</th></tr></thead>
      <tbody>{"".join(exp_trs)}</tbody>
    </table>
  </div>"""

        pill_cls = "pill-done" if n_m1_done >= n_m1_tot else "pill-pending"
        pill_txt = "COMPLETED" if n_m1_done >= n_m1_tot else f"ROLLING ({n_m1_done}/{n_m1_tot} · {pct}%)"
        row_cls = "row-done" if n_m1_done >= n_m1_tot else "row-pending"
        mol1_status_row = f"""
        <tr class="{row_cls}">
          <td><span class="{pill_cls}">{pill_txt}</span></td>
          <td><b>Mol-1-constraint Full-Panel Cross-Check (All {n_m1_tot} Unified Systems)</b></td>
          <td>{n_m1_done} completed · {n_m1_run} actively running on 12-GPU fleet · {n_m1_fail} OOM/retry</td>
          <td>Updated on a rolling basis via <code>score_mol1_unified.py</code>. Completed complexes appear in the Joint Boltz-2 × Mol-1 table (Section 6); in-flight complexes remain excluded from completed Mol-1 statistics until all 5 <code>.cif</code> models finish.</td>
        </tr>"""

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Inverse Nylon Oligomer Cascade (−NH₂ ⇌ −OH) — Co-Design Walkthrough</title>
<style>
  :root {{
    --bg:#ffffff; --ink:#0f172a; --muted:#475569; --line:#e2e8f0; --soft:#f8fafc;
    --ta:#1d4ed8; --amdh:#059669; --sdr:#7c3aed; --mdr:#d97706; --warn:#b45309; --red:#dc2626;
    --sidebar-w:248px;
  }}
  * {{ box-sizing:border-box; }}
  html {{ scroll-behavior:smooth; }}
  body {{
    font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
    color:var(--ink); background:var(--bg); margin:0; line-height:1.55;
  }}

  /* Layout with Sticky Sidebar Navigation */
  .layout {{ display:flex; min-height:100vh; }}
  nav.sidebar {{
    width:var(--sidebar-w); flex:0 0 var(--sidebar-w);
    position:sticky; top:0; height:100vh; overflow-y:auto;
    background:#0f172a; color:#e2e8f0; padding:22px 16px;
    border-right:1px solid #1e293b;
  }}
  nav.sidebar .brand {{ font-weight:800; font-size:0.98rem; color:#ffffff; letter-spacing:-0.01em; margin-bottom:4px; }}
  nav.sidebar .meta {{ font-size:0.75rem; color:#94a3b8; margin-bottom:18px; padding-bottom:14px; border-bottom:1px solid #1e293b; }}
  nav.sidebar a {{
    display:flex; align-items:baseline; gap:8px;
    padding:8px 10px; margin:3px 0; border-radius:7px;
    color:#cbd5e1; text-decoration:none; font-size:0.84rem; font-weight:500;
    transition:background 0.15s, color 0.15s;
  }}
  nav.sidebar a:hover {{ background:#1e293b; color:#ffffff; }}
  nav.sidebar a.active {{ background:#1d4ed8; color:#ffffff; font-weight:700; }}
  nav.sidebar a .num {{ font-size:0.72rem; opacity:0.75; font-weight:700; min-width:16px; }}
  nav.sidebar .legend {{ margin-top:22px; padding-top:14px; border-top:1px solid #1e293b; font-size:0.74rem; color:#94a3b8; }}
  nav.sidebar .legend-item {{ display:flex; align-items:center; gap:7px; margin:5px 0; }}
  nav.sidebar .dot {{ width:9px; height:9px; border-radius:50%; display:inline-block; }}

  main {{ flex:1; min-width:0; max-width:1180px; padding:28px 34px 72px; margin:0 auto; }}

  @media (max-width:1020px) {{
    .layout {{ flex-direction:column; }}
    nav.sidebar {{
      width:100%; height:auto; position:sticky; top:0; z-index:50;
      padding:10px 14px; display:flex; flex-wrap:wrap; align-items:center; gap:6px;
    }}
    nav.sidebar .brand, nav.sidebar .meta, nav.sidebar .legend {{ display:none; }}
    nav.sidebar a {{ padding:5px 9px; font-size:0.78rem; margin:0; }}
    main {{ padding:18px 16px 56px; }}
  }}

  /* Header & Pills */
  header {{
    border-bottom:2px solid var(--ink); padding-bottom:14px; margin-bottom:20px;
    display:flex; justify-content:space-between; align-items:flex-end; flex-wrap:wrap; gap:12px;
  }}
  header h1 {{ margin:0; font-size:1.68rem; letter-spacing:-0.02em; }}
  header .sub {{ color:var(--muted); font-size:0.88rem; margin-top:4px; }}
  .pill-verdict {{
    display:inline-block; padding:5px 12px; border-radius:999px; font-size:0.78rem;
    font-weight:700; background:#fef3c7; color:var(--warn); border:1px solid #fcd34d;
  }}
  .pill-done {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.72rem; font-weight:700; background:#dcfce7; color:#166534; }}
  .pill-pending {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.72rem; font-weight:700; background:#fef3c7; color:#92400e; border:1px solid #f59e0b; }}
  .pill-planned {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.72rem; font-weight:700; background:#e0e7ff; color:#3730a3; }}
  .pill-warn {{ display:inline-block; padding:1px 6px; border-radius:4px; font-size:0.74rem; font-weight:700; background:#fee2e2; color:#991b1b; }}

  /* Section & Takeaway */
  section {{ scroll-margin-top:22px; margin-bottom:38px; }}
  h2 {{
    font-size:1.30rem; margin:0 0 10px; padding-bottom:7px;
    border-bottom:2px solid var(--line); display:flex; align-items:center; gap:9px;
  }}
  h2 .sec-num {{
    background:var(--ink); color:#fff; font-size:0.78rem; font-weight:800;
    padding:2px 8px; border-radius:6px;
  }}
  h3 {{ font-size:1.02rem; margin:18px 0 8px; color:var(--ink); }}
  .takeaway {{
    background:#eff6ff; border-left:4px solid var(--ta); padding:11px 15px;
    border-radius:0 8px 8px 0; font-size:0.92rem; margin:0 0 16px; color:#1e293b;
  }}
  .takeaway b {{ color:#0f172a; }}
  .callout {{
    background:#fffbeb; border-left:4px solid #d97706; padding:12px 16px;
    border-radius:0 8px 8px 0; font-size:0.88rem; margin:14px 0;
  }}
  .muted {{ color:var(--muted); font-size:0.85em; }}

  /* Badges (Consistent Color Coding) */
  .badge {{ display:inline-block; padding:2px 7px; border-radius:5px; font-size:0.72rem; font-weight:700; white-space:nowrap; }}
  .b-ta {{ background:#dbeafe; color:#1e40af; }}
  .b-amdh {{ background:#d1fae5; color:#065f46; }}
  .b-adh {{ background:#ede9fe; color:#5b21b6; }}
  .b-mdr {{ background:#fef3c7; color:#92400e; }}

  /* Cards & Grids */
  .kpi-grid {{ display:grid; grid-template-columns:repeat(4,1fr); gap:12px; margin:16px 0 8px; }}
  .card-grid-3 {{ display:grid; grid-template-columns:repeat(3,1fr); gap:14px; margin:12px 0 18px; }}
  .card-grid-2 {{ display:grid; grid-template-columns:repeat(2,1fr); gap:14px; margin:12px 0 18px; }}
  @media (max-width:860px) {{
    .kpi-grid, .card-grid-3, .card-grid-2 {{ grid-template-columns:1fr; }}
  }}
  .kpi, .card {{
    background:var(--soft); border:1px solid var(--line); border-radius:10px;
    padding:13px 15px; border-top:3px solid var(--ta);
  }}
  .kpi.g, .card.g {{ border-top-color:var(--amdh); }}
  .kpi.p, .card.p {{ border-top-color:var(--sdr); }}
  .kpi.o, .card.o {{ border-top-color:var(--mdr); }}
  .kpi .k {{ font-size:0.72rem; text-transform:uppercase; letter-spacing:0.05em; color:var(--muted); font-weight:700; }}
  .kpi .v {{ font-size:1.12rem; font-weight:800; margin:4px 0; }}
  .kpi .d {{ font-size:0.79rem; color:var(--muted); }}
  .card h4 {{ margin:0 0 6px; font-size:0.95rem; }}
  .card p, .card ul {{ margin:4px 0; font-size:0.85rem; color:#334155; }}
  .card ul {{ padding-left:18px; }}

  /* Figures & Gallery */
  .fig-card {{
    margin:14px 0 20px; padding:14px; border:1px solid var(--line);
    border-radius:10px; background:#fff; box-shadow:0 1px 3px rgba(15,23,42,0.04);
  }}
  .fig-title {{ font-weight:700; font-size:0.94rem; margin-bottom:8px; color:var(--ink); }}
  .fig-card img {{ width:100%; height:auto; display:block; border-radius:6px; border:1px solid #f1f5f9; }}
  figcaption {{ font-size:0.84rem; color:var(--muted); margin-top:8px; }}
  .gallery-grid {{ display:grid; grid-template-columns:repeat(2,1fr); gap:14px; }}
  @media (max-width:900px) {{ .gallery-grid {{ grid-template-columns:1fr; }} }}
  .gallery-grid .fig-card {{ margin:0; }}

  /* Tables & Progressive Disclosure */
  .tbl-wrap {{ overflow-x:auto; }}
  table {{ width:100%; border-collapse:collapse; font-size:0.83rem; margin:8px 0 14px; }}
  th, td {{ padding:7px 9px; border-bottom:1px solid var(--line); text-align:left; vertical-align:top; }}
  th {{ background:var(--soft); font-weight:700; border-top:1px solid var(--line); white-space:nowrap; }}
  th.sortable {{ cursor:pointer; user-select:none; }}
  th.sortable:hover {{ background:#e2e8f0; }}
  tr.row-pending {{ background:#fffbeb; }}
  code {{ background:#f1f5f9; padding:1px 5px; border-radius:4px; font-size:0.84em; font-family:ui-monospace,SFMono-Regular,Menlo,monospace; }}

  details {{
    margin:12px 0; border:1px solid var(--line); border-radius:9px;
    padding:10px 14px; background:var(--soft);
  }}
  summary {{ cursor:pointer; font-weight:700; font-size:0.90rem; color:var(--ta); list-style-position:outside; margin-left:14px; }}
  .filter-bar {{ display:flex; flex-wrap:wrap; gap:8px; align-items:center; margin:10px 0; }}
  .filter-bar input {{
    padding:6px 10px; border:1px solid #cbd5e1; border-radius:6px; font-size:0.83rem; min-width:210px;
  }}
  .filter-btn {{
    padding:4px 10px; border:1px solid #cbd5e1; border-radius:999px; background:#fff;
    font-size:0.78rem; font-weight:600; cursor:pointer; color:#334155;
  }}
  .filter-btn.active {{ background:var(--ink); color:#fff; border-color:var(--ink); }}

  /* Formula box */
  .eq-box {{
    background:#f8fafc; border:1px solid #cbd5e1; border-radius:8px; padding:11px 14px;
    font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:0.83rem; margin:8px 0;
  }}
</style>
</head>
<body>
<div class="layout">

<!-- Sticky Walkthrough Navigation -->
<nav class="sidebar" aria-label="Section Navigation">
  <div class="brand">Nylon Oligomer Co-Design</div>
  <div class="meta">Unified <code>{ver}</code> · {now}<br/>326 Boltz-2 complexes · {n_pairs} tracked pairs</div>
  <a href="#s1-objective" class="active"><span class="num">01</span> Target Reactions &amp; Goal</a>
  <a href="#s2-routes"><span class="num">02</span> Route Selection</a>
  <a href="#s3-discovery"><span class="num">03</span> Enzyme Classes &amp; Discovery</a>
  <a href="#s4-workflow"><span class="num">04</span> Workflow &amp; Candidate Funnel</a>
  <a href="#s5-scoring"><span class="num">05</span> Scoring &amp; Ranking Logic</a>
  <a href="#s6-results"><span class="num">06</span> Results &amp; Visualizations</a>
  <a href="#s7-status"><span class="num">07</span> Run Status &amp; Discussion</a>

  <div class="legend">
    <div style="font-weight:700;color:#e2e8f0;margin-bottom:6px;">Consistent Color Key</div>
    <div class="legend-item"><span class="dot" style="background:#1d4ed8"></span> Step 1 · ω-TA (PLP)</div>
    <div class="legend-item"><span class="dot" style="background:#059669"></span> Step 1 · AmDH (NAD⁺)</div>
    <div class="legend-item"><span class="dot" style="background:#7c3aed"></span> Step 2 · SDR (NADPH/Mg²⁺)</div>
    <div class="legend-item"><span class="dot" style="background:#d97706"></span> Step 2 · MDR (NADH/Zn²⁺)</div>
  </div>
</nav>

<main>
<header>
  <div>
    <h1>Inverse Nylon Oligomer Cascade (<code>−NH₃⁺ ⇌ −OH</code>)</h1>
    <div class="sub">Self-Contained Walkthrough · Grounded in <code>data/unified_summary.json</code> (<code>{ver}</code>, clash cutoff &lt;{cut} Å) · {now}</div>
  </div>
  <div><span class="pill-verdict">VERDICT: CONDITIONAL GO (4-Construct Purified PA55_CG Screen)</span></div>
</header>

<!-- ====================================================================== -->
<!-- SECTION 1: TARGET REACTIONS & OBJECTIVE -->
<!-- ====================================================================== -->
<section id="s1-objective">
  <h2><span class="sec-num">1</span> Target Reactions &amp; Objective</h2>
  <div class="takeaway">
    <b>Takeaway:</b> We aim to convert the terminal primary amine of a nylon oligomer into a terminal alcohol (<code>R–CH₂–NH₃⁺ ⇌ R–CHO ⇌ R–CH₂–OH</code>) to create ω-hydroxy acid monomers for <b>sequence-controlled poly(ester amide)s (PEAs)</b> — running the exact inverse of the alcohol-to-amine cascade in Valentino et al. (<i>Green Chem.</i> 2025).
  </div>

  {build_reaction_svg()}

  <div class="kpi-grid">
    <div class="kpi">
      <div class="k">Wave 1 · Step 1 ω-TAs (PA55_CG)</div>
      <div class="v">OaTA {lk[('OaTA_WT','PA55_CG')]['clash_filtered_p_nac_mean']:.2f} · PjTA W58A {lk[('PjTA_W58A','PA55_CG')]['clash_filtered_p_nac_mean']:.2f}</div>
      <div class="d">Both 5/5 clash-free in covalent ExtAld → test side-by-side</div>
    </div>
    <div class="kpi p">
      <div class="k">Wave 1 · Step 2 ADHs (PA55_CG)</div>
      <div class="v">LbADH {lk[('LbADH_WT','PA55_CG')]['clash_filtered_p_nac_mean']:.2f} · HtADH V51Q {lk[('HtADH_W49R_V51Q','PA55_CG')]['clash_filtered_p_nac_mean']:.2f}</div>
      <div class="d">NADPH (+Mg²⁺/Mn²⁺!) &amp; pan-oligomer NADH (in-house)</div>
    </div>
    <div class="kpi g">
      <div class="k">Stage 2 · Redox-Closed AmDHs</div>
      <div class="v">V156A {lk[('LE_AmDH_v11_M329A_V156A','PA55_CG')]['clash_filtered_p_nac_mean']:.2f} (CG) · Y238A {lk[('LE_AmDH_v11_M329A_Y238A','PA66_MA')]['clash_filtered_p_nac_mean']:.2f} (MA)</div>
      <div class="d">5/5 cf vs. v11 parent ({lk[('LE_AmDH_v11_parent','PA55_CG')]['clash_filtered_p_nac_mean']:.2f}/{lk[('LE_AmDH_v11_parent','PA66_MA')]['clash_filtered_p_nac_mean']:.2f}); defer to Stage 2</div>
    </div>
    <div class="kpi o">
      <div class="k">Blocking Prerequisite (Gate 0)</div>
      <div class="v">RT+MS/MS + Isolated Steps</div>
      <div class="d">Verify CG/HH standards &amp; aldehyde stability before coupling</div>
    </div>
  </div>
</section>

<!-- ====================================================================== -->
<!-- SECTION 2: ROUTE SELECTION -->
<!-- ====================================================================== -->
<section id="s2-routes">
  <h2><span class="sec-num">2</span> Route Selection</h2>
  <div class="takeaway">
    <b>Takeaway:</b> We prioritize <b>Route 1 (<code>PA55_CG</code> diad → <code>HO-CG</code> → ligate)</b> for Wave 1 because it is the most soluble, easiest to test <i>in vitro</i> (and potentially <i>in vivo</i>), and has strong clash-free candidates for both steps; Routes 2 &amp; 3 (tetramers) are gated on solving Step 1 steric/polarity bottlenecks.
  </div>

  <div class="card-grid-3">
    <div class="card">
      <h4>Route 1 (Primary): PA55_CG Diad → Ligate</h4>
      <p><b>Substrate:</b> <code>PA55_CG</code> (C5 cadaverine + C5 glutarate, MW 216 Da, 1 internal amide).</p>
      <ul>
        <li>Convert half of <code>CG</code> to <code>HO-CG</code>, then ligate with unmodified <code>CG</code> to form <code>HO-CGCG</code>.</li>
        <li><b>Why first:</b> Highest solubility, only route with Wave-1-ready Step 1 + Step 2 hits.</li>
        <li><b>Trade-off:</b> Downstream ligation selectivity (avoiding <code>CG–CG</code> side-product).</li>
      </ul>
    </div>
    <div class="card o">
      <h4>Route 2 (Direct): PA55_CGCG Tetrad</h4>
      <p><b>Substrate:</b> <code>PA55_CGCG</code> (C5+C5 tetrad, MW 414 Da, 3 internal amides).</p>
      <ul>
        <li>Synthesize full <code>CGCG</code> first, then convert terminal <code>−NH₃⁺ → −OH</code> directly (no ligation step).</li>
        <li><b>Current status:</b> Step 2 solved (<code>HtADH W49R/V51Q</code> CF 0.71, <code>ChnD</code> 0.48); Step 1 pre-reaction LLP CF = 0.00 (ExtAld fits 5/5).</li>
      </ul>
    </div>
    <div class="card p">
      <h4>Route 3 (Upcycling): PA6_HHHH Tetramer</h4>
      <p><b>Substrate:</b> <code>PA6_HHHH</code> (4× 6-aminohexanoate from PA6 hydrolysis, MW 471 Da, 3 amides).</p>
      <ul>
        <li>Starts at tetramer because enzymatic PA6 hydrolysis yields oligomer distributions (not clean diads).</li>
        <li><b>Current status:</b> Multiple Step 2 winners (<code>ADHA</code> 0.72, <code>LbADH</code> 0.67, <code>GkADH368</code> 0.60); Step 1 is the bottleneck (pre-reaction CF = 0.00; ExtAld fits 5/5).</li>
      </ul>
    </div>
  </div>

  <p class="muted" style="margin-top:-6px;">
    <b>Companion C6+C6 benchmark (<code>PA66_MA</code> / <code>PA66_MAMA</code>, MW 244 / 471 Da) &amp; <code>PA6_HH</code>:</b> Retained alongside true C5+C5 (<code>PA55_CG</code> / <code>CGCG</code>). Comparing C5 vs. C6 directly exposed a <b>~2.5 Å molecular-ruler effect</b> that differentiates pan-oligomer designs (<code>HtADH W49R/V51Q</code>) from rigid C6-only clamps (<code>HtADH W49R/I285R</code>).
  </p>

  <figure class="fig-card">
    <div class="fig-title">Fig. 1 · Stoichiometric Cascade Architectures, Cofactor Coupling &amp; Conditional-Go Gate</div>
    <img src="{img_uri('fig2_cascade_architectures_and_process.png')}" alt="Cascade Architectures and Gating"/>
    <figcaption>Explicitly separates balanced stoichiometry (AmDH+ADH closed-loop vs. TA+AlaDH+ADH vs. TA+LbADH+iPrOH) from unverified operating performance (dissolved concentration, aldehyde stability, regeneration flux). First wet-lab milestone: authenticated <code>HO-CG</code> via isolated Step 1 and Step 2 assays before coupling.</figcaption>
  </figure>
</section>

<!-- ====================================================================== -->
<!-- SECTION 3: RELEVANT ENZYME CLASSES & CANDIDATE DISCOVERY -->
<!-- ====================================================================== -->
<section id="s3-discovery">
  <h2><span class="sec-num">3</span> Relevant Enzyme Classes &amp; Candidate Discovery</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Rather than picking enzymes from memory, two 3M-token autonomous discovery campaigns (<code>enzyme_discovery_agent</code>) plus a &lt;40%-identity PDB fold screen harvested <b>814 candidates across 16 mechanism families</b>, uncovering key non-obvious hits like thermophilic <code>LysEDH</code> (EC 1.4.1.15) and <code>LbADH</code>/<code>GkADH368</code>/<code>ChnD</code>.
  </div>

  <div class="card-grid-2">
    <div class="card">
      <h4>Step 1 Classes (<code>R–CH₂–NH₃⁺ ⇌ R–CHO</code>)</h4>
      <ul>
        <li><span class="badge b-ta">Class-III ω-TA (Fold-Type I)</span> PLP-dependent, pyruvate acceptor. Open dual-pocket homodimers (<code>OaTA_WT</code>, <code>PjTA W58A</code>) — <b>Wave 1 primary</b>.</li>
        <li><span class="badge b-amdh">LysEDH-derived AmDH (EC 1.4.1.15)</span> NAD⁺-dependent oxidative deamination (zero pyruvate, redox-self-sufficient with NADH-ADH). Surfaced from primary literature (<code>LE-AmDH-v11</code>) — <b>Stage 2 primary</b>.</li>
        <li><span class="badge" style="background:#f1f5f9;color:#475569">Ruled Out Folds</span> Canonical/nat-AmDHs (<code>Ch1+</code>, <code>CfusAmDH</code>, <code>AmDH4</code>: pocket too narrow, CF ≤ 0.002), Fold-Type IV (R)-TAs (<code>ATA-117</code>: 0.00), and FAD putrescine oxidase (<code>2YG3</code>: 15.7 Å off-register).</li>
      </ul>
    </div>
    <div class="card p">
      <h4>Step 2 Classes (<code>R–CHO ⇌ R–CH₂–OH</code>)</h4>
      <ul>
        <li><span class="badge b-adh">Mg²⁺ / Metal-Free SDR</span> Short-chain dehydrogenases with canonical Ser/Tyr/Lys triad (<code>LbADH_WT</code> NADPH+Mg²⁺, <code>GkSDR287_WT</code> NADH) — <b>highest diad &amp; broad tetramer scores</b>.</li>
        <li><span class="badge b-mdr">Zn²⁺-Dependent MDR ADH</span> Medium-chain NADH reductases (<code>HtADH W49R/V51Q</code> on in-house plasmid, <code>GkADH368_WT</code>, <code>ChnD_WT</code>, <code>ADHA</code>) — <b>thermophilic NADH arm</b>.</li>
        <li><span class="badge" style="background:#cffafe;color:#155e75">Group III Fe/Zn-ADH</span> <code>Ahr_WT</code> strong on C6 diad (0.70), inactive on tetramers (0.00).</li>
        <li><span class="badge" style="background:#f1f5f9;color:#475569">Ruled Out Fold</span> TIM-barrel AKRs (<code>DkgA</code> &amp; <code>TpAKR</code> scored 0/2; 18 AKRs triaged in Track B).</li>
      </ul>
    </div>
  </div>

  <details>
    <summary>Discovery Audit Summary (100% of Ranked Leads Accounted For in <code>CANDIDATE_SELECTION_AUDIT.md</code>)</summary>
    <div class="tbl-wrap">
      <table>
        <thead><tr><th>Campaign</th><th>Harvested Coverage</th><th>Ranked Leads</th><th>Modeled / Cluster Rep</th><th>Excluded (with Explicit Basis)</th><th>Top Uncovered Leads</th></tr></thead>
        <tbody>
          <tr>
            <td><b>Step 1 Discovery</b><br/>(3M-token agent)</td>
            <td>542 candidates (9 families; 194 lit mentions)</td>
            <td>7 ranked + <code>LysEDH</code> harvest</td>
            <td>6 ranked + <code>LysEDH</code> lineage</td>
            <td>1 excluded (<code>Q0C8G1</code>, Fold-Type IV D-AA-AT)</td>
            <td><code>OaTA_WT</code> (A6WVC6), <code>LysEDH/LE-AmDH</code> (Q9AJC6)</td>
          </tr>
          <tr>
            <td><b>Step 2 Track B</b><br/>(3M-token agent)</td>
            <td>272 candidates (7 families; 92 lit mentions)</td>
            <td>46 ranked</td>
            <td>14 directly modeled + 6 cluster reps (&gt;95% ID)</td>
            <td>6 redundant (&gt;93% ID), 18 AKR fold (0/2 sentinels), 2 off-target (quinone/enoyl)</td>
            <td><code>LbADH_WT</code> (Q84EX5), <code>GkADH368</code> (Q5KW77), <code>GkSDR287</code> (Q5L232), <code>ChnD</code> (C0STX5)</td>
          </tr>
          <tr>
            <td><b>Step 2 Track A</b><br/>(&lt;40%-ID PDB screen)</td>
            <td>5 distinct folds (≤ 2.5 Å)</td>
            <td>5 fold reps</td>
            <td>5 modeled as holo dimers</td>
            <td>0</td>
            <td><code>Ahr_WT</code> (P27250), <code>SsADH_WT</code> (P39462)</td>
          </tr>
        </tbody>
      </table>
    </div>
  </details>
</section>

<!-- ====================================================================== -->
<!-- SECTION 4: MODELING WORKFLOW & CANDIDATE FUNNEL -->
<!-- ====================================================================== -->
<section id="s4-workflow">
  <h2><span class="sec-num">4</span> Modeling Workflow &amp; Candidate Funnel</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Across 26 batches, we co-folded <b>326 Boltz-2 holo-oligomer complexes</b> using native assemblies, covalent PLP internal/external aldimines, and physiological protonation states — narrowing 814 harvested leads down to <b>4 core Wave-1 constructs</b> (plus 2 Stage-2 AmDHs).
  </div>

  <figure class="fig-card">
    <div class="fig-title">Fig. 2 · Quantitative Discovery-to-Shortlist Funnel &amp; Enzyme-Family Structural Performance</div>
    <img src="{img_uri('fig_funnel_and_families.png')}" alt="Candidate Funnel and Enzyme Family Breakdown"/>
    <figcaption>Left (A): Exact candidate attrition from discovery harvest to Wave-1 shortlist (log scale). Right (B): Best clash-filtered <code>p_NAC</code> per enzyme family under <code>{ver}</code>, illustrating why Class-III ω-TAs, LysEDH-AmDHs, SDRs, and Zn²⁺-MDRs succeed while canonical AmDHs, Fold-Type IV TAs, and AKRs fail.</figcaption>
  </figure>

  <h3>Modeling Parameters &amp; Native Assembly Provenance</h3>
  <p style="font-size:0.87rem;margin:4px 0 10px;">
    <b>Tool &amp; Settings:</b> Boltz-2 diffusion (<code>200</code> steps, <code>5</code> samples/complex, batched ColabFold MMseqs2 MSA, explicit cofactors &amp; structural/catalytic metals). For ω-TAs, we modeled both the pre-reaction covalent <code>CCD: LLP</code> internal aldimine and the post-attack covalent external aldimine (<code>PLP=N-substrate</code> + free <code>Lys287</code>). Independent <b>Mol-1-constraint</b> cross-checks are currently running (Section 7).
  </p>

  <div class="tbl-wrap">
    <table>
      <thead><tr><th>Scaffold</th><th>PDB Asymmetric Unit</th><th>Solution Functional Unit (Lit.)</th><th>Modeled Boltz-2 Assembly</th><th>Critical Assay / Tag Implication</th></tr></thead>
      <tbody>
        <tr><td><code>OaTA_WT</code> / <code>PjTA</code></td><td>Dimer (<code>5GHF</code>, <code>6TB1</code>)</td><td>Obligate homodimer (<code>A2</code>)</td><td><code>A2 + 2×LLP287</code> (+ <code>ExtAld</code>)</td><td>Active site spans dimer interface; standard N-term His-tag.</td></tr>
        <tr><td><code>LbADH_WT</code></td><td>Tetramer (<code>1ZK4</code>, D2)</td><td><b>Mg²⁺/Mn²⁺ homotetramer (<code>A4</code>)</b></td><td><b><code>A4 + 4×NDP + 2×MG</code></b> (verified)</td><td><b>CRITICAL:</b> C-term <code>Gln252</code> coordinates structural Mg²⁺ (1.85–1.96 Å). <b>N-term tag ONLY</b> + 1–2 mM Mg²⁺/Mn²⁺!</td></tr>
        <tr><td><code>HtADH</code> / <code>GkADH368</code></td><td>Tetramer (<code>1RJW</code>, dimer-of-dimers)</td><td>Homotetramer (<code>A4</code>)</td><td>Catalytic dimer <code>A2 + 2×NAI + 4×ZN</code></td><td>Each dimer contains complete catalytic + structural Zn²⁺ active sites; matches Josh's in-house plasmid.</td></tr>
        <tr><td><code>LE-AmDH-v11</code> / <code>Ch1+</code></td><td>Dimer (<code>6G1H</code>/<code>1BW9</code>-like)</td><td>Homodimer (<code>A2</code>)</td><td>Matched homodimer <code>A2 + 2×NAD</code></td><td>Upgraded from early monomer runs (purged) so parent &amp; control comparisons are strictly assembly-matched.</td></tr>
      </tbody>
    </table>
  </div>
</section>

<!-- ====================================================================== -->
<!-- SECTION 5: SCORING & RANKING LOGIC -->
<!-- ====================================================================== -->
<section id="s5-scoring">
  <h2><span class="sec-num">5</span> Scoring &amp; Ranking Logic</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Every pose across all routes is scored by one versioned, clash-aware equation (<code>{ver}</code>) that zeros any heavy-atom steric overlap &lt;{cut} Å, keeps the full sample count in the denominator, and checks stability via leave-one-out (<code>LOO</code>) and alternative-width sensitivity.
  </div>

  <div class="card-grid-2">
    <div class="card">
      <h4>1. Continuous Near-Attack Conformation (<code>p_NAC</code>)</h4>
      <div class="eq-box">
        <b>Hydride (AmDH / ADH):</b><br/>
        p_NAC = exp(-0.5 * (max(0, d - 3.5) / 0.5)²) × exp(-0.5 * ((θ - 107°) / 18°)²)<br/>
        <span class="muted">d = cofactor C4N···reactive C (Å); θ = C4N–C–O/N attack angle (°)</span><br/><br/>
        <b>Transaminase (ω-TA):</b><br/>
        p_NAC = exp(-0.5 * (max(0, d - 3.2) / 0.6)²)  [0 if not head-first]<br/>
        <span class="muted">d = LLP.C4'···substrate terminal NH₂ (Å); head-first = d(NH₂) &lt; d(COO⁻)</span>
      </div>
      <p><b>Mechanism separation:</b> Step 1 and Step 2 scores are never multiplied into an uncalibrated "cascade probability."</p>
    </div>
    <div class="card o">
      <h4>2. Clash Filtering, QC &amp; Validation Scope</h4>
      <ul>
        <li><b><code>CF</code> vs. <code>raw</code>:</b> Any pose with heavy-atom substrate–environment distance <b>&lt; {cut} Å</b> is zeroed in <code>CF</code> (denominator stays full <code>n</code>, never dropping failed poses).</li>
        <li><b>Input-graph QC:</b> Flags intraligand collapses (&lt;1.05 Å) or broken bonds: <b>{n_qc_ok}/{n_poses}</b> poses QC-OK, <b>{n_cf_poses}/{n_poses}</b> clash-free.</li>
        <li><b>Sensitivity checks:</b> Every row reports <b><code>LOO</code></b> (min–max mean dropping 1 pose) and <b><code>Alt Scorer</code></b> (d₀=3.2/0.6 Å, 110°±27.5°).</li>
        <li><b>Retrospective benchmark (Valentino 2025):</b> Spearman <b>ρ = +0.84, p = 0.0043</b> on 9 <code>Ch1-AmDH</code> variants — validates geometry for <i>prioritization</i>, not as a calibrated rate or yield predictor.</li>
      </ul>
    </div>
  </div>
</section>

<!-- ====================================================================== -->
<!-- SECTION 6: MODELING RESULTS & INTUITIVE VISUALIZATIONS -->
<!-- ====================================================================== -->
<section id="s6-results">
  <h2><span class="sec-num">6</span> Modeling Results &amp; Intuitive Visualizations</h2>
  <div class="takeaway">
    <b>Takeaway:</b> <b>Route 1 (<code>PA55_CG</code>)</b> is ready for a 4-construct purified screen across both steps (<code>OaTA_WT</code> &amp; <code>PjTA W58A</code> × <code>LbADH_WT</code> &amp; <code>HtADH W49R/V51Q</code>); <b>Routes 2 &amp; 3</b> have strong clash-free Step 2 enzymes while Step 1 requires either covalent-intermediate validation or polar-track engineering.
  </div>

  <figure class="fig-card">
    <div class="fig-title">Fig. 3 · Executive Route Comparison: Top Candidates Across Josh's Three Target Routes</div>
    <img src="{img_uri('fig0_three_routes_top_candidates.png')}" alt="Top Candidates Across Three Routes"/>
    <figcaption>One-glance summary of <code>PA55_CG</code> (Route 1), <code>PA55_CGCG</code> (Route 2), and <code>PA6_HHHH</code> (Route 3) pulled directly from <code>data/unified_summary.json</code> (<code>{ver}</code>).</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title">Fig. 4 · Unified v2.0 Cross-Oligomer Matrix (C5+C5 vs. C6+C6 Molecular-Ruler Effect, Raw vs. CF + LOO)</div>
    <img src="{img_uri('fig1_fair_route_matrix.png')}" alt="Cross-Oligomer Matrix"/>
    <figcaption>Highlights the ~2.5 Å C5-vs-C6 molecular-ruler shift: <code>HtADH W49R/V51Q</code> stays clash-free across all 4 PA55/PA66 substrates (0.53–0.71), whereas <code>HtADH W49R/I285R</code> drops on shorter C5 <code>PA55_CG</code> (0.64 → 0.19). Likewise, <code>LE-AmDH M329A/V156A</code> beats <code>Y238A</code> by 4.3× on C5 <code>PA55_CG</code>.</figcaption>
  </figure>

  <h3>Top-Candidate Comparison Table (Live from <code>unified_summary.json</code>)</h3>
  <div class="tbl-wrap">
    <table>
      <thead>
        <tr>
          <th>Wave / Step</th><th>Construct</th><th>Mut.</th><th>Modeled Assembly</th><th>Cofactor / Metal</th>
          <th>PA55_CG (C5+C5)</th><th>PA66_MA (C6+C6)</th><th>Tetramer (HHHH / CGCG)</th><th>Key Rationale &amp; Caveats</th>
        </tr>
      </thead>
      <tbody>{top_trs}</tbody>
    </table>
  </div>

  <div class="callout">
    <b>Covalent External Aldimine (<code>ExtAld</code>) Resolution of ω-TA Pre-Reaction Clashes:</b>
    In pre-reaction <code>LLP287</code> co-folds, both <code>OaTA_WT</code> and <code>PjTA W58A</code> show <code>substrate-N···LLP.NZ</code> overlaps (1.3–1.9 Å) in 2–3/5 poses. Modeling the true post-attack <b>covalent external aldimine (<code>PLP=N-substrate</code> + free <code>Lys287</code>)</b> yields <b>5/5 clash-free poses</b> with catalytic <code>Lys287.NZ···Cα</code> = 2.81–3.37 Å for <code>OaTA_WT</code> (CG, MA, HHHH) and <code>PjTA W58A/WT</code> (MA, CGCG, HHHH) — confirming the active site physically accommodates the full oligomer and that pre-reaction overlaps reflect a Boltz-2 diffusion-prior artifact (independently confirmed below by Mol-1, which shows <b>0/20 LLP clashes</b>).
  </div>

  {mol1_section6_html}

  <h3>3D Active-Site Pose Hypotheses (Single-Model Views · Not Ensemble Occupancy)</h3>
  <div class="gallery-grid">
    {gallery_html}
  </div>

  <!-- Collapsible Interactive Appendices -->
  <h3 style="margin-top:26px;">Interactive Data Appendices (Progressive Disclosure)</h3>

  <details>
    <summary>Appendix A · Complete Unified v2.0 Table ({n_pairs} Enzyme–Substrate Pairs — Searchable, Filterable &amp; Sortable)</summary>
    <div class="filter-bar">
      <input type="text" id="appA-search" placeholder="Filter enzyme or substrate (e.g. HtADH, PA55)..." oninput="filterAppA()"/>
      <button class="filter-btn active" onclick="setGroupFilter('ALL', this)">All ({n_pairs})</button>
      <button class="filter-btn" onclick="setGroupFilter('Step1_TA', this)">Step 1 ω-TA</button>
      <button class="filter-btn" onclick="setGroupFilter('Step1_AmDH', this)">Step 1 AmDH</button>
      <button class="filter-btn" onclick="setGroupFilter('Step2_ADH', this)">Step 2 ADH/SDR</button>
      <span id="appA-count" class="muted" style="margin-left:auto;"></span>
    </div>
    <div class="tbl-wrap">
      <table id="appA-table">
        <thead>
          <tr>
            <th class="sortable" onclick="sortTable('appA-table',0)">Group ↕</th>
            <th class="sortable" onclick="sortTable('appA-table',1)">Enzyme ↕</th>
            <th class="sortable" onclick="sortTable('appA-table',2)">Substrate ↕</th>
            <th>Assembly</th>
            <th class="sortable" onclick="sortTable('appA-table',4,true)">n/ok/cf/≤4Å ↕</th>
            <th class="sortable" onclick="sortTable('appA-table',5,true)">min NB ↕</th>
            <th class="sortable" onclick="sortTable('appA-table',6,true)">Raw ↕</th>
            <th class="sortable" onclick="sortTable('appA-table',7,true)">Clash-Filt. ↕</th>
            <th class="sortable" onclick="sortTable('appA-table',8,true)">Alt Scorer ↕</th>
            <th>LOO Range</th>
          </tr>
        </thead>
        <tbody>{sum_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix B · Per-Pose Clash &amp; Geometry Audit for Core Wave-1 &amp; Stage-2 Candidates ({len(fw_poses)} Poses)</summary>
    <div class="tbl-wrap">
      <table id="appB-table">
        <thead>
          <tr><th>Enzyme</th><th>Substrate</th><th>Model</th><th>QC</th><th>Reactive Dist</th><th>Angle / HF</th><th>Worst Nonbonded Pair</th><th>Clash (&lt;{cut} Å)</th><th>Raw → CF</th></tr>
        </thead>
        <tbody>{pose_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix C · Verified First-Wave Construct Ordering Specifications (<code>FIRST_WAVE_CONSTRUCT_SPECS.csv</code>)</summary>
    <div class="tbl-wrap">
      <table>
        <thead>
          <tr><th>Construct</th><th>UniProt / PDB</th><th>Role</th><th>Mutations</th><th>Tag Rule</th><th>Solution Oligomer</th><th>Cofactor</th><th>Metal / Buffer</th><th>Length</th></tr>
        </thead>
        <tbody>{spec_trs}</tbody>
      </table>
    </div>
  </details>
</section>

<!-- ====================================================================== -->
<!-- SECTION 7: RUN STATUS & DISCUSSION POINTS -->
<!-- ====================================================================== -->
<section id="s7-status">
  <h2><span class="sec-num">7</span> Run Status &amp; Discussion Points</h2>
  <div class="takeaway">
    <b>Takeaway:</b> All core Boltz-2 evaluations across PA55/PA66/PA6 are complete, and the <b>full 67-system Mol-1-constraint cross-check is rolling out across a 12-GPU fleet</b> (live progress below; completed systems are ranked jointly in Section 6). Next wet-lab step is Gate 0 analyte qualification before ordering constructs.
  </div>

  <h3>Computational Run Status (Completed vs. Pending)</h3>
  <div class="tbl-wrap">
    <table>
      <thead><tr><th>Status</th><th>Workstream</th><th>Scope</th><th>Key Output / Notes</th></tr></thead>
      <tbody>
        <tr>
          <td><span class="pill-done">COMPLETED</span></td>
          <td><b>Unified v2.0 Boltz-2 Panel &amp; Native Assemblies</b></td>
          <td>326 holo-complexes · {n_pairs} tracked pairs · {n_poses} poses</td>
          <td>Includes <code>LbADH_WT</code> <code>A4+2×Mg²⁺</code> tetramer, matched <code>A2</code> AmDHs, true C5 <code>PA55_CG/CGCG</code> (Batches 10–12), and pan-oligomer <code>HtADH W49R/V51Q</code>.</td>
        </tr>
        <tr>
          <td><span class="pill-done">COMPLETED</span></td>
          <td><b>Covalent External Aldimine (<code>ExtAld</code>) Verification</b></td>
          <td><code>OaTA_WT</code> &amp; <code>PjTA_WT/W58A</code> across CG, MA, CGCG, HHHH</td>
          <td>5/5 clash-free on <code>OaTA_WT</code> (CG/MA/HHHH) and <code>PjTA_WT</code> (CGCG/HHHH); rules out steric blockage of the catalytic intermediate.</td>
        </tr>
        <tr>
          <td><span class="pill-done">COMPLETED</span></td>
          <td><b>Zone 1–4 Chemistry Diagnostics &amp; Long-Chain PDB Screen</b></td>
          <td>CPU structural audit + RCSB PDB ≤ 2.3 Å query</td>
          <td>Identified buried amide-1 desolvation walls (<code>L164N/Q</code>, <code>F86Y/H</code>, <code>A230S/T</code>) + 3 unmodeled long-chain leads (<code>4UHO</code> nylon-12 AAC, <code>2CJG</code> Lat, <code>1RSG</code> Fms1).</td>
        </tr>
        {mol1_status_row}
        <tr>
          <td><span class="pill-planned">PLANNED NEXT</span></td>
          <td><b>Route 2/3 Step 1 Engineering &amp; New Scaffolds</b></td>
          <td>Zone 3 polar-track mutants + <code>4UHO</code>/<code>2CJG</code>/<code>1RSG</code></td>
          <td>Hold until Mol-1 cross-check finishes and colleague aligns on Route 2/3 priority vs. Wave-1 <code>PA55_CG</code> screen.</td>
        </tr>
      </tbody>
    </table>
  </div>

  <h3>Wet-Lab Gating &amp; Key Discussion Points for Collaborators</h3>
  <div class="card-grid-2">
    <div class="card o">
      <h4>Mandatory Experimental Gates (Before Full Order)</h4>
      <ul>
        <li><b>Gate 0 (Analytical Qualification):</b> Confirm authentic amine, aldehyde, and alcohol standards by <b>RT + MS/MS</b> (<code>PA66_MA</code> &amp; <code>PA6_HH</code> share nominal mass 244 Da; <code>PA55_CG</code> = 216 Da). Measure aldehyde spike recovery &amp; stability in amine-containing buffer.</li>
        <li><b>Gate 1 (Isolated Half-Reactions):</b> Test Step 1 (<code>OaTA_WT</code> vs. <code>PjTA W58A</code> + <code>PjTA_WT</code>; quantify aldehyde + alanine) and Step 2 (<code>LbADH_WT</code> with <b>1–2 mM Mg²⁺/Mn²⁺ &amp; N-term tag ONLY</b> vs. <code>HtADH W49R/V51Q</code> + <code>HtADH_WT</code>; quantify alcohol + acid) separately with native-substrate positive controls and a true no-enzyme blank.</li>
        <li><b>Gate 2 (Coupling &amp; Regeneration):</b> Couple only after both isolated steps show time-dependent product above blanks; verify &gt;1 turnover beyond limiting cofactor pool.</li>
      </ul>
    </div>
    <div class="card">
      <h4>Open Decisions for Today's Discussion</h4>
      <ul>
        <li><b>First-wave substrate:</b> Confirm <code>PA55_CG</code> (C5+C5, 216 Da) as primary screen vs. running <code>PA66_MA</code> (244 Da) in parallel to test the modeled molecular-ruler effect.</li>
        <li><b>Construct order scope:</b> Lock the 4-construct Wave 1 core (<code>OaTA_WT</code>, <code>PjTA W58A</code>, <code>LbADH_WT</code>, <code>HtADH W49R/V51Q</code> on in-house plasmid) + defer <code>LE-AmDH-v11 + M329A/V156A</code> to Stage 2?</li>
        <li><b>Route 2/3 Step 1 priority:</b> Should we immediately model the Zone 3 polar-track mutants (<code>L164N/Q</code>, <code>F86Y/H</code>, <code>A230S/T</code>) and nylon-12 ω-TA (<code>4UHO</code>) once Mol-1 finishes, or wait for Gate 1 <code>PA55_CG</code> data?</li>
        <li><b>Ligation &amp; polymerization interface:</b> How will <code>HO-CG</code> → <code>HO-CGCG</code> ligation selectivity be controlled downstream?</li>
      </ul>
    </div>
  </div>
</section>

</main>
</div>

<script>
// 1. Active sidebar section highlight on scroll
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

// 2. Appendix A search & group filter
let currentGroup = 'ALL';
function setGroupFilter(g, btn) {{
  currentGroup = g;
  document.querySelectorAll('.filter-btn').forEach(b => b.classList.remove('active'));
  if (btn) btn.classList.add('active');
  filterAppA();
}}
function filterAppA() {{
  const q = (document.getElementById('appA-search')?.value || '').toLowerCase().trim();
  const rows = document.querySelectorAll('#appA-table tbody tr');
  let shown = 0;
  rows.forEach(tr => {{
    const grpOk = currentGroup === 'ALL' || tr.dataset.group === currentGroup;
    const txtOk = !q || tr.innerText.toLowerCase().includes(q);
    const vis = grpOk && txtOk;
    tr.style.display = vis ? '' : 'none';
    if (vis) shown++;
  }});
  const cnt = document.getElementById('appA-count');
  if (cnt) cnt.textContent = `Showing ${{shown}} of ${{rows.length}} rows`;
}}
filterAppA();

// 3. Lightweight click-to-sort table columns
const sortState = {{}};
function sortTable(tableId, colIdx, isNum = false) {{
  const tbl = document.getElementById(tableId);
  const tbody = tbl.tBodies[0];
  const rows = Array.from(tbody.rows);
  const key = tableId + ':' + colIdx;
  const asc = !sortState[key];
  sortState[key] = asc;
  rows.sort((a, b) => {{
    const ca = a.cells[colIdx], cb = b.cells[colIdx];
    const va = isNum ? parseFloat(ca.dataset.num ?? ca.innerText) : ca.innerText.trim().toLowerCase();
    const vb = isNum ? parseFloat(cb.dataset.num ?? cb.innerText) : cb.innerText.trim().toLowerCase();
    if (isNum) return asc ? (va - vb) : (vb - va);
    return asc ? va.localeCompare(vb) : vb.localeCompare(va);
  }});
  rows.forEach(r => tbody.appendChild(r));
}}
</script>
</body>
</html>
"""


def main():
    OUT_HTML.write_text(build_html())
    print(f"Wrote 100% self-contained 7-section HTML: {OUT_HTML} ({OUT_HTML.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
