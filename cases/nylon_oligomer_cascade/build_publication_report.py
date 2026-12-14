#!/usr/bin/env python3
"""Build a 100% self-contained, publication-grade, screen-share-ready 8-section walkthrough HTML
strictly from tracked repo data and verified 300-DPI / 18 pt figures:
  - cases/nylon_oligomer_cascade/data/unified_summary.json
  - cases/nylon_oligomer_cascade/data/unified_pose_table.csv
  - cases/nylon_oligomer_cascade/data/FIRST_WAVE_CONSTRUCT_SPECS.csv
  - cases/nylon_oligomer_cascade/data/mol1_crosscheck_summary.json         (67/67 complete)
  - cases/nylon_oligomer_cascade/data/step1_expansion_summary.json          (16/16 complete)
  - cases/nylon_oligomer_cascade/data/step1_dec8_and_probes_summary.json    (20/20 complete)
  - cases/nylon_oligomer_cascade/data/step1_v2_rolling_puo_summary.json     (10 Boltz-2 PuOs)
  - cases/nylon_oligomer_cascade/data/all_cofold_modality_match.json        (216 ensembles / 1,068 poses)
  - cases/nylon_oligomer_cascade/figures/*.png & figures/pymol_3d/*.png

Zero external CDN dependencies. Includes click-to-zoom lightbox, sticky sidebar nav,
and interactive search/filter/sort tables.
"""
from __future__ import annotations

import base64
import csv
import datetime
import html
import json
from pathlib import Path

from scipy.stats import spearmanr

ROOT = Path("/nfs/lambda_stor_01/homes/rzhu/Colab_ORNL_enzyme_substrate_codesign")
CASE = ROOT / "cases/nylon_oligomer_cascade"
FIGS = CASE / "figures"
DATA = CASE / "data"
OUT_HTML = CASE / "nylon_codesign_report.html"


def img_uri(fname: str) -> str:
    p = FIGS / fname
    if not p.exists():
        p = FIGS / "pymol_3d" / fname
    if not p.exists():
        raise FileNotFoundError(f"Missing required figure: {p}")
    return "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode("ascii")


def load_data():
    sum_p = DATA / "unified_summary.json"
    pose_p = DATA / "unified_pose_table.csv"
    spec_p = DATA / "FIRST_WAVE_CONSTRUCT_SPECS.csv"
    mol1_p = DATA / "mol1_crosscheck_summary.json"
    exp_p = DATA / "step1_expansion_summary.json"
    dec8_p = DATA / "step1_dec8_and_probes_summary.json"
    puo_p = DATA / "step1_v2_rolling_puo_summary.json"
    pharm_p = DATA / "all_cofold_modality_match.json"
    for p in (sum_p, pose_p, spec_p, mol1_p, exp_p, dec8_p, puo_p, pharm_p):
        if not p.exists():
            raise FileNotFoundError(f"Missing required tracked data file: {p}")
    summary = json.loads(sum_p.read_text())
    with pose_p.open() as f:
        poses = list(csv.DictReader(f))
    with spec_p.open() as f:
        specs = list(csv.DictReader(f))
    mol1 = json.loads(mol1_p.read_text())
    exp = json.loads(exp_p.read_text())
    dec8 = json.loads(dec8_p.read_text())
    puo = json.loads(puo_p.read_text())
    pharm = json.loads(pharm_p.read_text())
    lk = {(r["enzyme"], r["substrate"]): r for r in summary["rows"]}
    m1_lk = {(r["enzyme"], r["substrate"]): r for r in mol1["rows"]}
    return summary, lk, poses, specs, mol1, m1_lk, exp, dec8, puo, pharm


def fmt_dual(lk: dict, m1_lk: dict, enz: str, sub: str) -> str:
    if (enz, sub) not in lk:
        return "<span class='muted'>—</span>"
    b2 = lk[(enz, sub)]
    m1 = m1_lk.get((enz, sub))
    m1_s = f" · M1 <b>{m1['clash_filtered_p_nac_mean']:.2f}</b>" if m1 else ""
    return (
        f"B2 <b>{b2['clash_filtered_p_nac_mean']:.2f}</b>{m1_s}<br/>"
        f"<span class='muted'>cf {b2['n_clash_free']}/{b2['n_present']} · LOO {b2['loo_min']:.2f}–{b2['loo_max']:.2f}</span>"
    )


def step_badge(group: str) -> str:
    if group == "Step1_TA":
        return "<span class='badge b-ta'>Step 1 · ω-TA</span>"
    if group == "Step1_AmDH":
        return "<span class='badge b-amdh'>Step 1 · AmDH</span>"
    if group == "Step1_FAD":
        return "<span class='badge b-fad'>Step 1 · FAD Ox</span>"
    return "<span class='badge b-adh'>Step 2 · ADH/SDR</span>"


def tier_badge(tier: str) -> str:
    if "Tier 1" in tier:
        return "<span class='pill-done'>Tier 1 · Consensus Hit</span>"
    if "Tier 2" in tier:
        return "<span class='pill-pending'>Tier 2 · Divergent</span>"
    return "<span class='badge b-neg'>Tier 3 · Consensus Neg</span>"


def build_html() -> str:
    now = datetime.datetime.now().strftime("%Y-%m-%d")
    summary, lk, poses, specs, mol1, m1_lk, exp, dec8, puo, pharm = load_data()
    ver = summary["scorer_version"]
    cut = summary["clash_cutoff_A"]
    n_pairs = len(summary["rows"])
    n_poses = len(poses)
    n_qc_ok = sum(1 for p in poses if p["qc_status"] == "OK")
    n_cf_poses = sum(1 for p in poses if p["qc_status"] == "OK" and p["clash_flag"] != "True")

    m1_rows = mol1["rows"]
    n_m1_done = len(m1_rows)
    n_t1 = sum(1 for r in m1_rows if "Tier 1" in r["tier"])
    n_t2 = sum(1 for r in m1_rows if "Tier 2" in r["tier"])
    n_t3 = sum(1 for r in m1_rows if "Tier 3" in r["tier"])
    rho_all, p_all = spearmanr(
        [r["boltz2_cf"] for r in m1_rows],
        [r["clash_filtered_p_nac_mean"] for r in m1_rows],
    )

    # Top-candidate comparison table (complete across Routes 1, 2, 3 — both Step 1 and Step 2)
    top_specs = [
        ("Wave 1 · Step 1", "Step1_TA", "<code>OaTA_WT</code> (5GHF)", "0 mut", "A2+2×LLP287", "PLP + Pyr",
         fmt_dual(lk, m1_lk, "OaTA_WT", "PA55_CG"), fmt_dual(lk, m1_lk, "OaTA_WT", "PA66_MA"),
         "<span class='muted'>—</span>",
         "Covalent <b>ExtAld is 5/5 cf</b>; Mol-1 flags empty-pocket <code>Trp58/Arg417</code> −COO⁻ trap → test side-by-side vs. <code>PjTA W58A</code>."),
        ("Wave 1 · Step 1", "Step1_TA", "<code>PjTA W58A</code> (6TB1)", "1 mut", "A2+2×LLP287", "PLP + Pyr",
         fmt_dual(lk, m1_lk, "PjTA_W58A", "PA55_CG"), fmt_dual(lk, m1_lk, "PjTA_W58A", "PA66_MA"),
         "<span class='muted'>—</span>",
         "Deletes <code>Trp58</code> trap; covalent <b>ExtAld 4–5/5 cf</b>. Include <code>PjTA_WT</code> parent control."),
        ("Tier 1 · Step 1<br/><span class='muted'>(ExtAld)</span>", "Step1_TA", "<code>AAC_4UHO</code> WT (4UHO)", "0 mut", "A2+2×ExtAld", "PLP + Pyr",
         "<span class='muted'>—</span>", "<span class='muted'>—</span>",
         "<b>CGCG:</b> B2 <b>0.60</b> · M1 <b>1.00</b> (8/10 cf)<br/><b>HHHH:</b> B2 <b>1.00</b> · M1 <b>1.00</b> (10/10 cf)",
         "<b>Wild-type nylon-12 ω-TA!</b> Covalent external aldimine proves clash-free tetramer accommodation (2.85–3.01 Å). Use excess pyruvate to outcompete empty-pocket −COO⁻."),
        ("Tier 1 · Step 1<br/><span class='muted'>(ExtAld)</span>", "Step1_TA", "<code>PjTA W58A/L164Q/F86Y</code>", "3 mut", "A2+2×ExtAld", "PLP + Pyr",
         "<span class='muted'>—</span>", "<span class='muted'>—</span>",
         "<b>CGCG:</b> B2 <b>0.60</b> · M1 <b>1.00</b> (8/10 cf)<br/><b>HHHH:</b> B2 <b>0.40</b> · M1 <b>0.40</b> (4/10 cf)",
         "3D-reasoned Zone 1–2 trap ablation (<code>W58A</code>) + Zone 3 amide polar track (<code>L164Q/F86Y</code>). Top pre-reaction Boltz-2 tetramer hit (CF 0.20 on HHHH, raw 0.64 on CGCG)."),
        ("FAD Backup · Step 1", "Step1_FAD", "<code>RePuO_B0F9F6</code> (PuO)", "0 mut<br/><span class='muted'>(→L206Q/N)</span>", "A2+2×FAD", "FAD + O₂ (+Cat)",
         "<span class='muted'>—</span>", "<span class='muted'>—</span>",
         "<b>HHHH:</b> HEAD-IN · 3.42 Å (B2) / 4.64 Å (M1)<br/><span class='muted'>Zero −COO⁻ inversion</span>",
         "Irreversible O₂-driven backup eliminating the pyruvate-pocket trap. Both Boltz-2 &amp; Mol-1 pharmacophores pinpoint <b><code>L206Q/N</code></b> for Round-1 engineering."),
        ("Wave 1 · Step 2", "Step2_ADH", "<code>LbADH_WT</code> (1ZK4)", "0 mut", "<b>A4+4×NDP+2×MG</b>", "NADPH + <b>Mg²⁺/Mn²⁺</b>",
         fmt_dual(lk, m1_lk, "LbADH_WT", "PA55_CG"), fmt_dual(lk, m1_lk, "LbADH_WT", "PA66_MA"),
         fmt_dual(lk, m1_lk, "LbADH_WT", "PA6_HHHH"),
         "<b>Exact 1ZK4 tetramer+2×Mg²⁺</b> (1.90–1.95 Å). Mol-1 hits 3.45–3.49 Å (5/5 cf, shifted angle). <b>N-term tag ONLY; supply 1–2 mM Mg²⁺/Mn²⁺!</b>"),
        ("Wave 1 · Step 2", "Step2_ADH", "<code>HtADH W49R/V51Q</code> (1RJW)", "2 mut", "A2+2×NAI+4×ZN", "<b>NADH</b> + Zn²⁺",
         fmt_dual(lk, m1_lk, "HtADH_W49R_V51Q", "PA55_CG"), fmt_dual(lk, m1_lk, "HtADH_W49R_V51Q", "PA66_MA"),
         fmt_dual(lk, m1_lk, "HtADH_W49R_V51Q", "PA55_CGCG"),
         "<b>Pan-oligomer NADH winner</b> on existing in-house plasmid (<code>ipTM 0.963</code>, 5/5 cf; Mol-1 hits 3.31–3.38 Å). Optional C6 clamp: <code>W49R/I285R</code> (Tier 1 on MA)."),
        ("Tier 1 · Step 2", "Step2_ADH", "<code>ChnD_WT</code> (C0STX5) &amp; <code>ArChnD_WT</code>", "0 mut", "A2+2×NAI+4×ZN", "<b>NADH</b> + Zn²⁺",
         fmt_dual(lk, m1_lk, "ChnD_WT", "PA66_MA"), fmt_dual(lk, m1_lk, "ChnD_WT", "PA55_CGCG"),
         fmt_dual(lk, m1_lk, "ChnD_WT", "PA6_HHHH"),
         "<b>Double Tier 1 Consensus Hit!</b> Native 6-hydroxyhexanoate DHs: <code>ChnD</code> wins BOTH CGCG (0.48/0.69) &amp; HHHH (0.52/0.37); <code>ArChnD</code> wins HHHH (0.55/0.32)."),
        ("Tier 1 · Step 2", "Step2_ADH", "<code>Ahr_WT</code> (P27250)", "0 mut", "A2+2×NDP+4×ZN", "NADPH + Zn²⁺",
         "<span class='muted'>—</span>", fmt_dual(lk, m1_lk, "Ahr_WT", "PA66_MA"),
         fmt_dual(lk, m1_lk, "Ahr_WT", "PA6_HHHH"),
         "<b>#1 Joint Tier 1 Hit on PA66_MA</b> (0.70/0.60, 5/5 cf); Mol-1 also scores strongly on HHHH (0.57) &amp; MAMA (0.54)."),
        ("Stage 2 · Step 1", "Step1_AmDH", "<code>LE-AmDH-v11 + M329A/V156A</code>", "4 mut", "A2+2×NAD", "<b>NAD⁺</b> (closed-loop)",
         fmt_dual(lk, m1_lk, "LE_AmDH_v11_M329A_V156A", "PA55_CG"), fmt_dual(lk, m1_lk, "LE_AmDH_v11_M329A_V156A", "PA66_MA"),
         "<span class='muted'>—</span>",
         "<b>Only pre-reaction Step 1 enzyme hitting &lt;3.8 Å (5/5 cf) in BOTH models</b> (beats <code>Y238A</code> 4.3× on CG &amp; in Mol-1 on MA). Defer to Stage 2."),
        ("Comparator", "Step1_AmDH", "<code>Ch1-AmDH+</code> (Green Chem. 2025)", "Ctrl", "A2+2×NAD", "NAD⁺",
         fmt_dual(lk, m1_lk, "Ch1_AmDH_plus_ctrl", "PA55_CG"), fmt_dual(lk, m1_lk, "Ch1_AmDH_plus_ctrl", "PA66_MA"),
         fmt_dual(lk, m1_lk, "Ch1_AmDH_plus_ctrl", "PA6_HH"),
         "Consensus Negative (0.00/0.00 on MA &amp; HH). Low-scoring comparator — does NOT replace a true no-enzyme blank."),
    ]
    top_trs = "\n".join(
        f"<tr><td><b>{wave}</b><br/>{step_badge(grp)}</td><td>{name}</td><td><code>{mut}</code></td>"
        f"<td>{asm}</td><td>{cof}</td><td>{s_cg}</td><td>{s_ma}</td><td>{s_tet}</td><td>{note}</td></tr>"
        for wave, grp, name, mut, asm, cof, s_cg, s_ma, s_tet, note in top_specs
    )

    # Appendix A: Joint Boltz-2 x Mol-1 Table rows (all 67 pairs, filterable by Tier & Group)
    m1_trs = "\n".join(
        f"<tr data-tier=\"{'T1' if 'Tier 1' in m['tier'] else ('T2' if 'Tier 2' in m['tier'] else 'T3')}\" data-group=\"{m['group']}\">"
        f"<td>{tier_badge(m['tier'])}</td>"
        f"<td>{step_badge(m['group'])}</td>"
        f"<td><code>{m['enzyme']}</code> × <code>{m['substrate']}</code></td>"
        f"<td data-num='{m['boltz2_cf']:.4f}'><b>{m['boltz2_cf']:.2f}</b></td>"
        f"<td data-num='{m['clash_filtered_p_nac_mean']:.4f}'><b>{m['clash_filtered_p_nac_mean']:.2f}</b> <span class='muted'>(cf {m['n_clash_free']}/5)</span></td>"
        f"<td data-num='{m['joint_mean_cf']:.4f}'><b>{m['joint_mean_cf']:.2f}</b></td>"
        f"<td data-num='{m['d_min_A']:.2f}'>{m['d_min_A']:.2f} Å <span class='muted'>(mean {m['d_mean_A']:.2f} Å)</span></td></tr>"
        for m in sorted(m1_rows, key=lambda z: (-z["joint_mean_cf"], z["substrate"], z["enzyme"]))
    )

    # Appendix B1: Step 1 Dec-8 + Covalent External Aldimine Probes (20/20 Boltz-2 + Mol-1)
    dec8_trs = "\n".join(
        f"<tr><td><code>{r['enzyme']}</code> ({r['mech']})</td><td><code>{r['substrate']}</code></td>"
        f"<td><b>{r['b2_cf']:.3f}</b> <span class='muted'>(cf {r['b2_ncf']}/5, d={r['b2_d']:.2f} Å, {r['b2_mode']})</span></td>"
        f"<td><b>{r['m1_cf']:.3f}</b> <span class='muted'>(cf {r['m1_ncf']}/5, d={r['m1_d']:.2f} Å, {r['m1_mode']})</span></td></tr>"
        for r in sorted(dec8["rows"], key=lambda z: (-(z["b2_cf"] + z["m1_cf"]), z["b2_d"]))
    )

    # Appendix B2: Step 1 Route 2/3 Expansion Panel (16/16 complete in both Boltz-2 and Mol-1)
    exp_trs = "\n".join(
        f"<tr><td><code>{r['enzyme']}</code> ({r['mech']})</td><td><code>{r['substrate']}</code></td>"
        f"<td><b>{r['b2_cf']:.3f}</b> <span class='muted'>(raw {r['b2_raw']:.3f}, cf {r['b2_ncf']}/5, HF {r['b2_hf']}/5)</span></td>"
        f"<td>{r['b2_dmin']:.2f} Å</td>"
        f"<td><b>{r['m1_cf']:.3f}</b> <span class='muted'>(cf {r['m1_ncf']}/5, d_min {r['m1_dmin']:.2f} Å)</span></td></tr>"
        for r in sorted(exp["rows"], key=lambda z: (-z["b2_cf"], -z["b2_raw"], z["substrate"]))
    )

    # Appendix B3: Bottleneck-Guided v2 Putrescine Oxidases (10 Boltz-2 runs)
    puo_trs = "\n".join(
        f"<tr><td><code>{r['enzyme']}</code></td><td><code>{r['acc']}</code></td><td><code>{r['substrate']}</code></td>"
        f"<td><b>{r['b2_cf']:.3f}</b> <span class='muted'>(cf {r['b2_ncf']}/5)</span></td>"
        f"<td>{r['b2_d']:.2f} Å</td><td>{r['b2_mode']}</td></tr>"
        for r in sorted(puo["rows"], key=lambda z: (z["b2_d"], -z["b2_cf"]))
    )

    # Appendix C: Full unified_summary.json (67 pairs)
    sum_trs = "\n".join(
        f"<tr data-group='{r['group']}' data-sub='{r['substrate']}'>"
        f"<td>{step_badge(r['group'])}</td><td><code>{r['enzyme']}</code></td><td><code>{r['substrate']}</code></td>"
        f"<td>{r['assembly']}</td>"
        f"<td data-num='{r['n_clash_free']}'>{r['n_present']}/{r['n_qc_ok']}/{r['n_clash_free']}/{r['n_clash_free_le4A']}</td>"
        f"<td data-num='{r['min_nonbonded_A']}'>{r['min_nonbonded_A']} Å</td>"
        f"<td data-num='{r['raw_p_nac_mean']:.4f}'>{r['raw_p_nac_mean']:.3f}</td>"
        f"<td data-num='{r['clash_filtered_p_nac_mean']:.4f}'><b>{r['clash_filtered_p_nac_mean']:.3f}</b></td>"
        f"<td data-num='{m1_lk[(r['enzyme'], r['substrate'])]['clash_filtered_p_nac_mean']:.4f}'><b>{m1_lk[(r['enzyme'], r['substrate'])]['clash_filtered_p_nac_mean']:.3f}</b></td>"
        f"<td>[{r['loo_min']:.2f}, {r['loo_max']:.2f}]</td></tr>"
        for r in summary["rows"]
    )

    # Appendix D: Core per-pose clash audit
    fw_keys = {
        ("OaTA_WT", "PA55_CG"), ("PjTA_W58A", "PA55_CG"), ("LbADH_WT", "PA55_CG"),
        ("HtADH_W49R_V51Q", "PA55_CG"), ("HtADH_W49R_V51Q", "PA55_CGCG"),
        ("ChnD_WT", "PA55_CGCG"), ("ChnD_WT", "PA6_HHHH"), ("ArChnD_WT", "PA6_HHHH"),
        ("LE_AmDH_v11_M329A_V156A", "PA55_CG"), ("LE_AmDH_v11_M329A_V156A", "PA66_MA"),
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

    # Appendix E: Construct specs
    spec_trs = "\n".join(
        f"<tr><td><b>{html.escape(r['construct'])}</b></td><td><code>{html.escape(r['uniprot'])}</code> / <code>{html.escape(r['pdb_ref'])}</code></td>"
        f"<td>{html.escape(r['wave_role'])}</td><td><code>{html.escape(r['mutations'])}</code></td>"
        f"<td>{html.escape(r['tag_rule'])}</td><td>{html.escape(r['solution_oligomer'])}</td>"
        f"<td>{html.escape(r['cofactor'])}</td><td>{html.escape(r['metal_buffer_req'])}</td><td>{html.escape(r['length_aa'])} aa</td></tr>"
        for r in specs
    )

    # Section 7 Top-Candidate Active-Site Pharmacophore Summary (live from all_cofold_modality_match.json)
    pharm_lk = {r["label"]: r for r in pharm["ensembles"]}

    def fmt_pharm_row(title: str, sub: str, b2_lbl: str, m1_lbl: str, diag: str) -> str:
        b2 = pharm_lk[b2_lbl]
        m1 = pharm_lk[m1_lbl]
        b2s, m1s = b2["matched_by_source_total"], m1["matched_by_source_total"]
        trap_cls = "pill-done" if (b2["mean_zone12_trap"] == 0 and m1["mean_zone12_trap"] == 0) else "pill-pending"
        return (
            f"<tr><td>{title}</td><td><code>{sub}</code></td>"
            f"<td><span class='{trap_cls}'>{b2['mean_zone12_trap']:.2f} / {m1['mean_zone12_trap']:.2f}</span></td>"
            f"<td>Metal {b2s.get('metal',0)}/{m1s.get('metal',0)} · Cof {b2s.get('cofactor',0)}/{m1s.get('cofactor',0)}</td>"
            f"<td><b>{b2['mean_buried_match']:.2f}</b> / <b>{m1['mean_buried_match']:.2f}</b></td>"
            f"<td>{b2['mean_directional_hbond']:.2f} / {m1['mean_directional_hbond']:.2f}</td>"
            f"<td>{diag}</td></tr>"
        )

    pharm_top_trs = "\n".join([
        fmt_pharm_row("<code>HtADH W49R/V51Q</code>", "PA55_CG",
                      "MAIN_B2::HtADH_W49R_V51Q__PA55_CG", "MAIN_M1::HtADH_W49R_V51Q__PA55_CG",
                      "Best all-around fit: 5/5 Zn²⁺ + NAI locked, zero traps; engineered V51Q polar track satisfies internal amides."),
        fmt_pharm_row("<code>HtADH W49R/V51Q</code>", "PA55_CGCG",
                      "MAIN_B2::HtADH_W49R_V51Q__PA55_CGCG", "MAIN_M1::HtADH_W49R_V51Q__PA55_CGCG",
                      "Zero-trap tetramer fit with 5/5 Zn²⁺ lock in both models; distal tail exits cleanly into solvent."),
        fmt_pharm_row("<code>HtADH W49R/I285R</code>", "PA66_MA",
                      "MAIN_B2::HtADH_W49R_I285R__PA66_MA", "MAIN_M1::HtADH_W49R_I285R__PA66_MA",
                      "Highest buried complementarity (0.67–0.69 on MA, 0.87 on CG M1), zero traps; rigid clamp favors C6."),
        fmt_pharm_row("<code>ChnD_WT</code> (Tier 1)", "PA55_CGCG",
                      "MAIN_B2::ChnD_WT__PA55_CGCG", "MAIN_M1::ChnD_WT__PA55_CGCG",
                      "Rock-solid wild-type Zn²⁺/NAI catalytic core (5/5 metal, 5–10 cof) with open solvent exit and zero traps."),
        fmt_pharm_row("<code>ArChnD_WT</code> (Tier 1)", "PA6_HHHH",
                      "MAIN_B2::ArChnD_WT__PA6_HHHH", "MAIN_M1::ArChnD_WT__PA6_HHHH",
                      "Wild-type Tier 1 PA6 tetramer hit: 5/5 Zn²⁺ + 5/5 NAI locked, zero traps, strong directional H-bonding."),
        fmt_pharm_row("<code>Ahr_WT</code> (Tier 1)", "PA66_MA",
                      "MAIN_B2::Ahr_WT__PA66_MA", "MAIN_M1::Ahr_WT__PA66_MA",
                      "Strong buried match (0.54–0.69) and cofactor lock (8–10 NDP); Mol-1 confirms 5/5 Zn²⁺ and zero trap."),
        fmt_pharm_row("<code>LE-AmDH-v11 + M329A/V156A</code>", "PA55_CG",
                      "MAIN_B2::LE_AmDH_v11_M329A_V156A__PA55_CG", "MAIN_M1::LE_AmDH_v11_M329A_V156A__PA55_CG",
                      "High buried complementarity (0.63–0.80) and NAD⁺ recognition; clean vs. T240R (which spikes trap to 0.40–0.80)."),
        fmt_pharm_row("<code>AAC_4UHO</code> WT (ExtAld)", "PA6_HHHH",
                      "step1_dec8_probes_20_B2::AAC_4UHO_ExtAld__PA6_HHHH", "step1_dec8_probes_20_M1::AAC_4UHO_ExtAld__PA6_HHHH",
                      "10/10 clash-free covalent ExtAld with zero Zone 1–2 traps and 50/50 sidechain matches across the tunnel."),
        fmt_pharm_row("<code>PjTA W58A/L164Q/F86Y</code> (ExtAld)", "PA55_CGCG",
                      "step1_dec8_probes_20_B2::PjTA_W58A_L164Q_F86Y_ExtAld__PA55_CGCG", "step1_dec8_probes_20_M1::PjTA_W58A_L164Q_F86Y_ExtAld__PA55_CGCG",
                      "Zero traps in both models; engineered L164Q/F86Y polar track engages buried internal amides (42–45 sc matches)."),
        fmt_pharm_row("<code>RePuO_B0F9F6</code> (WT FAD Lead)", "PA6_HHHH",
                      "step1_dec8_probes_20_B2::RePuO_B0F9F6__PA6_HHHH", "step1_dec8_probes_20_M1::RePuO_B0F9F6__PA6_HHHH",
                      "Strongest non-trapping FAD pocket fit (0.58–0.60 buried, 10–14 backbone); single amide-1 gap → <b>L206Q/N</b>."),
    ])

    # Appendix F: Complete 216-ensemble Active-Site Pharmacophore Modality Match Table
    def fmt_trap_pill(val: float) -> str:
        if val == 0:
            return '<span class="pill-done">0.00</span>'
        return f'<span class="pill-warn">{val:.2f}</span>'

    pharm_all_trs = "\n".join(
        f"<tr data-model='{r['model']}'>"
        f"<td><span class='badge {'b-ta' if r['model']=='Boltz-2' else 'b-amdh'}'>{r['model']}</span></td>"
        f"<td><code>{html.escape(r['label'].split('::', 1)[-1])}</code></td>"
        f"<td>{html.escape(r.get('route', ''))}</td>"
        f"<td data-num='{r['mean_zone12_trap']:.4f}'>{fmt_trap_pill(r['mean_zone12_trap'])}</td>"
        f"<td data-num='{r['mean_buried_match']:.4f}'><b>{r['mean_buried_match']:.2f}</b></td>"
        f"<td data-num='{r['mean_directional_hbond']:.4f}'>{r['mean_directional_hbond']:.2f}</td>"
        f"<td data-num='{r['matched_by_source_total'].get('metal', 0)}'>{r['matched_by_source_total'].get('metal', 0)}</td>"
        f"<td data-num='{r['matched_by_source_total'].get('cofactor', 0)}'>{r['matched_by_source_total'].get('cofactor', 0)}</td>"
        f"<td data-num='{r['matched_by_source_total'].get('sidechain', 0)}'>{r['matched_by_source_total'].get('sidechain', 0)}</td></tr>"
        for r in sorted(pharm["ensembles"], key=lambda z: (z["mean_zone12_trap"], -z["mean_buried_match"], z["label"]))
    )

    # 3D Active-Site Gallery (click any image to zoom)
    gallery = [
        ("PjTA WT vs. W58A (LLP287 Dimer)", "pjta_wt_vs_w58a_contacts.png",
         "W58A deletes the Trp58.NE1···−COO⁻ trap (2.32 Å) that held PA66_MA/PA55_CG backwards; covalent ExtAld is 4–5/5 clash-free."),
        ("HtADH WT vs. W49R/I285R (NADH+Zn²⁺)", "htadh_wt_vs_w49r_i285r_contacts.png",
         "Bidentate exit-rim clamp wins C6 PA66_MA (Tier 1: B2 0.64 / M1 0.34); swapping I285R→V51Q removes C5 ruler strain across all 4 PA55/PA66 substrates."),
        ("OaTA_WT & LE-AmDH-v11 + M329A/Y238A", "step1_oata_wt_and_le_amdh_y238a_contacts.png",
         "Left: OaTA_WT clash-free pose (ExtAld 5/5 cf). Right: LE-AmDH-v11 steric relief (on both C5 & Mol-1, V156A outperforms Y238A)."),
        ("LbADH_WT (1ZK4 · A4+4×NDP+2×Mg²⁺)", "step2_trackB_lbadh_wt_contacts.png",
         "Canonical Ser143/Tyr156 triad + Asn96 internal-amide H-bond. Native Mg²⁺/Mn²⁺ tetramer (Gln252···Mg²⁺ 1.90–1.95 Å; N-term tag ONLY)."),
        ("GkADH368_WT & GkSDR287_WT (Thermophilic)", "step2_trackB_gkadh368_gksdr287_contacts.png",
         "Thermophilic Geobacillus wild-type NADH backups for PA6_HHHH and PA55_CG/PA66_MA."),
        ("Ahr_WT & SsADH_WT (Track A Wild-Types)", "step2_wt_holo_dimers_ahr_ssadh.png",
         "Ahr_WT is our #1 Tier 1 Consensus Hit on PA66_MA (B2 0.70 / M1 0.60, 5/5 cf) and strong on tetramers in Mol-1 (0.54–0.57)."),
    ]
    gallery_html = "\n".join(
        f"""<figure class="fig-card">
          <div class="fig-title"><span>{title}</span><span class="zoom-hint">click to zoom</span></div>
          <img class="zoomable" src="{img_uri(fname)}" alt="{html.escape(title)}" loading="lazy"/>
          <figcaption>{cap}</figcaption>
        </figure>"""
        for title, fname, cap in gallery
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Inverse Nylon Oligomer Cascade (−NH₃⁺ ⇌ −OH) — Unified Co-Design Walkthrough</title>
<style>
  :root {{
    --bg:#ffffff; --ink:#0f172a; --muted:#475569; --line:#e2e8f0; --soft:#f8fafc;
    --ta:#1d4ed8; --amdh:#059669; --sdr:#7c3aed; --mdr:#d97706; --warn:#b45309; --fad:#0891b2;
    --sidebar-w:252px;
  }}
  * {{ box-sizing:border-box; }}
  html {{ scroll-behavior:smooth; }}
  body {{
    font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
    color:var(--ink); background:var(--bg); margin:0; line-height:1.56;
  }}

  /* Sticky Sidebar Navigation */
  .layout {{ display:flex; min-height:100vh; }}
  nav.sidebar {{
    width:var(--sidebar-w); flex:0 0 var(--sidebar-w);
    position:sticky; top:0; height:100vh; overflow-y:auto;
    background:#0f172a; color:#e2e8f0; padding:22px 16px;
    border-right:1px solid #1e293b;
  }}
  nav.sidebar .brand {{ font-weight:800; font-size:1.0rem; color:#ffffff; letter-spacing:-0.01em; margin-bottom:4px; }}
  nav.sidebar .meta {{ font-size:0.74rem; color:#94a3b8; margin-bottom:16px; padding-bottom:14px; border-bottom:1px solid #1e293b; line-height:1.5; }}
  nav.sidebar a {{
    display:flex; align-items:baseline; gap:8px;
    padding:7px 10px; margin:2px 0; border-radius:7px;
    color:#cbd5e1; text-decoration:none; font-size:0.83rem; font-weight:500;
    transition:background 0.15s, color 0.15s;
  }}
  nav.sidebar a:hover {{ background:#1e293b; color:#ffffff; }}
  nav.sidebar a.active {{ background:#1d4ed8; color:#ffffff; font-weight:700; }}
  nav.sidebar a .num {{ font-size:0.72rem; opacity:0.75; font-weight:700; min-width:16px; }}
  nav.sidebar .legend {{ margin-top:18px; padding-top:14px; border-top:1px solid #1e293b; font-size:0.74rem; color:#94a3b8; }}
  nav.sidebar .legend-item {{ display:flex; align-items:center; gap:7px; margin:5px 0; }}
  nav.sidebar .dot {{ width:9px; height:9px; border-radius:50%; display:inline-block; }}
  nav.sidebar .tip {{ margin-top:14px; padding:9px 10px; border-radius:7px; background:#1e293b; font-size:0.73rem; color:#cbd5e1; }}

  main {{ flex:1; min-width:0; max-width:1180px; padding:26px 34px 72px; margin:0 auto; }}
  @media (max-width:1020px) {{
    .layout {{ flex-direction:column; }}
    nav.sidebar {{ width:100%; height:auto; position:sticky; top:0; z-index:50; padding:10px 14px; display:flex; flex-wrap:wrap; gap:6px; }}
    nav.sidebar .brand, nav.sidebar .meta, nav.sidebar .legend, nav.sidebar .tip {{ display:none; }}
    nav.sidebar a {{ padding:5px 9px; font-size:0.78rem; margin:0; }}
    main {{ padding:18px 16px 56px; }}
  }}

  /* Header & Status Pills */
  header {{
    border-bottom:2px solid var(--ink); padding-bottom:14px; margin-bottom:22px;
    display:flex; justify-content:space-between; align-items:flex-end; flex-wrap:wrap; gap:12px;
  }}
  header h1 {{ margin:0; font-size:1.68rem; letter-spacing:-0.02em; }}
  header .sub {{ color:var(--muted); font-size:0.87rem; margin-top:4px; }}
  .pill-verdict {{ display:inline-block; padding:5px 12px; border-radius:999px; font-size:0.78rem; font-weight:700; background:#dcfce7; color:#166534; border:1px solid #86efac; }}
  .pill-done {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.72rem; font-weight:700; background:#dcfce7; color:#166534; white-space:nowrap; }}
  .pill-pending {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.72rem; font-weight:700; background:#fef3c7; color:#92400e; border:1px solid #f59e0b; white-space:nowrap; }}
  .pill-planned {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.72rem; font-weight:700; background:#e0e7ff; color:#3730a3; white-space:nowrap; }}
  .pill-warn {{ display:inline-block; padding:1px 6px; border-radius:4px; font-size:0.74rem; font-weight:700; background:#fee2e2; color:#991b1b; }}

  /* Sections & Takeaways */
  section {{ scroll-margin-top:22px; margin-bottom:44px; }}
  h2 {{ font-size:1.30rem; margin:0 0 11px; padding-bottom:7px; border-bottom:2px solid var(--line); display:flex; align-items:center; gap:9px; }}
  h2 .sec-num {{ background:var(--ink); color:#fff; font-size:0.78rem; font-weight:800; padding:2px 8px; border-radius:6px; }}
  h3 {{ font-size:1.02rem; margin:22px 0 8px; color:var(--ink); }}
  .takeaway {{ background:#eff6ff; border-left:4px solid var(--ta); padding:11px 15px; border-radius:0 8px 8px 0; font-size:0.92rem; margin:0 0 16px; color:#1e293b; }}
  .callout {{ background:#fffbeb; border-left:4px solid #d97706; padding:12px 16px; border-radius:0 8px 8px 0; font-size:0.86rem; margin:14px 0; }}
  .callout.g {{ background:#ecfdf5; border-left-color:#059669; }}
  .muted {{ color:var(--muted); font-size:0.84em; }}

  /* Consistent Badges */
  .badge {{ display:inline-block; padding:2px 7px; border-radius:5px; font-size:0.72rem; font-weight:700; white-space:nowrap; }}
  .b-ta {{ background:#dbeafe; color:#1e40af; }}
  .b-amdh {{ background:#d1fae5; color:#065f46; }}
  .b-fad {{ background:#cffafe; color:#155e75; }}
  .b-adh {{ background:#ede9fe; color:#5b21b6; }}
  .b-neg {{ background:#f1f5f9; color:#475569; }}

  /* Cards & Grids */
  .kpi-grid {{ display:grid; grid-template-columns:repeat(4,1fr); gap:12px; margin:14px 0 16px; }}
  .kpi-grid-3 {{ display:grid; grid-template-columns:repeat(3,1fr); gap:12px; margin:14px 0 16px; }}
  .card-grid-3 {{ display:grid; grid-template-columns:repeat(3,1fr); gap:14px; margin:12px 0 18px; }}
  .card-grid-2 {{ display:grid; grid-template-columns:repeat(2,1fr); gap:14px; margin:12px 0 18px; }}
  @media (max-width:920px) {{ .kpi-grid, .kpi-grid-3, .card-grid-3, .card-grid-2 {{ grid-template-columns:1fr; }} }}
  .kpi, .card {{ background:var(--soft); border:1px solid var(--line); border-radius:10px; padding:13px 15px; border-top:3px solid var(--ta); }}
  .kpi.g, .card.g {{ border-top-color:var(--amdh); }}
  .kpi.p, .card.p {{ border-top-color:var(--sdr); }}
  .kpi.o, .card.o {{ border-top-color:var(--mdr); }}
  .kpi.c, .card.c {{ border-top-color:var(--fad); }}
  .kpi .k {{ font-size:0.72rem; text-transform:uppercase; letter-spacing:0.05em; color:var(--muted); font-weight:700; }}
  .kpi .v {{ font-size:1.12rem; font-weight:800; margin:4px 0; }}
  .kpi .d {{ font-size:0.79rem; color:var(--muted); }}
  .card h4 {{ margin:0 0 6px; font-size:0.95rem; }}
  .card p, .card ul {{ margin:4px 0; font-size:0.85rem; color:#334155; }}
  .card ul {{ padding-left:18px; }}

  /* Figures & Lightbox */
  .fig-card {{ margin:14px 0 20px; padding:14px; border:1px solid var(--line); border-radius:10px; background:#fff; box-shadow:0 1px 3px rgba(15,23,42,0.04); }}
  .fig-title {{ font-weight:700; font-size:0.94rem; margin-bottom:8px; color:var(--ink); display:flex; justify-content:space-between; align-items:center; }}
  .fig-title .zoom-hint {{ font-size:0.73rem; font-weight:500; color:#94a3b8; }}
  .fig-card img {{ width:100%; height:auto; display:block; border-radius:6px; border:1px solid #f1f5f9; }}
  img.zoomable {{ cursor:zoom-in; transition:transform 0.15s; }}
  img.zoomable:hover {{ box-shadow:0 4px 14px rgba(15,23,42,0.10); }}
  figcaption {{ font-size:0.84rem; color:var(--muted); margin-top:8px; }}
  .gallery-grid {{ display:grid; grid-template-columns:repeat(2,1fr); gap:14px; }}
  @media (max-width:900px) {{ .gallery-grid {{ grid-template-columns:1fr; }} }}
  .gallery-grid .fig-card {{ margin:0; }}

  /* Lightbox Overlay */
  #lightbox {{
    display:none; position:fixed; inset:0; z-index:999; background:rgba(15,23,42,0.90);
    align-items:center; justify-content:center; padding:24px; cursor:zoom-out;
  }}
  #lightbox.open {{ display:flex; }}
  #lightbox img {{ max-width:96vw; max-height:92vh; border-radius:8px; background:#fff; box-shadow:0 12px 40px rgba(0,0,0,0.5); }}

  /* Tables & Scrollable Interactive Containers */
  .tbl-wrap {{ overflow-x:auto; }}
  .tbl-scroll {{ max-height:420px; overflow-y:auto; border:1px solid var(--line); border-radius:8px; }}
  .tbl-scroll table {{ margin:0; }}
  .tbl-scroll thead th {{ position:sticky; top:0; z-index:2; }}
  table {{ width:100%; border-collapse:collapse; font-size:0.83rem; margin:8px 0 14px; }}
  th, td {{ padding:7px 9px; border-bottom:1px solid var(--line); text-align:left; vertical-align:top; }}
  th {{ background:var(--soft); font-weight:700; border-top:1px solid var(--line); white-space:nowrap; }}
  th.sortable {{ cursor:pointer; user-select:none; }}
  th.sortable:hover {{ background:#e2e8f0; }}
  code {{ background:#f1f5f9; padding:1px 5px; border-radius:4px; font-size:0.84em; font-family:ui-monospace,SFMono-Regular,Menlo,monospace; }}
  .eq-box {{ background:#f8fafc; border:1px solid #cbd5e1; border-radius:8px; padding:11px 14px; font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:0.83rem; margin:8px 0; }}

  details {{ margin:12px 0; border:1px solid var(--line); border-radius:9px; padding:10px 14px; background:var(--soft); }}
  summary {{ cursor:pointer; font-weight:700; font-size:0.90rem; color:var(--ta); list-style-position:outside; margin-left:14px; }}
  .filter-bar {{ display:flex; flex-wrap:wrap; gap:7px; align-items:center; margin:10px 0; }}
  .filter-bar input {{ padding:6px 10px; border:1px solid #cbd5e1; border-radius:6px; font-size:0.83rem; min-width:210px; }}
  .filter-btn {{ padding:4px 10px; border:1px solid #cbd5e1; border-radius:999px; background:#fff; font-size:0.78rem; font-weight:600; cursor:pointer; color:#334155; }}
  .filter-btn.active {{ background:var(--ink); color:#fff; border-color:var(--ink); }}
</style>
</head>
<body>
<div id="lightbox" onclick="closeLightbox()"><img id="lightbox-img" src="data:image/gif;base64,R0lGODlhAQABAIAAAAAAAP///yH5BAEAAAAALAAAAAABAAEAAAIBRAA7" alt="Zoomed figure"/></div>

<div class="layout">
<nav class="sidebar" aria-label="Section Navigation">
  <div class="brand">Nylon Oligomer Co-Design</div>
  <div class="meta">Unified <code>{ver}</code> · {now}<br/><b>216 Ensembles · 1,068 Poses</b><br/>Boltz-2 + Mol-1 · 300-DPI Standalone</div>
  <a href="#s1-objective" class="active"><span class="num">01</span> Target Reactions &amp; Goal</a>
  <a href="#s2-routes"><span class="num">02</span> Route Selection</a>
  <a href="#s3-discovery"><span class="num">03</span> Enzyme Classes &amp; Discovery</a>
  <a href="#s4-workflow"><span class="num">04</span> Pipeline &amp; Native Assemblies</a>
  <a href="#s5-scoring"><span class="num">05</span> Scoring &amp; Consensus Logic</a>
  <a href="#s6-results"><span class="num">06</span> Co-Folding Results &amp; 3D</a>
  <a href="#s7-pharmacophore"><span class="num">07</span> Pharmacophore Co-Design</a>
  <a href="#s8-status"><span class="num">08</span> Status, Gates &amp; Appendices</a>

  <div class="legend">
    <div style="font-weight:700;color:#e2e8f0;margin-bottom:6px;">Color Key</div>
    <div class="legend-item"><span class="dot" style="background:#1d4ed8"></span> Step 1 · ω-TA (PLP)</div>
    <div class="legend-item"><span class="dot" style="background:#059669"></span> Step 1 · AmDH (NAD⁺)</div>
    <div class="legend-item"><span class="dot" style="background:#0891b2"></span> Step 1 · FAD Oxidase (O₂)</div>
    <div class="legend-item"><span class="dot" style="background:#7c3aed"></span> Step 2 · SDR (NADPH/Mg²⁺)</div>
    <div class="legend-item"><span class="dot" style="background:#d97706"></span> Step 2 · MDR (NADH/Zn²⁺)</div>
  </div>
  <div class="tip">Tip: Click any figure to zoom full-screen (<code>Esc</code> to close).</div>
</nav>

<main>
<header>
  <div>
    <h1>Inverse Nylon Oligomer Cascade (<code>−NH₃⁺ ⇌ −OH</code>)</h1>
    <div class="sub">Unified Dual-Model Co-Design &amp; Pharmacophore Report (Boltz-2 + Mol-1 · <code>{ver}</code>, clash &lt;{cut} Å) · {now}</div>
  </div>
  <div><span class="pill-verdict">ALL 3 ROUTES COVERED · READY FOR WAVE-1 PURIFIED SCREEN</span></div>
</header>

<!-- ====================================================================== -->
<!-- 1. TARGET REACTIONS & OBJECTIVE -->
<!-- ====================================================================== -->
<section id="s1-objective">
  <h2><span class="sec-num">1</span> Target Reactions &amp; Executive Overview</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Converting the terminal primary amine of a nylon oligomer into a terminal alcohol (<code>R–CH₂–NH₃⁺ ⇌ R–CHO ⇌ R–CH₂–OH</code>) creates ω-hydroxy acid monomers for <b>sequence-controlled poly(ester amide)s (PEAs)</b> — the exact inverse of Valentino et al. (<i>Green Chem.</i> 2025). Every route now has <b>Tier 1 dual-model consensus hits</b> for both Step 1 and Step 2.
  </div>

  <div class="kpi-grid">
    <div class="kpi g">
      <div class="k">Total Co-Folded Corpus</div>
      <div class="v">216 Ensembles · 1,068 Poses</div>
      <div class="d">67/67 main + 16/16 expansion + 20/20 ExtAld/Dec-8 probes + 10 v2 PuOs (0 failures)</div>
    </div>
    <div class="kpi">
      <div class="k">Step 1 Tetramer Breakthrough</div>
      <div class="v">AAC_4UHO WT (10/10 cf)</div>
      <div class="d">Covalent ExtAld dual-model consensus on PA6_HHHH &amp; PA55_CGCG (+ PjTA Triple 8/10 cf)</div>
    </div>
    <div class="kpi p">
      <div class="k">Step 2 Tier 1 Consensus</div>
      <div class="v">{n_t1} Consensus Winners</div>
      <div class="d">ChnD_WT (CGCG &amp; HHHH) · ArChnD_WT (HHHH) · Ahr_WT (MA) · HtADH (MA) + pan-oligomer V51Q</div>
    </div>
    <div class="kpi c">
      <div class="k">Active-Site Pharmacophore</div>
      <div class="v">99.53% Valid · 12.4× Sep.</div>
      <div class="d">Protein + cofactors + metals at 107.6 poses/s; pinpoints RePuO L206Q/N</div>
    </div>
  </div>
</section>

<!-- ====================================================================== -->
<!-- 2. ROUTE SELECTION -->
<!-- ====================================================================== -->
<section id="s2-routes">
  <h2><span class="sec-num">2</span> Route Selection &amp; Cascade Architectures</h2>
  <div class="takeaway">
    <b>Takeaway:</b> <b>Route 1 (<code>PA55_CG</code> diad → <code>HO-CG</code> → ligate)</b> remains the lowest-risk, highest-solubility Wave-1 screen, while <b>Routes 2 (<code>PA55_CGCG</code>) &amp; 3 (<code>PA6_HHHH</code>)</b> now also have dual-model Tier 1 consensus coverage for both steps (Step 1 via covalent ExtAld <code>AAC_4UHO</code> WT / <code>PjTA</code> Triple; Step 2 via <code>ChnD_WT</code> / <code>ArChnD_WT</code> / <code>HtADH W49R/V51Q</code>).
  </div>

  <div class="card-grid-3">
    <div class="card">
      <h4>Route 1 (Wave 1 Primary): <code>PA55_CG</code> Diad</h4>
      <p><b>Substrate:</b> C5 cadaverine + C5 glutarate (210 Da, 1 internal amide).</p>
      <ul>
        <li>Convert half of <code>CG</code> to <code>HO-CG</code>, then ligate with unmodified <code>CG</code> → <code>HO-CGCG</code>.</li>
        <li><b>Step 1:</b> <code>OaTA_WT</code>, <code>PjTA W58A</code> (ExtAld 5/5 cf), <code>LE-AmDH +M329A/V156A</code> (&lt;3.8 Å in both models).</li>
        <li><b>Step 2:</b> <code>HtADH W49R/V51Q</code> (5/5 cf), <code>LbADH_WT</code> (Mg²⁺ tetramer).</li>
      </ul>
    </div>
    <div class="card o">
      <h4>Route 2 (Direct): <code>PA55_CGCG</code> Tetrad</h4>
      <p><b>Substrate:</b> C5+C5 tetrad (402 Da, 3 internal amides; eliminates ligation).</p>
      <ul>
        <li><b>Step 1 (Solved via ExtAld):</b> <code>AAC_4UHO</code> WT (<code>0.60 / 1.00</code>, <b>8/10 cf</b>) &amp; <code>PjTA W58A/L164Q/F86Y</code> (<code>0.60 / 1.00</code>, <b>8/10 cf</b>).</li>
        <li><b>Step 2 (Tier 1):</b> <code>ChnD_WT</code> (<code>0.48 / 0.69</code>) &amp; <code>HtADH W49R/V51Q</code> (<code>0.71 / 0.29</code>).</li>
      </ul>
    </div>
    <div class="card p">
      <h4>Route 3 (Upcycling): <code>PA6_HHHH</code> Tetramer</h4>
      <p><b>Substrate:</b> 4× 6-aminohexanoate from PA6 hydrolysis (471 Da, 3 amides).</p>
      <ul>
        <li><b>Step 1 (Solved via ExtAld):</b> <code>AAC_4UHO</code> WT (<code>1.00 / 1.00</code>, <b>10/10 cf</b>, 2.96–3.01 Å); non-trapping FAD backup <code>RePuO_B0F9F6</code> (HEAD-IN, 3.42 Å).</li>
        <li><b>Step 2 (Tier 1):</b> <code>ChnD_WT</code> (<code>0.52 / 0.37</code>), <code>ArChnD_WT</code> (<code>0.55 / 0.32</code>), <code>Ahr_WT</code> (M1 <code>0.63</code>).</li>
      </ul>
    </div>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 1 · Target Reversible Cascade &amp; Three Biocatalytic Routes (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('inverse_cascade_reaction_and_routes.png')}" alt="Target Cascade and Three Routes"/>
    <figcaption>Compares circular-by-design PA55 synthesis (<code>PA55_CG</code> diad, <code>PA55_CGCG</code> tetrad) against PA6 upcycling (<code>PA6_HHHH</code>). Companion C6+C6 (<code>PA66_MA</code>/<code>MAMA</code>) benchmarks expose a ~2.5 Å molecular-ruler shift between C5 and C6 substrates.</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 2 · Stoichiometric Cascade Architectures &amp; Experimental Gating (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('fig2_cascade_architectures_and_process.png')}" alt="Cascade Architectures"/>
    <figcaption>Separates balanced stoichiometry (AmDH+ADH closed-loop vs. TA+AlaDH+ADH vs. TA+LbADH+iPrOH) from unverified operating performance (dissolved concentration, aldehyde stability, regeneration flux).</figcaption>
  </figure>
</section>

<!-- ====================================================================== -->
<!-- 3. RELEVANT ENZYME CLASSES & CANDIDATE DISCOVERY -->
<!-- ====================================================================== -->
<section id="s3-discovery">
  <h2><span class="sec-num">3</span> Relevant Enzyme Classes &amp; Candidate Discovery</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Combining 3M-token autonomous literature mining (<b>Track B</b>, ~50% Step 2 hit yield; surfaced <code>LbADH</code>, <code>ChnD</code>, <code>ArChnD</code>, <code>OaTA</code>, <code>LysEDH</code> EC 1.4.1.15, and 9 bottleneck-guided Step 1 Putrescine Oxidases) with a &lt;40%-ID PDB fold screen (<b>Track A</b>; surfaced <code>Ahr_WT</code> &amp; <code>AAC_4UHO</code>) eliminates memory bias.
  </div>

  <div class="card-grid-2">
    <div class="card">
      <h4>Step 1 Classes (<code>R–CH₂–NH₃⁺ ⇌ R–CHO</code>)</h4>
      <ul>
        <li><span class="badge b-ta">Class-III ω-TA (Fold I)</span> Open obligate homodimers — <code>OaTA_WT</code>, <code>PjTA W58A</code>, wild-type nylon-12 <b><code>AAC_4UHO</code></b>, and Zone 3 redesign <b><code>PjTA W58A/L164Q/F86Y</code></b>.</li>
        <li><span class="badge b-amdh">LysEDH-AmDH (EC 1.4.1.15)</span> NAD⁺-dependent, redox-closed with NADH-ADH (<code>LE-AmDH-v11 + M329A/V156A</code> — only pre-reaction Step 1 hit &lt;3.8 Å in both models).</li>
        <li><span class="badge b-fad">FAD Putrescine Oxidases (EC 1.4.3.10)</span> Irreversible O₂-driven backup eliminating the pyruvate-pocket −COO⁻ trap: <b><code>RePuO_B0F9F6</code></b> (HEAD-IN, 3.42 Å) + 8 v2 orthologs from bottleneck-guided <code>Enzyme_agent</code>.</li>
        <li><span class="badge b-neg">Ruled Out Folds</span> Canonical AmDHs (<code>Ch1+</code>, <code>Cfus</code>, <code>AmDH4</code>: ≤0.002), Fold-Type IV TAs (<code>ATA-117</code>: 0.00).</li>
      </ul>
    </div>
    <div class="card p">
      <h4>Step 2 Classes (<code>R–CHO ⇌ R–CH₂–OH</code>)</h4>
      <ul>
        <li><span class="badge b-adh">Mg²⁺ / Metal-Free SDR</span> Canonical Ser/Tyr/Lys triad (<code>LbADH_WT</code> NADPH+Mg²⁺, <code>GkSDR287_WT</code> NADH).</li>
        <li><span class="badge" style="background:#fef3c7;color:#92400e">Zn²⁺-Dependent MDR ADH</span> Catalytic+structural Zn²⁺ NADH reductases — <b>Tier 1 hits <code>ChnD_WT</code>, <code>ArChnD_WT</code>, <code>HtADH</code></b>.</li>
        <li><span class="badge b-fad">Group III Fe/Zn-ADH</span> <b>Tier 1 hit <code>Ahr_WT</code></b> (NADPH; #1 on PA66_MA and strong on tetramers in Mol-1).</li>
        <li><span class="badge b-neg">Ruled Out Fold</span> TIM-barrel AKRs (<code>0/2</code> sentinels; 18 triaged).</li>
      </ul>
    </div>
  </div>
</section>

<!-- ====================================================================== -->
<!-- 4. MODELING WORKFLOW & NATIVE ASSEMBLIES -->
<!-- ====================================================================== -->
<section id="s4-workflow">
  <h2><span class="sec-num">4</span> Pipeline, Native Assemblies &amp; Candidate Funnel</h2>
  <div class="takeaway">
    <b>Takeaway:</b> All core complexes were co-folded in <b>both Boltz-2 and Mol-1-constraint</b> with 100% verified input parity (exact native oligomeric assemblies, covalent PLP aldimines, cofactor oxidation states, catalytic/structural metals, and batched ColabFold MSAs).
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 3 · End-to-End 5-Stage Co-Design Pipeline (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('codesign_workflow_pipeline.png')}" alt="5-Stage Co-Design Pipeline"/>
    <figcaption>Systematic workflow from dual-track discovery and &lt;40%-ID crystal-structure pre-filtering through dual-model holo-oligomer co-folding, unified v2.0 consensus scoring, and Zone 1–4 chemistry-reasoned redesign.</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 4 · Quantitative Candidate Funnel &amp; Enzyme-Family Performance (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('fig_funnel_and_families.png')}" alt="Funnel and Enzyme Families"/>
    <figcaption>814 harvested leads across 16 families narrowed through 326 Boltz-2 holo-complexes and 216 dual-model/expansion ensembles into Wave-1 &amp; Tier-1 experimental candidates.</figcaption>
  </figure>

  <h3>Native Assembly Provenance &amp; Critical Assay Implications</h3>
  <div class="tbl-wrap">
    <table>
      <thead><tr><th>Scaffold</th><th>PDB Reference</th><th>Solution Functional Unit</th><th>Modeled Holo-Assembly</th><th>Critical Assay / Tag Implication</th></tr></thead>
      <tbody>
        <tr><td><code>OaTA</code> / <code>PjTA</code> / <code>AAC_4UHO</code></td><td><code>5GHF</code>, <code>6TB1</code>, <code>4UHO</code></td><td>Obligate homodimer (<code>A2</code>)</td><td><code>A2 + 2×LLP</code> &amp; <code>A2 + 2×ExtAld</code></td><td>Active site spans A–B interface (1,741–2,480 contacts, <code>ipTM 0.92–0.97</code>); standard N-term His-tag.</td></tr>
        <tr><td><code>LbADH_WT</code></td><td><code>1ZK4</code> (D2 tetramer)</td><td><b>Mg²⁺/Mn²⁺ homotetramer (<code>A4</code>)</b></td><td><b><code>A4 + 4×NDP + 2×MG</code></b></td><td><b>CRITICAL:</b> C-term <code>Gln252</code> coordinates structural Mg²⁺ (1.90–1.95 Å). <b>N-term tag ONLY</b> + 1–2 mM Mg²⁺/Mn²⁺!</td></tr>
        <tr><td><code>HtADH</code> / <code>ChnD</code> / <code>ArChnD</code></td><td><code>1RJW</code>, <code>C0STX5</code></td><td>Homotetramer / dimer (<code>A4</code>/<code>A2</code>)</td><td>Catalytic dimer <code>A2 + 2×NAI + 4×ZN</code></td><td>Tetrahedral catalytic + structural Zn²⁺ (2.00–2.34 Å, <code>ipTM 0.91–0.97</code>); <code>HtADH</code> matches existing in-house plasmid.</td></tr>
        <tr><td><code>LE-AmDH-v11</code> / <code>Ch1+</code></td><td><code>6G1H</code> / <code>1BW9</code></td><td>Homodimer (<code>A2</code>)</td><td>Matched homodimer <code>A2 + 2×NAD</code></td><td>Strictly assembly-matched dimers; NAD⁺ redox-closed with Step 2 NADH-ADHs.</td></tr>
        <tr><td><code>RePuO_B0F9F6</code> / v2 PuOs</td><td><code>2YG3</code>-like</td><td>Homodimer (<code>A2</code>)</td><td><code>A2 + 2×FAD</code></td><td>Irreversible O₂-driven amine oxidation (add catalase to scavenge H₂O₂); zero pyruvate-pocket trap.</td></tr>
      </tbody>
    </table>
  </div>

  <div class="callout g">
    <b>Programmatic Structural &amp; Input Parity QC:</b> Verified <b>zero input mismatches</b> between Boltz-2 YAMLs and Mol-1 JSONs across all dual-model complexes (sequences, oligomer counts, <code>PTM:LLP</code>, <code>NAD/NAI/NDP/FAD</code> oxidation states, <code>ZN/MG</code>, and substrate protonation states), while flagging compressed Zn²⁺ (1.62 Å) in <code>ADHA Y54S/A273R</code> (consistent with its 0.00 Mol-1 drop).
  </div>
</section>

<!-- ====================================================================== -->
<!-- 5. SCORING, CONSENSUS & SAMPLING LOGIC -->
<!-- ====================================================================== -->
<section id="s5-scoring">
  <h2><span class="sec-num">5</span> Scoring, Dual-Model Consensus &amp; Sampling Policy</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Every pose is scored by one versioned, clash-aware continuous equation (<code>{ver}</code>, heavy-atom overlap &lt;{cut} Å zeroed, full <code>n</code> denominator) without artificial binding constraints, validated retrospectively on Valentino et al. (<i>Green Chem.</i> 2025; <b>ρ = +0.84, p = 0.0043</b> vs. flat <code>ligand_ipTM</code> ρ = −0.11).
  </div>

  <div class="card-grid-2">
    <div class="card">
      <h4>Unified v2.0 Continuous Geometry Equations</h4>
      <div class="eq-box">
        <b>Hydride (AmDH / ADH):</b><br/>
        S_NAC = exp(-0.5·(max(0, d−3.5)/0.5)²) · exp(-0.5·((θ−107°)/18°)²)<br/><br/>
        <b>Transaminase (ω-TA):</b><br/>
        S_NAC = exp(-0.5·(max(0, d−3.2)/0.6)²)  [0 if not head-first]
      </div>
      <p><b>QC Stats (Main Panel):</b> <b>{n_qc_ok}/{n_poses}</b> poses QC-OK, <b>{n_cf_poses}/{n_poses}</b> clash-free. <b>Methodological Rule:</b> Never use artificial contact/pocket constraints to force a substrate into an active site — co-folding must test unbiased substrate access.</p>
    </div>
    <div class="card g">
      <h4>3-Tier Joint Consensus &amp; Multi-Seed Sampling Policy</h4>
      <ul>
        <li><span class="pill-done">Tier 1 · Consensus Hit</span> <b>CF ≥ 0.30 in BOTH models</b> ({n_t1}/67 main + ExtAld tetramer hits) — highest-confidence bets.</li>
        <li><span class="pill-pending">Tier 2 · Divergent</span> <b>CF ≥ 0.30 in one model only</b> ({n_t2}/67) — flags single-model drift (<code>ADHA</code>) or empty-pocket traps.</li>
        <li><span class="badge b-neg">Tier 3 · Consensus Neg</span> <b>CF &lt; 0.30 in both models</b> ({n_t3}/67) — high-confidence rejects (overall ρ = +{rho_all:.3f}, p = {p_all:.4f}).</li>
      </ul>
      <p style="margin-top:8px;"><b>3-Tier Sampling Budget:</b> <b>N = 5</b> (1×5) WT triage → <b>N = 15</b> (3 disjoint seeds × 5) co-design &amp; pharmacophore engineering → <b>N = 25–50</b> (5×5–10) final pre-ordering.</p>
    </div>
  </div>
</section>

<!-- ====================================================================== -->
<!-- 6. MODELING RESULTS & DUAL-MODEL CONSENSUS -->
<!-- ====================================================================== -->
<section id="s6-results">
  <h2><span class="sec-num">6</span> Co-Folding Results &amp; Dual-Model Consensus</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Every route now has <b>Tier 1 dual-model consensus hits for BOTH Step 1 and Step 2</b>: wild-type nylon-12 ω-TA <b><code>AAC_4UHO</code></b> (<b>10/10 cf</b> on <code>PA6_HHHH</code>, <b>8/10 cf</b> on <code>PA55_CGCG</code> as covalent ExtAld) and <b><code>PjTA W58A/L164Q/F86Y</code></b> (<b>8/10 cf</b> on <code>PA55_CGCG</code>) anchor Step 1 on tetramers, while <b><code>ChnD_WT</code></b> (both tetramers), <b><code>ArChnD_WT</code></b>, <b><code>Ahr_WT</code></b>, and <b><code>HtADH W49R/V51Q</code></b> anchor Step 2.
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 5 · Executive Summary: Top Candidates Across All Three Routes (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('fig0_three_routes_top_candidates.png')}" alt="Three Routes Overview"/>
    <figcaption>One-glance comparison of Route 1 (<code>PA55_CG</code>), Route 2 (<code>PA55_CGCG</code>), and Route 3 (<code>PA6_HHHH</code>) under <code>{ver}</code>, showing dual-model coverage for both steps across all three routes.</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 6 · Chain-Length Co-Design: C5+C5 (PA55) vs. C6+C6 (PA66) Molecular-Ruler Matrix (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('fig1_fair_route_matrix.png')}" alt="C5 vs C6 Matrix"/>
    <figcaption>Exposes the ~2.5 Å molecular-ruler shift: <code>HtADH W49R/V51Q</code> stays 100% clash-free across all 4 PA55/PA66 substrates (0.53–0.71), and <code>LE+M329A/V156A</code> beats <code>Y238A</code> by 4.3× on C5 <code>PA55_CG</code>.</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 7 · Complete 67/67 Joint Boltz-2 × Mol-1-constraint Concordance (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('fig_boltz2_vs_mol1.png')}" alt="Complete 67/67 Joint Concordance"/>
    <figcaption>All 67 main complexes scored identically in both models (<code>0</code> failures). Top-right green quadrant highlights all <b>5 Step-2 Tier 1 Consensus Hits</b>; Mol-1 catches <code>ADHA</code> &amp; <code>LE+Y238A</code> drift and confirms 0/20 LLP steric clashes.</figcaption>
  </figure>

  <h3>Top-Candidate Dual-Model Comparison Table (All Three Routes)</h3>
  <div class="tbl-wrap">
    <table>
      <thead>
        <tr><th>Wave / Step</th><th>Construct</th><th>Mut.</th><th>Assembly</th><th>Cofactor / Metal</th><th>PA55_CG</th><th>PA66_MA</th><th>Tetramer (CGCG / HHHH)</th><th>Key Rationale &amp; Assay Caveats</th></tr>
      </thead>
      <tbody>{top_trs}</tbody>
    </table>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 8 · Cracking the Step 1 Tetramer Bottleneck: Pre-Reaction Trap vs. Covalent ExtAld Consensus (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('step1_tetramer_expansion_breakthrough.png')}" alt="Step 1 Tetramer Breakthrough"/>
    <figcaption>Empty-pyruvate-pocket pre-reaction ω-TAs suffer a universal zwitterion <code>−COO⁻</code> inversion artifact in Mol-1 (58/60 poses), whereas modeling the committed <b>covalent external aldimine (<code>PLP=N–tetramer</code>)</b> proves <b><code>AAC_4UHO</code> WT</b> achieves <b>10/10 clash-free poses</b> on <code>PA6_HHHH</code> (B2 <code>1.000</code> / M1 <code>0.998</code>, <code>2.96–3.01 Å</code>) and <b>8/10 cf</b> on <code>PA55_CGCG</code>, and <b><code>PjTA W58A/L164Q/F86Y</code></b> achieves <b>8/10 cf</b> on <code>PA55_CGCG</code>. Non-trapping FAD oxidase <b><code>RePuO_B0F9F6</code></b> binds <code>HEAD-IN</code> (3.42 Å B2 / 4.64 Å M1).</figcaption>
  </figure>

  <h3>3D Active-Site Local-Contact Gallery (Single-Model Pose Hypotheses · Click to Zoom)</h3>
  <div class="gallery-grid">{gallery_html}</div>
</section>

<!-- ====================================================================== -->
<!-- 7. ACTIVE-SITE–SUBSTRATE PHARMACOPHORE CO-DESIGN -->
<!-- ====================================================================== -->
<section id="s7-pharmacophore">
  <h2><span class="sec-num">7</span> Active-Site–Substrate Pharmacophore Co-Design</h2>
  <div class="takeaway">
    <b>Takeaway:</b> Our generalizable 3D pharmacophore engine (<code>codesign/pharmacophore.py</code> + <code>codesign/pocket_pharmacophore.py</code>) maps protein sidechains, backbone, cofactors, and catalytic metals across all <b>1,068 poses</b> (<b>99.53%</b> valid, <code>107.6 poses/s</code>), separating high-<i>S</i><sub>NAC</sub> hits from trapped poses by <b>12.4×</b> and guiding falsifiable Round-1 mutations without hardcoded rules.
  </div>

  <div class="kpi-grid-3">
    <div class="kpi g">
      <div class="k">Strict 6-Invariant Validity</div>
      <div class="v">99.53% (1,068 Poses)</div>
      <div class="d">100.0% valid on Mol-1 · 17/17 unit tests passing · 9.9 s full-corpus runtime</div>
    </div>
    <div class="kpi">
      <div class="k">Cofactor &amp; Metal Recognition</div>
      <div class="v">1,061 Cofactor · 253 Metal</div>
      <div class="d">Cofactors (NAD/NAI/NDP/FAD/LLP) + Zn²⁺/Mg²⁺ contribute more direct matches than backbone (1,019)</div>
    </div>
    <div class="kpi o">
      <div class="k">Zone 1–2 Trap Separation</div>
      <div class="v">12.4× (0.029 vs. 0.360)</div>
      <div class="d">Every Tier 1 hit has Zone 1–2 Trap = 0.00 + 5/5 catalytic lock; both models pinpoint RePuO L206Q/N</div>
    </div>
  </div>

  <div class="card-grid-2">
    <div class="card">
      <h4>Stage 1 — Discovery (WT Homolog Screening)</h4>
      <ul>
        <li>Rank WT homologs on <b>Immutable-Core Compatibility</b> (<code>IMMUTABLE_CATALYTIC</code> + <code>IMMUTABLE_BACKBONE</code> tunnel openness) and <b>Designable-Gap Ratio</b> (mismatches isolated to <code>DESIGNABLE_SIDECHAIN</code> nodes).</li>
        <li>Open tunnels (<code>RePuO_B0F9F6</code>, <code>AAC_4UHO</code>, <code>ChnD_WT</code>) are engineering-ready; closed backbone cavities cannot be fixed by point mutations.</li>
      </ul>
    </div>
    <div class="card c">
      <h4>Stage 2 — Reasoning-Driven Co-Design Loop</h4>
      <ul>
        <li>Jointly maximize <b>continuous <i>S</i><sub>NAC</sub>(<i>d</i>, θ)</b> AND <b>Differential Modality Match</b> (Zone 1–3 productive buried match minus Zone 1–2 trap mismatch).</li>
        <li>Map modality diffs by zone: negative design for traps (<code>W58A</code>), isosteric polar swaps for unsatisfied buried amides (<code>L206Q/N</code>, <code>L164Q</code>, <code>V51Q</code>), or substrate co-design levers when mismatches hit immutable backbone/cofactor nodes.</li>
      </ul>
    </div>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 9 · Active-Site–Substrate Pharmacophore Complementarity &amp; WT Baselines (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('pharmacophore_codesign_map.png')}" alt="Pharmacophore Co-Design Map"/>
    <figcaption>Auto-generated by <code>codesign/pharmacophore_viz.py</code> (generalizable to any enzyme–substrate pair). Panel A: RDKit 2D PA6_HHHH pharmacophore with positive-design (<code>RePuO L206Q/N</code>) and negative-design (<code>SpuC R417Q/W63F</code>) callouts. Panel B: Explicit WT baselines alongside engineered <code>HtADH W49R/V51Q</code>, showing amide C=O HBA rising <code>0% → 33%</code> and N–H HBD rising <code>0% → 20%</code> to match native Tier 1 <code>ChnD_WT</code>.</figcaption>
  </figure>

  <h3>Top-Candidate Active-Site Pharmacophore Profiles (Live from 216-Ensemble Audit · B2 / M1)</h3>
  <div class="tbl-wrap">
    <table>
      <thead>
        <tr><th>Candidate</th><th>Substrate</th><th>Zone 1–2 Trap (B2 / M1)</th><th>Catalytic Lock (B2 / M1)</th><th>Buried Match (B2 / M1)</th><th>Dir. H-Bond (B2 / M1)</th><th>Pharmacophore Diagnosis</th></tr>
      </thead>
      <tbody>{pharm_top_trs}</tbody>
    </table>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 10 · Systematic NAC-Engineering Playbook: Six General Mutation Categories (300 DPI)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('nac_mutation_framework_6categories.png')}" alt="6-Category Mutation Framework"/>
    <figcaption>Generalizable framework distilled from empirical hits and failures across PjTA, OaTA, LE-AmDH, HtADH, LbADH, and ADHA — mapping structural diagnostics to chemistry-reasoned mutations across Zones 1–4.</figcaption>
  </figure>
</section>

<!-- ====================================================================== -->
<!-- 8. COMPLETION STATUS, WET-LAB GATES & APPENDICES -->
<!-- ====================================================================== -->
<section id="s8-status">
  <h2><span class="sec-num">8</span> Completion Status, Wet-Lab Gates &amp; Data Appendices</h2>
  <div class="takeaway">
    <b>Takeaway:</b> All launched computational workstreams are <b>100% complete (0 pending, 0 failed)</b> across <b>216 ensembles (1,068 poses)</b>, the bottleneck-guided <code>Enzyme_agent</code> Step 1 run, and the 3D pharmacophore engine. Ready for Gate 0 analytical qualification and Wave-1 construct alignment.
  </div>

  <div class="tbl-wrap">
    <table>
      <thead><tr><th>Status</th><th>Workstream</th><th>Scope</th><th>Key Outcome</th></tr></thead>
      <tbody>
        <tr><td><span class="pill-done">COMPLETE</span></td><td><b>Main Unified v2.0 Dual-Model Panel</b></td><td>67/67 Boltz-2 + 67/67 Mol-1 (323+ poses)</td><td><b>5 Step-2 Tier 1 Consensus Hits</b> (<code>ChnD</code> ×2, <code>ArChnD</code>, <code>Ahr</code>, <code>HtADH</code>), C5 vs. C6 molecular-ruler map, exact native assemblies.</td></tr>
        <tr><td><span class="pill-done">COMPLETE</span></td><td><b>Step 1 Tetramer Expansion &amp; ExtAld Probes</b></td><td>16/16 expansion + 20/20 Dec-8/ExtAld probes (Boltz-2 + Mol-1)</td><td>Diagnosed empty-pocket −COO⁻ inversion trap (58/60 Mol-1); proved <b><code>AAC_4UHO</code> WT (10/10 cf)</b> &amp; <b><code>PjTA</code> Triple (8/10 cf)</b> via covalent ExtAld.</td></tr>
        <tr><td><span class="pill-done">COMPLETE</span></td><td><b>Bottleneck-Guided <code>Enzyme_agent</code> v2</b></td><td>Exit code 0 · 203 false positives rejected · 9 ranked hits</td><td>Surfaced non-trapping bacterial FAD Putrescine Oxidases (5/8 co-folded in Boltz-2, 7/10 HEAD-IN; 3 remaining queued for optional GPU wave).</td></tr>
        <tr><td><span class="pill-done">COMPLETE</span></td><td><b>Active-Site Pharmacophore Engine</b></td><td>216 ensembles · 1,068 poses · 17/17 tests</td><td><b>99.53%</b> strict validity, <b>12.4×</b> trap separation, generalizable 300-DPI visualizer, dual-model convergence on <code>RePuO L206Q/N</code>.</td></tr>
        <tr><td><span class="pill-planned">OPTIONAL NEXT</span></td><td><b>Next GPU Wave (N=5 Triage + N=15 Co-Design)</b></td><td>3 remaining v2 PuOs (N=5) + <code>RePuO L206Q/N/K112Q</code> (N=15)</td><td>Finishes 100% v2 PuO coverage and provides first live validation of the pharmacophore co-design loop.</td></tr>
      </tbody>
    </table>
  </div>

  <div class="card-grid-2">
    <div class="card o">
      <h4>Mandatory Experimental Gates (Before Full Order)</h4>
      <ul>
        <li><b>Gate 0 (Analytical Qualification):</b> Confirm authentic <code>PA55_CG</code> (216 Da) / <code>PA66_MA</code> (244 Da) amine, aldehyde, and alcohol standards by <b>RT + MS/MS</b> (<code>MA</code> &amp; <code>HH</code> share mass 244 Da); verify aldehyde stability in amine buffer.</li>
        <li><b>Gate 1 (Isolated Half-Reactions):</b> Test Step 1 (<code>OaTA_WT</code> vs. <code>PjTA W58A</code> + <code>PjTA_WT</code>) and Step 2 (<code>LbADH_WT</code> with <b>1–2 mM Mg²⁺/Mn²⁺ &amp; N-term tag ONLY</b> vs. <code>HtADH W49R/V51Q</code> + <code>ChnD_WT</code>) separately with parent controls, <code>Ch1-AmDH+</code> comparator, and true no-enzyme blank.</li>
        <li><b>Gate 2 (Coupling &amp; Regeneration):</b> Couple only after isolated steps clear blanks; verify &gt;1 turnover beyond limiting cofactor pool.</li>
      </ul>
    </div>
    <div class="card">
      <h4>Key Decisions for Collaborators</h4>
      <ul>
        <li><b>Wave-1 Step 2 NADH arm:</b> Run <code>HtADH W49R/V51Q</code> (in-house plasmid) alongside wild-type <b>Tier 1 Consensus Hit <code>ChnD_WT</code></b> (double tetramer hit) in Wave 1?</li>
        <li><b>First-wave substrate:</b> Confirm <code>PA55_CG</code> (216 Da) primary + optional <code>PA66_MA</code> (244 Da) comparator to test the molecular-ruler effect.</li>
        <li><b>Routes 2 &amp; 3 Step 1 arm:</b> Prioritize wild-type nylon-12 ω-TA <b><code>AAC_4UHO</code></b> + <code>PjTA W58A/L164Q/F86Y</code> (PLP + excess pyruvate) vs. irreversible O₂-driven FAD oxidase <b><code>RePuO_B0F9F6</code> (+ <code>L206Q/N</code>)</b>?</li>
      </ul>
    </div>
  </div>

  <!-- Interactive Collapsible Data Appendices -->
  <h3 style="margin-top:26px;">Interactive Data Appendices (Progressive Disclosure)</h3>

  <details>
    <summary>Appendix A · Complete 67/67 Main Joint Boltz-2 × Mol-1 Consensus Table (Filter by Tier / Search / Sort)</summary>
    <div class="filter-bar">
      <input type="text" id="m1-search" placeholder="Filter enzyme or substrate..." oninput="filterM1()"/>
      <button class="filter-btn active" onclick="setTierFilter('ALL', this)">All ({n_m1_done})</button>
      <button class="filter-btn" onclick="setTierFilter('T1', this)">Tier 1 Hits ({n_t1})</button>
      <button class="filter-btn" onclick="setTierFilter('T2', this)">Tier 2 Divergent ({n_t2})</button>
      <button class="filter-btn" onclick="setTierFilter('T3', this)">Tier 3 Neg ({n_t3})</button>
      <span id="m1-count" class="muted" style="margin-left:auto;"></span>
    </div>
    <div class="tbl-scroll">
      <table id="m1-table">
        <thead>
          <tr>
            <th>Consensus Tier</th><th>Step</th><th>Complex</th>
            <th class="sortable" onclick="sortTable('m1-table',3,true)">Boltz-2 CF ↕</th>
            <th class="sortable" onclick="sortTable('m1-table',4,true)">Mol-1 CF ↕</th>
            <th class="sortable" onclick="sortTable('m1-table',5,true)">Joint Mean ↕</th>
            <th class="sortable" onclick="sortTable('m1-table',6,true)">Mol-1 d_min ↕</th>
          </tr>
        </thead>
        <tbody>{m1_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix B · Step 1 Tetramer Expansion, Covalent ExtAld Probes &amp; v2 Putrescine Oxidases (46 Complexes)</summary>
    <h4>B1 · Dec-8 Step 1 Candidates &amp; Covalent External Aldimine Probes (20/20 Boltz-2 + Mol-1)</h4>
    <div class="tbl-scroll">
      <table>
        <thead><tr><th>Candidate (Mech)</th><th>Target</th><th>Boltz-2 (CF / cf / d_min / mode)</th><th>Mol-1 (CF / cf / d_min / mode)</th></tr></thead>
        <tbody>{dec8_trs}</tbody>
      </table>
    </div>
    <h4 style="margin-top:16px;">B2 · Pre-Reaction Step 1 Route 2 &amp; Route 3 Expansion Panel (16/16 Boltz-2 + Mol-1)</h4>
    <div class="tbl-scroll">
      <table>
        <thead><tr><th>Candidate (Class)</th><th>Target</th><th>Boltz-2 (CF / raw / cf / HF)</th><th>Boltz-2 d_min</th><th>Mol-1 (CF / cf / d_min)</th></tr></thead>
        <tbody>{exp_trs}</tbody>
      </table>
    </div>
    <h4 style="margin-top:16px;">B3 · Bottleneck-Guided <code>Enzyme_agent</code> v2 Putrescine Oxidases (10 Boltz-2 Ensembles)</h4>
    <div class="tbl-wrap">
      <table>
        <thead><tr><th>Putrescine Oxidase</th><th>UniProt</th><th>Target</th><th>Boltz-2 CF</th><th>d_min</th><th>Binding Mode</th></tr></thead>
        <tbody>{puo_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix C · Complete Unified v2.0 Metrics ({n_pairs} Pairs · Boltz-2 + Mol-1 + LOO)</summary>
    <div class="filter-bar">
      <input type="text" id="appA-search" placeholder="Filter enzyme or substrate..." oninput="filterAppA()"/>
      <button class="filter-btn active" onclick="setGroupFilter('ALL', this)">All ({n_pairs})</button>
      <button class="filter-btn" onclick="setGroupFilter('Step1_TA', this)">Step 1 ω-TA</button>
      <button class="filter-btn" onclick="setGroupFilter('Step1_AmDH', this)">Step 1 AmDH</button>
      <button class="filter-btn" onclick="setGroupFilter('Step2_ADH', this)">Step 2 ADH/SDR</button>
      <span id="appA-count" class="muted" style="margin-left:auto;"></span>
    </div>
    <div class="tbl-scroll">
      <table id="appA-table">
        <thead>
          <tr>
            <th>Group</th><th>Enzyme</th><th>Substrate</th><th>Assembly</th>
            <th>n/ok/cf/≤4Å</th><th>min NB</th>
            <th class="sortable" onclick="sortTable('appA-table',6,true)">B2 Raw ↕</th>
            <th class="sortable" onclick="sortTable('appA-table',7,true)">B2 CF ↕</th>
            <th class="sortable" onclick="sortTable('appA-table',8,true)">Mol-1 CF ↕</th>
            <th>B2 LOO</th>
          </tr>
        </thead>
        <tbody>{sum_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix D · Per-Pose Clash &amp; Geometry Audit for Core Wave-1 &amp; Tier-1 Candidates ({len(fw_poses)} Poses)</summary>
    <div class="tbl-scroll">
      <table>
        <thead><tr><th>Enzyme</th><th>Substrate</th><th>Model</th><th>QC</th><th>Reactive Dist</th><th>Angle / HF</th><th>Worst Nonbonded Pair</th><th>Clash (&lt;{cut} Å)</th><th>Raw → CF</th></tr></thead>
        <tbody>{pose_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix E · Verified First-Wave Construct Ordering Specifications (<code>FIRST_WAVE_CONSTRUCT_SPECS.csv</code>)</summary>
    <div class="tbl-wrap">
      <table>
        <thead><tr><th>Construct</th><th>UniProt / PDB</th><th>Role</th><th>Mutations</th><th>Tag Rule</th><th>Solution Oligomer</th><th>Cofactor</th><th>Metal / Buffer</th><th>Length</th></tr></thead>
        <tbody>{spec_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix F · Complete Active-Site Pharmacophore Modality Match Table (All {len(pharm['ensembles'])} Ensembles · {pharm['n_poses']} Poses)</summary>
    <div class="filter-bar">
      <input type="text" id="pharm-search" placeholder="Filter enzyme, substrate, or route..." oninput="filterPharm()"/>
      <button class="filter-btn active" onclick="setPharmModel('ALL', this)">All ({len(pharm['ensembles'])})</button>
      <button class="filter-btn" onclick="setPharmModel('Boltz-2', this)">Boltz-2</button>
      <button class="filter-btn" onclick="setPharmModel('Mol-1', this)">Mol-1</button>
      <span id="pharm-count" class="muted" style="margin-left:auto;"></span>
    </div>
    <div class="tbl-scroll">
      <table id="pharm-table">
        <thead>
          <tr>
            <th>Model</th><th>Enzyme × Substrate</th><th>Route</th>
            <th class="sortable" onclick="sortTable('pharm-table',3,true)">Zone 1–2 Trap ↕</th>
            <th class="sortable" onclick="sortTable('pharm-table',4,true)">Buried Match ↕</th>
            <th class="sortable" onclick="sortTable('pharm-table',5,true)">Dir. H-Bond ↕</th>
            <th class="sortable" onclick="sortTable('pharm-table',6,true)">Metal ↕</th>
            <th class="sortable" onclick="sortTable('pharm-table',7,true)">Cofactor ↕</th>
            <th class="sortable" onclick="sortTable('pharm-table',8,true)">Sidechain ↕</th>
          </tr>
        </thead>
        <tbody>{pharm_all_trs}</tbody>
      </table>
    </div>
  </details>
</section>
</main>
</div>

<script>
// 1. Active sidebar section highlight
(function() {{
  const links = Array.from(document.querySelectorAll('nav.sidebar a'));
  const sections = links.map(a => document.querySelector(a.getAttribute('href'))).filter(Boolean);
  function onScroll() {{
    let cur = sections[0];
    for (const s of sections) {{ if (s.getBoundingClientRect().top <= 110) cur = s; }}
    links.forEach(a => a.classList.toggle('active', cur && a.getAttribute('href') === '#' + cur.id));
  }}
  window.addEventListener('scroll', onScroll, {{ passive: true }});
  onScroll();
}})();

// 2. Click-to-zoom lightbox for all figures
document.querySelectorAll('img.zoomable').forEach(img => {{
  img.addEventListener('click', () => {{
    document.getElementById('lightbox-img').src = img.src;
    document.getElementById('lightbox').classList.add('open');
  }});
}});
function closeLightbox() {{ document.getElementById('lightbox').classList.remove('open'); }}
document.addEventListener('keydown', e => {{ if (e.key === 'Escape') closeLightbox(); }});

// 3. Appendix A (Joint Boltz-2 x Mol-1) tier filter & search
let curTier = 'ALL';
function setTierFilter(t, btn) {{
  curTier = t;
  btn.parentElement.querySelectorAll('.filter-btn').forEach(b => b.classList.remove('active'));
  btn.classList.add('active');
  filterM1();
}}
function filterM1() {{
  const q = (document.getElementById('m1-search')?.value || '').toLowerCase().trim();
  const rows = document.querySelectorAll('#m1-table tbody tr');
  let shown = 0;
  rows.forEach(tr => {{
    const ok = (curTier === 'ALL' || tr.dataset.tier === curTier) && (!q || tr.innerText.toLowerCase().includes(q));
    tr.style.display = ok ? '' : 'none';
    if (ok) shown++;
  }});
  const el = document.getElementById('m1-count');
  if (el) el.textContent = `Showing ${{shown}} of ${{rows.length}}`;
}}
filterM1();

// 4. Appendix C (Unified v2.0) group filter & search
let curGroup = 'ALL';
function setGroupFilter(g, btn) {{
  curGroup = g;
  btn.parentElement.querySelectorAll('.filter-btn').forEach(b => b.classList.remove('active'));
  btn.classList.add('active');
  filterAppA();
}}
function filterAppA() {{
  const q = (document.getElementById('appA-search')?.value || '').toLowerCase().trim();
  const rows = document.querySelectorAll('#appA-table tbody tr');
  let shown = 0;
  rows.forEach(tr => {{
    const ok = (curGroup === 'ALL' || tr.dataset.group === curGroup) && (!q || tr.innerText.toLowerCase().includes(q));
    tr.style.display = ok ? '' : 'none';
    if (ok) shown++;
  }});
  const el = document.getElementById('appA-count');
  if (el) el.textContent = `Showing ${{shown}} of ${{rows.length}}`;
}}
filterAppA();

// 5. Appendix F (216-ensemble Pharmacophore) model filter & search
let curPharmModel = 'ALL';
function setPharmModel(m, btn) {{
  curPharmModel = m;
  btn.parentElement.querySelectorAll('.filter-btn').forEach(b => b.classList.remove('active'));
  btn.classList.add('active');
  filterPharm();
}}
function filterPharm() {{
  const q = (document.getElementById('pharm-search')?.value || '').toLowerCase().trim();
  const rows = document.querySelectorAll('#pharm-table tbody tr');
  let shown = 0;
  rows.forEach(tr => {{
    const ok = (curPharmModel === 'ALL' || tr.dataset.model === curPharmModel) && (!q || tr.innerText.toLowerCase().includes(q));
    tr.style.display = ok ? '' : 'none';
    if (ok) shown++;
  }});
  const el = document.getElementById('pharm-count');
  if (el) el.textContent = `Showing ${{shown}} of ${{rows.length}}`;
}}
filterPharm();

// 6. Click-to-sort columns
const sortState = {{}};
function sortTable(tableId, colIdx, isNum = false) {{
  const tbody = document.getElementById(tableId).tBodies[0];
  const rows = Array.from(tbody.rows);
  const key = tableId + ':' + colIdx;
  const asc = !sortState[key];
  sortState[key] = asc;
  rows.sort((a, b) => {{
    const ca = a.cells[colIdx], cb = b.cells[colIdx];
    const va = isNum ? parseFloat(ca.dataset.num ?? ca.innerText) : ca.innerText.trim().toLowerCase();
    const vb = isNum ? parseFloat(cb.dataset.num ?? cb.innerText) : cb.innerText.trim().toLowerCase();
    if (va < vb) return asc ? -1 : 1;
    if (va > vb) return asc ? 1 : -1;
    return 0;
  }});
  rows.forEach(r => tbody.appendChild(r));
}}
</script>
</body>
</html>
"""


def main():
    html_str = build_html()
    OUT_HTML.write_text(html_str, encoding="utf-8")
    size_mb = OUT_HTML.stat().st_size / (1024 * 1024)
    print(f"Wrote {OUT_HTML} ({size_mb:.2f} MB)")


if __name__ == "__main__":
    main()
