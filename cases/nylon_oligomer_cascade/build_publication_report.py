#!/usr/bin/env python3
"""Build a clean, visual-first, 100% self-contained walkthrough HTML strictly from tracked repo data:
  - cases/nylon_oligomer_cascade/data/unified_summary.json
  - cases/nylon_oligomer_cascade/data/unified_pose_table.csv
  - cases/nylon_oligomer_cascade/data/FIRST_WAVE_CONSTRUCT_SPECS.csv
  - cases/nylon_oligomer_cascade/data/mol1_crosscheck_summary.json         (67/67 complete)
  - cases/nylon_oligomer_cascade/data/step1_expansion_summary.json          (16/16 complete)
  - cases/nylon_oligomer_cascade/data/step1_dec8_and_probes_summary.json    (20/20 complete)
  - cases/nylon_oligomer_cascade/data/step1_v2_rolling_puo_summary.json     (10 Boltz-2 PuOs)
  - cases/nylon_oligomer_cascade/data/all_cofold_modality_match.json        (216 ensembles / 1,068 poses)
  - cases/nylon_oligomer_cascade/figures/*.png & figures/pymol_3d/*.png
"""
from __future__ import annotations

import base64
import csv
import datetime
import html
import json
from pathlib import Path

from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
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
    od_p = DATA / "opendde_v2_all_crossval.json"
    reg_p = DATA / "unified_candidate_registry.json"
    lit_p = DATA / "literature_evidence/candidate_literature_evidence.csv"
    dm_p = DATA / "literature_evidence/dark_matter_crosswalk.csv"
    for p in (sum_p, pose_p, spec_p, mol1_p, exp_p, dec8_p, puo_p, pharm_p, od_p, reg_p, lit_p, dm_p):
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
    od_all = json.loads(od_p.read_text())
    reg = json.loads(reg_p.read_text())
    with lit_p.open() as f:
        lit_rows = list(csv.DictReader(f))
    with dm_p.open() as f:
        dm_rows = list(csv.DictReader(f))
    lk = {(r["enzyme"], r["substrate"]): r for r in summary["rows"]}
    m1_lk = {(r["enzyme"], r["substrate"]): r for r in mol1["rows"]}
    return summary, lk, poses, specs, mol1, m1_lk, exp, dec8, puo, pharm, od_all, reg, lit_rows, dm_rows


def fmt_dual(lk: dict, m1_lk: dict, enz: str, sub: str) -> str:
    if (enz, sub) not in lk:
        return "<span class='muted'>—</span>"
    b2 = lk[(enz, sub)]
    m1 = m1_lk.get((enz, sub))
    m1_v = f" / <b>{m1['clash_filtered_p_nac_mean']:.2f}</b>" if m1 else ""
    cf_tot = b2["n_clash_free"] + (m1["n_clash_free"] if m1 else 0)
    n_tot = b2["n_present"] + (5 if m1 else 0)
    return f"<b>{b2['clash_filtered_p_nac_mean']:.2f}</b>{m1_v}<br/><span class='muted'>{cf_tot}/{n_tot} cf</span>"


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
        return "<span class='pill-done'>Tier 1 · Consensus</span>"
    if "Tier 2" in tier:
        return "<span class='pill-pending'>Tier 2 · Divergent</span>"
    return "<span class='badge b-neg'>Tier 3 · Negative</span>"


def fmt_trap_pill(val: float) -> str:
    if val == 0:
        return '<span class="pill-done">0.00</span>'
    return f'<span class="pill-warn">{val:.2f}</span>'


def build_html() -> str:
    now = datetime.datetime.now().strftime("%Y-%m-%d")
    summary, lk, poses, specs, mol1, m1_lk, exp, dec8, puo, pharm, od_all, reg, lit_rows, dm_rows = load_data()
    cut = summary["clash_cutoff_A"]
    n_pairs = len(summary["rows"])
    n_od = len(od_all)
    n_reg_new = sum(
        1 for r in reg
        if r.get("source_stage") in ("homolog_expansion", "bottleneck_guided")
        and r.get("boltz2_PA55_CG_mean") is not None
    )
    new_dual_ids = sorted({
        r["candidate_id"] for r in reg
        if r.get("source_stage") in ("homolog_expansion", "bottleneck_guided")
        and any(r.get(f"screen_{rt}") == "pass" for rt in ("PA55_CG", "PA55_CGCG", "PA6_HHHH"))
    })
    n_new_dual = len(new_dual_ids)
    n_new_dual_s1 = sum(1 for r in reg if r["candidate_id"] in new_dual_ids and r.get("step") == "step1")
    n_new_dual_s2 = sum(1 for r in reg if r["candidate_id"] in new_dual_ids and r.get("step") == "step2")

    # Dark-matter external evidence rows
    dm_meta = {
        "A0A5J6MI13": ("AAC_hom_A0A5J6MI13", "Step 1 · RefSeq AptA ω-TA (NF052567.1) & KEGG K00822 (EC 2.6.1.18); no direct assay."),
        "A0A127ESN6": ("PjTA_hom_A0A127ESN6", "Step 1 · Rugositalea oryzae YC6860 (CP007440); KEGG K16871 (EC 2.6.1.96); archived PANTHER also notes BioA-like."),
        "A0A7V7E4Z7": ("OaTA_hom_A0A7V7E4Z7", "Step 1 · Metagenome assembly; class-III TA cd00610 / IPR005814; substrate specificity unresolved."),
        "A0A522VZB4": ("ChnD_hom_A0A522VZB4", "Step 2 · Groundwater MAG; 6-hydroxyhexanoate DH-like cd08240; passes both models on PA55_CG & PA6_HHHH."),
    }
    dm_order = ["A0A5J6MI13", "A0A127ESN6", "A0A7V7E4Z7", "A0A522VZB4"]
    dm_by_uid = {r["uniprot"]: r for r in dm_rows}
    dm_trs = "\n".join(
        f"<tr><td><code>{dm_meta[uid][0]}</code></td>"
        f"<td><code>{html.escape(uid)}</code></td>"
        f"<td>{html.escape(dm_by_uid[uid]['length'])} aa</td>"
        f"<td><a href='https://www.ncbi.nlm.nih.gov/protein/{html.escape(dm_by_uid[uid]['genbank_protein'])}' target='_blank'><code>{html.escape(dm_by_uid[uid]['genbank_protein'])}</code></a>"
        f"{' · <code>' + html.escape(dm_by_uid[uid]['refseq']) + '</code>' if dm_by_uid[uid].get('refseq') else ''}</td>"
        f"<td><code>{html.escape(dm_by_uid[uid].get('ko') or '—')}</code>{' (' + html.escape(dm_by_uid[uid]['kegg']) + ')' if dm_by_uid[uid].get('kegg') else ''}</td>"
        f"<td><code>{html.escape(dm_by_uid[uid].get('cdd') or '—')}</code></td>"
        f"<td>{html.escape(dm_meta[uid][1])}</td></tr>"
        for uid in dm_order if uid in dm_by_uid
    )

    # Appendix G: OpenDDE v2 55/55 cross-architecture rows
    od_rows_html = []
    for r in sorted(od_all, key=lambda z: (z["step"], z["route"], -float(z["opendde_mean_snac"]))):
        b2_val = r.get("boltz2_mean_snac")
        b2_cell = f"<b>{float(b2_val):.3f}</b>" if b2_val is not None else "—"
        passed = b2_val is not None and float(b2_val) >= 0.12 and float(r["opendde_mean_snac"]) >= 0.10
        scr = '<span class="pill-done">PASS</span>' if passed else '<span class="muted">below</span>'
        od_rows_html.append(
            f"<tr><td>{html.escape(r['step'])}</td><td><code>{html.escape(r['candidate_id'])}</code></td>"
            f"<td><code>{html.escape(r['route'])}</code></td><td>{html.escape(str(r.get('wave', '')))}</td>"
            f"<td>{b2_cell}</td>"
            f"<td><b>{float(r['opendde_mean_snac']):.3f}</b> <span class='muted'>(max {float(r['opendde_max_snac']):.3f}, {r['opendde_cf']})</span></td>"
            f"<td>{scr}</td></tr>"
        )
    od_trs = "\n".join(od_rows_html)

    # Appendix H: Curated literature & database evidence rows
    lit_trs = "\n".join(
        f"<tr><td>{html.escape(r['step'])}</td><td><code>{html.escape(r['candidate_id'])}</code></td>"
        f"<td><code>{html.escape(r['uniprot_id'])}</code></td><td>{html.escape(r['evidence_tier'])}</td>"
        f"<td>{html.escape(r['ec_numbers'] or '—')}</td><td><code>{html.escape(r['pdb_ids'] or '—')}</code></td>"
        f"<td><code>{html.escape(r['genbank_protein'] or '—')}</code>{' ' + html.escape(r['ko']) if r.get('ko') else ''}</td>"
        f"<td>{html.escape(r['pmids'] or '—')}</td></tr>"
        for r in lit_rows
    )

    m1_rows = mol1["rows"]
    n_m1_done = len(m1_rows)
    n_t1 = sum(1 for r in m1_rows if "Tier 1" in r["tier"])
    n_t2 = sum(1 for r in m1_rows if "Tier 2" in r["tier"])
    n_t3 = sum(1 for r in m1_rows if "Tier 3" in r["tier"])
    rho_all, p_all = spearmanr(
        [r["boltz2_cf"] for r in m1_rows],
        [r["clash_filtered_p_nac_mean"] for r in m1_rows],
    )

    # Concise Top-Candidate Table (1 short takeaway per row)
    top_specs = [
        ("Wave 1 · Step 1", "Step1_TA", "<code>OaTA_WT</code>", "0", "PLP + Pyr",
         fmt_dual(lk, m1_lk, "OaTA_WT", "PA55_CG"), "<span class='muted'>—</span>", "<span class='muted'>—</span>",
         "5/5 cf ExtAld; test vs. <code>PjTA W58A</code> for Trp58 trap."),
        ("Wave 1 · Step 1", "Step1_TA", "<code>PjTA W58A</code>", "1", "PLP + Pyr",
         fmt_dual(lk, m1_lk, "PjTA_W58A", "PA55_CG"), "<span class='muted'>—</span>", "<span class='muted'>—</span>",
         "Deletes Trp58 trap; 4–5/5 cf ExtAld."),
        ("Stage 2 · Step 1", "Step1_AmDH", "<code>LE-AmDH +M329A/V156A</code>", "4", "NAD⁺",
         fmt_dual(lk, m1_lk, "LE_AmDH_v11_M329A_V156A", "PA55_CG"), "<span class='muted'>—</span>", "<span class='muted'>—</span>",
         "Redox-closed; only pre-reaction Step 1 &lt;3.8 Å in both models."),
        ("Tier 1 · Step 1<br/><span class='muted'>(ExtAld)</span>", "Step1_TA", "<code>AAC_4UHO</code> WT", "0", "PLP + Pyr",
         "<span class='muted'>—</span>", "<b>0.60 / 1.00</b><br/><span class='muted'>8/10 cf</span>", "<b>1.00 / 1.00</b><br/><span class='muted'>10/10 cf</span>",
         "Wild-type nylon-12 ω-TA; use excess pyruvate."),
        ("Tier 1 · Step 1<br/><span class='muted'>(ExtAld)</span>", "Step1_TA", "<code>PjTA W58A/L164Q/F86Y</code>", "3", "PLP + Pyr",
         "<span class='muted'>—</span>", "<b>0.60 / 1.00</b><br/><span class='muted'>8/10 cf</span>", "<b>0.40 / 0.40</b><br/><span class='muted'>4/10 cf</span>",
         "Trap-ablated + Zone 3 amide polar track."),
        ("FAD Backup · Step 1", "Step1_FAD", "<code>RePuO_B0F9F6</code>", "0", "FAD + O₂",
         "<span class='muted'>—</span>", "<span class='muted'>—</span>", "HEAD-IN<br/><span class='muted'>3.42 Å B2</span>",
         "Zero −COO⁻ trap; next Round-1 target: <b><code>L206Q/N</code></b>."),
        ("Wave 1 · Step 2", "Step2_ADH", "<code>HtADH W49R/V51Q</code>", "2", "NADH + Zn²⁺",
         fmt_dual(lk, m1_lk, "HtADH_W49R_V51Q", "PA55_CG"), fmt_dual(lk, m1_lk, "HtADH_W49R_V51Q", "PA55_CGCG"), "<span class='muted'>—</span>",
         "Pan-oligomer NADH winner (in-house plasmid)."),
        ("Wave 1 · Step 2", "Step2_ADH", "<code>LbADH_WT</code>", "0", "NADPH + <b>Mg²⁺</b>",
         fmt_dual(lk, m1_lk, "LbADH_WT", "PA55_CG"), fmt_dual(lk, m1_lk, "LbADH_WT", "PA55_CGCG"), fmt_dual(lk, m1_lk, "LbADH_WT", "PA6_HHHH"),
         "<b>N-term tag ONLY + 1–2 mM Mg²⁺/Mn²⁺!</b>"),
        ("Tier 1 · Step 2", "Step2_ADH", "<code>ChnD_WT</code>", "0", "NADH + Zn²⁺",
         "<span class='muted'>—</span>", fmt_dual(lk, m1_lk, "ChnD_WT", "PA55_CGCG"), fmt_dual(lk, m1_lk, "ChnD_WT", "PA6_HHHH"),
         "<b>Double Tier 1 wild-type hit</b> (both tetramers)."),
        ("Tier 1 · Step 2", "Step2_ADH", "<code>ArChnD_WT</code>", "0", "NADH + Zn²⁺",
         "<span class='muted'>—</span>", "<span class='muted'>—</span>", fmt_dual(lk, m1_lk, "ArChnD_WT", "PA6_HHHH"),
         "<b>Tier 1 wild-type hit</b> on PA6 tetramer."),
        ("Tier 1 · Step 2", "Step2_ADH", "<code>Ahr_WT</code>", "0", "NADPH + Zn²⁺",
         "<span class='muted'>—</span>", "<span class='muted'>—</span>", fmt_dual(lk, m1_lk, "Ahr_WT", "PA6_HHHH"),
         "<b>#1 Tier 1 on PA66_MA (0.70/0.60)</b>; strong M1 on HHHH."),
    ]
    top_trs = "\n".join(
        f"<tr><td><b>{wave}</b><br/>{step_badge(grp)}</td><td>{name}</td><td><code>{mut}</code></td>"
        f"<td>{cof}</td><td>{s_cg}</td><td>{s_cgcg}</td><td>{s_hhhh}</td><td>{note}</td></tr>"
        for wave, grp, name, mut, cof, s_cg, s_cgcg, s_hhhh, note in top_specs
    )

    # Appendix A: Joint Boltz-2 x Mol-1 (67 pairs)
    m1_trs = "\n".join(
        f"<tr data-tier=\"{'T1' if 'Tier 1' in m['tier'] else ('T2' if 'Tier 2' in m['tier'] else 'T3')}\" data-group=\"{m['group']}\">"
        f"<td>{tier_badge(m['tier'])}</td>"
        f"<td>{step_badge(m['group'])}</td>"
        f"<td><code>{m['enzyme']}</code> × <code>{m['substrate']}</code></td>"
        f"<td data-num='{m['boltz2_cf']:.4f}'><b>{m['boltz2_cf']:.2f}</b></td>"
        f"<td data-num='{m['clash_filtered_p_nac_mean']:.4f}'><b>{m['clash_filtered_p_nac_mean']:.2f}</b> <span class='muted'>({m['n_clash_free']}/5)</span></td>"
        f"<td data-num='{m['joint_mean_cf']:.4f}'><b>{m['joint_mean_cf']:.2f}</b></td>"
        f"<td data-num='{m['d_min_A']:.2f}'>{m['d_min_A']:.2f} Å</td></tr>"
        for m in sorted(m1_rows, key=lambda z: (-z["joint_mean_cf"], z["substrate"], z["enzyme"]))
    )

    # Appendix B1–B3: Step 1 Expansion, Dec-8/ExtAld Probes, v2 PuOs
    dec8_trs = "\n".join(
        f"<tr><td><code>{r['enzyme']}</code> ({r['mech']})</td><td><code>{r['substrate']}</code></td>"
        f"<td><b>{r['b2_cf']:.2f}</b> <span class='muted'>({r['b2_ncf']}/5, {r['b2_d']:.2f} Å, {r['b2_mode']})</span></td>"
        f"<td><b>{r['m1_cf']:.2f}</b> <span class='muted'>({r['m1_ncf']}/5, {r['m1_d']:.2f} Å, {r['m1_mode']})</span></td></tr>"
        for r in sorted(dec8["rows"], key=lambda z: (-(z["b2_cf"] + z["m1_cf"]), z["b2_d"]))
    )
    exp_trs = "\n".join(
        f"<tr><td><code>{r['enzyme']}</code> ({r['mech']})</td><td><code>{r['substrate']}</code></td>"
        f"<td><b>{r['b2_cf']:.2f}</b> <span class='muted'>(raw {r['b2_raw']:.2f}, {r['b2_ncf']}/5)</span></td>"
        f"<td>{r['b2_dmin']:.2f} Å</td>"
        f"<td><b>{r['m1_cf']:.2f}</b> <span class='muted'>({r['m1_ncf']}/5, {r['m1_dmin']:.2f} Å)</span></td></tr>"
        for r in sorted(exp["rows"], key=lambda z: (-z["b2_cf"], -z["b2_raw"], z["substrate"]))
    )
    puo_trs = "\n".join(
        f"<tr><td><code>{r['enzyme']}</code></td><td><code>{r['acc']}</code></td><td><code>{r['substrate']}</code></td>"
        f"<td><b>{r['b2_cf']:.3f}</b> <span class='muted'>({r['b2_ncf']}/5)</span></td>"
        f"<td>{r['b2_d']:.2f} Å</td><td>{r['b2_mode']}</td></tr>"
        for r in sorted(puo["rows"], key=lambda z: (z["b2_d"], -z["b2_cf"]))
    )

    # Appendix C: Clash-aware (67 pairs)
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

    # Appendix D: Per-pose audit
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

    # Section 7: Concise Top-Candidate Pharmacophore Table (live from all_cofold_modality_match.json)
    pharm_lk = {r["label"]: r for r in pharm["ensembles"]}

    def fmt_pharm_row(title: str, sub: str, b2_lbl: str, m1_lbl: str, diag: str) -> str:
        b2 = pharm_lk[b2_lbl]
        m1 = pharm_lk[m1_lbl]
        b2s, m1s = b2["matched_by_source_total"], m1["matched_by_source_total"]
        trap_cls = "pill-done" if (b2["mean_zone12_trap"] == 0 and m1["mean_zone12_trap"] == 0) else "pill-pending"
        return (
            f"<tr><td>{title}</td><td><code>{sub}</code></td>"
            f"<td><span class='{trap_cls}'>{b2['mean_zone12_trap']:.2f} / {m1['mean_zone12_trap']:.2f}</span></td>"
            f"<td>Zn/Mg {b2s.get('metal',0)}/{m1s.get('metal',0)} · Cof {b2s.get('cofactor',0)}/{m1s.get('cofactor',0)}</td>"
            f"<td><b>{b2['mean_buried_match']:.2f}</b> / <b>{m1['mean_buried_match']:.2f}</b></td>"
            f"<td>{b2['mean_directional_hbond']:.2f} / {m1['mean_directional_hbond']:.2f}</td>"
            f"<td>{diag}</td></tr>"
        )

    pharm_top_trs = "\n".join([
        fmt_pharm_row("<code>HtADH W49R/V51Q</code>", "PA55_CG",
                      "MAIN_B2::HtADH_W49R_V51Q__PA55_CG", "MAIN_M1::HtADH_W49R_V51Q__PA55_CG",
                      "5/5 Zn²⁺ locked; V51Q polar track satisfies internal amides."),
        fmt_pharm_row("<code>HtADH W49R/V51Q</code>", "PA55_CGCG",
                      "MAIN_B2::HtADH_W49R_V51Q__PA55_CGCG", "MAIN_M1::HtADH_W49R_V51Q__PA55_CGCG",
                      "Zero-trap tetramer fit; distal tail exits cleanly to solvent."),
        fmt_pharm_row("<code>HtADH W49R/I285R</code>", "PA66_MA",
                      "MAIN_B2::HtADH_W49R_I285R__PA66_MA", "MAIN_M1::HtADH_W49R_I285R__PA66_MA",
                      "Highest buried match (0.67–0.69); rigid clamp favors C6."),
        fmt_pharm_row("<code>ChnD_WT</code>", "PA55_CGCG",
                      "MAIN_B2::ChnD_WT__PA55_CGCG", "MAIN_M1::ChnD_WT__PA55_CGCG",
                      "Native Zn²⁺/NAI core + open solvent exit; zero traps."),
        fmt_pharm_row("<code>ArChnD_WT</code>", "PA6_HHHH",
                      "MAIN_B2::ArChnD_WT__PA6_HHHH", "MAIN_M1::ArChnD_WT__PA6_HHHH",
                      "5/5 Zn²⁺ + 5/5 NAI locked; zero traps."),
        fmt_pharm_row("<code>Ahr_WT</code>", "PA66_MA",
                      "MAIN_B2::Ahr_WT__PA66_MA", "MAIN_M1::Ahr_WT__PA66_MA",
                      "Strong buried match + 8–10 NDP contacts."),
        fmt_pharm_row("<code>LE-AmDH +M329A/V156A</code>", "PA55_CG",
                      "MAIN_B2::LE_AmDH_v11_M329A_V156A__PA55_CG", "MAIN_M1::LE_AmDH_v11_M329A_V156A__PA55_CG",
                      "Tight dimer complementarity (0.63–0.80 buried)."),
        fmt_pharm_row("<code>AAC_4UHO</code> WT (ExtAld)", "PA6_HHHH",
                      "step1_dec8_probes_20_B2::AAC_4UHO_ExtAld__PA6_HHHH", "step1_dec8_probes_20_M1::AAC_4UHO_ExtAld__PA6_HHHH",
                      "10/10 clash-free; zero traps; 50/50 sidechain matches."),
        fmt_pharm_row("<code>PjTA</code> Triple (ExtAld)", "PA55_CGCG",
                      "step1_dec8_probes_20_B2::PjTA_W58A_L164Q_F86Y_ExtAld__PA55_CGCG", "step1_dec8_probes_20_M1::PjTA_W58A_L164Q_F86Y_ExtAld__PA55_CGCG",
                      "Zero traps; L164Q/F86Y polar track engages buried amides."),
        fmt_pharm_row("<code>RePuO_B0F9F6</code> (FAD)", "PA6_HHHH",
                      "step1_dec8_probes_20_B2::RePuO_B0F9F6__PA6_HHHH", "step1_dec8_probes_20_M1::RePuO_B0F9F6__PA6_HHHH",
                      "Best non-trapping FAD pocket; 1 amide-1 gap → <b>L206Q/N</b>."),
    ])

    # Appendix F: Complete 216-ensemble Pharmacophore table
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

    # 3D Active-Site Gallery (short 1-line captions)
    gallery = [
        ("PjTA WT vs. W58A (LLP287)", "pjta_wt_vs_w58a_contacts.png",
         "W58A deletes the Trp58···−COO⁻ trap (2.32 Å) that locked substrate backwards."),
        ("HtADH WT vs. W49R/I285R (NADH+Zn²⁺)", "htadh_wt_vs_w49r_i285r_contacts.png",
         "Rim clamp wins C6 PA66_MA; swapping I285R→V51Q unlocks both C5 and C6."),
        ("OaTA_WT & LE-AmDH-v11", "step1_oata_wt_and_le_amdh_y238a_contacts.png",
         "OaTA_WT (ExtAld 5/5 cf) and LE-AmDH-v11 steric gatekeeper carving."),
        ("LbADH_WT (A4 + 4×NDP + 2×Mg²⁺)", "step2_trackB_lbadh_wt_contacts.png",
         "Ser143/Tyr156 triad + Asn96 amide H-bond; Gln252 binds Mg²⁺ (N-term tag ONLY)."),
        ("GkADH368_WT & GkSDR287_WT", "step2_trackB_gkadh368_gksdr287_contacts.png",
         "Thermophilic wild-type NADH backups across dimers and PA6 tetramer."),
        ("Ahr_WT & SsADH_WT (Track A)", "step2_wt_holo_dimers_ahr_ssadh.png",
         "Track A PDB folds: Ahr_WT is #1 Tier 1 on PA66_MA (0.70/0.60)."),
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
<title>Inverse Nylon Oligomer Cascade (−NH₃⁺ ⇌ −OH) — Co-Design Report</title>
<style>
  :root {{
    --bg:#ffffff; --ink:#0f172a; --muted:#475569; --line:#e2e8f0; --soft:#f8fafc;
    --ta:#1d4ed8; --amdh:#059669; --sdr:#7c3aed; --mdr:#d97706; --fad:#0891b2;
    --sidebar-w:240px;
  }}
  * {{ box-sizing:border-box; }}
  html {{ scroll-behavior:smooth; }}
  body {{
    font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
    color:var(--ink); background:var(--bg); margin:0; line-height:1.58;
  }}

  /* Sticky Sidebar */
  .layout {{ display:flex; min-height:100vh; }}
  nav.sidebar {{
    width:var(--sidebar-w); flex:0 0 var(--sidebar-w);
    position:sticky; top:0; height:100vh; overflow-y:auto;
    background:#0f172a; color:#e2e8f0; padding:22px 15px;
    border-right:1px solid #1e293b;
  }}
  nav.sidebar .brand {{ font-weight:800; font-size:0.98rem; color:#fff; margin-bottom:4px; }}
  nav.sidebar .meta {{ font-size:0.73rem; color:#94a3b8; margin-bottom:16px; padding-bottom:12px; border-bottom:1px solid #1e293b; line-height:1.5; }}
  nav.sidebar a {{
    display:flex; align-items:baseline; gap:8px;
    padding:7px 9px; margin:2px 0; border-radius:7px;
    color:#cbd5e1; text-decoration:none; font-size:0.83rem; font-weight:500;
    transition:background 0.15s, color 0.15s;
  }}
  nav.sidebar a:hover {{ background:#1e293b; color:#fff; }}
  nav.sidebar a.active {{ background:#1d4ed8; color:#fff; font-weight:700; }}
  nav.sidebar a .num {{ font-size:0.72rem; opacity:0.75; font-weight:700; min-width:16px; }}
  nav.sidebar .legend {{ margin-top:18px; padding-top:12px; border-top:1px solid #1e293b; font-size:0.73rem; color:#94a3b8; }}
  nav.sidebar .legend-item {{ display:flex; align-items:center; gap:7px; margin:5px 0; }}
  nav.sidebar .dot {{ width:9px; height:9px; border-radius:50%; display:inline-block; }}
  nav.sidebar .tip {{ margin-top:14px; padding:8px 10px; border-radius:7px; background:#1e293b; font-size:0.72rem; color:#cbd5e1; }}

  main {{ flex:1; min-width:0; max-width:1160px; padding:28px 36px 76px; margin:0 auto; }}
  @media (max-width:1020px) {{
    .layout {{ flex-direction:column; }}
    nav.sidebar {{ width:100%; height:auto; position:sticky; top:0; z-index:50; padding:10px 14px; display:flex; flex-wrap:wrap; gap:6px; }}
    nav.sidebar .brand, nav.sidebar .meta, nav.sidebar .legend, nav.sidebar .tip {{ display:none; }}
    nav.sidebar a {{ padding:5px 9px; font-size:0.78rem; margin:0; }}
    main {{ padding:18px 16px 56px; }}
  }}

  /* Header & Pills */
  header {{
    border-bottom:2px solid var(--ink); padding-bottom:14px; margin-bottom:24px;
    display:flex; justify-content:space-between; align-items:flex-end; flex-wrap:wrap; gap:12px;
  }}
  header h1 {{ margin:0; font-size:1.65rem; letter-spacing:-0.02em; }}
  header .sub {{ color:var(--muted); font-size:0.86rem; margin-top:4px; }}
  .pill-verdict {{ display:inline-block; padding:5px 12px; border-radius:999px; font-size:0.77rem; font-weight:700; background:#dcfce7; color:#166534; border:1px solid #86efac; }}
  .pill-done {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.72rem; font-weight:700; background:#dcfce7; color:#166534; white-space:nowrap; }}
  .pill-pending {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.72rem; font-weight:700; background:#fef3c7; color:#92400e; border:1px solid #f59e0b; white-space:nowrap; }}
  .pill-planned {{ display:inline-block; padding:2px 8px; border-radius:999px; font-size:0.72rem; font-weight:700; background:#e0e7ff; color:#3730a3; white-space:nowrap; }}
  .pill-warn {{ display:inline-block; padding:1px 6px; border-radius:4px; font-size:0.74rem; font-weight:700; background:#fee2e2; color:#991b1b; }}

  /* Sections */
  section {{ scroll-margin-top:22px; margin-bottom:46px; }}
  h2 {{ font-size:1.28rem; margin:0 0 10px; padding-bottom:7px; border-bottom:2px solid var(--line); display:flex; align-items:center; gap:9px; }}
  h2 .sec-num {{ background:var(--ink); color:#fff; font-size:0.77rem; font-weight:800; padding:2px 8px; border-radius:6px; }}
  h3 {{ font-size:1.0rem; margin:22px 0 8px; color:var(--ink); }}
  .takeaway {{ background:#eff6ff; border-left:4px solid var(--ta); padding:10px 14px; border-radius:0 8px 8px 0; font-size:0.93rem; margin:0 0 16px; color:#1e293b; }}
  .muted {{ color:var(--muted); font-size:0.84em; }}

  /* Badges */
  .badge {{ display:inline-block; padding:2px 7px; border-radius:5px; font-size:0.72rem; font-weight:700; white-space:nowrap; }}
  .b-ta {{ background:#dbeafe; color:#1e40af; }}
  .b-amdh {{ background:#d1fae5; color:#065f46; }}
  .b-fad {{ background:#cffafe; color:#155e75; }}
  .b-adh {{ background:#ede9fe; color:#5b21b6; }}
  .b-neg {{ background:#f1f5f9; color:#475569; }}

  /* Cards & KPIs */
  .kpi-grid {{ display:grid; grid-template-columns:repeat(4,1fr); gap:12px; margin:14px 0 18px; }}
  .kpi-grid-3 {{ display:grid; grid-template-columns:repeat(3,1fr); gap:12px; margin:14px 0 18px; }}
  .card-grid-3 {{ display:grid; grid-template-columns:repeat(3,1fr); gap:14px; margin:12px 0 18px; }}
  .card-grid-2 {{ display:grid; grid-template-columns:repeat(2,1fr); gap:14px; margin:12px 0 18px; }}
  @media (max-width:920px) {{ .kpi-grid, .kpi-grid-3, .card-grid-3, .card-grid-2 {{ grid-template-columns:1fr; }} }}
  .kpi, .card {{ background:var(--soft); border:1px solid var(--line); border-radius:10px; padding:13px 15px; border-top:3px solid var(--ta); }}
  .kpi.g, .card.g {{ border-top-color:var(--amdh); }}
  .kpi.p, .card.p {{ border-top-color:var(--sdr); }}
  .kpi.o, .card.o {{ border-top-color:var(--mdr); }}
  .kpi.c, .card.c {{ border-top-color:var(--fad); }}
  .kpi .k {{ font-size:0.71rem; text-transform:uppercase; letter-spacing:0.05em; color:var(--muted); font-weight:700; }}
  .kpi .v {{ font-size:1.15rem; font-weight:800; margin:4px 0; }}
  .kpi .d {{ font-size:0.79rem; color:var(--muted); }}
  .card h4 {{ margin:0 0 6px; font-size:0.95rem; }}
  .card p, .card ul {{ margin:4px 0; font-size:0.86rem; color:#334155; }}
  .card ul {{ padding-left:18px; }}

  /* Figures & Lightbox */
  .fig-card {{ margin:14px 0 22px; padding:14px; border:1px solid var(--line); border-radius:10px; background:#fff; box-shadow:0 1px 3px rgba(15,23,42,0.04); }}
  .fig-title {{ font-weight:700; font-size:0.93rem; margin-bottom:8px; color:var(--ink); display:flex; justify-content:space-between; align-items:center; }}
  .fig-title .zoom-hint {{ font-size:0.73rem; font-weight:500; color:#94a3b8; }}
  .fig-card img {{ width:100%; height:auto; display:block; border-radius:6px; border:1px solid #f1f5f9; }}
  img.zoomable {{ cursor:zoom-in; }}
  img.zoomable:hover {{ box-shadow:0 4px 14px rgba(15,23,42,0.10); }}
  figcaption {{ font-size:0.84rem; color:var(--muted); margin-top:8px; }}
  .gallery-grid {{ display:grid; grid-template-columns:repeat(2,1fr); gap:14px; }}
  @media (max-width:900px) {{ .gallery-grid {{ grid-template-columns:1fr; }} }}
  .gallery-grid .fig-card {{ margin:0; }}

  #lightbox {{
    display:none; position:fixed; inset:0; z-index:999; background:rgba(15,23,42,0.90);
    align-items:center; justify-content:center; padding:24px; cursor:zoom-out;
  }}
  #lightbox.open {{ display:flex; }}
  #lightbox img {{ max-width:96vw; max-height:92vh; border-radius:8px; background:#fff; box-shadow:0 12px 40px rgba(0,0,0,0.5); }}

  /* Tables & Collapsibles */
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
  .eq-box {{ background:#f8fafc; border:1px solid #cbd5e1; border-radius:8px; padding:10px 14px; font-family:ui-monospace,SFMono-Regular,Menlo,monospace; font-size:0.82rem; margin:8px 0; }}

  details {{ margin:10px 0; border:1px solid var(--line); border-radius:9px; padding:10px 14px; background:var(--soft); }}
  summary {{ cursor:pointer; font-weight:700; font-size:0.89rem; color:var(--ta); list-style-position:outside; margin-left:14px; }}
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
  <div class="meta">Clash-Free <i>S</i><sub>NAC</sub> · {now}<br/><b>132 Expanded + {n_od} OpenDDE v2</b><br/>Boltz-2 + OpenDDE v2 + Mol-1</div>
  <a href="#s1-overview" class="active"><span class="num">01</span> Executive Overview</a>
  <a href="#s2-routes"><span class="num">02</span> Three Target Routes</a>
  <a href="#s3-discovery"><span class="num">03</span> Discovery &amp; Pipeline</a>
  <a href="#s4-scoring"><span class="num">04</span> Scoring &amp; Rules</a>
  <a href="#s5-results"><span class="num">05</span> Modeling Results</a>
  <a href="#s6-pharmacophore"><span class="num">06</span> Pharmacophore Co-Design</a>
  <a href="#s7-gates"><span class="num">07</span> Wet-Lab Gates &amp; Data</a>

  <div class="legend">
    <div style="font-weight:700;color:#e2e8f0;margin-bottom:6px;">Enzyme Classes</div>
    <div class="legend-item"><span class="dot" style="background:#1d4ed8"></span> Step 1 · ω-TA (PLP)</div>
    <div class="legend-item"><span class="dot" style="background:#059669"></span> Step 1 · AmDH (NAD⁺)</div>
    <div class="legend-item"><span class="dot" style="background:#0891b2"></span> Step 1 · FAD Oxidase</div>
    <div class="legend-item"><span class="dot" style="background:#7c3aed"></span> Step 2 · SDR (NADPH)</div>
    <div class="legend-item"><span class="dot" style="background:#d97706"></span> Step 2 · MDR (NADH)</div>
  </div>
  <div class="tip">Click any figure to zoom (<code>Esc</code> to close).</div>
</nav>

<main>
<header>
  <div>
    <h1>Inverse Nylon Oligomer Cascade (<code>−NH₃⁺ ⇌ −OH</code>)</h1>
    <div class="sub">Multi-Model Co-Design Report (Boltz-2 + OpenDDE v2 + Mol-1 · Clash-Free <i>S</i><sub>NAC</sub>) · {now}</div>
  </div>
  <div><span class="pill-verdict">ALL 3 ROUTES COVERED · WAVE-1 READY</span></div>
</header>

<!-- ====================================================================== -->
<!-- 1. EXECUTIVE OVERVIEW -->
<!-- ====================================================================== -->
<section id="s1-overview">
  <h2><span class="sec-num">1</span> Executive Overview</h2>
  <div class="takeaway">
    <b>Goal:</b> Convert nylon oligomer amines (<code>−NH₃⁺</code>) into alcohols (<code>−OH</code>) for poly(ester amide) synthesis — the inverse of Valentino et al. (<i>Green Chem.</i> 2025).
  </div>

  <div class="kpi-grid">
    <div class="kpi g">
      <div class="k">Expanded Dual-Model Screen</div>
      <div class="v">{n_new_dual} New Consensus Hits</div>
      <div class="d">{n_new_dual_s1} Step 1 + {n_new_dual_s2} Step 2 ({n_reg_new} new · 132 B2 · {n_od}/{n_od} OpenDDE v2)</div>
    </div>
    <div class="kpi">
      <div class="k">Step 1 Dark-Matter Leads</div>
      <div class="v">A0A5J6MI13 (3/3 Routes)</div>
      <div class="d">Unlocks both tetramers non-covalently · RefSeq AptA / K00822</div>
    </div>
    <div class="kpi p">
      <div class="k">Step 2 Consensus Bench</div>
      <div class="v">ChnD_WT + 7 New Hits</div>
      <div class="d">AdhA P74721 · YqhD · FucO · 6C49 · A0A522VZB4</div>
    </div>
    <div class="kpi c">
      <div class="k">Stage-1 &amp; Pharmacophore</div>
      <div class="v">216 Ensembles · 99.5%</div>
      <div class="d">67/67 Mol-1 · 1,068 poses · 12.4× trap separation</div>
    </div>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 1 · Top Candidates Across All Three Routes (Boltz-2 vs. Mol-1 · 10 Poses Each)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('three_routes_top_candidates.png')}" alt="Three Routes Overview"/>
    <figcaption>Top Step 1 &amp; Step 2 hits per route. Solid = Boltz-2, hatched = Mol-1, counts = clash-free poses out of 10.</figcaption>
  </figure>
</section>

<!-- ====================================================================== -->
<!-- 2. THREE TARGET ROUTES -->
<!-- ====================================================================== -->
<section id="s2-routes">
  <h2><span class="sec-num">2</span> Three Target Routes</h2>
  <div class="takeaway">
    <b>Strategy:</b> Start wet-lab validation on <b>Route 1 (<code>PA55_CG</code>)</b> (highest solubility), with <b>Routes 2 &amp; 3</b> backed by dual-model Step 1 (ExtAld) and Step 2 wild-type hits.
  </div>

  <div class="card-grid-3">
    <div class="card">
      <h4>Route 1 · <code>PA55_CG</code> Diad (Wave 1)</h4>
      <ul>
        <li><b>210 Da</b>, 1 amide → convert half, then ligate.</li>
        <li><b>Step 1:</b> <code>OaTA_WT</code>, <code>PjTA W58A</code>, <code>LE-AmDH +V156A</code>.</li>
        <li><b>Step 2:</b> <code>HtADH W49R/V51Q</code>, <code>LbADH_WT</code>.</li>
      </ul>
    </div>
    <div class="card o">
      <h4>Route 2 · <code>PA55_CGCG</code> Direct Tetrad</h4>
      <ul>
        <li><b>402 Da</b>, 3 amides → skips ligation.</li>
        <li><b>Step 1 (ExtAld):</b> <code>AAC_4UHO</code> WT &amp; <code>PjTA</code> Triple (<b>8/10 cf</b>).</li>
        <li><b>Step 2 (Tier 1):</b> <code>ChnD_WT</code> (<code>0.48/0.69</code>), <code>HtADH V51Q</code>.</li>
      </ul>
    </div>
    <div class="card p">
      <h4>Route 3 · <code>PA6_HHHH</code> Upcycling</h4>
      <ul>
        <li><b>471 Da</b>, 3 amides → direct PA6 hydrolysis feed.</li>
        <li><b>Step 1 (ExtAld):</b> <code>AAC_4UHO</code> WT (<b>10/10 cf</b>); FAD backup <code>RePuO</code>.</li>
        <li><b>Step 2 (Tier 1):</b> <code>ChnD_WT</code>, <code>ArChnD_WT</code>, <code>Ahr_WT</code>.</li>
      </ul>
    </div>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 2 · Target Cascade &amp; Three Biocatalytic Routes</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('inverse_cascade_reaction_and_routes.png')}" alt="Target Cascade and Three Routes"/>
    <figcaption>PA55 circular synthesis (Routes 1–2) vs. PA6 upcycling (Route 3).</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 3 · Cascade Stoichiometry &amp; Cofactor Coupling</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('cascade_architectures_and_process.png')}" alt="Cascade Architectures"/>
    <figcaption>Redox-closed AmDH+ADH vs. ω-TA+AlaDH+ADH vs. ω-TA+LbADH+iPrOH architectures.</figcaption>
  </figure>
</section>

<!-- ====================================================================== -->
<!-- 3. DISCOVERY & PIPELINE -->
<!-- ====================================================================== -->
<section id="s3-discovery">
  <h2><span class="sec-num">3</span> Unbiased Discovery &amp; Modeling Pipeline</h2>
  <div class="takeaway">
    <b>Dual-Track Discovery:</b> Track B (<code>Enzyme_agent</code> literature mining, ~75%) + Track A (&lt;40%-ID PDB folds, ~25%) prevented bias and surfaced orthogonal Tier 1 hits (<code>ChnD</code>, <code>LbADH</code>, <code>Ahr</code>, <code>AAC_4UHO</code>).
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 4 · End-to-End 5-Stage Discovery &amp; Co-Folding Pipeline</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('discovery_and_cofolding_pipeline.png')}" alt="5-Stage Discovery and Co-Folding Pipeline"/>
    <figcaption>From dual-track discovery and &lt;40%-ID filtering to dual-model co-folding and Zone 1–4 redesign.</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 5 · Discovery Funnel &amp; Enzyme-Family Performance</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('funnel_and_families.png')}" alt="Funnel and Enzyme Families"/>
    <figcaption>814 harvested candidates across 16 families narrowed to Wave-1 &amp; Tier-1 hits; canonical AmDHs, Fold-IV TAs, and AKRs ruled out.</figcaption>
  </figure>

  <details>
    <summary>Native Holo-Assemblies &amp; Critical Assay Guardrails (Click to Expand)</summary>
    <div class="tbl-wrap" style="margin-top:8px;">
      <table>
        <thead><tr><th>Scaffold</th><th>Native Assembly</th><th>Modeled Holo-Unit</th><th>Critical Assay / Tag Rule</th></tr></thead>
        <tbody>
          <tr><td><code>OaTA</code> / <code>PjTA</code> / <code>AAC_4UHO</code></td><td>Obligate dimer (<code>A2</code>)</td><td><code>A2 + 2×LLP</code> &amp; <code>ExtAld</code></td><td>Cross-subunit active site (<code>ipTM 0.92–0.97</code>); standard N-term tag.</td></tr>
          <tr><td><code>LbADH_WT</code> (<code>1ZK4</code>)</td><td><b>Mg²⁺ tetramer (<code>A4</code>)</b></td><td><b><code>A4 + 4×NDP + 2×MG</code></b></td><td><b>N-term tag ONLY + 1–2 mM Mg²⁺/Mn²⁺</b> (C-term <code>Gln252</code> binds Mg²⁺).</td></tr>
          <tr><td><code>HtADH</code> / <code>ChnD</code> / <code>ArChnD</code></td><td><code>A4</code> / <code>A2</code> Zn²⁺-MDR</td><td><code>A2 + 2×NAI + 4×ZN</code></td><td>Tetrahedral catalytic + structural Zn²⁺ (2.00–2.34 Å).</td></tr>
          <tr><td><code>LE-AmDH-v11</code></td><td>Homodimer (<code>A2</code>)</td><td><code>A2 + 2×NAD</code></td><td>Redox-closed with Step 2 NADH-ADHs.</td></tr>
          <tr><td><code>RePuO_B0F9F6</code> / v2 PuOs</td><td>Homodimer (<code>A2</code>)</td><td><code>A2 + 2×FAD</code></td><td>Irreversible O₂-driven (+ catalase); zero pyruvate-pocket trap.</td></tr>
        </tbody>
      </table>
    </div>
  </details>
</section>

<!-- ====================================================================== -->
<!-- 4. SCORING & RULES -->
<!-- ====================================================================== -->
<section id="s4-scoring">
  <h2><span class="sec-num">4</span> Scoring, Consensus &amp; Methodological Rules</h2>
  <div class="takeaway">
    <b>Validated Metric:</b> Continuous attack geometry <i>S</i><sub>NAC</sub> ranks Valentino 2025 evolution with <b>ρ = +0.84 (p = 0.0043)</b>, whereas generic <code>ipTM</code> is flat (<b>ρ = −0.11</b>).
  </div>

  <div class="card-grid-2">
    <div class="card">
      <h4>Continuous Clash-Free <i>S</i><sub>NAC</sub> (Clash &lt;{cut} Å Zeroed)</h4>
      <div class="eq-box">
        <b>Hydride (AmDH/ADH):</b> exp(-0.5·(max(0,d−3.5)/0.5)²) · exp(-0.5·((θ−107°)/18°)²)<br/>
        <b>Transaminase (ω-TA):</b> exp(-0.5·(max(0,d−3.2)/0.6)²) [head-first only]
      </div>
      <ul>
        <li><b>No forced binding constraints:</b> Never use contact constraints to force substrate access.</li>
      </ul>
    </div>
    <div class="card g">
      <h4>Dual-Model Consensus &amp; 3-Tier Sampling</h4>
      <ul>
        <li><span class="pill-done">Tier 1</span> Both Boltz-2 &amp; Mol-1 <b>≥ 0.30</b> ({n_t1}/67 main + ExtAld hits).</li>
        <li><span class="pill-pending">Tier 2</span> One model ≥ 0.30 ({n_t2}/67) — catches single-model drift.</li>
        <li><b>Sampling Budget:</b> <code>N=5</code> triage → <code>N=15</code> (3×5) co-design → <code>N=25–50</code> final ordering.</li>
      </ul>
    </div>
  </div>
</section>

<!-- ====================================================================== -->
<!-- 5. MODELING RESULTS -->
<!-- ====================================================================== -->
<section id="s5-results">
  <h2><span class="sec-num">5</span> Co-Folding Results &amp; 3D Contacts</h2>
  <div class="takeaway">
    <b>Key Findings:</b> Dual-model consensus elevates wild-type <b><code>ChnD_WT</code> / <code>ArChnD_WT</code> / <code>Ahr_WT</code></b> (Step 2) and covalent ExtAld <b><code>AAC_4UHO</code> WT / <code>PjTA</code> Triple</b> (Step 1 tetramers), while <b><code>HtADH W49R/V51Q</code></b> solves C5 vs. C6 ruler strain.
  </div>

  <h3>Top Candidates at a Glance (Boltz-2 / Mol-1 <i>S</i><sub>NAC</sub>)</h3>
  <div class="tbl-wrap">
    <table>
      <thead>
        <tr><th>Role</th><th>Construct</th><th>Mut.</th><th>Cofactor</th><th>Route 1 (CG)</th><th>Route 2 (CGCG)</th><th>Route 3 (HHHH)</th><th>Key Note</th></tr>
      </thead>
      <tbody>{top_trs}</tbody>
    </table>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 6 · Dual-Model Concordance Across All 67 Main Complexes (Boltz-2 vs. Mol-1)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('boltz2_vs_mol1.png')}" alt="Complete 67/67 Joint Concordance"/>
    <figcaption>Top-right green box = 5 Tier 1 Step-2 Consensus Hits (ρ = +{rho_all:.3f}, p = {p_all:.4f}). Mol-1 catches ADHA single-model drift.</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 6B · Primary Cross-Architecture Validation: Boltz-2 vs. OpenDDE v2 (AF3/Protenix-Lineage)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('boltz2_vs_opendde_v2.png')}" alt="Boltz-2 vs OpenDDE v2 Cross-Architecture Validation"/>
    <figcaption>Orthogonal validation across baseline seeds, bottleneck-guided Swiss-Prot ADHs, and Foldseek 3D-tunnel-expanded homologs. Foldseek expansion unlocks Step 1 tetramers in both architectures (<code>AAC_hom_A0A5J6MI13</code> across all 3 routes; <code>OaTA_hom_A0A7V7E4Z7</code> 0.521 on PA5,5 tetramer; <code>PjTA_hom_A0A127ESN6</code> on PA6 tetramer), while <code>ChnD_WT</code> (0.77 / 0.75 / 0.65) and expanded Group-III/MDR homologs dominate Step 2.</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 7 · C5 (PA55) vs. C6 (PA66) Molecular-Ruler Matrix</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('fair_route_matrix.png')}" alt="C5 vs C6 Matrix"/>
    <figcaption><code>HtADH W49R/V51Q</code> stays 100% clash-free across all C5/C6 substrates; <code>LE+M329A/V156A</code> beats <code>Y238A</code> 4.3× on C5.</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 7B · Stage 2 Homolog-Expanded &amp; Bottleneck-Guided Route Matrix (Boltz-2 + OpenDDE v2)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('expanded_route_matrix.png')}" alt="Expanded Route Matrix"/>
    <figcaption>Clash-free mean S<sub>NAC</sub> across all 3 target routes (Boltz-2 primary, OpenDDE v2 in parentheses; ✓ = dual-model pass, B2 ≥ 0.12 &amp; OpenDDE ≥ 0.10). Complete 132/132 Boltz-2 expanded campaign + {n_od}/{n_od} OpenDDE v2 cross-check merged into <code>data/unified_candidate_registry.csv</code>.</figcaption>
  </figure>

  <h3>External Database Evidence for Four Uncharacterized "Dark-Matter" Leads</h3>
  <p style="font-size:0.86rem;color:#475569;margin-bottom:8px;">All four modeled sequences match their full GenBank translations residue-for-residue (<code>DARK_MATTER_EVIDENCE.md</code>). Family/KO assignments support the proposed chemistry, while direct turnover on nylon oligomers remains untested pending experimental assays.</p>
  <div class="tbl-wrap">
    <table>
      <thead>
        <tr><th>Candidate</th><th>UniProt</th><th>Len</th><th>Exact GenBank / RefSeq</th><th>KEGG KO</th><th>CDD Domain</th><th>Scope &amp; Evidence Note</th></tr>
      </thead>
      <tbody>{dm_trs}</tbody>
    </table>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 7C · Separate Step 1 Follow-Up Comparison (Incomplete: 9/15 Boltz-2 · 1/15 OpenDDE v2)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('step1_followup.png')}" alt="Step 1 Follow-up Comparison"/>
    <figcaption>Kept strictly separate from the completed {n_od}/{n_od} campaign (<code>STEP1_COMPARISON.md</code>). Earlier dark-matter lead <code>AAC_hom_A0A5J6MI13</code> outperforms all three completed characterized challengers (<code>VfTA</code>, <code>PutTA</code>, <code>SpuC</code>) in Boltz-2; remaining A4 tetramers and OpenDDE v2 pairs are pending.</figcaption>
  </figure>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 8 · Step 1 Tetramer Breakthrough (Pre-Reaction Trap vs. Covalent ExtAld)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('step1_tetramer_expansion_breakthrough.png')}" alt="Step 1 Tetramer Breakthrough"/>
    <figcaption>Empty-pocket ω-TAs invert −COO⁻ in Mol-1 (58/60); covalent ExtAld proves <code>AAC_4UHO</code> WT (10/10 cf) &amp; <code>PjTA</code> Triple (8/10 cf) fit cleanly.</figcaption>
  </figure>

  <h3>3D Active-Site Contact Gallery (Click Any Panel to Zoom)</h3>
  <div class="gallery-grid">{gallery_html}</div>
</section>

<!-- ====================================================================== -->
<!-- 6. PHARMACOPHORE CO-DESIGN -->
<!-- ====================================================================== -->
<section id="s6-pharmacophore">
  <h2><span class="sec-num">6</span> Active-Site–Substrate Pharmacophore Co-Design</h2>
  <div class="takeaway">
    <b>Why Hits Work:</b> Across all 1,068 poses (<b>99.53% valid</b>), every Tier 1 hit combines <b>Zone 1–2 Trap = 0.00</b> with a <b>5/5 metal/cofactor lock</b> (<b>12.4×</b> separation from failed poses).
  </div>

  <div class="kpi-grid-3">
    <div class="kpi g">
      <div class="k">Extraction Validity</div>
      <div class="v">99.53% (1,068 Poses)</div>
      <div class="d">100% Mol-1 · 17/17 tests · 107.6 poses/s</div>
    </div>
    <div class="kpi">
      <div class="k">Cofactor &amp; Metal Locks</div>
      <div class="v">1,061 Cof · 253 Metal</div>
      <div class="d">Exceeds protein backbone matches (1,019)</div>
    </div>
    <div class="kpi o">
      <div class="k">Zone 1–2 Trap Separation</div>
      <div class="v">12.4× (0.029 vs. 0.360)</div>
      <div class="d">Both models pinpoint RePuO L206Q/N</div>
    </div>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 9 · Active-Site–Substrate Pharmacophore Map (WT Baselines vs. Engineered)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('pharmacophore_codesign_map.png')}" alt="Pharmacophore Co-Design Map"/>
    <figcaption>Auto-generated via <code>codesign/pharmacophore_viz.py</code>. <code>HtADH W49R/V51Q</code> raises amide HBA 0%→33% and HBD 0%→20%, matching native <code>ChnD_WT</code>.</figcaption>
  </figure>

  <h3>Top-Candidate Pharmacophore Profiles (Boltz-2 / Mol-1)</h3>
  <div class="tbl-wrap">
    <table>
      <thead>
        <tr><th>Candidate</th><th>Substrate</th><th>Zone 1–2 Trap</th><th>Catalytic Lock</th><th>Buried Match</th><th>Dir. H-Bond</th><th>Diagnosis</th></tr>
      </thead>
      <tbody>{pharm_top_trs}</tbody>
    </table>
  </div>

  <figure class="fig-card">
    <div class="fig-title"><span>Fig. 10 · Six General Categories of NAC-Improving Mutations (Zones 1–4)</span><span class="zoom-hint">click to zoom</span></div>
    <img class="zoomable" src="{img_uri('mutation_thinking_framework.png')}" alt="6-Category Mutation Framework"/>
    <figcaption>Zone 1 (≤5 Å, never mutate) → Zone 2 (5–9 Å, traps/backstop) → Zone 3 (9–16 Å, polar track) → Zone 4 (&gt;16 Å, rim).</figcaption>
  </figure>
</section>

<!-- ====================================================================== -->
<!-- 7. WET-LAB GATES & INTERACTIVE DATA APPENDICES -->
<!-- ====================================================================== -->
<section id="s7-gates">
  <h2><span class="sec-num">7</span> Wet-Lab Gates &amp; Full Data Appendices</h2>
  <div class="takeaway">
    <b>Next Step:</b> Qualify authentic standards (<b>Gate 0</b>) → test isolated Step 1 &amp; Step 2 half-reactions on <code>PA55_CG</code> (<b>Gate 1</b>) before coupling (<b>Gate 2</b>).
  </div>

  <div class="card-grid-3">
    <div class="card o">
      <h4>Gate 0 · Analytical Standards</h4>
      <ul>
        <li>Confirm <code>PA55_CG</code> / <code>PA66_MA</code> amine, aldehyde, alcohol by <b>RT + MS/MS</b>.</li>
        <li>Verify aldehyde stability in amine buffer.</li>
      </ul>
    </div>
    <div class="card">
      <h4>Gate 1 · Isolated Half-Reactions</h4>
      <ul>
        <li><b>Step 1:</b> <code>OaTA_WT</code> vs. <code>PjTA W58A</code> (+ WT &amp; blank).</li>
        <li><b>Step 2:</b> <code>LbADH_WT</code> (<b>+Mg²⁺, N-tag</b>) vs. <code>HtADH V51Q</code> + <code>ChnD_WT</code>.</li>
      </ul>
    </div>
    <div class="card g">
      <h4>Gate 2–3 · Coupling &amp; Tetramers</h4>
      <ul>
        <li>Couple only after isolated steps clear blanks.</li>
        <li>Advance <code>AAC_4UHO</code> WT + <code>ChnD_WT</code> / <code>ArChnD_WT</code> + <code>RePuO L206Q/N</code>.</li>
      </ul>
    </div>
  </div>

  <h3>Interactive Data Appendices (Click Any Table to Expand &amp; Search)</h3>

  <details>
    <summary>Appendix A · All 67 Main Joint Boltz-2 × Mol-1 Complexes (Filter / Sort)</summary>
    <div class="filter-bar">
      <input type="text" id="m1-search" placeholder="Filter enzyme or substrate..." oninput="filterM1()"/>
      <button class="filter-btn active" onclick="setTierFilter('ALL', this)">All ({n_m1_done})</button>
      <button class="filter-btn" onclick="setTierFilter('T1', this)">Tier 1 ({n_t1})</button>
      <button class="filter-btn" onclick="setTierFilter('T2', this)">Tier 2 ({n_t2})</button>
      <button class="filter-btn" onclick="setTierFilter('T3', this)">Tier 3 ({n_t3})</button>
      <span id="m1-count" class="muted" style="margin-left:auto;"></span>
    </div>
    <div class="tbl-scroll">
      <table id="m1-table">
        <thead>
          <tr>
            <th>Tier</th><th>Step</th><th>Complex</th>
            <th class="sortable" onclick="sortTable('m1-table',3,true)">Boltz-2 ↕</th>
            <th class="sortable" onclick="sortTable('m1-table',4,true)">Mol-1 ↕</th>
            <th class="sortable" onclick="sortTable('m1-table',5,true)">Joint ↕</th>
            <th class="sortable" onclick="sortTable('m1-table',6,true)">M1 d_min ↕</th>
          </tr>
        </thead>
        <tbody>{m1_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix B · Step 1 Tetramer Expansion, ExtAld Probes &amp; v2 Putrescine Oxidases (46 Complexes)</summary>
    <h4>B1 · Dec-8 &amp; Covalent ExtAld Probes (20/20 Boltz-2 + Mol-1)</h4>
    <div class="tbl-scroll">
      <table>
        <thead><tr><th>Candidate</th><th>Target</th><th>Boltz-2</th><th>Mol-1</th></tr></thead>
        <tbody>{dec8_trs}</tbody>
      </table>
    </div>
    <h4 style="margin-top:14px;">B2 · Pre-Reaction Step 1 Expansion (16/16 Boltz-2 + Mol-1)</h4>
    <div class="tbl-scroll">
      <table>
        <thead><tr><th>Candidate</th><th>Target</th><th>Boltz-2</th><th>B2 d_min</th><th>Mol-1</th></tr></thead>
        <tbody>{exp_trs}</tbody>
      </table>
    </div>
    <h4 style="margin-top:14px;">B3 · v2 Putrescine Oxidases (10 Boltz-2 Ensembles)</h4>
    <div class="tbl-wrap">
      <table>
        <thead><tr><th>Putrescine Oxidase</th><th>UniProt</th><th>Target</th><th>B2 CF</th><th>d_min</th><th>Mode</th></tr></thead>
        <tbody>{puo_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix C · Clash-aware Metrics ({n_pairs} Pairs · Boltz-2 + Mol-1 + LOO)</summary>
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
    <summary>Appendix D · Per-Pose Clash &amp; Geometry Audit ({len(fw_poses)} Core Poses)</summary>
    <div class="tbl-scroll">
      <table>
        <thead><tr><th>Enzyme</th><th>Substrate</th><th>Model</th><th>QC</th><th>Dist</th><th>Angle/HF</th><th>Worst Pair</th><th>Clash</th><th>Raw → CF</th></tr></thead>
        <tbody>{pose_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix E · First-Wave Construct Ordering Specs (<code>FIRST_WAVE_CONSTRUCT_SPECS.csv</code>)</summary>
    <div class="tbl-wrap">
      <table>
        <thead><tr><th>Construct</th><th>UniProt / PDB</th><th>Role</th><th>Mutations</th><th>Tag Rule</th><th>Oligomer</th><th>Cofactor</th><th>Metal / Buffer</th><th>Len</th></tr></thead>
        <tbody>{spec_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix F · All {len(pharm['ensembles'])} Active-Site Pharmacophore Ensembles ({pharm['n_poses']} Poses)</summary>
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

  <details>
    <summary>Appendix G · Complete {n_od}/{n_od} OpenDDE v2 Cross-Architecture Systems (<code>opendde_v2_all_crossval.csv</code>)</summary>
    <div class="tbl-scroll">
      <table>
        <thead><tr><th>Step</th><th>Candidate</th><th>Route</th><th>Wave</th><th>Boltz-2 Mean</th><th>OpenDDE v2 Mean (Max, CF)</th><th>Screen</th></tr></thead>
        <tbody>{od_trs}</tbody>
      </table>
    </div>
  </details>

  <details>
    <summary>Appendix H · Curated Literature &amp; External Database Evidence ({len(lit_rows)} Shortlisted Leads · <code>LITERATURE_EVIDENCE_LOG.md</code>)</summary>
    <div class="tbl-scroll">
      <table>
        <thead><tr><th>Step</th><th>Candidate</th><th>UniProt</th><th>Evidence Tier</th><th>EC</th><th>PDBs</th><th>GenBank / KO</th><th>PMIDs</th></tr></thead>
        <tbody>{lit_trs}</tbody>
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

// 2. Click-to-zoom lightbox
document.querySelectorAll('img.zoomable').forEach(img => {{
  img.addEventListener('click', () => {{
    document.getElementById('lightbox-img').src = img.src;
    document.getElementById('lightbox').classList.add('open');
  }});
}});
function closeLightbox() {{ document.getElementById('lightbox').classList.remove('open'); }}
document.addEventListener('keydown', e => {{ if (e.key === 'Escape') closeLightbox(); }});

// 3. Appendix A filter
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

// 4. Appendix C filter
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

// 5. Appendix F filter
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

// 6. Click-to-sort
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
