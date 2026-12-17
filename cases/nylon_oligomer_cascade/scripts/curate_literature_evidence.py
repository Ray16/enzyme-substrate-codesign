#!/usr/bin/env python3
"""Download and curate structured UniProt + PubMed literature evidence for all
shortlisted Step 1 & Step 2 nylon-oligomer cascade candidates."""
from __future__ import annotations

import csv
import json
from pathlib import Path
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

REPO = Path(__file__).resolve().parents[3]
CASE = REPO / "cases/nylon_oligomer_cascade"
OUT = CASE / "data/literature_evidence"
UNIPROT_DIR = OUT / "uniprot_json"
PUBMED_DIR = OUT / "pubmed_abstracts"

CANDIDATES = [
    # Step 1
    ("OaTA_WT", "A6WVC6", "step1", "broad_discovery", []),
    ("PjTA_WT", "A0A2W0F5X5", "step1", "broad_discovery", ["32953233"]),
    ("AAC_hom_P28269", "P28269", "step1", "homolog_expansion", ["1618757", "2500426", "6822556"]),
    ("AAC_hom_A0A5J6MI13", "A0A5J6MI13", "step1", "homolog_expansion", []),
    ("OaTA_hom_A0A7V7E4Z7", "A0A7V7E4Z7", "step1", "homolog_expansion", []),
    ("PjTA_hom_A0A127ESN6", "A0A127ESN6", "step1", "homolog_expansion", []),
    # Step 2
    ("ChnD_WT", "C0STX5", "step2", "broad_discovery", []),
    ("Ahr_WT", "P27250", "step2", "broad_discovery", ["32455802"]),
    ("LbADH_WT", "Q84EX5", "step2", "broad_discovery", ["12628239", "15896805", "30511668"]),
    ("HtADH_WT", "P42328", "step2", "broad_discovery", ["15122892", "8020473"]),
    ("Ahr_hom_P74721", "P74721", "step2", "homolog_expansion", ["19411329"]),
    ("YqhD_Q46856", "Q46856", "step2", "bottleneck_guided", ["18211903", "19429550", "20543070"]),
    ("FucO_P0A9S1", "P0A9S1", "step2", "bottleneck_guided", ["2661535", "2553671", "2664711"]),
    ("ChnD_hom_P42327", "P42327", "step2", "homolog_expansion", ["8049268"]),
    ("ChnD_hom_Q9HTD9", "Q9HTD9", "step2", "homolog_expansion", ["15152088"]),
    ("Ahr_hom_A0A1E3MC83", "A0A1E3MC83", "step2", "homolog_expansion", []),
    ("ChnD_hom_A0A522VZB4", "A0A522VZB4", "step2", "homolog_expansion", []),
]


def fetch_url(url: str, timeout: int = 15) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "ORNL-Codesign-LiteratureCurator/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def fetch_pubmed_batch(pmids: list[str]) -> dict[str, dict]:
    if not pmids:
        return {}
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        + urllib.parse.urlencode({"db": "pubmed", "id": ",".join(pmids), "retmode": "xml"})
    )
    xml_bytes = fetch_url(url, timeout=25)
    root = ET.fromstring(xml_bytes)
    out: dict[str, dict] = {}
    for art in root.findall(".//PubmedArticle"):
        pmid_el = art.find(".//MedlineCitation/PMID")
        if pmid_el is None or not pmid_el.text:
            continue
        pmid = pmid_el.text.strip()
        title = "".join(art.find(".//ArticleTitle").itertext()).strip() if art.find(".//ArticleTitle") is not None else ""
        journal = art.findtext(".//Journal/Title", default="").strip()
        year = art.findtext(".//JournalIssue/PubDate/Year", default="") or art.findtext(".//JournalIssue/PubDate/MedlineDate", default="")
        doi = ""
        for aid in art.findall(".//PubmedData/ArticleIdList/ArticleId"):
            if aid.attrib.get("IdType") == "doi" and aid.text:
                doi = aid.text.strip()
                break
        abs_parts = []
        for ab in art.findall(".//Abstract/AbstractText"):
            lbl = ab.attrib.get("Label")
            txt = "".join(ab.itertext()).strip()
            abs_parts.append(f"{lbl}: {txt}" if lbl else txt)
        abstract = "\n".join(abs_parts)
        rec = {
            "pmid": pmid,
            "doi": doi,
            "year": year,
            "journal": journal,
            "title": title,
            "abstract": abstract,
            "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
        }
        out[pmid] = rec
        (PUBMED_DIR / f"PMID_{pmid}.json").write_text(json.dumps(rec, indent=2))
        (PUBMED_DIR / f"PMID_{pmid}.txt").write_text(
            f"PMID: {pmid}\nDOI: {doi}\nYear: {year}\nJournal: {journal}\nTitle: {title}\nURL: {rec['url']}\n\nABSTRACT:\n{abstract}\n"
        )
    return out


def main() -> None:
    UNIPROT_DIR.mkdir(parents=True, exist_ok=True)
    PUBMED_DIR.mkdir(parents=True, exist_ok=True)

    rows = []
    all_pmids: set[str] = set()

    with (OUT / "dark_matter_crosswalk.csv").open() as f:
        crosswalk = {r["uniprot"]: r for r in csv.DictReader(f)}
    for cid, uid, step, stage, seed_pmids in CANDIDATES:
        u_path = UNIPROT_DIR / f"{uid}.json"
        u_data = {}
        if not u_path.exists():
            u_path.write_bytes(fetch_url(f"https://rest.uniprot.org/uniprotkb/{uid}.json"))
        u_data = json.loads(u_path.read_text())

        etype = u_data.get("entryType", "Unknown")
        org = u_data.get("organism", {}).get("scientificName", "")
        desc = u_data.get("proteinDescription", {})
        pname = (
            desc.get("recommendedName", {}).get("fullName", {}).get("value")
            or (desc.get("submissionNames", [{}])[0].get("fullName", {}).get("value") if desc.get("submissionNames") else "")
            or ""
        )
        ecs = [e.get("value", "") for e in desc.get("recommendedName", {}).get("ecNumbers", [])]
        if not ecs and desc.get("submissionNames"):
            for sn in desc["submissionNames"]:
                ecs.extend(e.get("value", "") for e in sn.get("ecNumbers", []))
        pdbs = [x["id"] for x in u_data.get("uniProtKBCrossReferences", []) if x.get("database") == "PDB"]
        funcs = [c["texts"][0]["value"] for c in u_data.get("comments", []) if c.get("commentType") == "FUNCTION" and c.get("texts")]
        cats = [c["reaction"]["name"] for c in u_data.get("comments", []) if c.get("commentType") == "CATALYTIC ACTIVITY" and c.get("reaction")]

        # Curated references only. Genome citations are tracked separately.
        pmids = seed_pmids
        all_pmids.update(pmids)
        tier = "Structure" if pdbs else "Database annotation"
        if pmids:
            tier += " + related literature"
        evidence = crosswalk.get(uid, {})
        if evidence:
            tier = "Sequence match and predicted family"
        rows.append({
            "candidate_id": cid,
            "uniprot_id": uid,
            "step": step,
            "source_stage": stage,
            "evidence_tier": tier,
            "uniprot_status": etype,
            "organism": org,
            "protein_name": pname,
            "ec_numbers": "; ".join(dict.fromkeys(ecs)),
            "pdb_ids": "; ".join(pdbs[:6]),
            "catalytic_reaction": cats[0] if cats else "",
            "uniprot_function": funcs[0] if funcs else "",
            **{k: evidence.get(k, "") for k in ("genbank_protein", "locus", "refseq", "kegg", "ko", "cdd")},
            "pmids": "; ".join(pmids),
        })

    # Batch-fetch all PubMed abstracts + DOIs
    pmid_list = sorted(all_pmids)
    pubmed_map = {p: json.loads((PUBMED_DIR / f"PMID_{p}.json").read_text())
                  for p in pmid_list if (PUBMED_DIR / f"PMID_{p}.json").exists()}
    pubmed_map.update(fetch_pubmed_batch(sorted(all_pmids - pubmed_map.keys())))
    if set(pubmed_map) != all_pmids:
        raise ValueError("Missing PubMed records")

    # Enrich rows with formatted citations
    for r in rows:
        p_ids = [p.strip() for p in r["pmids"].split(";") if p.strip()]
        cites = []
        for p in p_ids:
            m = pubmed_map.get(p)
            if m:
                cites.append(f"PMID:{p} ({m['year']}, {m['journal']}, DOI:{m['doi'] or 'n/a'}): {m['title']}")
        r["citations"] = " | ".join(cites[:3])

    # Save CSV + JSON
    csv_path = OUT / "candidate_literature_evidence.csv"
    with csv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (OUT / "candidate_literature_evidence.json").write_text(json.dumps({"candidates": rows, "pubmed": pubmed_map}, indent=2))

    # Write clean human-readable LITERATURE_EVIDENCE_LOG.md
    md_lines = [
        "# Literature & Biochemical Evidence Log — Nylon Oligomer Cascade",
        "",
        f"Curated automatically from UniProtKB REST API and NCBI PubMed E-utilities (`{len(rows)}` shortlisted candidates, `{len(pubmed_map)}` PubMed records retrieved to `data/literature_evidence/pubmed_abstracts/`).",
        "",
        "[Four sequence matches and source papers](DARK_MATTER_EVIDENCE.md) · [Database crosswalk](data/literature_evidence/dark_matter_crosswalk.csv)\n\nRelated papers may describe a scaffold or organism. No direct nylon oligomer assay was located for the four matched leads. The [5GHF study](https://doi.org/10.1021/acscatal.6b03242) covers OaTA. PjTA_WT denotes the 6TB1 background, which differs from the mapped UniProt sequence.\n\n## 1. Evidence Summary Table",
        "",
        "| Step | Candidate | UniProt | Stage | Evidence Tier | EC | PDBs | PMIDs |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        md_lines.append(
            f"| {r['step']} | `{r['candidate_id']}` | `{r['uniprot_id']}` | `{r['source_stage']}` | {r['evidence_tier']} | {r['ec_numbers'] or '—'} | {r['pdb_ids'] or '—'} | {r['pmids'] or '—'} |"
        )

    md_lines.extend(["", "## 2. Candidate-by-Candidate Curated Annotations & Downloaded Abstracts", ""])
    for r in rows:
        md_lines.append(f"### `{r['candidate_id']}` (`{r['uniprot_id']}` · {r['organism'] or 'archived/unreviewed'})")
        md_lines.append(f"- **Tier:** {r['evidence_tier']} (`{r['uniprot_status']}`)")
        if r["genbank_protein"]:
            acc = r["genbank_protein"]
            md_lines.append(f"- Exact GenBank match [{acc}](https://www.ncbi.nlm.nih.gov/protein/{acc}) · {r['locus']} · {r['cdd']} {r['ko']} {r['refseq']}")
        if r["protein_name"]:
            md_lines.append(f"- **Protein / EC:** {r['protein_name']} ({r['ec_numbers'] or 'no EC'})")
        if r["pdb_ids"]:
            md_lines.append(f"- **PDB Structures:** {r['pdb_ids']}")
        if r["catalytic_reaction"]:
            md_lines.append(f"- **Catalytic Reaction (UniProt):** {r['catalytic_reaction']}")
        if r["uniprot_function"]:
            md_lines.append(f"- **Function (UniProt):** {r['uniprot_function']}")
        p_ids = [p.strip() for p in r["pmids"].split(";") if p.strip()]
        if p_ids:
            md_lines.append("- **Downloaded PubMed Literature:**")
            for p in p_ids:
                m = pubmed_map.get(p)
                if m:
                    md_lines.append(f"  - **PMID `{p}`** ({m['year']}, *{m['journal']}*, DOI: `{m['doi'] or 'n/a'}`): *{m['title']}* — saved in `data/literature_evidence/pubmed_abstracts/PMID_{p}.txt`")
        else:
            md_lines.append("- **Downloaded PubMed Literature:** No curated PMID in this table. See the evidence notes above.")
        md_lines.append("")

    (CASE / "LITERATURE_EVIDENCE_LOG.md").write_text("\n".join(md_lines))
    print(f"Curated {len(rows)} candidates and linked {len(pubmed_map)} PubMed records into {OUT}")


if __name__ == "__main__":
    main()
