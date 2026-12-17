# Literature & Biochemical Evidence Log — Nylon Oligomer Cascade

Curated automatically from UniProtKB REST API and NCBI PubMed E-utilities (`17` shortlisted candidates, `19` PubMed records retrieved to `data/literature_evidence/pubmed_abstracts/`).

[Four sequence matches and source papers](DARK_MATTER_EVIDENCE.md) · [Database crosswalk](data/literature_evidence/dark_matter_crosswalk.csv)

Related papers may describe a scaffold or organism. No direct nylon oligomer assay was located for the four matched leads. The [5GHF study](https://doi.org/10.1021/acscatal.6b03242) covers OaTA. PjTA_WT denotes the 6TB1 background, which differs from the mapped UniProt sequence.

## 1. Evidence Summary Table

| Step | Candidate | UniProt | Stage | Evidence Tier | EC | PDBs | PMIDs |
|---|---|---|---|---|---|---|---|
| step1 | `OaTA_WT` | `A6WVC6` | `broad_discovery` | Structure | — | 5GHF; 5GHG | — |
| step1 | `PjTA_WT` | `A0A2W0F5X5` | `broad_discovery` | Structure + related literature | — | 7B4J | 32953233 |
| step1 | `AAC_hom_P28269` | `P28269` | `homolog_expansion` | Structure + related literature | 2.6.1.18 | 3A8U | 1618757; 2500426; 6822556 |
| step1 | `AAC_hom_A0A5J6MI13` | `A0A5J6MI13` | `homolog_expansion` | Sequence match and predicted family | — | — | — |
| step1 | `OaTA_hom_A0A7V7E4Z7` | `A0A7V7E4Z7` | `homolog_expansion` | Sequence match and predicted family | — | — | — |
| step1 | `PjTA_hom_A0A127ESN6` | `A0A127ESN6` | `homolog_expansion` | Sequence match and predicted family | — | — | — |
| step2 | `ChnD_WT` | `C0STX5` | `broad_discovery` | Database annotation | — | — | — |
| step2 | `Ahr_WT` | `P27250` | `broad_discovery` | Structure + related literature | 1.1.1.2 | 7BU2; 7BU3 | 32455802 |
| step2 | `LbADH_WT` | `Q84EX5` | `broad_discovery` | Structure + related literature | — | 1NXQ; 1ZJY; 1ZJZ; 1ZK0; 1ZK1; 1ZK2 | 12628239; 15896805; 30511668 |
| step2 | `HtADH_WT` | `P42328` | `broad_discovery` | Structure + related literature | 1.1.1.1 | 1RJW; 3PII | 15122892; 8020473 |
| step2 | `Ahr_hom_P74721` | `P74721` | `homolog_expansion` | Database annotation + related literature | 1.1.1.2 | — | 19411329 |
| step2 | `YqhD_Q46856` | `Q46856` | `bottleneck_guided` | Structure + related literature | 1.1.1.2 | 1OJ7; 4QGS | 18211903; 19429550; 20543070 |
| step2 | `FucO_P0A9S1` | `P0A9S1` | `bottleneck_guided` | Structure + related literature | 1.1.1.77 | 1RRM; 2BI4; 2BL4; 5BR4; 7QLG; 7QLQ | 2661535; 2553671; 2664711 |
| step2 | `ChnD_hom_P42327` | `P42327` | `homolog_expansion` | Structure + related literature | 1.1.1.1 | 6IQD | 8049268 |
| step2 | `ChnD_hom_Q9HTD9` | `Q9HTD9` | `homolog_expansion` | Structure + related literature | 1.1.1.1 | 1LLU | 15152088 |
| step2 | `Ahr_hom_A0A1E3MC83` | `A0A1E3MC83` | `homolog_expansion` | Structure | 1.1.1.2 | 6C49 | — |
| step2 | `ChnD_hom_A0A522VZB4` | `A0A522VZB4` | `homolog_expansion` | Sequence match and predicted family | — | — | — |

## 2. Candidate-by-Candidate Curated Annotations & Downloaded Abstracts

### `OaTA_WT` (`A6WVC6` · Brucella anthropi (strain ATCC 49188 / DSM 6882 / CCUG 24695 / JCM 21032 / LMG 3331 / NBRC 15819 / NCTC 12168 / Alc 37))
- **Tier:** Structure (`UniProtKB unreviewed (TrEMBL)`)
- **Protein / EC:** Aminotransferase class-III (no EC)
- **PDB Structures:** 5GHF; 5GHG
- **Downloaded PubMed Literature:** No curated PMID in this table. See the evidence notes above.

### `PjTA_WT` (`A0A2W0F5X5` · Pseudomonas jessenii)
- **Tier:** Structure + related literature (`UniProtKB unreviewed (TrEMBL)`)
- **Protein / EC:** Aspartate aminotransferase family protein (no EC)
- **PDB Structures:** 7B4J
- **Downloaded PubMed Literature:**
  - **PMID `32953233`** (2020, *ACS catalysis*, DOI: `10.1021/acscatal.9b05223`): *Robust ω-Transaminases by Computational Stabilization of the Subunit Interface.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_32953233.txt`

### `AAC_hom_P28269` (`P28269` · Pseudomonas putida)
- **Tier:** Structure + related literature (`UniProtKB reviewed (Swiss-Prot)`)
- **Protein / EC:** Omega-amino acid--pyruvate aminotransferase (2.6.1.18)
- **PDB Structures:** 3A8U
- **Catalytic Reaction (UniProt):** 3-oxopropanoate + L-alanine = beta-alanine + pyruvate
- **Function (UniProt):** Catalyzes transamination between a variety of omega-amino acids, mono and diamines, and pyruvate. Plays a pivotal role in the metabolism of the omega amino acids
- **Downloaded PubMed Literature:**
  - **PMID `1618757`** (1992, *The Journal of biological chemistry*, DOI: `n/a`): *The primary structure of omega-amino acid:pyruvate aminotransferase.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_1618757.txt`
  - **PMID `2500426`** (1989, *Journal of biochemistry*, DOI: `10.1093/oxfordjournals.jbchem.a122600`): *Crystal structure analysis of omega-amino acid:pyruvate aminotransferase with a newly developed Weissenberg camera and an imaging plate using synchrotron radiation.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_2500426.txt`
  - **PMID `6822556`** (1983, *The Journal of biological chemistry*, DOI: `n/a`): *Properties of the bound coenzyme and subunit structure of omega-amino acid:pyruvate aminotransferase.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_6822556.txt`

### `AAC_hom_A0A5J6MI13` (`A0A5J6MI13` · Hypericibacter terrae)
- **Tier:** Sequence match and predicted family (`UniProtKB unreviewed (TrEMBL)`)
- Exact GenBank match [QEX15880.1](https://www.ncbi.nlm.nih.gov/protein/QEX15880.1) · FRZ44_11690 · cd00610 K00822 WP_151176299.1
- **Protein / EC:** Aspartate aminotransferase family protein (no EC)
- **Downloaded PubMed Literature:** No curated PMID in this table. See the evidence notes above.

### `OaTA_hom_A0A7V7E4Z7` (`A0A7V7E4Z7` · archived/unreviewed)
- **Tier:** Sequence match and predicted family (`Inactive`)
- Exact GenBank match [HIJ61642.1](https://www.ncbi.nlm.nih.gov/protein/HIJ61642.1) · HPQ04_03020 · cd00610  
- **Downloaded PubMed Literature:** No curated PMID in this table. See the evidence notes above.

### `PjTA_hom_A0A127ESN6` (`A0A127ESN6` · archived/unreviewed)
- **Tier:** Sequence match and predicted family (`Inactive`)
- Exact GenBank match [AMN40311.1](https://www.ncbi.nlm.nih.gov/protein/AMN40311.1) · RHPLAN_18600 · cd00610 K16871 
- **Downloaded PubMed Literature:** No curated PMID in this table. See the evidence notes above.

### `ChnD_WT` (`C0STX5` · Rhodococcus sp. HI-31)
- **Tier:** Database annotation (`UniProtKB unreviewed (TrEMBL)`)
- **Protein / EC:** 6-hydroxyhexanoate dehydrogenase (no EC)
- **Downloaded PubMed Literature:** No curated PMID in this table. See the evidence notes above.

### `Ahr_WT` (`P27250` · Escherichia coli (strain K12))
- **Tier:** Structure + related literature (`UniProtKB reviewed (Swiss-Prot)`)
- **Protein / EC:** Aldehyde reductase Ahr (1.1.1.2)
- **PDB Structures:** 7BU2; 7BU3
- **Catalytic Reaction (UniProt):** a primary alcohol + NADP(+) = an aldehyde + NADPH + H(+)
- **Function (UniProt):** Catalyzes the reduction of a wide range of aldehydes including aliphatic fatty aldehydes (C4-C16), into their corresponding alcohols. Has a strong preference for NADPH over NADH as the electron donor. Cannot use glyceraldehyde or a ketone as substrate. Is a relevant source of NADPH-dependent aldehyde reductase activity in E.coli. The in vivo functions of Ahr has yet to be determined
- **Downloaded PubMed Literature:**
  - **PMID `32455802`** (2020, *Molecules (Basel, Switzerland)*, DOI: `10.3390/molecules25102404`): *Structural Basis for Broad Substrate Selectivity of Alcohol Dehydrogenase YjgB from Escherichia coli.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_32455802.txt`

### `LbADH_WT` (`Q84EX5` · Levilactobacillus brevis)
- **Tier:** Structure + related literature (`UniProtKB unreviewed (TrEMBL)`)
- **Protein / EC:** R-specific alcohol dehydrogenase (no EC)
- **PDB Structures:** 1NXQ; 1ZJY; 1ZJZ; 1ZK0; 1ZK1; 1ZK2
- **Downloaded PubMed Literature:**
  - **PMID `12628239`** (2003, *Journal of molecular biology*, DOI: `10.1016/s0022-2836(03)00081-0`): *The crystal structure of R-specific alcohol dehydrogenase from Lactobacillus brevis suggests the structural basis of its metal dependency.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_12628239.txt`
  - **PMID `15896805`** (2005, *Journal of molecular biology*, DOI: `10.1016/j.jmb.2005.04.029`): *Atomic resolution structures of R-specific alcohol dehydrogenase from Lactobacillus brevis provide the structural bases of its substrate and cosubstrate specificity.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_15896805.txt`
  - **PMID `30511668`** (2018, *Acta crystallographica. Section F, Structural biology communications*, DOI: `10.1107/S2053230X18015273`): *Neutron and X-ray crystal structures of Lactobacillus brevis alcohol dehydrogenase reveal new insights into hydrogen-bonding pathways.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_30511668.txt`

### `HtADH_WT` (`P42328` · Geobacillus stearothermophilus)
- **Tier:** Structure + related literature (`UniProtKB reviewed (Swiss-Prot)`)
- **Protein / EC:** Alcohol dehydrogenase (1.1.1.1)
- **PDB Structures:** 1RJW; 3PII
- **Catalytic Reaction (UniProt):** a primary alcohol + NAD(+) = an aldehyde + NADH + H(+)
- **Function (UniProt):** Thermophilic NAD(+)-dependent alcohol dehydrogenase. Bears mainly an ethanol-dehydrogenase activity
- **Downloaded PubMed Literature:**
  - **PMID `15122892`** (2004, *Biochemistry*, DOI: `10.1021/bi049736p`): *Crystal structure and amide H/D exchange of binary complexes of alcohol dehydrogenase from Bacillus stearothermophilus: insight into thermostability and cofactor binding.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_15122892.txt`
  - **PMID `8020473`** (1994, *European journal of biochemistry*, DOI: `10.1111/j.1432-1033.1994.tb18873.x`): *A few amino acid substitutions are responsible for the higher thermostability of a novel NAD(+)-dependent bacillar alcohol dehydrogenase.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_8020473.txt`

### `Ahr_hom_P74721` (`P74721` · Synechocystis sp. (strain ATCC 27184 / PCC 6803 / Kazusa))
- **Tier:** Database annotation + related literature (`UniProtKB reviewed (Swiss-Prot)`)
- **Protein / EC:** Aldehyde reductase AdhA (1.1.1.2)
- **Catalytic Reaction (UniProt):** a primary alcohol + NADP(+) = an aldehyde + NADPH + H(+)
- **Function (UniProt):** Active on a wide variety of primary alcohols and their corresponding aldehydes, but not against ketones nor secondary alcohols. Active on aliphatic compounds up to 5 carbons in length and aromatic alcohols, less effective on branched-chain primary alcohols. Prefers NADPH to NADH. Its catalytic efficiency is greatest for aldehydes, suggesting the reduction of aromatic and medium-chain aliphatic aldehydes is its in vivo activity (PubMed:19411329). Plays a role in tolerance to internally produced ethanol (PubMed:28160048)
- **Downloaded PubMed Literature:**
  - **PMID `19411329`** (2009, *Journal of bacteriology*, DOI: `10.1128/JB.00183-09`): *Characterization of an alcohol dehydrogenase from the Cyanobacterium Synechocystis sp. strain PCC 6803 that responds to environmental stress conditions via the Hik34-Rre1 two-component system.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_19411329.txt`

### `YqhD_Q46856` (`Q46856` · Escherichia coli (strain K12))
- **Tier:** Structure + related literature (`UniProtKB reviewed (Swiss-Prot)`)
- **Protein / EC:** NADPH-dependent aldehyde reductase YqhD (1.1.1.2)
- **PDB Structures:** 1OJ7; 4QGS
- **Catalytic Reaction (UniProt):** a primary alcohol + NADP(+) = an aldehyde + NADPH + H(+)
- **Function (UniProt):** Exhibits NADPH-dependent reductase activity for a broad range of short-chain aldehydes (PubMed:18211903, PubMed:19429550, PubMed:19609521, PubMed:20543070). Shows highest catalytic efficiency toward butanal, propanal and the highly toxic aldehydes acrolein and malondialdehyde (MDA), which are produced mainly during lipid peroxidation (PubMed:18211903, PubMed:20543070). Mediates resistance to reactive oxygen species (ROS) elicitors, such as paraquat and potassium tellurite, probably by protecting the cell against the toxic effects of reactive aldehydes derived from membrane lipid peroxidation (PubMed:18211903). Also acts, with lower efficiency, on acetaldehyde, glyceraldehyde, glycolaldehyde, methylglyoxal, glyoxal and hydroxyacetone (PubMed:18211903, PubMed:19609521, PubMed:20543070). Could be involved in glyoxal metabolism, by catalyzing the reduction of glyoxal to glycolaldehyde, and further to 1,2-ethandiol (PubMed:20543070). Catalyzes the reduction of isobutyraldehyde (2-methylpropanal) to isobutanol, and probably contributes to the production of isobutanol (PubMed:19609521). Can probably catalyze the reduction of glutaraldehyde, a widely used biocide, to 1,5-pentanediol, which is non-toxic (PubMed:34248896). Overexpression of YqhD protects the cells against glutaraldehyde toxicity (PubMed:34248896). Can catalyze in vitro the NADPH-dependent reduction of furfural, a natural product of lignocellulosic decomposition, to the less toxic product, furfuryl alcohol (PubMed:19429550). However, it is unlikely that furfural is a physiological substrate (PubMed:19429550)
- **Downloaded PubMed Literature:**
  - **PMID `18211903`** (2008, *The Journal of biological chemistry*, DOI: `10.1074/jbc.M708846200`): *Escherichia coli YqhD exhibits aldehyde reductase activity and protects from the harmful effect of lipid peroxidation-derived aldehydes.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_18211903.txt`
  - **PMID `19429550`** (2009, *Applied and environmental microbiology*, DOI: `10.1128/AEM.00567-09`): *Silencing of NADPH-dependent oxidoreductase genes (yqhD and dkgA) in furfural-resistant ethanologenic Escherichia coli.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_19429550.txt`
  - **PMID `20543070`** (2010, *Journal of bacteriology*, DOI: `10.1128/JB.01127-09`): *Transcriptional activation of the aldehyde reductase YqhD by YqhC and its implication in glyoxal metabolism of Escherichia coli K-12.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_20543070.txt`

### `FucO_P0A9S1` (`P0A9S1` · Escherichia coli (strain K12))
- **Tier:** Structure + related literature (`UniProtKB reviewed (Swiss-Prot)`)
- **Protein / EC:** Lactaldehyde reductase (1.1.1.77)
- **PDB Structures:** 1RRM; 2BI4; 2BL4; 5BR4; 7QLG; 7QLQ
- **Catalytic Reaction (UniProt):** (R)-propane-1,2-diol + NAD(+) = (R)-lactaldehyde + NADH + H(+)
- **Downloaded PubMed Literature:**
  - **PMID `2661535`** (1989, *Journal of bacteriology*, DOI: `10.1128/jb.171.7.3754-3759.1989`): *Similarity of Escherichia coli propanediol oxidoreductase (fucO product) and an unusual alcohol dehydrogenase from Zymomonas mobilis and Saccharomyces cerevisiae.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_2661535.txt`
  - **PMID `2553671`** (1989, *Journal of bacteriology*, DOI: `10.1128/jb.171.11.6097-6105.1989`): *Constitutive activation of the fucAO operon and silencing of the divergently transcribed fucPIK operon by an IS5 element in Escherichia coli mutants selected for growth on L-1,2-propanediol.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_2553671.txt`
  - **PMID `2664711`** (1989, *Nucleic acids research*, DOI: `10.1093/nar/17.12.4883`): *The nucleotide sequence of Escherichia coli genes for L-fucose dissimilation.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_2664711.txt`

### `ChnD_hom_P42327` (`P42327` · Geobacillus stearothermophilus)
- **Tier:** Structure + related literature (`UniProtKB reviewed (Swiss-Prot)`)
- **Protein / EC:** Alcohol dehydrogenase (1.1.1.1)
- **PDB Structures:** 6IQD
- **Catalytic Reaction (UniProt):** a primary alcohol + NAD(+) = an aldehyde + NADH + H(+)
- **Function (UniProt):** Active with primary alcohols, including methanol
- **Downloaded PubMed Literature:**
  - **PMID `8049268`** (1994, *Biochimica et biophysica acta*, DOI: `10.1016/0167-4781(94)90199-6`): *Gene structure and amino acid sequences of alcohol dehydrogenases of Bacillus stearothermophilus.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_8049268.txt`

### `ChnD_hom_Q9HTD9` (`Q9HTD9` · Pseudomonas aeruginosa (strain ATCC 15692 / DSM 22644 / CIP 104116 / JCM 14847 / LMG 12228 / 1C / PRS 101 / PAO1))
- **Tier:** Structure + related literature (`UniProtKB unreviewed (TrEMBL)`)
- **Protein / EC:** alcohol dehydrogenase (1.1.1.1)
- **PDB Structures:** 1LLU
- **Downloaded PubMed Literature:**
  - **PMID `15152088`** (2004, *Protein science : a publication of the Protein Society*, DOI: `10.1110/ps.03531404`): *The ternary complex of Pseudomonas aeruginosa alcohol dehydrogenase with NADH and ethylene glycol.* — saved in `data/literature_evidence/pubmed_abstracts/PMID_15152088.txt`

### `Ahr_hom_A0A1E3MC83` (`A0A1E3MC83` · Acinetobacter baumannii)
- **Tier:** Structure (`UniProtKB unreviewed (TrEMBL)`)
- **Protein / EC:** alcohol dehydrogenase (NADP(+)) (1.1.1.2)
- **PDB Structures:** 6C49
- **Downloaded PubMed Literature:** No curated PMID in this table. See the evidence notes above.

### `ChnD_hom_A0A522VZB4` (`A0A522VZB4` · archived/unreviewed)
- **Tier:** Sequence match and predicted family (`Inactive`)
- Exact GenBank match [TAN55721.1](https://www.ncbi.nlm.nih.gov/protein/TAN55721.1) · EPN19_02370 · cd08240  
- **Downloaded PubMed Literature:** No curated PMID in this table. See the evidence notes above.
