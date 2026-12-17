# External evidence for four nylon cascade leads

17 December 2026 · [Identifier crosswalk, sequence hashes and search counts](data/literature_evidence/dark_matter_crosswalk.csv)

All four modeled sequences matched their full GenBank translations and the indicated [UniSave](https://rest.uniprot.org/unisave/A0A127ESN6?format=txt) versions residue for residue. The two KEGG sequences and the RefSeq sequence below also matched exactly. Database entries can share a genome submission or computational annotations. An exact match establishes identity, while a family assignment suggests chemistry. Neither establishes turnover on nylon oligomers.

## Step 1 · Terminal amine to aldehyde

* **A0A5J6MI13** · 436 aa · [QEX15880.1](https://www.ncbi.nlm.nih.gov/protein/QEX15880.1). [RefSeq WP_151176299.1](https://www.ncbi.nlm.nih.gov/protein/WP_151176299.1) assigns omega-aminotransferase AptA by profile NF052567.1. [KEGG FRZ44_11690](https://www.kegg.jp/entry/htq:FRZ44_11690) assigns K00822, beta-alanine–pyruvate transaminase (EC 2.6.1.18). These support terminal amine chemistry on a small substrate. The [R5913 paper](https://doi.org/10.1099/ijsem.0.003983) describes the source organism. The [enzyme paper cited by RefSeq](https://pubmed.ncbi.nlm.nih.gov/18239415/) studied Caulobacter, a different organism.
* **A0A127ESN6** · 508 aa · [AMN40311.1](https://www.ncbi.nlm.nih.gov/protein/AMN40311.1). [KEGG RHPLAN_18600](https://www.kegg.jp/entry/rhz:RHPLAN_18600) assigns K16871, 4-aminobutyrate–pyruvate transaminase (EC 2.6.1.96). Search under [Rugositalea oryzae YC6860](https://doi.org/10.3390/life15091337) as well as the registry’s older Rhodoplanes label. Both point to CP007440. The paper establishes strain and genome provenance.
* **A0A7V7E4Z7** · 456 aa · [HIJ61642.1](https://www.ncbi.nlm.nih.gov/protein/HIJ61642.1). The [source study](https://doi.org/10.1038/s41597-020-00593-0) concerns metagenome assemblies. The broad GenBank aminotransferase label and [archived class III signature IPR005814](https://rest.uniprot.org/unisave/A0A7V7E4Z7?format=txt) leave substrate specificity unresolved.

For A0A127ESN6 and A0A7V7E4Z7, archived PANTHER assignments also suggest a BioA-like function. Retain this alternative when interpreting broad aminotransferase signatures.

## Step 2 · Aldehyde to alcohol

**A0A522VZB4** · 355 aa · [TAN55721.1](https://www.ncbi.nlm.nih.gov/protein/TAN55721.1). This groundwater metagenome translation carries the [6-hydroxyhexanoate dehydrogenase-like domain cd08240](https://www.ncbi.nlm.nih.gov/Structure/cdd/cddsrv.cgi?uid=cd08240), consistent with the ChnD family. The [source study](https://doi.org/10.1186/s40168-020-00825-w) documents the dataset. Reaction direction and oligomer acceptance remain open. Both models passed the screen for PA55_CG and PA6_HHHH only. Boltz-2 scored PA55_CGCG zero.

## Search limits

PubMed searches used UniProt and GenBank protein accessions. Europe PMC searches also included locus tags and the available RefSeq identifier. No indexed hits returned for the exact identifier queries in the crosswalk. Source papers were traced separately via sequence records and genome aliases. Different naming, supplementary data and unindexed literature could hide relevant experiments. Blank database fields mean unverified here. See the [Step 1 comparison](STEP1_COMPARISON.md) for the model scores and missing follow-up results.
