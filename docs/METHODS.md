# Methods

This document describes how every gene of *Medicago truncatula* A17 genome release
MtrunA17r5.0-ANR was re-annotated from evidence, and how the result was compared with the
published gene descriptions.

## 1. Gene set and published descriptions

| Source | Version | Used for |
|---|---|---|
| INRAE LIPME portal (`medicago.toulouse.inra.fr/MtrunA17r5.0-ANR`) | annotation r1.9 (2022-07-08) | primary gene models (`prot.fasta`, `gff3`), published `PRODUCT` names, iTAK and PlantTFcat calls, InterProScan 5 r87 output, Blast2GO, E2P2 EC predictions, expert-curated gene names (LeGOO, P. Gamas) with PubMed IDs, Mt4.0v2 correspondence tables |
| NCBI GenBank `GCA_003473485.2` | r1.6 submission (RHN* proteins) | the models and names shown by Ensembl Plants, UniProt and GenBank; 156 r1.6 genes absent from r1.9 are kept in the table as `release = r1.6_only` (r1.9 replaced 150 of them with expert models and deleted 6; `gene_model_flag` names the replacement) |
| Ensembl Plants | release 63 | Ensembl stable IDs (`gene0`…`geneN`), mapped through the RHN protein IDs |
| NCBI RefSeq `GCF_003473485.1-RS_2025_04` | Gnomon, April 2025 | an independent gene model and name at each locus (CDS overlap on the same strand) |

The published description (`original_description`) is the INRAE r1.9 `PRODUCT`. It is identical
to the GenBank/Ensembl/UniProt product name for the 44,294 genes shared with r1.6. For each gene
we also record which INRAE pipeline produced that name (`original_description_source`): an
expert-curated name, a PlantTFcat/iTAK transcription-factor or regulator label, an iTAK kinase
class, an E2P2 enzyme-commission prediction, InterPro signature names, or a placeholder
("putative protein"/"hypothetical protein").

In the INRAE r1.9 summary table, a PlantTFcat/iTAK regulator call takes precedence over the
InterPro-based name. That precedence produced your two examples:
`MtrunA17_Chr4g0030951` is "Putative transcription factor Hap3/NF-YB family", although its own
InterPro summary reads "putative histone H2B". `MtrunA17_Chr5g0424971` is "Putative
transcription factor C2H2 family", although its InterPro summary reads "seven-in-absentia protein,
TRAF-like domain".

## 2. Independent evidence generated for every protein

All 44,750 protein-coding genes were analysed (one protein per gene: the r1.9 protein, or the
GenBank protein for r1.6-only genes).

1. **Homology to curated proteins.** DIAMOND 2.1.9 `blastp --more-sensitive`, e ≤ 1e-5, against
   - UniProtKB/Swiss-Prot release 2026_03 (575,748 reviewed entries), top 10 hits;
   - the *Arabidopsis thaliana* reference proteome (UniProt UP000006548, with TAIR AGI codes and gene symbols), top 5;
   - the NCBI RefSeq proteins of the same assembly (to check the RefSeq model at the same locus);
   - PlantTFDB v5 transcription factors of 165 species, top 25.

   Coverage is computed on both the query (`qcov`) and the subject (`scov`).
2. **Protein domains.** All proteins were scanned against Pfam 38.2 (30,134 families) with
   pyhmmer 0.12 `hmmsearch` using gathering (GA) thresholds. We also condensed the INRAE
   InterProScan 5 r87 run (InterPro, PANTHER, SMART, PROSITE, Phobius) to one row per gene.
   InterPro entry names and the entry hierarchy come from InterPro 110.0, and PANTHER names
   from PANTHER 19.0.
3. **Transcription-factor family** (`pipeline/06_tf_classify.py`). We applied the PlantTFDB
   v4/v5 family-assignment rules (Jin et al. 2017, *NAR* 45:D1040), which use DNA-binding,
   auxiliary and forbidden domains, to the Pfam 38.2 hits. PlantTFDB defines some families with
   unpublished self-built HMMs, so those families use these replacements:
   - NF-YB/NF-YC: the CBF/NF-Y histone-fold domain (PF00808) plus best homology to PlantTFDB NF-YB/NF-YC proteins. The protein is rejected when the core-histone domain (PF00125) scores higher than PF00808. This is the rule that separates histone H2B from NF-YB.
   - G2-like/ARR-B (GARP): a Myb-like domain plus the GARP B-motif `SH[LAIVM]QK[YF]R`. CCA1/LHY/RVE-type MYB-related proteins carry `SHAQKYF` and are not captured.
   - HD-ZIP, TALE, WOX, Trihelix: the homeodomain or Myb/SANT domain plus homology to PlantTFDB proteins of that family.
   - STAT and VOZ: the Pfam 38 domains STAT_bind, VOZ_N and VOZ_C.
   - SAP: Swiss-Prot STERILE APETALA homology.
   - HRT-like: not assigned. It has no diagnostic domain, and PlantTFDB's multi-species set contains mislabelled proteins (e.g. kinases labelled "STAT", PPR proteins labelled "HRT-like"), so homology alone never defines a family.

   Families with DAP-seq-relevant caveats are annotated in `tf_dapseq_caveat`. Examples: NF-YB/NF-YC bind DNA only as the NF-Y trimer, and most CCCH (C3H) proteins bind RNA.
4. **Literature.** Two sources are used:
   - Expert-curated LeGOO names, with PubMed IDs (4,397 genes).
   - Europe PMC full-text mentions of the gene's Mt4.0v2 identifier(s), via the INRAE minimap2 correspondence table. v5 locus tags are not tokenised by the Europe PMC index, so they cannot be searched directly.

   A literature mention shows that the gene was studied; it does not prove its function.

## 3. Choosing the corrected description

The rules are applied in order, and the first one that applies sets the description:

| # | Rule | Description produced |
|---|---|---|
| 1 | Expert-curated LeGOO name exists | curated product name + acronym |
| 2 | Same-gene Swiss-Prot entry (*M. truncatula*, ≥98 % identity, ≥90 % coverage of both sequences) | Swiss-Prot name |
| 3 | DNA-binding TF family assigned in §2.3 | family name, e.g. "WRKY transcription factor"; "(WRKY40-like)" is added when a Swiss-Prot homolog with ≥50 % identity has a gene symbol |
| 4 | Swiss-Prot hit with ≥80 % identity and ≥80 % coverage of both sequences (ortholog level) | Swiss-Prot name as is |
| 5 | Swiss-Prot hit with ≥50 % identity and ≥60 % coverage | family-level name: paralog numbers, locus IDs and "Probable/Putative" removed, plus "(SYMBOL-like)", e.g. "Purple acid phosphatase (PAP15-like)" |
| 6 | Arabidopsis homolog (TAIR/UniProt) ≥15 identity points closer than the best Swiss-Prot hit, when there is no InterPro family | family-level Arabidopsis name, e.g. "Regulator of chromosome condensation (RCC1) family protein" rather than "Ultraviolet-B receptor" (34 %) |
| 7 | InterPro Family entry | the most specific Family entry in the InterPro hierarchy. InterPro 110 names, with InterPro 87 names for entries retired since then (e.g. IPR003480 → "HXXXD-type acyltransferase (BAHD family)") |
| 8 | Swiss-Prot hit with ≥30 % identity and ≥50 % coverage (plant hit, or ≥40 % identity) | family-level name |
| 9 | PANTHER subfamily/family | the name, after filtering out clone IDs and placeholders (e.g. "PROTEIN-RELATED", "OSJNBa…", "Genome assembly, chromosome…", "Riken cDNA…"), animal-only families (e.g. steroid receptor, retrovirus receptor) and names claiming a TF/NB-ARC domain that is not detected; conventional case is restored |
| 10 | Arabidopsis homolog whose name is supported by the protein's domains, or a near-ortholog (≥60 % identity, ≥80 % coverage of both) | family-level Arabidopsis name |
| 11 | InterPro Domain/Repeat or Pfam domain | "<domain>-containing protein", using the least frequent (most informative) domain |
| 12 | Short nuclear ORF matching a chloroplast/mitochondrial gene (≥70 % identity) | "<organelle protein>-like (organelle-derived sequence in the nuclear genome, possible NUPT/NUMT)" |
| 13 | No evidence | "Uncharacterized protein" |

Two clean-ups run after naming:
- Names claiming a receptor kinase on a protein with no kinase domain become e.g. "Leucine-rich repeat receptor-like protein (kinase domain not detected)".
- Rules 6, 9 and 10 were tuned on the blind quality-control sample (§6).

Swiss-Prot hits must reach e ≤ 1e-10, ≥50 % query coverage and ≥40 % subject coverage. A plant
entry is preferred when its score is within 5 % of the top hit.

**Confidence.** We count the evidence lines whose names agree with the chosen description:
Swiss-Prot, InterPro, PANTHER, NCBI RefSeq, Arabidopsis, the curated name and the TF rules.
Two names agree when ≥34 % of the description's informative terms appear in the other name,
with synonym groups (e.g. NB-ARC ≈ disease resistance; P450 ≈ monooxygenase). NCBI RefSeq is
never used to choose a name, only as a check.
- *High*: ≥3 agreeing lines, or ≥2 together with an ortholog-level or homolog-level Swiss-Prot hit or a TF family call.
- *Medium*: 1–2 agreeing lines.
- *Low*: the only support is the source used for naming (e.g. a weak homolog or a single domain).
- *No evidence*: the gene is uncharacterized.

## 4. Comparison with the published description (`verdict`)

| Verdict | Meaning |
|---|---|
| Consistent | the published name's informative terms (≥50 %) are found in the evidence, or the E2P2 EC number matches a Swiss-Prot homolog's EC number to all four levels, or (for TF claims) the TF family is confirmed |
| Consistent (same enzyme sub-subclass; name refined) | E2P2 EC number matches a Swiss-Prot homolog's EC number at three levels |
| Partially consistent | some terms or two EC levels shared; usually a generic or over-specific published name |
| Function assigned (original uninformative) | the published name is a placeholder, and evidence now supports a function |
| Uncharacterized in both | no evidence either way |
| Discrepant: not a DNA-binding transcription factor | the published name claims a transcription factor, but no DNA-binding domain qualifies under PlantTFDB rules |
| Discrepant: TF family corrected | a TF, but of a different family than published |
| Discrepant: description not supported by evidence | the published name shares no informative term or EC class with any evidence line |
| Unsupported: no evidence for published description | the published name is specific, but no homology or domain evidence exists |

Every gene flagged as discrepant or partially consistent, every gene whose published name claims
a TF, and every gene the pipeline calls a DNA-binding TF was then reviewed manually (§5).

## 5. Expert review of flagged genes (reviewer → skeptic → judge)

**Which genes were reviewed.** The review covered every protein-coding gene that meets any of these conditions:
- its published name claims a transcription factor;
- the pipeline calls it a DNA-binding TF;
- its verdict is *Discrepant*, *Partially consistent* or *Unsupported*.

One exception: TF calls confirmed by three independent sources were not reviewed (the published TF label, the PlantTFDB family of the Mt4.0v2 counterpart, and High-confidence evidence).

**Evidence cards.** Each gene was summarised as a card (`pipeline/08_make_review_cards.py`) holding:
- the published name and the pipeline that produced it;
- the pipeline call;
- the Pfam 38.2 architecture with coordinates, the InterPro family and PANTHER;
- the top three Swiss-Prot hits with identity and query/subject coverage;
- the best Arabidopsis hit, the NCBI RefSeq name at the same locus, PlantTFDB homology and the curated name.

The cards were then judged in three steps (guidelines in `docs/review/`):

1. **Reviewer A** adjudicates every card. It records accept/revise/uncertain, the final
   description, `dna_binding_tf` and `tf_family` (PlantTFDB definitions), a ≤25-word rationale,
   and whether the *published* name is acceptable (`published_ok` = yes/partly/no).
2. **Independent skeptic.** A second curator tries to refute Reviewer A on every high-impact card:
   - the pipeline call was revised or marked uncertain;
   - the published name claims a TF, or the gene is called a TF;
   - the TF call or family differs from the pipeline;
   - the published name is judged wrong.

   The skeptic re-checks the local raw data (full InterProScan 5 r87 output, sequences, hit
   tables) and overturns only for a concrete, evidence-based reason.
3. **Judge.** A third curator settles every overturned card, deciding on the evidence alone
   whether A, the skeptic, or a new call is right.

The same three steps were applied to two further gene sets:
- a blind stratified QA sample of unflagged genes (§6);
- the curated LeGOO names whose wording shares no term with any homology or domain evidence. These were judged with an addendum that keeps legitimate literature names, e.g. RDN = hydroxyproline O-arabinosyltransferase, GASA = snakin.

Final decisions override the automatic call. `review_status`, `review_rationale`,
`published_description_ok` and `review_verification` record each gene's review outcome
(`pipeline/review_tools.py finalize`, `pipeline/10_apply_review.py`).

**Gene-model checks.** Many reviewed "TFs" turned out to be truncated, split or fused gene
models. A split model is one RefSeq gene covered by two v5 genes, each carrying only part of the
DNA-binding domain. These get `dna_binding_tf = no` (the v5 model cannot bind DNA as annotated),
a `gene_model_flag`, and a `dapseq_recommendation` that points to the full-length RefSeq/Mt4.0
model. Genome-wide, `gene_model_flag` also marks two cases:
- a possible truncation, when the protein covers <60 % of a ≥50 %-identity homolog;
- a possible fusion, when the homolog covers <50 % of the protein.

It also marks RefSeq loci covered by ≥2 v5 genes.

## 6. Benchmarks and quality control

- `results/benchmarks.md`:
  - TF calls compared with PlantTFDB v5 (its Mt4.0v2 list projected to v5);
  - the published and the corrected descriptions compared with the independent NCBI RefSeq names.
- `results/quality_control.md`: estimated error rate of the ~40,000 genes that were **not**
  flagged for review. Details:
  - **Sample.** A stratified random sample of 950 unflagged genes, 20–150 per evidence category
    (Swiss-Prot tier, InterPro, PANTHER, domain, curated, uncharacterized).
  - **Review.** The sample was reviewed blind with the same reviewer → skeptic → judge procedure.
  - **Error definition.** A verified revision that changes the TF call or materially changes the
    description.
  - **Reporting.** Rates are weighted by category size, with Wilson 95 % intervals.
  - **Rule tuning.** The QA findings were used to tune naming rules 6, 9 and 10. The report gives
    the error rate before tuning, and the residual rate after tuning; the residual is optimistic
    because the rules were tuned on this sample.
  - **Sampled genes.** These carry their verified review decision in the final table.

## 7. GFF3 with the corrected descriptions

`pipeline/13_export_gff.py` writes `results/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz`.
It holds the INRAE r1.9 gene models with their original coordinates and IDs: genes, mRNAs, exons,
CDS, UTRs, ncRNAs, tRNAs, rRNAs and miRNA precursors. Repeat and transposon features are left out.

- **gene.** `description` holds the corrected description. The other attributes are
  `annotation_confidence`, `annotation_verdict`, `dna_binding_tf`, `tf_family`,
  `dapseq_recommendation`, `gene_model_flag`, `curated_name`, `mt4_gene_ids` and
  `inrae_product` (the published description). Empty values are omitted.
- **mRNA.** `product` holds the corrected description; the published one moves to `inrae_product`.
- **EC numbers.** INRAE `ec_number` is kept only when the published description is consistent with
  the evidence. Otherwise it is renamed `inrae_ec_number`.
- **GO terms.** Terms for DNA-binding transcription-factor activity (GO:0003700, GO:0000981,
  GO:0001216/7, GO:0001227/8) are removed from genes that are not DNA-binding TFs. GO:0003700 is
  added to those that are.
- **r1.6-only models.** The 156 r1.6-only models are not in the GFF, because r1.9 replaced or
  deleted them.

## 8. Limitations

- Function is inferred from homology and domains. Most genes have no direct experimental evidence in *M. truncatula*.
- Legume- and *Medicago*-specific families (NCRs, other nodule peptides) are named from the curated LeGOO list or from InterPro. They have no Swiss-Prot homologs.
- TF classification follows PlantTFDB's definition, "sequence-specific DNA binding and transcriptional activation/repression". Co-regulators (Aux/IAA, JAZ/TIFY, OFP, GRAS-interacting proteins), chromatin regulators (PHD, SET, SNF2, ARID, Bromodomain) and WD40 scaffolds are not counted as DNA-binding TFs, even when the published name calls them "transcription factor" or "transcription regulator".
- Gene-model errors (fusions, fragments, split genes) can make a description partly right. The table reports query and subject coverage and a `gene_model_flag` so you can spot these cases.
- The expert review was performed by AI curators (Claude) working only from the evidence on each card, the local raw data and established knowledge of plant protein families. No web or literature lookup was done during review. Treat `review_rationale` as an expert opinion that can be checked, not as experimental evidence.
- Unflagged genes were not reviewed one by one; §6 estimates their residual error rate.
