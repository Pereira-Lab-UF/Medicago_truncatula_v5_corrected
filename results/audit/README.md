# results/audit: evidence of the audit of 2026-11-11

The audit report is `docs/AUDIT_REPORT.md`. The code is in `pipeline/audit/`.

## reviewer_reports/

The reports of the six independent reviewers, as they returned them: `audit-seq` (sequence), `audit-merge` (split genes
and broken models), `audit-class` (coding status and absent genes), `audit-tf` (descriptions and TF labels), `audit-facts`
(every number and external fact) and `audit-code` (code and delivered files). Where a report and `docs/AUDIT_REPORT.md`
differ, the audit report gives the figure that was re-checked.

## read_test/

Exact allele probes counted in public Illumina reads of four A17 stocks (`pipeline/audit/read_test/`).

| File | Contents |
|---|---|
| `datasets.tsv` | The read sets: run, source, reads used, depth |
| `per_read_set_summary.txt` | Per read set: controls (depth, homopolymer error profile), verdicts per class, agreement between read sets |
| `aggregate_by_class_and_run_length.txt` | Reads per class; for 1-bp homopolymer differences, the share of reads with the v5 length against the control share, by run length |
| `haplotype_presence_by_class.txt` | Observed against expected reads for each haplotype, by class |
| `pooled_site_verdicts_summary.txt`, `pooled_site_verdicts.tsv.gz` | One verdict per site over the four read sets |
| `snv_haplotype_presence_summary.txt`, `snv_haplotype_presence.tsv.gz` | SNV sites: is the v6 haplotype, and the v5 haplotype, present in the reads? |
| `junction_probes.tsv`, `junction_read_counts.tsv` | The chr4/chr8 junction probes and the reads that contain them |
| `site_evidence_counts.txt` | Counts of the audit calls in `tables/site_evidence.tsv.gz` |
| `probes.clusters.tsv.gz` | Every probe pair: position, differences covered, class, decision in release 1 |
| `counts/` | Reads per probe for each FASTQ file (the raw result of the test) |

## tables/

| File | Contents |
|---|---|
| `site_evidence.tsv.gz` | **Every one of the 46,103 v5/v6 differences** with: decision in release 1, like-for-like repeat context and its insertion:deletion count, reads with the v5 and with the v6 allele in each stock, pooled verdict, presence of each haplotype (SNV sites), allele in Mt4.0, and `audit_call` |
| `v5c_release1_gene_flags.tsv.gz` | **Gene-level problems in release 1**, one row per gene and flag (the flags are explained below) |
| `merges_false_or_not_a_split.tsv` | The 79 false merges and the 8 that are not split genes, with the evidence |
| `merges_all_with_evidence_tiers.tsv.gz` | Every merge with each line of evidence and its tier (column `category`) |
| `merges_name_crossovers.tsv`, `merges_curated_genes_merged_away.tsv` | Kept IDs that now carry another copy's name; curated genes merged into another ID |
| `splits_spanned_by_refseq_not_merged.tsv.gz` | Groups of r1.9 genes spanned by one RefSeq mRNA, with whether they were merged |
| `splice_sites_changed_by_corrections.tsv` | The four introns whose GT or AG was lost |
| `inrae_curator_created_models_fate.tsv` | The 90 models created by the INRAE curator in r1.8 and r1.9 and what release 1 does with them |
| `arabidopsis_genes_whose_only_medicago_hit_was_reclassified.tsv`, `busco_lost.tsv` | Conserved genes whose only Medicago counterpart was reclassified or removed |
| `class_manual_sample_verdicts.tsv` | The manual sample of 30 genes per class, with rationales |
| `curated_names_contradicted_mt4_check.tsv`, `audit-tf_judgements/` | The curated-name check and the blind calls of the TF reviewer |

### Flags in `v5c_release1_gene_flags.tsv.gz`

| Flag | Meaning |
|---|---|
| `merge_false`, `merge_not_a_split` | The merge is wrong: use the r1.9 models of the pieces |
| `merge_evidence_tier` | For every other merge: how much independent evidence supports it |
| `merge_name_crossover`, `curated_gene_merged_away` | Name or ID consequences of a merge |
| `class_has_independent_coding_evidence` | A reclassified gene for which NCBI models an intact protein in the same frame, or which has a full-length homolog in two or more other legumes |
| `class_changes_if_inrae_transcript_evidence_counts` | The class the project's own rules give when INRAE's transcript evidence is counted |
| `te_class_but_non_transposon_refseq_name` | Classed transposon-derived, but RefSeq names it as an ordinary gene |
| `pseudogene_call_used_the_gene_itself_as_template`, `pseudogene_call_doubtful` | Pseudogene calls resting on the wrong reference protein |
| `broken_by_correction_made_pseudogene_but_gene_probably_intact` | Models broken by a corrected base, made pseudogenes, although the gene is probably intact |
| `organelle_gene_classified_through_a_nuclear_copy` | Chloroplast or mitochondrial genes classed through their nuclear copies in v6 |
| `inrae_curator_created_model_reclassified` | A model created by the INRAE curator, reclassified as non-coding |
| `only_medicago_hit_of_an_arabidopsis_gene_reclassified` | The only Medicago counterpart of an Arabidopsis gene was reclassified |
| `splice_site_broken_by_placement_of_a_correction` | An intron lost its GT or AG |
| `tf_false_negative`, `tf_gene_with_truncated_model_wrong_dapseq_advice` | Errors in the TF table |
| `locus_named_MtNCR211_has_no_cds` | The MtNCR211 locus is annotated as non-coding although it holds an intact NCR ORF |
