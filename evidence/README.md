# Evidence

The record behind every change in MtrunA17r5.0c2. All tables use the coordinates of the **published v5**
(MtrunA17r5.0-ANR) unless a column says otherwise. Paths below are relative to the repository root.

How each record was produced is explained in [`docs/ISSUES_REPORT.md`](../docs/ISSUES_REPORT.md).

| Record | File |
|---|---|
| Every v5/v6 difference: coordinates in both genomes, context, read counts, Mt4.0 allele, decision, evidence, reason, release-1 decision | `evidence/v5_v6_differences_with_evidence_and_decisions.tsv.gz` |
| The applied corrections as a VCF (bgzip + tabix; `EVID` = evidence, `SLOTR` = rightmost equivalent position) | `evidence/corrections_v5_coordinates.vcf.gz` |
| The differences that were not applied, as a VCF (`WHY`, class, class support, `LR` = verdict of the long reads, `LRC` = candidate of the long-read rule) | `evidence/differences_not_applied_v5_coordinates.vcf.gz` |
| Insertions and deletions exactly as written into the genome (the coordinate map) | `evidence/coordinate_changing_edits.tsv.gz` |
| Counts per decision, evidence and type; changes from release 1 | `evidence/corrections_summary.tsv` |
| Support of every class rule and of the long-read rule | `evidence/class_rule_support.tsv`, `evidence/long_read_rule_support.tsv` |
| Long-read test: the read file, summary, verdict and read counts per cluster, every allele seen with its reads, control repeats, the targets (anchors and alleles in v6 coordinates) | `evidence/long_read_test_read_file.tsv`, `long_read_test_summary.txt`, `long_read_test_per_probe_cluster.tsv.gz`, `long_read_test_alleles.tsv.gz`, `long_read_test_control_repeats.tsv`, `long_read_test_targets.tsv.gz` |
| Long-read test: the reads are those of A17 and not of R108 (control windows and junction probes against an R108 assembly and the R108 reads) | `evidence/long_read_test_genotype_check.tsv`, `evidence/long_read_test_genotype_check_junction_probes.tsv` |
| The re-alignment check: rates per rule, and the corrections it withdrew | `evidence/realignment_check_by_rule.tsv`, `evidence/corrections_withdrawn_by_realignment_check.tsv` |
| Direction of insertions and deletions by repeat context | `evidence/insertion_deletion_direction_by_context.tsv` |
| Read test: read files, summary per read set, counts and calls per cluster, junction reads | `evidence/read_test_read_sets.tsv`, `read_test_summary.txt`, `read_test_per_probe_cluster.tsv.gz`, `read_test_chr4_chr8_junctions.tsv` |
| RNA-seq votes at exonic differences (two methods; release 1) | `evidence/rnaseq_votes_exact_reads.tsv`, `evidence/rnaseq_votes_unique_probes.tsv` |
| Redundancy of each unplaced contig | `evidence/unplaced_contig_redundancy.tsv`, `genome/masked_redundant_contigs.bed` |
| r1.9 CDS changed by the corrections, with the corrections inside each CDS and both proteins | `evidence/r1.9_cds_changed_by_corrections.tsv` |
| r1.9 introns at corrections | `evidence/r1.9_introns_at_corrections.tsv` |
| Merged split genes with their evidence tier; the audit of the release-1 merges | `evidence/split_genes_merged.tsv`, `evidence/audit_of_release1_merges.tsv` |
| Replaced models; re-fitted CDS and every candidate | `evidence/models_replaced.tsv`, `evidence/models_cds_refitted.tsv`, `evidence/models_cds_refit_candidates.tsv` |
| New genes (corrected and original v5 coordinates) | `evidence/new_genes.tsv` |
| ncRNA genes re-annotated as coding | `evidence/ncrna_reannotated_as_coding.tsv` |
| Reclassified r1.9 coding genes; genes kept against the v6 assessment | `evidence/r1.9_coding_genes_reclassified.tsv`, `evidence/r1.9_coding_genes_kept_against_the_v6_assessment.tsv` |
| Independent evidence per r1.9 gene; curator-made models; label corrections | `evidence/r1.9_independent_evidence_per_gene.tsv.gz`, `evidence/inrae_curator_models.tsv`, `evidence/label_corrections.tsv` |
| Removed or merged r1.9 genes | `evidence/r1.9_genes_removed_or_merged.tsv` |
| Isoforms added | `evidence/isoforms_added.tsv` |
| Every annotation decision, accepted or rejected | `evidence/annotation_decisions.tsv.gz` |
| Fate of every r1.9 gene; fate of every release-1 gene | `tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv`, `tables/id_map_release1_to_MtrunA17r5.0c2.tsv` |
| Validation | `evidence/validation_*.tsv` |
| Coordinate conversion | `genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz`, the reverse chain, and `genome/MtrunA17r5.0c_release1_to_MtrunA17r5.0c2.chain.gz` |
| Length of every sequence before and after correction | `genome/per_sequence_lengths.tsv` |
