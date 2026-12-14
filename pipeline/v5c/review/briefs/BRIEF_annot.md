# Reviewer "review-annot": the annotation of MtrunA17r5.0c2

Read CONTEXT.md in this folder first. Your folder: DATA/v5c2/review/review-annot/.

Question: is the annotation (assembly/MtrunA17r5.0c2.gff3, assembly/genes.tsv, assembly/id_map.tsv,
assembly/MtrunA17r5.0c2_on_original_v5.gff3) structurally right, does it follow the rules stated in the docstring of
pipeline/v5c/C6_assemble.py, and are its outcomes biologically sensible?

Do these, with your own code:
1. **Structure.** Parse the GFF3 yourself: IDs, parents, strands, exon/CDS nesting, phases, coordinates inside the
   sequences, nothing on masked contigs (masked_regions.bed). Translate every CDS of protein-coding genes from
   MtrunA17r5.0c2.genome.fa: frame, internal stops, start and stop codons, by gene_source. Check splice-site
   dinucleotides of all introns by transcript origin. Do the same for the GFF3 on original coordinates against the
   PUBLISHED genome (transcripts that carry v5_cds_note have no CDS there by design).
2. **Merged genes** (genes.tsv: merged_from non-empty). For all of them: is the merged protein longer than each piece;
   are the pieces similar to each other (tandem copies fused?); does the merged protein contain the pieces' proteins
   (align them)? Compare the merged proteins with the RefSeq proteins of the locus (DATA/src/ncbi/*protein.faa.gz; the
   gene table has ncbi_refseq) and with the audit's verdicts (pipeline/v5c/data/merge_review.tsv): no merge with
   audit_verdict FALSE or NOT_A_SPLIT may be present, in whole or as a sub-merge that repeats the same error. List the
   suspicious merges with reasons.
3. **Models changed because a correction breaks the r1.9 CDS** (r19_cds_check.tsv status 'disrupted'; evidence of the
   corrections in column corrections_in_cds_detail). Verify the fate of each (v6 model, RefSeq model, re-fitted CDS from
   refit/, merged, pseudogene). For replaced and re-fitted models: is the new protein a good match to the RefSeq or v6
   protein? For the pseudogenes: is there an obvious valid model that the pipeline missed (try miniprot with the RefSeq
   protein of the locus on the corrected genome)?
4. **Classes.** For the r1.9 protein-coding genes, check the class of each against the rules, using
   pipeline/v5c/data/r19_independent_evidence.tsv.gz, results/t2t/v5_to_v6.tsv, the v6 table
   DATA/t2t/out/v6_genes_reviewed.tsv and pipeline/v5c/data/inrae_curator_models.tsv. Report genes whose class
   contradicts the stated rule, and genes where the rule gives a result that the evidence does not support (for
   example protein_coding with no evidence at all, or non-coding with an intact RefSeq model in the same frame).
5. **New genes, isoforms, IDs.** New genes must not overlap an existing gene's CDS on the same strand; new-gene IDs must
   be those of release 1 (pipeline/v5c/data/release1_new_gene_ids.tsv; release-1 gene table:
   results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz). Isoforms: same gene, valid ORF. id_map.tsv: every r1.9 gene
   (results/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz) has exactly one row and a correct fate.
6. **Labels.** Spot-check descriptions, TF fields and curated names of merged and replaced genes (the kept ID must keep
   its own curated name). Check that pipeline/v5c/data/label_fixes.tsv was applied.
7. **Code review** of pipeline/v5c/C6_assemble.py, C5b_refit.py, C4_lift_r19.py, C7_backlift.py and the EditMap class in
   v5c_lib.py: bugs, cases handled differently from the docstring.

Report format: as CONTEXT.md says. For each finding give what you ran and the numbers, and name the genes.
