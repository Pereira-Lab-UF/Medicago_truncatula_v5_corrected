# Brief: audit-merge — split genes, broken models and replaced models

First read `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/AUDIT_CONTEXT.md` (paths, rules, deliverable). Your directory is `S/audit/audit-merge/`.

## Claims in your part (report sections 3.1 and 3.2)

1. **Split genes:** 3,005 r1.9 genes are pieces of 1,417 genes; they were merged in v5c (1,334 joined by v6 EviAnn models,
   83 rebuilt from full-length RefSeq proteins). Named examples include MtMYB038, MtMYB043, MtARF11, MtRRB1, MtRRB14,
   MtSPL10A/B, MtSPL5A, MtDML2, MtEF1, MtN6, MtLOX3/5, MtHK4, MtJMJ10/11/24, MtSYP132, NUP214.
   How a join was accepted is in `R/docs/T2T_METHODS.md` section 2 (`pipeline/t2t/T4_gene_evidence.py`, `T7_assemble.py`)
   and `pipeline/v5c/C6_assemble.py` step 2. The risk is the opposite error: a read-through or chimeric transcript that
   fuses two genuine neighbouring genes (tandem duplicates in particular).
2. **Models fitted around sequence errors:** 191 r1.9 CDS are valid on v5 but lose their reading frame on the corrected
   sequence; 52 were replaced by the v6 model, 35 are part of merged genes, 104 became pseudogenes (CDS dropped).
3. 221 r1.9 genes are "broken relative to v6" (`R/results/v5_vs_v6/v5_genes_with_cds_errors.tsv`).

## Tests wanted (add your own)

A. Recount everything from `R/results/v5c/evidence/split_genes_merged.tsv`, `models_replaced.tsv`,
   `r1.9_cds_changed_by_corrections.tsv`, `annotation_decisions.tsv.gz`, `R/results/v5c/tables/id_map_r1.9_to_v5c.tsv.gz`
   and the GFF3 (`R/results/v5c/annotation/MtrunA17r5.0c.gff3.gz`).

B. **Independent support for each merge.** For every merged gene determine which lines of evidence support it, keeping
   apart those that were used to accept it and those that were not:
   - NCBI RefSeq on the v5 assembly: is there one RefSeq gene whose CDS covers all the pieces? (RefSeq identity was one of
     three acceptance criteria, so say how many merges rest on it alone.)
   - Mt4.0 (JCVI, a different assembly and annotation pipeline): do the pieces correspond to one Mt4.0 gene? Use
     `S/src/inrae/20220812_CorrespondanceTables/` and/or the Mt4.0 annotation from NCBI.
   - Homolog geometry: run the merged proteins and the piece proteins against Swiss-Prot and Arabidopsis (DIAMOND,
     `S/src/uniprot/`); a real fix gives one homolog covered end-to-end by the merged protein and in adjacent,
     non-overlapping parts by the pieces; a false fusion of tandem duplicates gives a merged protein about twice as long
     as its homologs, with the pieces hitting the same region of the homolog. Classify all 1,417.
   - RNA-seq: `S/audit/shared/rnaseq_v5c.*.bam` (roots and shoot). For merged genes that are expressed, are there reads
     (spliced or contiguous) that bridge the former pieces in the way the merged model says? Is there evidence against
     (e.g. coverage that stops at a piece boundary with polyA-like drop, or the pieces expressed at very different levels)?
   Give the number of merges with: ≥ 2 independent supports, exactly 1, none, and contradicting evidence.

C. **Estimate the false-merge rate** from a random sample of at least 50 merges inspected one by one (stratify: 2 pieces
   vs ≥ 3; with/without RefSeq support). Also inspect all merges of ≥ 4 pieces and the named examples above.

D. **The opposite direction:** how many candidate merges were rejected and why (`annotation_decisions.tsv.gz`); do the
   rejections look right? Are there obvious split genes that were missed (e.g. adjacent r1.9 genes that one RefSeq gene
   and one Mt4.0 gene both span and that were not merged)? A count is enough.

E. **The 191 broken models.** Confirm each has a correction inside or at its CDS; confirm the three fates (52/35/104).
   For the 52 replaced: is the new protein better supported than the old one (homolog coverage, RefSeq identity)? For the
   104 made pseudogenes: are any of them expressed, conserved or curated genes for which "pseudogene" would be an
   embarrassing call? The report names six in section 4.6; are there more? For 20 random ones of the 191, show the
   frameshift site in v5, v6 and (if a RefSeq model exists) what NCBI did at that locus.

F. **Gene IDs after merging:** the merged gene keeps the ID of the piece that holds the start codon. Check that this
   holds, and that well-known gene IDs used in the literature did not silently disappear (give the list of curated or
   literature-cited genes whose ID is now "merged into" another).

Wording matters: say what the report can claim about split genes (how many are solid, how many are plausible but rest on
one line of evidence).
