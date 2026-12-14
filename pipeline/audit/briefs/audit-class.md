# Brief: audit-class — "protein-coding status over-called" and the new genes

First read `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/AUDIT_CONTEXT.md` (paths, rules, deliverable). Your directory is `S/audit/audit-class/`.

## Claims in your part (report sections 3.3 and 3.4; this is the largest and most contestable number in the report)

1. Of the r1.9 genes annotated as protein-coding, **10,431 "are not intact protein-coding genes on the evidence"** and were
   reclassified in v5c (kept in the annotation with a `gene_class`): 5,273 `unsupported_orf` (no transcript, homology or
   domain support), 2,096 `pseudogene` (+104 broken by sequence corrections), 1,843 `gene_fragment` (< 30 % of the closest
   protein), 635 `transposable_element`, 584 `lncRNA_candidate`/`lncRNA`. 32,444 stay `protein_coding`.
   The rules are in `R/docs/T2T_METHODS.md` sections 4–5 (`pipeline/t2t/T4…T7`), applied to v5 genes through
   `R/results/t2t/v5_to_v6.tsv` and `pipeline/v5c/C6_assemble.py` step 6 (with exemptions for curated genes and for
   pseudogene calls caused by a v6-specific base).
2. Stated reliability: reclassifications "confirmed in 95–100 % of cases for pseudogenes, fragments and transposons, and
   76 % for unsupported ORFs" (`R/results/t2t/quality_control.md`). Those confirmations came from AI reviewers looking at
   the same evidence, not from independent data.
3. **Missing genes:** 720 genes absent from r1.9 were added from v6 (444 protein-coding: 58 transcript-supported, 231
   matching a RefSeq model, 155 with homology plus a domain; 255 lncRNA; 21 lncRNA candidates); 20 r1.9 "ncRNA" genes were
   re-annotated as protein-coding.

## Tests wanted (add your own). Use evidence the rules did not use.

A. Recount from `R/results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz`, `R/results/v5c/evidence/*.tsv`, and the id map.

B. **NCBI RefSeq (Gnomon) on the same assembly** (`S/src/ncbi/…genomic.gff.gz`; map RefSeq sequence accessions to
   chromosome names with the assembly report). Cross-tabulate the v5c class of every r1.9 protein-coding gene against what
   NCBI annotates at that locus on the same strand: protein-coding gene with overlapping CDS (same frame? identical
   protein?), pseudogene, lncRNA/other, nothing. Be explicit about circularity: an identical *named* RefSeq model was one
   of the support lines in the rules; RefSeq pseudogene and "no gene" calls were not used. How many `unsupported_orf` genes
   does NCBI independently model as protein-coding (including "uncharacterized protein" models), and how many
   `pseudogene` genes does NCBI call pseudogene or leave unannotated?

C. **Expression.** `S/cmp/rnaseq/counts/*_v5.txt` are featureCounts tables for the r1.9 genes (7 libraries, roots and
   shoot). Compare classes by fraction expressed and by length-normalised level, against retained protein-coding genes and
   against a null (e.g. size-matched intergenic intervals counted in `S/audit/shared/rnaseq_v5c.*.bam`). Roots and shoots
   only: say what that cannot show (nodule-, seed-, flower-specific genes). If you can get a public expression table for
   v5 genes across many conditions (e.g. the INRAE MtExpress atlas) without heavy downloads, use it.

D. **Conservation in other legumes.** Download 2–3 reference proteomes of other legumes from UniProt (e.g. soybean
   UP000008827, chickpea, *Lotus japonicus*, pea, common bean; whichever exist as reference proteomes) and search the
   reclassified proteins plus a matched random sample of retained protein-coding genes (DIAMOND, lock). What fraction of
   each class has a full-length homolog in another legume? Keep in mind that gene predictions propagate between genomes
   and that transposon-derived ORFs are conserved too; interpret accordingly.

E. **Nothing important lost?** (i) Arabidopsis proteome coverage: number of Arabidopsis proteins with a good hit among
   all r1.9 proteins versus among v5c `protein_coding` proteins only. (ii) If feasible, a BUSCO-style completeness check
   (embryophyta or fabales odb lineage HMMs with hmmsearch and the lineage cut-offs) on the r1.9 protein set versus the v5c
   protein-coding set. (iii) List every reclassified gene that is curated (`curated_name`), cited in the literature
   (`literature_epmc_mt4` in the v5 table), a transcription factor, or highly expressed, and inspect the top 50.

F. **Rule audit.** Read the classification code for logic errors and for places where absence of evidence is treated as
   evidence of absence. In particular: what exactly counted as "transcript evidence" (EviAnn's evidence classes come from
   the T2T authors' RNA data; which tissues?), what counted as "homology" (only Swiss-Prot, Arabidopsis, PlantTFDB,
   PANTHER; no other legume proteomes), and how the miniprot pseudogene test can go wrong (diverged paralog chosen as
   template, alternative exon structure, small ORFs).

G. **Manual sample:** 30 genes per reclassified class, chosen at random with a fixed seed, judged by you from raw evidence
   (sequence, domains, homologs incl. other legumes, RefSeq, expression). Give your agreement rate per class with a 95 %
   interval, and compare with the stated reliability.

H. **New genes:** for the 444 added protein-coding genes, is there really no r1.9 gene at the locus (either strand)? Does
   RefSeq have a gene there? Are they expressed? Inspect 30 at random. Same for the 20 re-annotated ncRNAs.

I. **Wording.** "10,431 … are not intact protein-coding genes on the evidence" — propose the statement that the evidence
   supports for each class (e.g. what "unsupported" can and cannot claim), with numbers.
