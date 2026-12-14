# MtrunA17r5.0c2: the corrected *Medicago truncatula* A17 v5 genome and annotation, release 2

This bundle is a corrected release of the A17 v5 reference, MtrunA17r5.0-ANR (Pecrix et al. 2018), with its INRAE r1.9
annotation. It is meant to replace the published v5 files for downstream analysis: RNA-seq, single-cell, enrichment,
variants and peaks.

What stays the same as the published v5:
- the chromosome names;
- the r1.9 gene IDs;
- the assembly structure.

What is fixed:
- sequence errors, each one decided on reads or on a second assembly, not on the comparison that found it;
- split genes and genes missing from r1.9;
- gene models that do not fit the corrected sequence;
- the coding status of each gene, isoforms and gene descriptions.

**Release 2 replaces release 1** (MtrunA17r5.0c of 2026-10-22). Release 1 corrected whole classes of differences between
v5 and the telomere-to-telomere assembly v6.0 (Shen et al. 2025). An audit (`AUDIT_REPORT.md`) confirmed its main
findings and found errors in it. Release 2 fixes them: every base change now rests on genomic reads of other A17 read
sets, on the third A17 assembly (Mt4.0), on a class rule validated with the reads, or on the long reads of the plant
that was sequenced for v6 together with a rule validated in the same way. The annotation rules that the audit found
wrong were changed. The two releases have different coordinates; `tables/` and `genome/` hold the maps between them.

**This is the third build of release 2** (2026-11-13). It replaces the first two builds (12 November 2026). The
second build had added the PacBio HiFi reads of the v6 plant as evidence and a rule that uses them. This build adds a
sixth read set, the reads of a Hi-C library of A17 at 316-fold, which decides at the site many differences
that the second build had left to rules or unresolved: 29,257 of the 36,398 corrections now rest on
reads at the site (80 %; 62 % before). 574 corrections of the second build are withdrawn
and 1,243 are new (`ISSUES_REPORT.md`, section 10). Coordinates differ between the builds: do not mix
their files.

- **`ISSUES_REPORT.md`** explains each issue of v5 and r1.9: the evidence, how it was detected, its scale and the fix.
- **`AUDIT_REPORT.md`** is the audit of release 1, with a closing section on what release 2 changed and on the
  independent review of release 2 (the two reviewer reports are in `review/`).
- **`NCBI_COMPARISON.md`** answers whether the NCBI release of the same assembly already had these fixes. In brief:
  NCBI's sequence is the published one, so no sequence error is fixed there; NCBI's own annotation already avoids
  most of the annotation problems of r1.9.
- **`evidence/`** holds the record behind every change.
- Built by `pipeline/v5c/run_v5c.sh` in `wendelljpereira/Medicago_truncatula_v5_fix_gene_description`, branch
  `claude/inspiring-allen-u9oq8f`, on 2026-11-13.
- Check the files with `md5sum -c md5sums.txt`.

## What is different from the published v5

| | Published v5 (MtrunA17r5.0-ANR, r1.9) | This bundle (MtrunA17r5.0c2) |
|---|---|---|
| **Sequence** | 430,008,013 bp | 430,047,361 bp. **36,398 corrections**: 32,884 insertions (41,467 bp), 772 deletions (2,119 bp) and 2,742 single-base changes. Chromosomes are 3.6–7.0 kb longer |
| **Unplaced contigs** | 32, of which 10 duplicate chromosome sequence, so reads multi-map | The 10 duplicates are **hard-masked** (N); names and lengths kept |
| **Genes** | 52,689, all with one transcript | **51,883** genes, **70,834** transcripts |
| **Split genes** | – | **1,322 merged genes** replace 2,792 r1.9 genes; each merge carries its evidence tier (`merge_support`) |
| **Models that do not fit the corrected sequence** | – | 213 r1.9 coding sequences lose their reading frame at a correction: 59 replaced by the v6 model, 1 by the RefSeq model, 4 re-fitted, 57 merged with a neighbour, 92 left as pseudogenes with a flag |
| **Missing genes** | – | **717 new genes**: 444 protein-coding, 252 lncRNA, 21 lncRNA candidates (IDs `MtrunA17c_…`); 21 ncRNAs re-annotated as coding |
| **Coding status** | 44,594 "protein-coding" genes | `gene_class` on every gene: **33,954 protein_coding**, 3,123 lncRNA_candidate, 2,488 unsupported_orf, 1,887 pseudogene, 1,555 gene_fragment, 556 transposable_element, 252 lncRNA, 8,068 ncRNA (tRNA, rRNA, miRNA precursors, other) |
| **Isoforms** | none | **18,951** transcript-supported isoforms on 9,190 genes |
| **Descriptions** | INRAE r1.9 (names from automatic tools; many TF labels wrong) | Evidence-based, expert-reviewed descriptions, TF calls and DAP-seq advice |

**Not changed**, by design (`ISSUES_REPORT.md` section 4):
- the centromeric gaps, collapsed tandem copies and the rDNA array;
- differences of 50 bp or more (copy-number differences of repeats);
- 14,442 differences between v5 and v6 that the evidence does not decide (they are listed, with what is
  known about each);
- the arrangement of the chr4/chr8 arms: v5 carries the reciprocal translocation known in A17, and reads of all
  six A17 read sets cross its junctions (`evidence/read_test_chr4_chr8_junctions.tsv`).

## How each base change is supported

52,494 differences between v5 and v6 were examined: 46,103 in sequence that aligns one-to-one at less than 0.1 %
divergence, and 6,391 more in sequence that only aligned cleanly after the first round of corrections. Each was
decided in this order (`pipeline/v5c/C2_select.py` has the exact rules; `evidence/class_rule_support.tsv` and
`evidence/long_read_rule_support.tsv` the numbers behind each rule):

1. **Reads.** Illumina reads of genomic DNA of six A17 read sets (five whole-genome sets and the reads of a
   Hi-C library), searched for exact probes of the v5 and of the v6 haplotype. Where they carry the v6 haplotype, v5
   is corrected; where they carry the v5 haplotype, v5 is kept and the difference is specific to v6; where they
   carry both, or the read sets disagree, nothing is changed. In homopolymers and tandem repeats, where reads are
   themselves often a base or a unit short or long, the call is a likelihood ratio with rates measured on control
   repeats. Genome coverage used: HapMap HM101 20.8-fold; INRA Toulouse (EMS line) 24.6-fold; INRA Toulouse (ChIP input) 13.3-fold; Japan 6.5-fold; JCVI 20.0-fold; Lanzhou (Hi-C library) 315.7-fold.
   Where one of the two probes is not unique, a presence test is used instead (442 + 3,642 corrections),
   and only where v5 holds more copies of its haplotype than v6 does or the v5 haplotype is absent from the reads.
2. **Mt4.0**, the earlier A17 assembly (Sanger and short reads), where the reads do not decide: by exact probes, or,
   where a probe is not unique, by the allele of the one Mt4.0 copy that unique sequence places at the locus
   (1,551 of the corrections on Mt4.0).
3. **Class rules**, for differences that neither decides: a class of differences (for example "v6 has one more base in
   a homopolymer of 8–11 bp") is corrected only when at least 90 % of its members that the reads do decide are v5
   errors (at least 20 members, lower 95 % confidence bound at least 80 %). Classes below that stay as in v5. A rule
   is not applied where something at the site speaks against it: reads that lean to v5, a copy of the v5 haplotype
   elsewhere in v6, a difference of 50 bp or more close by, or high-copy sequence.
4. **Long reads of the v6 plant, and the long-read rule.** The PacBio HiFi reads from which v6 was assembled
   (93-fold) were searched for both haplotypes of every difference, with each read placed at its locus by
   unique sequence next to it. The v6 project also sequenced R108 and deposited both sets of reads together; the run used (CRR1954560) is the A17 run, as a test against an independent R108 assembly shows (it holds the A17 sequence at all 2,373 control windows at which R108 differs; the project's other HiFi run holds it at 7). They show what the v6 plant carries: the v6 haplotype at 40,736 of 44,938
   clusters of differences, and the v5 haplotype at 56 (errors of v6; v5 is kept there). A v6 haplotype in
   these reads is an error of v5 or a real difference between the two plants. So a difference that reads and Mt4.0
   do not decide is corrected on the long reads only when it belongs to a class in which at least 90 % of the members
   that independent reads decide are v5 errors (for example a cluster of several differences: 99.7 %).
   Classes below that are not corrected in this way: repeats of 2-bp units (85.0 % at 3–19 copies,
   76.9 % at 20–29: the longer the repeat, the more often the v6 plant really differs), and
   single-base differences (67.5 %). Nor are classes that no read tests: homopolymers and repeats of 30
   units and more.
   **About 3 of the 223 sites corrected by this rule (1 %)
   are expected to be such real differences** (`ISSUES_REPORT.md` section 2.1): at these sites v5 was right for its
   plant and now carries the sequence of the v6 plant.
5. **Re-alignment check.** After a first pass, v6 was aligned to the corrected genome. Corrections made without a
   direct comparison of two unique haplotypes in independent reads or Mt4.0 were withdrawn when the alignment did not
   confirm them: a difference remained within 3 bp, no alignment covered the site, or more than one did
   (448 differences).

| Decision | Evidence | Insertions in v6 | Deletions in v6 | Single-base |
|---|---|---:|---:|---:|
| Corrected | Independent reads carry the v6 haplotype | 27,250 | 510 | 1,497 |
| Corrected | Mt4.0 carries the v6 haplotype | 3,237 | 227 | 533 |
| Corrected | Class rule | 2,042 | 10 | 125 |
| Corrected | Long-read rule: the long reads of the v6 plant carry the v6 haplotype, in a class of v5 errors | 355 | 25 | 587 |
| **Corrected** | | **32,884** | **772** | **2,742** |
| Kept as v5 | Independent reads carry the v5 haplotype (difference specific to v6) | 374 | 123 | 214 |
| Kept as v5 | Mt4.0 carries the v5 haplotype | 293 | 98 | 266 |
| Kept as v5 | The long reads of the v6 plant carry the v5 haplotype (error of the v6 assembly) | 34 | 6 | 10 |
| Kept as v5 | Unresolved: the evidence does not decide | 5,658 | 1,177 | 7,607 |
| Kept as v5 | Difference of 50 bp or more | 160 | 76 | – |

Compared with release 1: 5,437 of its corrections are withdrawn (701 because the reads,
Mt4.0 or the long reads of the v6 plant carry the v5 base, 4,736 because the evidence does not decide
them),
and 4,045 corrections are new (2,347 differences that release 1 kept, 1,698 found in the
second alignment).

Per site: `evidence/v5_v6_differences_with_evidence_and_decisions.tsv.gz`. As VCF on published v5 coordinates:
`evidence/corrections_v5_coordinates.vcf.gz` (bgzip, with tabix index; the `EVID` tag gives the evidence: `reads`,
`Mt4.0`, `class_rule` or `long_reads`). The differences that were **not** applied are in
`evidence/differences_not_applied_v5_coordinates.vcf.gz`, each with the reason, the support of its class and the
verdict of the long reads, so that they can be tested with other data. 1,480 of them carry the flag `LRC`
(candidates of the long-read rule): length differences of repeats at which the long reads carry the v6 sequence
clearly and nothing speaks against a correction, but whose class is one in which more than one difference in ten is
real (106 repeats of 2-bp units of 3–19 copies, 650 of 20–29 copies, 254 additions of
several bases to a homopolymer) or one that no read tests (427 repeats of 30 copies and more,
42 homopolymers of 30 bp and more). About 75 % of them are expected to be v5 errors.
They do not overlap the corrections, so they can be applied together with them by anyone who prefers the more
probable allele at these sites; this release does not apply them.

**If you want only the corrections with evidence that is independent of v6** (91 % rest on
independent reads or Mt4.0; 6 % on class rules): leave out the VCF records tagged `long_reads`
(`bcftools view -e 'INFO/EVID~"long_reads"'`) and apply the rest to the published v5. The coordinates of that genome
differ from those of this bundle, so the annotation and chain files of the bundle do not fit it.

## Which file for which job

| Job | Files |
|---|---|
| Align reads (STAR, HISAT2, minimap2) | `genome/MtrunA17r5.0c2.genome.fa.gz`, with `annotation/MtrunA17r5.0c2.counting.gtf.gz` for splice junctions |
| Count reads per gene, bulk RNA-seq (featureCounts, HTSeq) | `annotation/MtrunA17r5.0c2.counting.gtf.gz` |
| Salmon or kallisto | `sequences/MtrunA17r5.0c2.transcripts.fa.gz` (the genome as decoys), `tables/tx2gene.tsv` |
| Single-cell or single-nucleus (Cell Ranger, STARsolo, alevin-fry) | `annotation/MtrunA17r5.0c2.scRNA.gtf.gz` |
| **Re-count BAM files already aligned to the published v5** | `annotation/original_v5_coordinates/MtrunA17r5.0c2_on_MtrunA17r5.0.counting.gtf.gz` (or `.scRNA.gtf.gz`): the same genes on the original coordinates |
| **Translate an r1.9 count matrix or gene list** | `tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv`; sum the pieces of merged genes |
| **Translate results made on release 1** | genes: `tables/id_map_release1_to_MtrunA17r5.0c2.tsv`; coordinates: `genome/MtrunA17r5.0c_release1_to_MtrunA17r5.0c2.chain.gz` |
| Move coordinates (peaks, variants, BED) between published v5 and this genome | `genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz` and the reverse chain (UCSC liftOver, CrossMap) |
| Annotate results | `tables/gene_annotation.tsv.gz` (simple), `tables/MtrunA17r5.0c2_gene_table.{tsv.gz,xlsx}` (every column) |
| GO enrichment | `tables/gene2go.tsv` (clusterProfiler), `tables/gene2go.topgo.txt` (topGO) |
| Orthology, InterProScan, BLAST | `sequences/MtrunA17r5.0c2.proteins.primary.faa.gz` (one protein per protein-coding gene) |
| TF panels, DAP-seq | `tables/transcription_factors.tsv` |
| Move to the T2T v6.0 genome | `tables/v5_to_v6.tsv` (keyed by r1.9 IDs) |
| Genome browser (IGV, JBrowse) | `genome/MtrunA17r5.0c2.genome.fa.gz` with `annotation/MtrunA17r5.0c2.gff3.gz` |
| Why was a gene or base changed? | `evidence/` (index in `ISSUES_REPORT.md` section 6) |

## Contents

```
README.md                    this file
ISSUES_REPORT.md             every issue found in v5/r1.9: evidence, detection, scale, fix
AUDIT_REPORT.md              the audit of release 1, what release 2 changed, and the review of release 2
NCBI_COMPARISON.md           did the NCBI release of this assembly already fix these issues?
review/                      the reports of the two independent reviewers of release 2, and what was done
md5sums.txt
genome/
  MtrunA17r5.0c2.genome.fa.gz              8 chromosomes, 32 unplaced contigs (10 hard-masked), chloroplast, mitochondrion
  MtrunA17r5.0c2.genome.chrom.sizes
  MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz  published v5 -> this genome (UCSC chain)
  MtrunA17r5.0c2_to_MtrunA17r5.0.chain.gz  this genome -> published v5
  MtrunA17r5.0c_release1_to_MtrunA17r5.0c2.chain.gz   release 1 -> this genome
  masked_redundant_contigs.bed            the 10 hard-masked contigs
  per_sequence_lengths.tsv                length of every sequence in the published v5 and here
annotation/
  MtrunA17r5.0c2.gff3.gz                   genes, transcripts, exons, CDS, UTRs; gene attributes listed below
  MtrunA17r5.0c2.all.gtf.gz                every gene (51,883) and transcript (70,834)
  MtrunA17r5.0c2.counting.gtf.gz           bulk RNA-seq: 51,595 genes (same-strand overlaps resolved)
  MtrunA17r5.0c2.scRNA.gtf.gz              single-cell: the counting GTF without tRNA, rRNA, miRNA precursors (49,430 genes)
  counting_gtf_excluded.tsv               the 288 genes left out of the counting GTF, and why
  original_v5_coordinates/                the same annotation on the PUBLISHED v5 genome (GFF3, counting and scRNA GTFs)
sequences/                                gffread, from the counting GTF (IDs match it)
  MtrunA17r5.0c2.transcripts.fa.gz         70,546 transcripts
  MtrunA17r5.0c2.cds.fa.gz                 52,898 CDS of protein-coding genes (all transcripts)
  MtrunA17r5.0c2.proteins.faa.gz           their proteins
  MtrunA17r5.0c2.proteins.primary.faa.gz   one protein per protein-coding gene (33,952)
tables/
  gene_annotation.tsv.gz                  one row per gene, simple columns
  MtrunA17r5.0c2_gene_table.tsv.gz / .xlsx every column; sheets All genes, Changed genes, Transcription factors
  tx2gene.tsv, gene2go.tsv, gene2go.topgo.txt, transcription_factors.tsv
  id_map_r1.9_to_MtrunA17r5.0c2.tsv        every r1.9 gene -> its gene here and its fate
  id_map_release1_to_MtrunA17r5.0c2.tsv    every gene of release 1 -> its gene here and what changed
  v5_to_v6.tsv                            every r1.9 gene -> A17 T2T v6.0 gene(s)
evidence/                                 the record behind every change; index in ISSUES_REPORT.md section 6
```

## The three GTFs

| gene_biotype | all GTF | counting GTF | scRNA GTF |
|---|---:|---:|---:|
| protein_coding | 33,954 | 33,952 | 33,952 |
| lncRNA_candidate | 3,123 | 3,122 | 3,122 |
| unsupported_orf | 2,488 | 2,488 | 2,488 |
| pseudogene | 1,887 | 1,886 | 1,886 |
| gene_fragment | 1,555 | 1,555 | 1,555 |
| transposable_element | 556 | 556 | 556 |
| lncRNA | 252 | 252 | 252 |
| ncRNA (r1.9 EuGene non-coding RNA) | 5,629 | 5,619 | 5,619 |
| miRNA (precursor) | 1,404 | 1,147 | – |
| tRNA | 973 | 958 | – |
| rRNA | 62 | 60 | – |

- **Counting GTF.** featureCounts, HTSeq, Cell Ranger and STARsolo discard a read that falls on exons of two genes on the
  same strand. The counting GTF therefore leaves out a gene whose exons overlap a higher-priority gene on the same strand
  by ≥ 20 % (≥ 50 % between two protein-coding genes). The priority order is protein_coding > other classes > small RNAs.
  The 288 genes left out are mostly miRNA precursors and tRNAs inside another gene's exon.
- **scRNA GTF.** This is the counting GTF without the small RNAs. Unlike the usual "protein-coding only" practice, it keeps
  the reclassified genes: lncRNA candidates, unsupported ORFs, pseudogenes, fragments and transposons. They were
  protein-coding genes in r1.9, and many are expressed. Filter on `gene_class` downstream if you want a strict set.
- **gene_biotype vs gene_class.** In the GTFs, `gene_biotype` = `gene_class`, except that the r1.9 small RNAs keep their
  r1.9 type (miRNA, tRNA, rRNA).

## Gene classes

`gene_class` is this project's call of what a gene model is. It starts from the assessment made for the v6 gene set
and is overruled by independent evidence (`ISSUES_REPORT.md` section 3.4). Of the 44,594 genes that r1.9 calls
protein-coding:

| Class | r1.9 genes | Meaning |
|---|---:|---|
| protein_coding | 34,959 | Kept as protein-coding (own model, merged gene, or replaced model) |
| lncRNA_candidate | 3,102 | Transcribed on its own strand, ORF under 100 aa, no evidence of coding |
| unsupported_orf | 2,488 | ORF without coding evidence: no transcript evidence on its own strand, or 100 aa and longer |
| pseudogene | 1,887 | Reading frame disabled relative to a homolog, or not intact on the corrected sequence |
| gene_fragment | 1,555 | Piece of a gene: covers less than 30 % of the closest protein |
| transposable_element | 556 | Transposon protein (domains and homologs), not a host gene |
| removed | 47 | On a masked duplicate contig (the chromosome copy remains) |

Columns that say how sure a call is: `transcript_evidence`, `independent_coding_evidence` (an intact RefSeq model in the
same frame, or full-length homologs in other legumes), `inrae_curator_model` and `gene_model_flag`.

## IDs

- **r1.9 genes keep their IDs** (`MtrunA17_Chr1g0146101`). Their r1.9 transcript keeps its INRAE ID
  (`mRNA:MtrunA17Chr1g0146101`); added isoforms are `<gene_id>.2`, `.3`, …
- **Merged genes** keep the ID of the piece holding the start codon. The other pieces are "merged into <ID>" in
  `tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv` and listed in the `merged_from` attribute. A curated name stays with its own
  ID; the names of all pieces are in `merged_curated_names`.
- **Replaced and re-fitted models** keep the v5 gene ID.
- **New genes** are `MtrunA17c_<Chr>g<6 digits>`. A gene that was new in release 1 keeps its release-1 ID. Their v6 gene
  is in `v6_gene_ids`.
- **Removed:** 53 genes on the masked contigs are removed. `tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv` names the chromosomal
  copy of each where one is annotated.
- **`gene_name`** is the curated symbol (MtNIN, …) when there is one, otherwise the gene ID. Use `gene_id` as the key.
- **Organelle genes for QC** start with `MtrunA17_CPg` (chloroplast) or `MtrunA17_MTg` (mitochondrion).

`gene_source` says where the model comes from:

| gene_source | Genes | Model |
|---|---:|---|
| `r1.9` | 49,755 | The INRAE model, lifted to the corrected sequence |
| `r1.9_merged_v6model` | 1,285 | Merged split gene; model from the v6 annotation |
| `r1.9_merged_refseqmodel` | 32 | Merged split gene; model from NCBI RefSeq |
| `r1.9_v6model` | 83 | v5 gene ID; model replaced by the v6 model |
| `r1.9_refseqmodel` | 2 | v5 gene ID; model replaced by the RefSeq model |
| `r1.9_merged_readthrough` | 5 | Merged split gene; two INRAE models whose reading frames a sequence correction joins |
| `r1.9_cds_refit` | 4 | INRAE transcript; CDS re-fitted on the corrected sequence |
| `new_from_v6` | 717 | New gene, projected from the v6 annotation |

GFF3 gene attributes:
- **Identity:** `ID`, `Name`, `description`.
- **Class and origin:** `gene_class`, `r19_biotype`, `gene_source`, `change` (what changed relative to r1.9).
- **Labels:** `confidence`, `dna_binding_tf`, `tf_family`, `dapseq_recommendation`, `curated_name`, `gene_model_flag`.
- **Merges:** `merged_from`, `merge_support`, `merged_curated_names`.
- **Cross-references:** `v6_gene_ids`, `mt4_gene_ids`.

## Example commands

```bash
# STAR index and alignment (--sjdbOverhang = read length - 1)
gunzip -k genome/MtrunA17r5.0c2.genome.fa.gz annotation/MtrunA17r5.0c2.counting.gtf.gz
STAR --runMode genomeGenerate --runThreadN 8 --genomeDir star_v5c2 --genomeSAindexNbases 13 \
     --genomeFastaFiles genome/MtrunA17r5.0c2.genome.fa \
     --sjdbGTFfile annotation/MtrunA17r5.0c2.counting.gtf --sjdbOverhang 149

# gene counts: -s = strandedness (0 unstranded, 1 forward, 2 reverse; TruSeq/dUTP = 2)
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id -a annotation/MtrunA17r5.0c2.counting.gtf -o counts.txt *.bam

# BAMs aligned to the PUBLISHED v5: count the corrected gene set without re-aligning
zcat annotation/original_v5_coordinates/MtrunA17r5.0c2_on_MtrunA17r5.0.counting.gtf.gz > v5c2_on_v5.counting.gtf
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id -a v5c2_on_v5.counting.gtf -o counts_new_genes.txt old_v5/*.bam

# Salmon with the genome as decoys
zcat genome/MtrunA17r5.0c2.genome.fa.gz | grep '^>' | cut -c2- | cut -d' ' -f1 > decoys.txt
cat sequences/MtrunA17r5.0c2.transcripts.fa.gz genome/MtrunA17r5.0c2.genome.fa.gz > gentrome.fa.gz
salmon index -t gentrome.fa.gz -d decoys.txt -i salmon_v5c2 -p 8

# 10x Cell Ranger reference (STARsolo: build the STAR index with the scRNA GTF)
gunzip -k annotation/MtrunA17r5.0c2.scRNA.gtf.gz
cellranger mkref --genome=MtrunA17r5.0c2 --fasta=genome/MtrunA17r5.0c2.genome.fa \
     --genes=annotation/MtrunA17r5.0c2.scRNA.gtf --nthreads=8

# coordinates from the published v5 to this genome (BED, VCF, ...)
liftOver peaks_v5.bed genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz peaks_v5c2.bed unmapped.bed
CrossMap vcf genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz calls_v5.vcf genome/MtrunA17r5.0c2.genome.fa calls_v5c2.vcf

# the corrections with standard tools
tabix evidence/corrections_v5_coordinates.vcf.gz MtrunA17Chr1:1-1000000
bcftools view -i 'INFO/EVID="reads"' evidence/corrections_v5_coordinates.vcf.gz | grep -vc '^#'
bcftools view -i 'INFO/EVID~"long_reads"' evidence/corrections_v5_coordinates.vcf.gz | grep -vc '^#'   # long-read rule

# the candidates of the long-read rule that were NOT applied (see above)
zcat evidence/differences_not_applied_v5_coordinates.vcf.gz | awk '/^#/ || $8 ~ /(^|;)LRC(;|$)/' | bgzip > candidates.vcf.gz
```

```r
# an r1.9 count matrix (rows = r1.9 gene IDs) -> genes of this release, summing merged pieces
idm <- read.delim("tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv")
new_id <- idm$v5c_gene_id[match(rownames(counts_r19), idm$r19_gene_id)]
keep <- !is.na(new_id) & new_id != ""
counts_new <- rowsum(counts_r19[keep, ], new_id[keep])     # genes removed on masked contigs drop out
# new genes have no r1.9 counts: re-count (see above) to get them

ann <- read.delim("tables/gene_annotation.tsv.gz", quote = "")
txi <- tximport::tximport(files, type = "salmon", tx2gene = read.delim("tables/tx2gene.tsv"))
g2g <- topGO::readMappings("tables/gene2go.topgo.txt")
```

## Should existing results be redone?

**Results on the published v5.** These checks were made on the same 7 RNA-seq libraries aligned to v5 and to this
genome (`evidence/validation_rnaseq.tsv`).
- **Mapping:** 99.23 % of read pairs map (published v5: 99.23 %). 87.64 % are
  assigned to genes, against 87.15 % on v5 + r1.9.
- **Per-gene counts:** counts of genes whose model is unchanged agree (0.07 % differ more than 2-fold).
- **Differential expression:** the DE genes of a root time course overlap with a Jaccard index of 0.970
  (log2FC r = 0.9999 for the shared genes).
- **Gene-level results translate.** Gene-level counts and differential expression on v5 therefore translate almost
  one-to-one through `id_map_r1.9_to_MtrunA17r5.0c2.tsv`. The genes that change are the merged split genes, the replaced
  and re-fitted models and the new genes, each listed in `evidence/`.
- **Re-count without re-aligning.** To use the improved gene set on data already aligned to v5, re-count the existing BAM
  files with the GTF in `annotation/original_v5_coordinates/`. 186 transcripts taken from v6 or RefSeq
  models use bases that exist only in the corrected sequence; on the original coordinates they have exons but no CDS
  (`v5_cds_note`). Their exons are still right for counting.
- **Re-align** when the question depends on base-level sequence: variant calling, allele-specific expression, CRISPR guides,
  primers. Re-align also for organelle reads (MAPQ of NUPT/NUMT reads), or for reads near the masked contigs.

**Results on release 1.** The coordinates differ (5,437 corrections withdrawn, 4,045 added), so
alignments to release 1 should be redone or lifted with the release-1 chain. Gene-level tables translate through
`tables/id_map_release1_to_MtrunA17r5.0c2.tsv`: 47,871 of the 51,768 genes of release 1 are unchanged in ID,
class and description; 3,613 change class, 147 merges are undone, and 56 IDs are gone.

## Rebuilding the genome from the published v5

The corrected genome is exactly the published `MtrunA17r5.0-20161119-ANR.genome.fasta` plus
`evidence/corrections_v5_coordinates.vcf.gz` plus `genome/masked_redundant_contigs.bed`. The repository script
`pipeline/v5c/C9_validate.py rebuild` rebuilds it from those three files and checks every sequence
(`evidence/validation_rebuild.tsv`). The VCF is sorted, bgzip-compressed and indexed; records whose ranges touch are
merged into one record, so the records never overlap.

## Caveats

- **Coordinates.** Positions here differ from published v5 positions by up to 7.0 kb, and from release-1
  positions as well. Never mix coordinate systems; use the chain files.
- **Sequence still as in v5.** The centromeric gaps, collapsed repeats and rDNA array of v5 are kept. So are the
  14,442 unresolved differences from v6: single-base differences in multi-copy sequence, deletions in
  repeats, clusters of differences in multi-copy sequence, and length differences of the longest homopolymers and of
  dinucleotide repeats. Many are v5 errors, but the evidence does not decide them; the long reads of the v6 plant
  carry the v6 sequence at 10,602 of them (`LR=v6` in the VCF of the differences that were not applied). For
  centromeres, satellites and repeat-array copy number, use the T2T v6.0 assembly.
- **Corrections by the long-read rule** (967, 3 % of all corrections) make v5 identical
  to the plant that was sequenced for v6. That plant is not the plant of v5: where independent reads can tell, it
  differs from the other A17 plants at 470 of the places that independent reads decide. The rule is applied
  only in classes where such differences are rare, but about 3 of its
  223 sites are expected to be real differences rather than v5 errors. No repeat of 2-bp units is
  corrected by a rule: a microsatellite length in this genome differs from the published v5 only where independent
  reads or Mt4.0 carry the other length at the site.
- **Gene classes are evidence-based calls, not proofs.** `lncRNA_candidate` and `unsupported_orf` mean "no evidence of
  coding was found", not "shown to be non-coding". A pseudogene made by a correction (92 genes) means "the
  published reading frame is not intact on the corrected sequence and no replacement model was valid"; the flag gives
  the evidence of the corrections involved.
- **Merged genes.** 1,037 of the 1,322 merges have independent support (RefSeq, Mt4.0, a homolog
  or RNA-seq across the join) and nothing against them. 115 rest on the v6 model alone, 159
  have one line of evidence against them, and 11 were not assessed (`merge_support` says which).
  NCBI's annotation has one model across all pieces of 1,159 of them (`evidence/ncbi_split_genes.tsv`).
- **Non-coding classes keep their CDS lines.** Genes of the classes `lncRNA_candidate`, `unsupported_orf`,
  `gene_fragment` and `transposable_element` keep the mRNA and CDS features of r1.9 in the GFF3. A tool that
  extracts every CDS from the GFF3 will translate them too. The files in `sequences/` hold protein-coding genes only.
- **GO terms** are the INRAE r1.9 terms, carried to merged and replaced genes from their v5 pieces, with the TF term
  GO:0003700 following this project's TF calls. New genes have none. 36,220 genes have GO terms. The files hold
  direct annotations: topGO handles parent terms itself; for clusterProfiler, add the ancestors from GO.db.
- **Organelle reads** still multi-map partly between the organelle genomes and the remaining NUPT/NUMT copies. Use the
  organelle genes for QC, not for quantification.
