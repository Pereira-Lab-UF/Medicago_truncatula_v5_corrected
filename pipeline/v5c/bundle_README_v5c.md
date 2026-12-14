# {{name}}: the corrected *Medicago truncatula* A17 v5 genome and annotation, release 2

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

**This is the third build of release 2** ({{build_date}}). It replaces the first two builds (12 November 2026). The
second build had added the PacBio HiFi reads of the v6 plant as evidence and a rule that uses them. This build adds a
sixth read set, the reads of a Hi-C library of A17 at {{cov_LZU_r}}-fold, which decides at the site many differences
that the second build had left to rules or unresolved: {{n_corr_reads}} of the {{n_corr}} corrections now rest on
reads at the site ({{corr_reads_pct}} %; 62 % before). {{sb_corr_kept}} corrections of the second build are withdrawn
and {{sb_kept_corr}} are new (`ISSUES_REPORT.md`, section 10). Coordinates differ between the builds: do not mix
their files.

- **`ISSUES_REPORT.md`** explains each issue of v5 and r1.9: the evidence, how it was detected, its scale and the fix.
- **`AUDIT_REPORT.md`** is the audit of release 1, with a closing section on what release 2 changed and on the
  independent review of release 2 (the two reviewer reports are in `review/`).
- **`NCBI_COMPARISON.md`** answers whether the NCBI release of the same assembly already had these fixes. In brief:
  NCBI's sequence is the published one, so no sequence error is fixed there; NCBI's own annotation already avoids
  most of the annotation problems of r1.9.
- **`evidence/`** holds the record behind every change.
- Built by `pipeline/v5c/run_v5c.sh` in `Pereira-Lab-UF/Medicago_truncatula_v5_corrected`, on {{build_date}}.
- Check the files with `md5sum -c md5sums.txt`.

## What is different from the published v5

| | Published v5 (MtrunA17r5.0-ANR, r1.9) | This bundle ({{name}}) |
|---|---|---|
| **Sequence** | {{v5_bp}} bp | {{new_bp}} bp. **{{n_corr}} corrections**: {{n_ins}} insertions ({{ins_bp}} bp), {{n_del}} deletions ({{del_bp}} bp) and {{n_snv}} single-base changes. Chromosomes are {{chr_min_kb}}–{{chr_max_kb}} kb longer |
| **Unplaced contigs** | 32, of which 10 duplicate chromosome sequence, so reads multi-map | The 10 duplicates are **hard-masked** (N); names and lengths kept |
| **Genes** | 52,689, all with one transcript | **{{n_genes}}** genes, **{{n_tx}}** transcripts |
| **Split genes** | – | **{{n_merged_genes}} merged genes** replace {{n_merged_pieces}} r1.9 genes; each merge carries its evidence tier (`merge_support`) |
| **Models that do not fit the corrected sequence** | – | {{n_disrupted}} r1.9 coding sequences lose their reading frame at a correction: {{n_dis_v6}} replaced by the v6 model, {{n_dis_refseq}} by the RefSeq model, {{n_dis_refit}} re-fitted, {{n_dis_merged}} merged with a neighbour, {{n_dis_pseudo}} left as pseudogenes with a flag |
| **Missing genes** | – | **{{n_new}} new genes**: {{n_new_pc}} protein-coding, {{n_new_lnc}} lncRNA, {{n_new_lncc}} lncRNA candidates (IDs `MtrunA17c_…`); {{n_reannot}} ncRNAs re-annotated as coding |
| **Coding status** | 44,594 "protein-coding" genes | `gene_class` on every gene: {{classes_inline}} |
| **Isoforms** | none | **{{n_isoforms}}** transcript-supported isoforms on {{n_iso_genes}} genes |
| **Descriptions** | INRAE r1.9 (names from automatic tools; many TF labels wrong) | Evidence-based, expert-reviewed descriptions, TF calls and DAP-seq advice |

**Not changed**, by design (`ISSUES_REPORT.md` section 4):
- the centromeric gaps, collapsed tandem copies and the rDNA array;
- differences of 50 bp or more (copy-number differences of repeats);
- {{n_unresolved}} differences between v5 and v6 that the evidence does not decide (they are listed, with what is
  known about each);
- the arrangement of the chr4/chr8 arms: v5 carries the reciprocal translocation known in A17, and reads of all
  {{n_read_sets}} A17 read sets cross its junctions (`evidence/read_test_chr4_chr8_junctions.tsv`).

## How each base change is supported

{{n_diff}} differences between v5 and v6 were examined: {{n_first}} in sequence that aligns one-to-one at less than 0.1 %
divergence, and {{n_ext}} more in sequence that only aligned cleanly after the first round of corrections. Each was
decided in this order (`pipeline/v5c/C2_select.py` has the exact rules; `evidence/class_rule_support.tsv` and
`evidence/long_read_rule_support.tsv` the numbers behind each rule):

1. **Reads.** Illumina reads of genomic DNA of {{n_read_sets}} A17 read sets (five whole-genome sets and the reads of a
   Hi-C library), searched for exact probes of the v5 and of the v6 haplotype. Where they carry the v6 haplotype, v5
   is corrected; where they carry the v5 haplotype, v5 is kept and the difference is specific to v6; where they
   carry both, or the read sets disagree, nothing is changed. In homopolymers and tandem repeats, where reads are
   themselves often a base or a unit short or long, the call is a likelihood ratio with rates measured on control
   repeats. Genome coverage used: {{read_sets_text}}.
   Where one of the two probes is not unique, a presence test is used instead ({{n_c_R2}} + {{n_c_R3}} corrections),
   and only where v5 holds more copies of its haplotype than v6 does or the v5 haplotype is absent from the reads.
2. **Mt4.0**, the earlier A17 assembly (Sanger and short reads), where the reads do not decide: by exact probes, or,
   where a probe is not unique, by the allele of the one Mt4.0 copy that unique sequence places at the locus
   ({{n_c_M2}} of the corrections on Mt4.0).
3. **Class rules**, for differences that neither decides: a class of differences (for example "v6 has one more base in
   a homopolymer of 8–11 bp") is corrected only when at least 90 % of its members that the reads do decide are v5
   errors (at least 20 members, lower 95 % confidence bound at least 80 %). Classes below that stay as in v5. A rule
   is not applied where something at the site speaks against it: reads that lean to v5, a copy of the v5 haplotype
   elsewhere in v6, a difference of 50 bp or more close by, or high-copy sequence.
4. **Long reads of the v6 plant, and the long-read rule.** The PacBio HiFi reads from which v6 was assembled
   ({{lr_cov}}-fold) were searched for both haplotypes of every difference, with each read placed at its locus by
   unique sequence next to it.{{genotype_short}} They show what the v6 plant carries: the v6 haplotype at {{lr_v6}} of {{lr_targets}}
   clusters of differences, and the v5 haplotype at {{lr_v5}} (errors of v6; v5 is kept there). A v6 haplotype in
   these reads is an error of v5 or a real difference between the two plants. So a difference that reads and Mt4.0
   do not decide is corrected on the long reads only when it belongs to a class in which at least 90 % of the members
   that independent reads decide are v5 errors (for example a cluster of several differences: {{lrs_cl_pct}} %).
   Classes below that are not corrected in this way: repeats of 2-bp units ({{lrs_dinuc_pct}} % at 3–19 copies,
   {{lrs_dinuc20_pct}} % at 20–29: the longer the repeat, the more often the v6 plant really differs), and
   single-base differences ({{lrs_snv_pct}} %). Nor are classes that no read tests: homopolymers and repeats of 30
   units and more.
   **About {{lr_expected_wrong}} of the {{lr_corr_sites}} sites corrected by this rule ({{lr_expected_wrong_pct}} %)
   are expected to be such real differences** (`ISSUES_REPORT.md` section 2.1): at these sites v5 was right for its
   plant and now carries the sequence of the v6 plant.
5. **Re-alignment check.** After a first pass, v6 was aligned to the corrected genome. Corrections made without a
   direct comparison of two unique haplotypes in independent reads or Mt4.0 were withdrawn when the alignment did not
   confirm them: a difference remained within 3 bp, no alignment covered the site, or more than one did
   ({{n_veto_final}} differences).

| Decision | Evidence | Insertions in v6 | Deletions in v6 | Single-base |
|---|---|---:|---:|---:|
{{table_decisions}}

Compared with release 1: {{n_withdrawn}} of its corrections are withdrawn ({{n_withdrawn_evid}} because the reads,
Mt4.0 or the long reads of the v6 plant carry the v5 base, {{n_withdrawn_unres}} because the evidence does not decide
them),
and {{n_newly}} corrections are new ({{n_newly_first}} differences that release 1 kept, {{n_newly_ext}} found in the
second alignment).

Per site: `evidence/v5_v6_differences_with_evidence_and_decisions.tsv.gz`. As VCF on published v5 coordinates:
`evidence/corrections_v5_coordinates.vcf.gz` (bgzip, with tabix index; the `EVID` tag gives the evidence: `reads`,
`Mt4.0`, `class_rule` or `long_reads`). The differences that were **not** applied are in
`evidence/differences_not_applied_v5_coordinates.vcf.gz`, each with the reason, the support of its class and the
verdict of the long reads, so that they can be tested with other data. {{n_lrc}} of them carry the flag `LRC`
(candidates of the long-read rule): length differences of repeats at which the long reads carry the v6 sequence
clearly and nothing speaks against a correction, but whose class is one in which more than one difference in ten is
real ({{lrc_di3_n}} repeats of 2-bp units of 3–19 copies, {{lrc_di20_n}} of 20–29 copies, {{lrc_hpm_n}} additions of
several bases to a homopolymer) or one that no read tests ({{lrc_di30_n}} repeats of 30 copies and more,
{{lrc_hp30_n}} homopolymers of 30 bp and more). About {{lrc_expected_pct}} % of them are expected to be v5 errors.
They do not overlap the corrections, so they can be applied together with them by anyone who prefers the more
probable allele at these sites; this release does not apply them.

**If you want only the corrections with evidence that is independent of v6** ({{pct_corr_direct}} % rest on
independent reads or Mt4.0; {{pct_corr_rule}} % on class rules): leave out the VCF records tagged `long_reads`
(`bcftools view -e 'INFO/EVID~"long_reads"'`) and apply the rest to the published v5. The coordinates of that genome
differ from those of this bundle, so the annotation and chain files of the bundle do not fit it.

## Which file for which job

| Job | Files |
|---|---|
| Align reads (STAR, HISAT2, minimap2) | `genome/{{name}}.genome.fa.gz`, with `annotation/{{name}}.counting.gtf.gz` for splice junctions |
| Count reads per gene, bulk RNA-seq (featureCounts, HTSeq) | `annotation/{{name}}.counting.gtf.gz` |
| Salmon or kallisto | `sequences/{{name}}.transcripts.fa.gz` (the genome as decoys), `tables/tx2gene.tsv` |
| Single-cell or single-nucleus (Cell Ranger, STARsolo, alevin-fry) | `annotation/{{name}}.scRNA.gtf.gz` |
| **Re-count BAM files already aligned to the published v5** | `annotation/original_v5_coordinates/{{name}}_on_MtrunA17r5.0.counting.gtf.gz` (or `.scRNA.gtf.gz`): the same genes on the original coordinates |
| **Translate an r1.9 count matrix or gene list** | `tables/id_map_r1.9_to_{{name}}.tsv`; sum the pieces of merged genes |
| **Translate results made on release 1** | genes: `tables/id_map_release1_to_{{name}}.tsv`; coordinates: `genome/MtrunA17r5.0c_release1_to_{{name}}.chain.gz` |
| Move coordinates (peaks, variants, BED) between published v5 and this genome | `genome/MtrunA17r5.0_to_{{name}}.chain.gz` and the reverse chain (UCSC liftOver, CrossMap) |
| Annotate results | `tables/gene_annotation.tsv.gz` (simple), `tables/{{name}}_gene_table.{tsv.gz,xlsx}` (every column) |
| GO enrichment | `tables/gene2go.tsv` (clusterProfiler), `tables/gene2go.topgo.txt` (topGO) |
| Orthology, InterProScan, BLAST | `sequences/{{name}}.proteins.primary.faa.gz` (one protein per protein-coding gene) |
| TF panels, DAP-seq | `tables/transcription_factors.tsv` |
| Move to the T2T v6.0 genome | `tables/v5_to_v6.tsv` (keyed by r1.9 IDs) |
| Genome browser (IGV, JBrowse) | `genome/{{name}}.genome.fa.gz` with `annotation/{{name}}.gff3.gz` |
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
  {{name}}.genome.fa.gz              8 chromosomes, 32 unplaced contigs (10 hard-masked), chloroplast, mitochondrion
  {{name}}.genome.chrom.sizes
  MtrunA17r5.0_to_{{name}}.chain.gz  published v5 -> this genome (UCSC chain)
  {{name}}_to_MtrunA17r5.0.chain.gz  this genome -> published v5
  MtrunA17r5.0c_release1_to_{{name}}.chain.gz   release 1 -> this genome
  masked_redundant_contigs.bed            the 10 hard-masked contigs
  per_sequence_lengths.tsv                length of every sequence in the published v5 and here
annotation/
  {{name}}.gff3.gz                   genes, transcripts, exons, CDS, UTRs; gene attributes listed below
  {{name}}.all.gtf.gz                every gene ({{n_genes}}) and transcript ({{n_tx}})
  {{name}}.counting.gtf.gz           bulk RNA-seq: {{n_counting}} genes (same-strand overlaps resolved)
  {{name}}.scRNA.gtf.gz              single-cell: the counting GTF without tRNA, rRNA, miRNA precursors ({{n_scrna}} genes)
  counting_gtf_excluded.tsv               the {{n_excluded}} genes left out of the counting GTF, and why
  original_v5_coordinates/                the same annotation on the PUBLISHED v5 genome (GFF3, counting and scRNA GTFs)
sequences/                                gffread, from the counting GTF (IDs match it)
  {{name}}.transcripts.fa.gz         {{n_seq_tx}} transcripts
  {{name}}.cds.fa.gz                 {{n_seq_cds}} CDS of protein-coding genes (all transcripts)
  {{name}}.proteins.faa.gz           their proteins
  {{name}}.proteins.primary.faa.gz   one protein per protein-coding gene ({{n_seq_primary}})
tables/
  gene_annotation.tsv.gz                  one row per gene, simple columns
  {{name}}_gene_table.tsv.gz / .xlsx every column; sheets All genes, Changed genes, Transcription factors
  tx2gene.tsv, gene2go.tsv, gene2go.topgo.txt, transcription_factors.tsv
  id_map_r1.9_to_{{name}}.tsv        every r1.9 gene -> its gene here and its fate
  id_map_release1_to_{{name}}.tsv    every gene of release 1 -> its gene here and what changed
  v5_to_v6.tsv                            every r1.9 gene -> A17 T2T v6.0 gene(s)
evidence/                                 the record behind every change; index in ISSUES_REPORT.md section 6
```

## The three GTFs

| gene_biotype | all GTF | counting GTF | scRNA GTF |
|---|---:|---:|---:|
{{table_gtf}}

- **Counting GTF.** featureCounts, HTSeq, Cell Ranger and STARsolo discard a read that falls on exons of two genes on the
  same strand. The counting GTF therefore leaves out a gene whose exons overlap a higher-priority gene on the same strand
  by ≥ 20 % (≥ 50 % between two protein-coding genes). The priority order is protein_coding > other classes > small RNAs.
  The {{n_excluded}} genes left out are mostly miRNA precursors and tRNAs inside another gene's exon.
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
{{table_r19_classes}}

Columns that say how sure a call is: `transcript_evidence`, `independent_coding_evidence` (an intact RefSeq model in the
same frame, or full-length homologs in other legumes), `inrae_curator_model` and `gene_model_flag`.

## IDs

- **r1.9 genes keep their IDs** (`MtrunA17_Chr1g0146101`). Their r1.9 transcript keeps its INRAE ID
  (`mRNA:MtrunA17Chr1g0146101`); added isoforms are `<gene_id>.2`, `.3`, …
- **Merged genes** keep the ID of the piece holding the start codon. The other pieces are "merged into <ID>" in
  `tables/id_map_r1.9_to_{{name}}.tsv` and listed in the `merged_from` attribute. A curated name stays with its own
  ID; the names of all pieces are in `merged_curated_names`.
- **Replaced and re-fitted models** keep the v5 gene ID.
- **New genes** are `MtrunA17c_<Chr>g<6 digits>`. A gene that was new in release 1 keeps its release-1 ID. Their v6 gene
  is in `v6_gene_ids`.
- **Removed:** 53 genes on the masked contigs are removed. `tables/id_map_r1.9_to_{{name}}.tsv` names the chromosomal
  copy of each where one is annotated.
- **`gene_name`** is the curated symbol (MtNIN, …) when there is one, otherwise the gene ID. Use `gene_id` as the key.
- **Organelle genes for QC** start with `MtrunA17_CPg` (chloroplast) or `MtrunA17_MTg` (mitochondrion).

`gene_source` says where the model comes from:

| gene_source | Genes | Model |
|---|---:|---|
{{table_sources}}

GFF3 gene attributes:
- **Identity:** `ID`, `Name`, `description`.
- **Class and origin:** `gene_class`, `r19_biotype`, `gene_source`, `change` (what changed relative to r1.9).
- **Labels:** `confidence`, `dna_binding_tf`, `tf_family`, `dapseq_recommendation`, `curated_name`, `gene_model_flag`.
- **Merges:** `merged_from`, `merge_support`, `merged_curated_names`.
- **Cross-references:** `v6_gene_ids`, `mt4_gene_ids`.

## Example commands

```bash
# STAR index and alignment (--sjdbOverhang = read length - 1)
gunzip -k genome/{{name}}.genome.fa.gz annotation/{{name}}.counting.gtf.gz
STAR --runMode genomeGenerate --runThreadN 8 --genomeDir star_{{short}} --genomeSAindexNbases 13 \
     --genomeFastaFiles genome/{{name}}.genome.fa \
     --sjdbGTFfile annotation/{{name}}.counting.gtf --sjdbOverhang 149

# gene counts: -s = strandedness (0 unstranded, 1 forward, 2 reverse; TruSeq/dUTP = 2)
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id -a annotation/{{name}}.counting.gtf -o counts.txt *.bam

# BAMs aligned to the PUBLISHED v5: count the corrected gene set without re-aligning
zcat annotation/original_v5_coordinates/{{name}}_on_MtrunA17r5.0.counting.gtf.gz > {{short}}_on_v5.counting.gtf
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id -a {{short}}_on_v5.counting.gtf -o counts_new_genes.txt old_v5/*.bam

# Salmon with the genome as decoys
zcat genome/{{name}}.genome.fa.gz | grep '^>' | cut -c2- | cut -d' ' -f1 > decoys.txt
cat sequences/{{name}}.transcripts.fa.gz genome/{{name}}.genome.fa.gz > gentrome.fa.gz
salmon index -t gentrome.fa.gz -d decoys.txt -i salmon_{{short}} -p 8

# 10x Cell Ranger reference (STARsolo: build the STAR index with the scRNA GTF)
gunzip -k annotation/{{name}}.scRNA.gtf.gz
cellranger mkref --genome={{name}} --fasta=genome/{{name}}.genome.fa \
     --genes=annotation/{{name}}.scRNA.gtf --nthreads=8

# coordinates from the published v5 to this genome (BED, VCF, ...)
liftOver peaks_v5.bed genome/MtrunA17r5.0_to_{{name}}.chain.gz peaks_{{short}}.bed unmapped.bed
CrossMap vcf genome/MtrunA17r5.0_to_{{name}}.chain.gz calls_v5.vcf genome/{{name}}.genome.fa calls_{{short}}.vcf

# the corrections with standard tools
tabix evidence/corrections_v5_coordinates.vcf.gz MtrunA17Chr1:1-1000000
bcftools view -i 'INFO/EVID="reads"' evidence/corrections_v5_coordinates.vcf.gz | grep -vc '^#'
bcftools view -i 'INFO/EVID~"long_reads"' evidence/corrections_v5_coordinates.vcf.gz | grep -vc '^#'   # long-read rule

# the candidates of the long-read rule that were NOT applied (see above)
zcat evidence/differences_not_applied_v5_coordinates.vcf.gz | awk '/^#/ || $8 ~ /(^|;)LRC(;|$)/' | bgzip > candidates.vcf.gz
```

```r
# an r1.9 count matrix (rows = r1.9 gene IDs) -> genes of this release, summing merged pieces
idm <- read.delim("tables/id_map_r1.9_to_{{name}}.tsv")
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
- **Mapping:** {{rna_mapped_new}} % of read pairs map (published v5: {{rna_mapped_v5}} %). {{rna_assigned_new}} % are
  assigned to genes, against {{rna_assigned_v5}} % on v5 + r1.9.
- **Per-gene counts:** counts of genes whose model is unchanged agree ({{rna_unchanged_2x}} % differ more than 2-fold).
- **Differential expression:** the DE genes of a root time course overlap with a Jaccard index of {{rna_jaccard}}
  (log2FC r = {{rna_lfc_r}} for the shared genes).
- **Gene-level results translate.** Gene-level counts and differential expression on v5 therefore translate almost
  one-to-one through `id_map_r1.9_to_{{name}}.tsv`. The genes that change are the merged split genes, the replaced
  and re-fitted models and the new genes, each listed in `evidence/`.
- **Re-count without re-aligning.** To use the improved gene set on data already aligned to v5, re-count the existing BAM
  files with the GTF in `annotation/original_v5_coordinates/`. {{n_backlift_nocds}} transcripts taken from v6 or RefSeq
  models use bases that exist only in the corrected sequence; on the original coordinates they have exons but no CDS
  (`v5_cds_note`). Their exons are still right for counting.
- **Re-align** when the question depends on base-level sequence: variant calling, allele-specific expression, CRISPR guides,
  primers. Re-align also for organelle reads (MAPQ of NUPT/NUMT reads), or for reads near the masked contigs.

**Results on release 1.** The coordinates differ ({{n_withdrawn}} corrections withdrawn, {{n_newly}} added), so
alignments to release 1 should be redone or lifted with the release-1 chain. Gene-level tables translate through
`tables/id_map_release1_to_{{name}}.tsv`: {{r1_same}} of the {{r1_genes}} genes of release 1 are unchanged in ID,
class and description; {{r1_class}} change class, {{r1_unmerged}} merges are undone, and {{r1_gone}} IDs are gone.

## Rebuilding the genome from the published v5

The corrected genome is exactly the published `MtrunA17r5.0-20161119-ANR.genome.fasta` plus
`evidence/corrections_v5_coordinates.vcf.gz` plus `genome/masked_redundant_contigs.bed`. The repository script
`pipeline/v5c/C9_validate.py rebuild` rebuilds it from those three files and checks every sequence
(`evidence/validation_rebuild.tsv`). The VCF is sorted, bgzip-compressed and indexed; records whose ranges touch are
merged into one record, so the records never overlap.

## Caveats

- **Coordinates.** Positions here differ from published v5 positions by up to {{chr_max_kb}} kb, and from release-1
  positions as well. Never mix coordinate systems; use the chain files.
- **Sequence still as in v5.** The centromeric gaps, collapsed repeats and rDNA array of v5 are kept. So are the
  {{n_unresolved}} unresolved differences from v6: single-base differences in multi-copy sequence, deletions in
  repeats, clusters of differences in multi-copy sequence, and length differences of the longest homopolymers and of
  dinucleotide repeats. Many are v5 errors, but the evidence does not decide them; the long reads of the v6 plant
  carry the v6 sequence at {{ur_lr_v6}} of them (`LR=v6` in the VCF of the differences that were not applied). For
  centromeres, satellites and repeat-array copy number, use the T2T v6.0 assembly.
- **Corrections by the long-read rule** ({{n_corr_hifi}}, {{pct_corr_hifi}} % of all corrections) make v5 identical
  to the plant that was sequenced for v6. That plant is not the plant of v5: where independent reads can tell, it
  differs from the other A17 plants at {{lr_r5_v6}} of the places that independent reads decide. The rule is applied
  only in classes where such differences are rare, but about {{lr_expected_wrong}} of its
  {{lr_corr_sites}} sites are expected to be real differences rather than v5 errors. No repeat of 2-bp units is
  corrected by a rule: a microsatellite length in this genome differs from the published v5 only where independent
  reads or Mt4.0 carry the other length at the site.
- **Gene classes are evidence-based calls, not proofs.** `lncRNA_candidate` and `unsupported_orf` mean "no evidence of
  coding was found", not "shown to be non-coding". A pseudogene made by a correction ({{n_dis_pseudo}} genes) means "the
  published reading frame is not intact on the corrected sequence and no replacement model was valid"; the flag gives
  the evidence of the corrections involved.
- **Merged genes.** {{n_merge_a}} of the {{n_merged_genes}} merges have independent support (RefSeq, Mt4.0, a homolog
  or RNA-seq across the join) and nothing against them. {{n_merge_a0}} rest on the v6 model alone, {{n_merge_against}}
  have one line of evidence against them, and {{n_merge_new}} were not assessed (`merge_support` says which).
  NCBI's annotation has one model across all pieces of {{s_all}} of them (`evidence/ncbi_split_genes.tsv`).
- **Non-coding classes keep their CDS lines.** Genes of the classes `lncRNA_candidate`, `unsupported_orf`,
  `gene_fragment` and `transposable_element` keep the mRNA and CDS features of r1.9 in the GFF3. A tool that
  extracts every CDS from the GFF3 will translate them too. The files in `sequences/` hold protein-coding genes only.
- **GO terms** are the INRAE r1.9 terms, carried to merged and replaced genes from their v5 pieces, with the TF term
  GO:0003700 following this project's TF calls. New genes have none. {{n_go}} genes have GO terms. The files hold
  direct annotations: topGO handles parent terms itself; for clusterProfiler, add the ancestors from GO.db.
- **Organelle reads** still multi-map partly between the organelle genomes and the remaining NUPT/NUMT copies. Use the
  organelle genes for QC, not for quantification.
