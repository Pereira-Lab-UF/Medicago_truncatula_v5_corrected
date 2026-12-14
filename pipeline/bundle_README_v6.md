# *Medicago truncatula* A17 T2T v6.0: files for downstream analysis

This bundle has what you need to analyse RNA-seq, single-cell and other data on the A17
telomere-to-telomere assembly. The assembly is Shen et al. 2025, *Mol. Plant* 18:1409–1412
(figshare doi:10.6084/m9.figshare.29665022, version 3).

The genes are the re-classified and re-labelled gene set from the repository
`Pereira-Lab-UF/Medicago_truncatula_v5_corrected`. That repository's `docs/T2T_METHODS.md` describes how it was built.

The bundle was made by `pipeline/make_bundle.py` (2026-10-22). Run `md5sum -c md5sums.txt` to
check the files.

## Which file for which job

| Job | Files |
|---|---|
| Align reads (STAR, HISAT2) | `genome/A17_T2T.v6.0.fa.gz` with `annotation/MtA17_T2T_v6.0.counting.gtf.gz`. Add the organelle add-on (below). |
| Count reads per gene, bulk RNA-seq (featureCounts, HTSeq) | `annotation/MtA17_T2T_v6.0.counting.gtf.gz` |
| Salmon or kallisto | `sequences/MtA17_T2T_v6.0.transcripts.fa.gz`; the genome as decoys; `tables/tx2gene.tsv` for tximport |
| Single-cell or single-nucleus (Cell Ranger, STARsolo, alevin-fry) | `annotation/MtA17_T2T_v6.0.scRNA.gtf.gz` |
| Annotate results (names, descriptions, classes, TFs, v5 IDs, Arabidopsis hits) | `tables/gene_annotation.tsv.gz` |
| GO enrichment | `tables/gene2go.tsv` (clusterProfiler), `tables/gene2go.topgo.txt` (topGO) |
| Orthology, InterProScan, BLAST | `sequences/MtA17_T2T_v6.0.proteins.primary.faa.gz` (one protein per gene) |
| TF panels, DAP-seq | `tables/transcription_factors.tsv` |
| Convert v5 (MtrunA17r5.0-ANR) gene IDs | `tables/v5_to_v6.tsv`; also `v5_gene_ids` in `gene_annotation.tsv.gz` |
| Genome browser (IGV, JBrowse) | `annotation/MtA17_T2T_v6.0.gff3.gz`, or `.all.gff3.gz` for every model |

## Contents

```
genome/
  A17_T2T.v6.0.fa.gz                 nuclear genome, 8 chromosomes (chr1-chr8), as published
  A17_T2T.v6.0.chrom.sizes           (uncompressed FASTA = figshare file 56630870, MD5 caf61140b8c26f819783436ed449c9a3)
  organelles_A17_v5_CP_MT.fa.gz      A17 chloroplast + mitochondrion from v5 (add-on, see below)
annotation/
  MtA17_T2T_v6.0.gff3.gz             protein_coding + lncRNA + ncRNA genes (41,598), full attributes
  MtA17_T2T_v6.0.all.gff3.gz         every model (65,040 genes), each with its gene_class
  MtA17_T2T_v6.0.all.gtf.gz          every model (65,040 genes, 95,821 transcripts); for reference, not for counting
  MtA17_T2T_v6.0.counting.gtf.gz     bulk RNA-seq: 63,244 non-redundant genes, 93,683 transcripts
  MtA17_T2T_v6.0.scRNA.gtf.gz        single-cell: the counting GTF, protein_coding + lncRNA only (33,551 genes)
  counting_gtf_excluded.tsv          the 1,796 models left out of the counting GTF, and why
  organelles_A17_v5_CP_MT.gtf.gz     326 organelle genes (v5 r1.9 models; add-on)
sequences/                           all made with gffread from the counting GTF, so the IDs match it
  MtA17_T2T_v6.0.transcripts.fa.gz   93,683 transcripts (Salmon, kallisto)
  MtA17_T2T_v6.0.cds.fa.gz           CDS of the protein-coding transcripts
  MtA17_T2T_v6.0.proteins.faa.gz     61,368 proteins: every isoform of the 32,976 protein-coding genes
  MtA17_T2T_v6.0.proteins.primary.faa.gz  one protein per protein-coding gene (the representative isoform)
  organelles_A17_v5_CP_MT.transcripts.fa.gz
tables/
  gene_annotation.tsv.gz             one row per gene (all models + organelle genes); simplified columns, below
  tx2gene.tsv                        transcript_id -> gene_id, for every transcript in any GTF here
  gene2go.tsv                        gene_id, go_id (one pair per line)
  gene2go.topgo.txt                  gene_id <tab> GO:1, GO:2, ... (topGO readMappings format)
  transcription_factors.tsv          TFs and TF-like genes, with DAP-seq recommendations
  MtA17_T2T_v6.0_gene_descriptions.{tsv.gz,xlsx}  full description table with all evidence columns
  v5_to_v6.tsv                       every v5 gene -> v6 gene(s) and v6 class
```

## Gene classes and the three GTFs

The published EviAnn annotation counts pseudogenes, gene fragments, transposons and unsupported
ORFs as genes. Here every model carries a class, as `gene_biotype` in the GTFs and `gene_class`
in the GFF3. Nothing is deleted.

| gene_biotype | Meaning | all GTF | counting GTF | scRNA GTF |
|---|---|---:|---:|---:|
| protein_coding | coding gene with transcript, homology or domain support | 33,156 | 32,976 | 32,976 |
| lncRNA | EviAnn lncRNA | 598 | 575 | 575 |
| ncRNA, tRNA, rRNA, miRNA | v5 non-coding RNA genes lifted to v6 | 7,844 | 7,354 | – |
| pseudogene | homolog alignment shows frameshifts or premature stops | 2,695 | 2,540 | – |
| gene_fragment | short model covering < 30 % of a conserved homolog | 6,494 | 6,379 | – |
| transposable_element | transposon protein | 2,501 | 2,472 | – |
| lncRNA_candidate | transcribed, short ORF (< 100 aa) without coding evidence | 685 | 618 | – |
| unsupported_orf | no transcript, homology, domain or curated evidence | 10,560 | 10,330 | – |
| partial_model | piece of a gene that a more complete model replaces | 329 | – | – |
| readthrough | transcript joining two genes | 178 | – | – |

**Counting GTF (bulk RNA-seq).** featureCounts, HTSeq, Cell Ranger and STARsolo discard a read that
falls on the exons of two genes on the same strand. Redundant models would therefore take reads away
from the real genes. The counting GTF is built as follows:
1. It leaves out the `partial_model` and `readthrough` classes.
2. Where two genes share exons on the same strand, it keeps the higher-priority one. The priority
   order is protein_coding > lncRNA > ncRNA > pseudogene, gene_fragment and transposable_element >
   lncRNA_candidate and unsupported_orf > tRNA, rRNA and miRNA. Within a class, rebuilt models come
   before EviAnn models, which come before lifted v5 models; after that, the longer CDS and then the
   longer exons win.
3. A gene is dropped only if the shared exon length is at least 20 % of either gene's exon length.
   Between two protein-coding genes the threshold is 50 %.

Smaller overlaps, such as neighbouring genes sharing a UTR end, are left alone.

Of the 180 protein-coding genes dropped, 147 are lifted v5 models; most of these are a second copy
of a v5 gene that an EviAnn model already covers. `counting_gtf_excluded.tsv` names, for each
dropped gene, the gene that was kept instead.

A simulation shows the effect. 100-bp reads were simulated from 2,504 protein-coding genes,
aligned with minimap2 and counted with featureCounts 2.0.8:

| Genes | Reads assigned to the right gene, all GTF | Same, counting GTF |
|---|---:|---:|
| 544 genes that overlapped a dropped model | 68 % (27 % discarded as ambiguous) | 94 % |
| 1,960 random genes | 96 % | 96 % |

Every class except partial_model and readthrough stays in the counting GTF, so their reads are
counted rather than lost or misassigned. Filter by `gene_biotype` afterwards. If one of your
genes of interest is a pseudogene, fragment or unsupported ORF but is clearly expressed, your data
are evidence that it is transcribed. Look at it before you discard it.

**scRNA GTF.** This is the counting GTF restricted to protein_coding and lncRNA, the usual filter
of Cell Ranger `mkgtf`. Cell Ranger rescues a multi-mapped read when only one of its alignments is
exonic. Leaving pseudogenes and fragments out of the GTF therefore returns reads to their parent
genes.

## Organelle add-on (recommended)

The v6 assembly has no chloroplast or mitochondrion. Without them, organelle reads (abundant in
green tissue) align to the nuclear insertions of organelle DNA (NUPTs and NUMTs) and are counted
for whatever genes lie there. Organelle reads are also the usual single-cell QC metric.

The add-on is the A17 organelle sequences of the v5 assembly, with their v5 r1.9 gene models:
- MtrunA17CP: 124,033 bp, 133 genes;
- MtrunA17MT: 271,618 bp, 193 genes.

Their gene IDs are v5 locus tags (`MtrunA17_CPg…`, `MtrunA17_MTg…`). Add them before building
indexes:

```bash
zcat genome/A17_T2T.v6.0.fa.gz genome/organelles_A17_v5_CP_MT.fa.gz > A17_T2T.v6.0_org.fa
for k in counting scRNA; do
  zcat annotation/MtA17_T2T_v6.0.$k.gtf.gz annotation/organelles_A17_v5_CP_MT.gtf.gz | grep -v '^#' > MtA17_T2T_v6.0_org.$k.gtf
done
zcat sequences/MtA17_T2T_v6.0.transcripts.fa.gz sequences/organelles_A17_v5_CP_MT.transcripts.fa.gz > transcripts_org.fa
```

`tables/tx2gene.tsv`, `gene_annotation.tsv.gz` and `gene2go.tsv` already include the organelle genes.

The add-on does not make organelle reads unique. v6 holds a 99.9 %-identical copy of the mitochondrial genome at
chr5:23.51–23.60 Mb (and 26.13 Mb), and near-identical chloroplast insertions at chr4:12.56–12.63 Mb, chr3:12.38 Mb and
chr7:7.46 Mb. Many organelle reads therefore get MAPQ 0, and mitochondrial reads with MAPQ ≥ 10 fell from 460–1,234 per sample
on v5 to 4–11 on v6 with the add-on in the test of `docs/V5_VS_V6.md`. If you use organelle read fractions for QC
(single-cell), count them without a MAPQ filter, or mask those nuclear copies.

## Example commands

```bash
# STAR index and alignment (STAR needs uncompressed files; --sjdbOverhang = read length - 1)
STAR --runMode genomeGenerate --runThreadN 8 --genomeDir star_v6 --genomeSAindexNbases 13 \
     --genomeFastaFiles A17_T2T.v6.0_org.fa --sjdbGTFfile MtA17_T2T_v6.0_org.counting.gtf --sjdbOverhang 149
STAR --runThreadN 8 --genomeDir star_v6 --readFilesIn R1.fq.gz R2.fq.gz --readFilesCommand zcat \
     --outSAMtype BAM SortedByCoordinate --outFileNamePrefix sample_

# gene counts: set -s to your library strandedness (0 unstranded, 1 forward, 2 reverse; TruSeq/dUTP = 2)
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id -a MtA17_T2T_v6.0_org.counting.gtf -o counts.txt *.bam

# Salmon with the whole genome as decoys
grep '^>' A17_T2T.v6.0_org.fa | cut -c2- | cut -d' ' -f1 > decoys.txt
cat transcripts_org.fa A17_T2T.v6.0_org.fa > gentrome.fa
salmon index -t gentrome.fa -d decoys.txt -i salmon_v6 -p 8

# 10x Cell Ranger reference (STARsolo: build the STAR index with the scRNA GTF instead)
cellranger mkref --genome=MtA17_T2T_v6 --fasta=A17_T2T.v6.0_org.fa --genes=MtA17_T2T_v6.0_org.scRNA.gtf --nthreads=8
```

```r
# tximport
tx2gene <- read.delim("tables/tx2gene.tsv")
txi <- tximport::tximport(files, type = "salmon", tx2gene = tx2gene)

# annotate a DESeq2 result
ann <- read.delim("tables/gene_annotation.tsv.gz", quote = "")
res <- merge(as.data.frame(res), ann, by.x = "row.names", by.y = "gene_id", all.x = TRUE)

# GO enrichment. gene2go holds direct annotations; topGO walks the GO graph itself.
g2g <- topGO::readMappings("tables/gene2go.topgo.txt")
# clusterProfiler: enricher(de_genes, universe = expressed_genes, TERM2GENE = read.delim("tables/gene2go.tsv")[, 2:1])
# (to count parent terms too, add the ancestors from GO.db, e.g. GOBPANCESTOR, before calling enricher)
```

## IDs and names

- **Genes.** `MtA17v6_Chr1g000010` and onwards: chromosome order, in steps of 10.
- **Transcripts.** `<gene_id>.1`, `.2`, and so on. The representative isoform is
  `primary_transcript` in `gene_annotation.tsv.gz`.
- **`gene_name`.** The curated symbol (e.g. MtNIN) when there is one, otherwise the gene ID. 47
  symbols are shared by more than one gene, such as members of a family that share one curated
  name. Seurat makes them unique with `.1`, `.2` suffixes. Use `gene_id` as the key.
- **Published IDs.** The published IDs of the same locus are in `gene_annotation.tsv.gz`:
  `eviann_gene_id` (EviAnn `LOC_…`) and `braker_gene_ids` (BRAKER3 `MtA17chr…`, the IDs of the
  published protein file). The table also has `v5_gene_ids` and `mt4_gene_ids` (Mt4.0).
- **`gene_annotation.tsv.gz` columns:**
  - identity: gene_id, gene_name, gene_biotype, description, confidence, chr, start, end, strand;
  - models: n_transcripts, primary_transcript, protein_length;
  - TFs: dna_binding_tf, tf_family;
  - GTF membership: in_counting_gtf (with the reason when a gene is not included), in_scRNA_gtf;
  - homology and GO: arabidopsis_best_hit (AGI), arabidopsis_symbol, n_go_terms;
  - origin: model_source, relation_to_v5, v5_gene_ids, mt4_gene_ids, eviann_gene_id, braker_gene_ids.

## Caveats

- **GO terms come from v5.** They are the INRAE r1.9 functional annotation of the v5 gene(s) each
  v6 gene derives from (same, modified or merged model, or an identical protein). 29,365 of the
  32,976 protein-coding genes have GO terms. Genes new in v6 have none: InterProScan was not run on
  v6 proteins.
- **Coding-status calls are made by rules.** An independent validation sample confirmed:
  - 95–100 % of the pseudogene, fragment and transposon calls;
  - 76 % of the unsupported-ORF calls;
  - 80 % of the promotions back to protein_coding.

  TF-relevant genes were reviewed individually. See `quality_control.md` in the repository.
- **Possible mis-splicing.** Four models rebuilt from RefSeq proteins (< 97 % identity) are flagged
  in `gene_model_flag` in the full description table.
- **rDNA array.** v6 resolves the 45S rDNA array: about 95 units at chr5:35.83–37.38 Mb. It carries 176 gene models, 62 of
  them protein-coding, and several of those lie inside 18S/28S rRNA sequence. With unique-read counting they receive almost
  nothing (0.001 % of reads in the test). With EM or multi-mapper tools (Salmon, STARsolo EM) they can absorb leftover rRNA
  reads, so mask them.
- **scRNA GTF and v5 markers.** The scRNA GTF leaves out genes that v6 reclassifies. Some are expressed (in roots, about 500
  have ≥ 100 reads), and v6 3' ends are often shorter than v5's, notably for NCR genes. For 10x data, check your markers,
  extend 3' ends where needed, or use the counting GTF. See `docs/V5_VS_V6.md`.
