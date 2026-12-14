# *Medicago truncatula* A17 MtrunA17r5.0-ANR (v5), annotation r1.9: files for downstream analysis

This bundle has what you need to analyse RNA-seq, single-cell and other data on the v5 A17 genome
(Pecrix et al. 2018, *Nat. Plants* 4:1017). The gene models are the INRAE r1.9 models, unchanged.
The gene descriptions are the corrected, evidence-based ones from the repository
`Pereira-Lab-UF/Medicago_truncatula_v5_corrected` (see `docs/METHODS.md` there).

The bundle was made by `pipeline/make_bundle.py` (2026-10-22). Run `md5sum -c md5sums.txt` to
check the files.

## Which file for which job

| Job | Files |
|---|---|
| Align reads (STAR, HISAT2) | `genome/MtrunA17r5.0-20161119-ANR.genome.fa.gz` with `annotation/MtrunA17r5.0-ANR-EGN-r1.9.counting.gtf.gz` |
| Count reads per gene, bulk RNA-seq (featureCounts, HTSeq) | `annotation/MtrunA17r5.0-ANR-EGN-r1.9.counting.gtf.gz` |
| Salmon or kallisto | `sequences/MtrunA17r5.0-ANR-EGN-r1.9.transcripts.fa.gz`; the genome as decoys; `tables/tx2gene.tsv` for tximport |
| Single-cell or single-nucleus (Cell Ranger, STARsolo, alevin-fry) | `annotation/MtrunA17r5.0-ANR-EGN-r1.9.scRNA.gtf.gz` |
| Annotate results (names, descriptions, TFs, v6 and Mt4.0 IDs, Arabidopsis hits) | `tables/gene_annotation.tsv.gz` |
| GO enrichment | `tables/gene2go.tsv` (clusterProfiler), `tables/gene2go.topgo.txt` (topGO) |
| Orthology, InterProScan, BLAST | `sequences/MtrunA17r5.0-ANR-EGN-r1.9.proteins.faa.gz` (one protein per gene) |
| TF panels, DAP-seq | `tables/transcription_factors.tsv` |
| Move to the T2T v6.0 genome | `tables/v5_to_v6.tsv` |
| Genome browser (IGV, JBrowse) | `annotation/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz` |

## Contents

```
genome/
  MtrunA17r5.0-20161119-ANR.genome.fa.gz   8 chromosomes (MtrunA17Chr1-8), 32 unplaced contigs (MtrunA17Chr0c..),
                                           chloroplast (MtrunA17CP) and mitochondrion (MtrunA17MT)
  MtrunA17r5.0-20161119-ANR.genome.chrom.sizes     (uncompressed FASTA = the INRAE r1.9 file, MD5 7c9ab10b153919cf5cd769f781cc6eb5)
annotation/
  MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz  INRAE r1.9 models with the corrected descriptions
  MtrunA17r5.0-ANR-EGN-r1.9.all.gtf.gz       every gene (52,689; one transcript each)
  MtrunA17r5.0-ANR-EGN-r1.9.counting.gtf.gz  bulk RNA-seq: 52,407 genes, without small RNAs nested in other genes' exons
  MtrunA17r5.0-ANR-EGN-r1.9.scRNA.gtf.gz     single-cell: protein_coding + ncRNA of the counting GTF (50,238 genes)
  counting_gtf_excluded.tsv                  the 282 genes left out of the counting GTF, and why
sequences/                                   made with gffread from the counting GTF, so the IDs match it
  MtrunA17r5.0-ANR-EGN-r1.9.transcripts.fa.gz  52,407 transcripts
  MtrunA17r5.0-ANR-EGN-r1.9.cds.fa.gz          CDS of the 44,592 protein-coding genes
  MtrunA17r5.0-ANR-EGN-r1.9.proteins.faa.gz    their proteins (one per gene)
tables/
  gene_annotation.tsv.gz        one row per gene; simplified columns, below
  tx2gene.tsv                   transcript_id -> gene_id
  gene2go.tsv                   gene_id, go_id (one pair per line)
  gene2go.topgo.txt             gene_id <tab> GO:1, GO:2, ... (topGO readMappings format)
  transcription_factors.tsv     TFs and TF-like genes, with DAP-seq recommendations
  MtrunA17r5.0-ANR_gene_descriptions.{tsv.gz,xlsx}  full description table with all evidence columns
  v5_to_v6.tsv                  every v5 gene -> A17 T2T v6.0 gene(s) and their v6 class
```

## The three GTFs

| gene_biotype | all GTF | counting GTF | scRNA GTF |
|---|---:|---:|---:|
| protein_coding | 44,594 | 44,592 | 44,592 |
| ncRNA (EuGene non-coding RNA, mostly long) | 5,653 | 5,646 | 5,646 |
| miRNA (precursor) | 1,406 | 1,150 | – |
| tRNA | 974 | 959 | – |
| rRNA | 62 | 60 | – |

**Counting GTF.** featureCounts, HTSeq, Cell Ranger and STARsolo discard a read that falls on the
exons of two genes on the same strand. The counting GTF therefore leaves out a gene when its exons
overlap a higher-priority gene on the same strand. The priority order is protein_coding > ncRNA >
tRNA, rRNA and miRNA.

A gene is dropped only when the shared exon length is at least 20 % of either gene's exon length,
or 50 % between two protein-coding genes. Almost all of the 282 dropped genes are miRNA precursors
or tRNAs lying inside an exon of a protein-coding gene or an ncRNA.

**scRNA GTF.** This is the counting GTF restricted to protein_coding and ncRNA. It follows the
usual Cell Ranger `mkgtf` practice of counting only polyadenylated gene types.

## Example commands

```bash
# STAR index and alignment (STAR needs uncompressed files; --sjdbOverhang = read length - 1)
gunzip -k genome/MtrunA17r5.0-20161119-ANR.genome.fa.gz annotation/MtrunA17r5.0-ANR-EGN-r1.9.counting.gtf.gz
STAR --runMode genomeGenerate --runThreadN 8 --genomeDir star_v5 --genomeSAindexNbases 13 \
     --genomeFastaFiles genome/MtrunA17r5.0-20161119-ANR.genome.fa \
     --sjdbGTFfile annotation/MtrunA17r5.0-ANR-EGN-r1.9.counting.gtf --sjdbOverhang 149

# gene counts: set -s to your library strandedness (0 unstranded, 1 forward, 2 reverse; TruSeq/dUTP = 2)
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id \
     -a annotation/MtrunA17r5.0-ANR-EGN-r1.9.counting.gtf -o counts.txt *.bam

# Salmon with the whole genome as decoys
zcat genome/MtrunA17r5.0-20161119-ANR.genome.fa.gz | grep '^>' | cut -c2- | cut -d' ' -f1 > decoys.txt
cat sequences/MtrunA17r5.0-ANR-EGN-r1.9.transcripts.fa.gz genome/MtrunA17r5.0-20161119-ANR.genome.fa.gz > gentrome.fa.gz
salmon index -t gentrome.fa.gz -d decoys.txt -i salmon_v5 -p 8

# 10x Cell Ranger reference (STARsolo: build the STAR index with the scRNA GTF instead)
gunzip -k annotation/MtrunA17r5.0-ANR-EGN-r1.9.scRNA.gtf.gz
cellranger mkref --genome=MtrunA17r5 --fasta=genome/MtrunA17r5.0-20161119-ANR.genome.fa \
     --genes=annotation/MtrunA17r5.0-ANR-EGN-r1.9.scRNA.gtf --nthreads=8
```

```r
tx2gene <- read.delim("tables/tx2gene.tsv")
txi <- tximport::tximport(files, type = "salmon", tx2gene = tx2gene)
ann <- read.delim("tables/gene_annotation.tsv.gz", quote = "")
g2g <- topGO::readMappings("tables/gene2go.topgo.txt")   # topGO walks the GO graph itself
# clusterProfiler: enricher(de_genes, universe = expressed_genes, TERM2GENE = read.delim("tables/gene2go.tsv")[, 2:1])
```

## IDs and names

- **Genes.** `gene_id` is the INRAE locus tag used in papers and in the INRAE and NCBI resources,
  e.g. `MtrunA17_Chr1g0146101`. Transcripts are `<gene_id>.1`; r1.9 has one transcript per gene.
- **`gene_name`.** The curated symbol (e.g. MtNIN) or the INRAE symbol (e.g. psbA for organelle
  genes) when there is one, otherwise the gene ID. 145 symbols are shared by more than one gene.
  Use `gene_id` as the key.
- **Organelle genes for QC.** Chloroplast genes start with `MtrunA17_CPg` and mitochondrial genes
  with `MtrunA17_MTg`.
- **`gene_annotation.tsv.gz` columns:**
  - identity: gene_id, gene_name, gene_biotype, description, confidence, chr, start, end, strand;
  - models: n_transcripts, primary_transcript, protein_length;
  - TFs: dna_binding_tf, tf_family;
  - GTF membership: in_counting_gtf (with the reason when a gene is not included), in_scRNA_gtf;
  - homology and GO: arabidopsis_best_hit (AGI), arabidopsis_symbol, n_go_terms;
  - v6: v6_gene_ids, v6_classes, v6_status;
  - other IDs: mt4_gene_ids (Mt4.0), ensembl_gene_id, genbank_protein.

  The table also lists 156 genes of the earlier r1.6 release that are not r1.9 models. They are
  absent from the GTFs.

## What the T2T v6.0 analysis says about v5 genes

The v6 gene set re-examined every v5 model. The `v6_classes` column carries its verdict. Of the
44,594 v5 protein-coding genes:

| Class on v6 | v5 genes |
|---|---:|
| protein_coding | 33,630 |
| unsupported_orf | 5,287 |
| pseudogene | 2,167 |
| gene_fragment | 1,827 |
| transposable_element | 636 |
| lncRNA_candidate | 578 |
| other or mixed | 469 |

The v5 GTFs keep the r1.9 models as they are. If you want a stricter gene universe, for example
for enrichment, filter on `v6_classes`.

Also, 2,881 v5 genes are pieces of 1,360 genes that are split in v5 and whole in v6
(`v6_status` "merged"). Their counts on v5 are spread over the pieces.

## Caveats

- **GO terms** are the INRAE r1.9 functional annotation, carried over unchanged. 37,624 of the
  44,592 protein-coding genes have GO terms. They are direct annotations: topGO handles parent
  terms itself; for clusterProfiler, add the ancestors from GO.db.
- **One protein has an internal stop.** The r1.9 model of `MtrunA17_Chr2g0302244` translates with
  a stop at residue 226, as in the original release.
