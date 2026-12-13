# Using MtrunA17r5.0c2

How to use each file of the release. The genome FASTA and the annotation files (GFF3, GTFs) are on
[Zenodo](https://doi.org/10.5281/zenodo.25168249); everything else is in this repository. Files marked (Zenodo) are
used by their bare name below, as if downloaded into the working folder. Paths such as `tables/`, `genome/`,
`evidence/`, `sequences/` and `pipeline/` are folders of this repository. The commands assume that the Zenodo files
sit in the root of a clone of this repository.

## Which file for which job

| Job | Files |
|---|---|
| Align reads (STAR, HISAT2, minimap2) | `MtrunA17r5.0c2.genome.fa.gz` (Zenodo), with `MtrunA17r5.0c2.counting.gtf.gz` (Zenodo) for splice junctions |
| Count reads per gene, bulk RNA-seq (featureCounts, HTSeq) | `MtrunA17r5.0c2.counting.gtf.gz` (Zenodo) |
| Salmon or kallisto | `sequences/MtrunA17r5.0c2.transcripts.fa.gz` (the genome as decoys), `tables/tx2gene.tsv` |
| Single-cell or single-nucleus (Cell Ranger, STARsolo, alevin-fry) | `MtrunA17r5.0c2.scRNA.gtf.gz` (Zenodo) |
| **Re-count BAM files already aligned to the published v5** | `MtrunA17r5.0c2_on_MtrunA17r5.0.counting.gtf.gz` (or `.scRNA.gtf.gz`): the same genes on the original coordinates |
| **Translate an r1.9 count matrix or gene list** | `tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv`; sum the pieces of merged genes |
| **Translate results made on release 1** | genes: `tables/id_map_release1_to_MtrunA17r5.0c2.tsv`; coordinates: `genome/MtrunA17r5.0c_release1_to_MtrunA17r5.0c2.chain.gz` |
| Move coordinates (peaks, variants, BED) between published v5 and this genome | `genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz` and the reverse chain (UCSC liftOver, CrossMap) |
| Annotate results | `tables/gene_annotation.tsv.gz` (simple), `tables/MtrunA17r5.0c2_gene_table.{tsv.gz,xlsx}` (every column) |
| GO enrichment | `tables/gene2go.tsv` (clusterProfiler), `tables/gene2go.topgo.txt` (topGO) |
| Orthology, InterProScan, BLAST | `sequences/MtrunA17r5.0c2.proteins.primary.faa.gz` (one protein per protein-coding gene) |
| TF panels, DAP-seq | `tables/transcription_factors.tsv` |
| Move to the T2T v6.0 genome | `tables/v5_to_v6.tsv` (keyed by r1.9 IDs) |
| Genome browser (IGV, JBrowse) | `MtrunA17r5.0c2.genome.fa.gz` (Zenodo) with `MtrunA17r5.0c2.gff3.gz` (Zenodo) |
| Why was a gene or base changed? | `evidence/` (index in [`ISSUES_REPORT.md`](ISSUES_REPORT.md) section 6) |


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
and is overruled by independent evidence ([`ISSUES_REPORT.md`](ISSUES_REPORT.md) section 3.4). Of the 44,594 genes that r1.9 calls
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
gunzip -k MtrunA17r5.0c2.genome.fa.gz MtrunA17r5.0c2.counting.gtf.gz
STAR --runMode genomeGenerate --runThreadN 8 --genomeDir star_v5c2 --genomeSAindexNbases 13 \
     --genomeFastaFiles MtrunA17r5.0c2.genome.fa \
     --sjdbGTFfile MtrunA17r5.0c2.counting.gtf --sjdbOverhang 149

# gene counts: -s = strandedness (0 unstranded, 1 forward, 2 reverse; TruSeq/dUTP = 2)
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id -a MtrunA17r5.0c2.counting.gtf -o counts.txt *.bam

# BAMs aligned to the PUBLISHED v5: count the corrected gene set without re-aligning
zcat MtrunA17r5.0c2_on_MtrunA17r5.0.counting.gtf.gz > v5c2_on_v5.counting.gtf
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id -a v5c2_on_v5.counting.gtf -o counts_new_genes.txt old_v5/*.bam

# Salmon with the genome as decoys
zcat MtrunA17r5.0c2.genome.fa.gz | grep '^>' | cut -c2- | cut -d' ' -f1 > decoys.txt
cat sequences/MtrunA17r5.0c2.transcripts.fa.gz MtrunA17r5.0c2.genome.fa.gz > gentrome.fa.gz
salmon index -t gentrome.fa.gz -d decoys.txt -i salmon_v5c2 -p 8

# 10x Cell Ranger reference (STARsolo: build the STAR index with the scRNA GTF)
gunzip -k MtrunA17r5.0c2.scRNA.gtf.gz
cellranger mkref --genome=MtrunA17r5.0c2 --fasta=MtrunA17r5.0c2.genome.fa \
     --genes=MtrunA17r5.0c2.scRNA.gtf --nthreads=8

# coordinates from the published v5 to this genome (BED, VCF, ...)
liftOver peaks_v5.bed genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz peaks_v5c2.bed unmapped.bed
CrossMap vcf genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz calls_v5.vcf MtrunA17r5.0c2.genome.fa calls_v5c2.vcf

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
  files with the GTF in ``. 186 transcripts taken from v6 or RefSeq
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
