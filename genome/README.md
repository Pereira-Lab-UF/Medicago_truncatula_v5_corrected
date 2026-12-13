# Genome companion files

The genome FASTA (`MtrunA17r5.0c2.genome.fa.gz`) and the annotation are on Zenodo:
[doi:10.5281/zenodo.25168249](https://doi.org/10.5281/zenodo.25168249). This folder holds the small files that go
with them.

| File | What it is |
|---|---|
| `MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz` | Published v5 → this genome (UCSC chain; liftOver, CrossMap) |
| `MtrunA17r5.0c2_to_MtrunA17r5.0.chain.gz` | This genome → published v5 |
| `MtrunA17r5.0c_release1_to_MtrunA17r5.0c2.chain.gz` | Release 1 (MtrunA17r5.0c) → this genome |
| `MtrunA17r5.0c2.genome.chrom.sizes` | Length of every sequence |
| `masked_redundant_contigs.bed` | The 10 unplaced contigs hard-masked because they duplicate chromosome sequence |
| `per_sequence_lengths.tsv` | Length of every sequence in the published v5 and here |

The corrected genome is exactly the published `MtrunA17r5.0-20161119-ANR.genome.fasta` plus
`evidence/corrections_v5_coordinates.vcf.gz` plus `masked_redundant_contigs.bed`.
