# results/v5c: MtrunA17r5.0c, the corrected A17 v5 genome and annotation (repository copy)

This folder holds the annotation, tables and full evidence record of MtrunA17r5.0c, **release 1** (2026-10-22).

**Audited on 2026-11-11.** Read `docs/AUDIT_REPORT.md` first: the sequence corrections were confirmed with independent
reads, but release 1 has known errors (at least 79 false gene merges, some misclassified genes, 64 wrong corrections).
`results/audit/tables/v5c_release1_gene_flags.tsv.gz` lists every affected gene.
- **The issues and their fixes:** `docs/V5_ISSUES_REPORT.md`.
- **The download bundle** (`MtrunA17r5.0c_bundle.zip`, about 270 MB, not in git) also has the genome FASTA, the GTFs,
  sequences and an xlsx table. Its README is `pipeline/v5c/bundle_README_v5c.md`.
- **To rebuild everything:** `bash pipeline/v5c/run_v5c.sh <data_dir> 4`.

| Path | Contents |
|---|---|
| `annotation/MtrunA17r5.0c.gff3.gz` | The annotation on the corrected genome (51,768 genes, 71,413 transcripts) |
| `annotation/MtrunA17r5.0c_on_MtrunA17r5.0.gff3.gz` | The same annotation on the **published** v5 coordinates (to re-count BAM files aligned to the published genome) |
| `tables/MtrunA17r5.0c_gene_table.tsv.gz` | One row per gene, every column (class, source, change, description, TF, DAP-seq, cross-references, GO, coordinates) |
| `tables/id_map_r1.9_to_v5c.tsv.gz` | Every r1.9 gene → its v5c gene and fate (unchanged, merged into …, replaced, reclassified, removed) |
| `tables/transcription_factors.tsv` | TFs and TF-like genes with DAP-seq recommendations |
| `genome/*.chain.gz` | UCSC chains, published v5 ↔ v5c |
| `genome/masked_redundant_contigs.bed` | The 10 hard-masked unplaced contigs |
| `genome/per_sequence_lengths_v5_v5c.tsv` | Length of every sequence before and after correction |
| `genome/MtrunA17r5.0c.genome.chrom.sizes` | Sequence lengths of v5c |
| `evidence/` | The record of every change, in original v5 coordinates; file index in `docs/V5_ISSUES_REPORT.md` §6 |
| `assembly_summary.txt` | Counts from the annotation assembly step (`C6_assemble.py`) |

**The genome FASTA is not committed.** It exceeds GitHub's 100 MB file limit, but it is fully defined by three files:
- the published `MtrunA17r5.0-20161119-ANR.genome.fasta` (MD5 7c9ab10b153919cf5cd769f781cc6eb5, in the INRAE r1.9 zip);
- `evidence/corrections_v5_coordinates.vcf.gz`;
- `genome/masked_redundant_contigs.bed`.

To rebuild it, and the GTFs, from this folder:

```bash
# genome: writes MtrunA17r5.0c.genome.fa (when the output FASTA already exists, compares with it instead)
python3 pipeline/v5c/C9_validate.py rebuild MtrunA17r5.0-20161119-ANR.genome.fasta \
        results/v5c/evidence/corrections_v5_coordinates.vcf.gz results/v5c/genome/masked_redundant_contigs.bed \
        MtrunA17r5.0c.genome.fa rebuild.tsv
# GTFs as in the bundle (the scRNA GTF is the counting GTF without tRNA, rRNA and miRNA genes)
python3 pipeline/gff_to_gtf.py results/v5c/annotation/MtrunA17r5.0c.gff3.gz MtrunA17r5.0c.all.gtf.gz
python3 pipeline/gtf_resolve_overlaps.py MtrunA17r5.0c.all.gtf.gz MtrunA17r5.0c.counting.gtf.gz counting_gtf_excluded.tsv
# transcripts, CDS and proteins
gffread <(zcat MtrunA17r5.0c.counting.gtf.gz) -g MtrunA17r5.0c.genome.fa -w transcripts.fa -x cds.fa -y proteins.fa
```

For `bcftools consensus` and `bedtools maskfasta`, first sort the VCF by position and compress it with bgzip: as shipped
it lists SNVs before insertions on each sequence and is plain gzip, so htslib cannot index it. That route was not tested
here.
