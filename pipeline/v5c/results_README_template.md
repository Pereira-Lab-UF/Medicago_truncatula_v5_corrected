# results/v5c2: MtrunA17r5.0c2, the corrected A17 v5 genome and annotation, release 2 (repository copy)

This folder holds the annotation, tables, read-test data and full evidence record of **MtrunA17r5.0c2** (release 2,
third build, {{build_date}}). It replaces release 1 (`results/v5c/`, kept for the record) and the first two builds of
release 2 (earlier commits of this folder): the first did not have the long-read test, the second did not have the
sixth read set (`docs/V5_ISSUES_REPORT.md`, section 10, compares the second build with this one).

- **The issues of v5 and r1.9, and how each is handled:** `docs/V5_ISSUES_REPORT.md`.
- **The audit of release 1 and what release 2 changed:** `docs/AUDIT_REPORT.md` (section 9).
- **The independent review of release 2:** `review/` (two reviewer reports; what was done is in section 9.5 of the
  audit report).
- **Whether the NCBI release of the assembly already had these fixes:** `docs/NCBI_COMPARISON.md`; its tables are the
  `evidence/ncbi_*.tsv` files, and NCBI's own records as read on 12 November 2026 are in `ncbi_records/`.
- **The download bundle** (`MtrunA17r5.0c2_bundle.zip`, {{zip_mb}} MB, not in git) also has the genome FASTA, the GTFs,
  sequences and an xlsx table. Its README is generated from `pipeline/v5c/bundle_README_v5c.md`; `bundle_README.md`
  here is a copy, and `bundle_md5sums.txt` lists the checksums of every file in the bundle.
- **To rebuild everything:** `bash pipeline/v5c/run_v5c.sh <data_dir> 4` (`pipeline/v5c/README.md`).

| Path | Contents |
|---|---|
| `annotation/MtrunA17r5.0c2.gff3.gz` | The annotation on the corrected genome ({{n_genes}} genes, {{n_tx}} transcripts) |
| `annotation/MtrunA17r5.0c2_on_MtrunA17r5.0.gff3.gz` | The same annotation on the **published** v5 coordinates (to re-count BAM files aligned to the published genome) |
| `annotation/counting_gtf_excluded.tsv` | The genes left out of the counting GTF, and why |
| `tables/MtrunA17r5.0c2_gene_table.tsv.gz` | One row per gene, every column (class, source, change, description, TF, DAP-seq, evidence columns, cross-references, GO, coordinates) |
| `tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv.gz` | Every r1.9 gene → its gene here and its fate |
| `tables/id_map_release1_to_MtrunA17r5.0c2.tsv.gz` | Every gene of release 1 → its gene here and what changed |
| `tables/transcription_factors.tsv` | TFs and TF-like genes with DAP-seq recommendations |
| `genome/*.chain.gz` | UCSC chains: published v5 ↔ corrected genome, and release 1 → release 2 |
| `genome/masked_redundant_contigs.bed`, `per_sequence_lengths.tsv`, `MtrunA17r5.0c2.genome.chrom.sizes` | The 10 hard-masked contigs; sequence lengths before and after |
| `evidence/` | The record of every change, in original v5 coordinates; file index in `docs/V5_ISSUES_REPORT.md` section 6 |
| `read_test/` | The read test: probe sequences (`all.patterns.tsv.gz`), cluster definitions, and the probe counts in v5, v6, Mt4.0 and in each of the {{n_read_files}} read files (`counts/`); the control tandem repeats (`controls_tandem.*`) and their counts per read file (`counts/*.tandem.counts.tsv.gz`), from which the slippage of the reads is measured |
| `long_read_test/` | The long-read test (PacBio HiFi reads of the v6 plant): verdict and read counts per cluster, every allele seen with its reads, control repeats, summary, the targets, the counts of the chr4/chr8 junction probes in a part of the reads, and the Mt4.0 allele of every cluster in the copy placed at the locus (`mt4_alleles.tsv.gz`) |
| `numbers.tsv` | Every number of the bundle README, of the issue report and of this page, computed from the build (`pipeline/v5c/C8b_readme.py`) |
| `assembly_summary.txt` | Counts from the annotation assembly step (`C6_assemble.py`) |

**The genome FASTA is not committed.** It exceeds GitHub's 100 MB file limit, but it is fully defined by three files:
- the published `MtrunA17r5.0-20161119-ANR.genome.fasta` (MD5 7c9ab10b153919cf5cd769f781cc6eb5, in the INRAE r1.9 zip);
- `evidence/corrections_v5_coordinates.vcf.gz` (sorted, bgzip, tabix index next to it);
- `genome/masked_redundant_contigs.bed`.

To rebuild it, and the GTFs, from this folder:

```bash
# genome: writes MtrunA17r5.0c2.genome.fa (when the output FASTA already exists, compares with it instead)
python3 pipeline/v5c/C9_validate.py rebuild MtrunA17r5.0-20161119-ANR.genome.fasta \
        results/v5c2/evidence/corrections_v5_coordinates.vcf.gz results/v5c2/genome/masked_redundant_contigs.bed \
        MtrunA17r5.0c2.genome.fa rebuild.tsv
# GTFs as in the bundle (the scRNA GTF is the counting GTF without tRNA, rRNA and miRNA genes)
python3 pipeline/gff_to_gtf.py results/v5c2/annotation/MtrunA17r5.0c2.gff3.gz MtrunA17r5.0c2.all.gtf.gz
python3 pipeline/gtf_resolve_overlaps.py MtrunA17r5.0c2.all.gtf.gz MtrunA17r5.0c2.counting.gtf.gz counting_gtf_excluded.tsv
# transcripts, CDS and proteins
gffread <(zcat MtrunA17r5.0c2.counting.gtf.gz) -g MtrunA17r5.0c2.genome.fa -w transcripts.fa -x cds.fa -y proteins.fa
```

The same genome can be made with standard tools, because the VCF records never overlap:

```bash
bcftools consensus -f MtrunA17r5.0-20161119-ANR.genome.fasta results/v5c2/evidence/corrections_v5_coordinates.vcf.gz > tmp.fa
bedtools maskfasta -fi tmp.fa -bed results/v5c2/genome/masked_redundant_contigs.bed -fo MtrunA17r5.0c2.genome.fa
```

(Not run here: bcftools and bedtools were not installed in the build environment. Note that the BED is in
corrected-genome coordinates; the masked contigs have no corrections, so their coordinates are the same in both.)

**To re-run the decisions without downloading reads:** unpack `read_test/counts/*.tsv.gz`,
`read_test/all.patterns.tsv.gz`, `read_test/probes.clusters.tsv.gz`, `read_test/genome_*.counts.tsv.gz` and
`read_test/controls_tandem.*.tsv.gz` into `<data_dir>/v5c2/reads/` (counts into `reads/counts/`) and run
`pipeline/v5c/run_v5c.sh`; the read stage is skipped
for files whose counts exist. For the long-read test, unpack `long_read_test/hifi.*` and
`long_read_test/mt4_alleles.tsv.gz` into `<data_dir>/v5c2/hifi/`; the 21-GB download is then skipped.
`long_read_test/genotype_check/` holds the control of which plant the long reads come from (A17, not the R108 that the
same project sequenced); copy it to `<data_dir>/v5c2/hifi/genotype/` and the reports include it.
