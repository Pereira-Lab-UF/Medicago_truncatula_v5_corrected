# Reproducing MtrunA17r5.0c2

Everything needed to check or re-make this release is public:

- the code that built it, in [`pipeline/`](pipeline/);
- the stored intermediate results of the release build, in [`results/`](results/) and [`review_data/`](review_data/),
  copied unchanged from the original working repository (commit `31014f1`, 13 November 2026);
- the software versions, as conda environments in [`envs/`](envs/);
- the public inputs (published v5, T2T v6, Mt4.0, NCBI RefSeq, public reads), which the scripts download.

There are four levels, from a few-minute check to a rebuild from the raw reads. Each level re-uses the stored results
for the steps it does not re-run, so you can stop wherever you have seen enough.

| Level | What it re-makes | What it needs | Time | Run for this repository |
|---|---|---|---|---|
| [1](#level-1-rebuild-the-corrected-genome-from-v5-and-the-vcf) | The corrected genome, from the published v5 + the corrections VCF + the masked-contig BED, compared base by base with the released genome | bash, curl, unzip, Python 3.9 or later (standard library), 2.5 GB of free disk | about 3 min on a fast connection, most of it downloads | Yes: PASS on macOS, Python 3.9.6, 14 Dec 2026 |
| [2](#level-2-re-make-the-decisions-and-the-genome) | The read evidence, the decision for every difference, the corrected genome, the VCFs and the chain files (`run_v5c.sh` stages A–D), from the stored read counts | conda, about 2.5 GB of downloads, 30 GB of disk, 16 GB of RAM | roughly 3 h on 4 CPUs | No |
| [3](#level-3-the-whole-release) | The annotation, the validation and the download bundle (stages E–G), and the gene sets they use | Level 2, plus the description pipeline's databases (about 7 GB) | several hours on 4 CPUs | No |
| [4](#level-4-from-the-raw-reads) | The probe counts of the Illumina reads and the long-read test, instead of using the stored ones | Level 2, plus about 60 GB streamed (not stored) | about 5 h more, mostly network | No |

## Level 1: rebuild the corrected genome from v5 and the VCF

```bash
git clone https://github.com/Pereira-Lab-UF/Medicago_truncatula_v5_corrected
cd Medicago_truncatula_v5_corrected
bash reproduce/01_check_genome_rebuild.sh            # work files go to ./rebuild_check
```

The script downloads the INRAE r1.9 annotation zip (which holds the published v5 genome) and
`MtrunA17r5.0c2.genome.fa.gz` from [Zenodo](https://doi.org/10.5281/zenodo.25168249), checks both against their
published MD5s, applies the 36,146 records of
[`evidence/corrections_v5_coordinates.vcf.gz`](evidence/corrections_v5_coordinates.vcf.gz) (which carry the 36,398
corrections; adjacent ones share a record) to v5, masks the 10
contigs in [`genome/masked_redundant_contigs.bed`](genome/masked_redundant_contigs.bed), and compares the result with
the released genome sequence by sequence (the INRAE zip is 1.4 GB; it is deleted once the v5 FASTA is extracted).
It ends with:

```
PASS: all 42 sequences of the rebuilt genome are identical to MtrunA17r5.0c2.
```

This shows that the released genome is exactly v5 plus the listed corrections, and nothing else. If you already have
the two FASTA files, pass them as `V5_FASTA=... C2_FASTA_GZ=...`.

This level was run from a fresh clone of this repository on macOS (system Python 3.9.6) on 14 December 2026: both
MD5s matched, all 42 sequences were identical, and it took 3 minutes 11 seconds, of which about 3 minutes were the two
downloads. Two small changes made after that run (the zip is deleted after extraction; the released genome must also
have no sequences beyond the 42) were tested on a small test genome. Levels 2 to 4 were not re-run for this repository; the scripts and commands below follow the pipeline's
own documentation and the original data-directory layout.

## Level 2: re-make the decisions and the genome

```bash
conda env create -f envs/medicago-v5c2.yml
conda activate medicago-v5c2
bash reproduce/02_prepare_data_dir.sh ~/mt_data 8     # downloads, tools, whole-genome alignments, stored counts
UNTIL=D bash pipeline/v5c/run_v5c.sh ~/mt_data 8      # stages A-D
```

`02_prepare_data_dir.sh` downloads the public inputs into `~/mt_data/src/`, links the tools of the conda
environment into `~/mt_data/tools/` (the layout `run_v5c.sh` expects) and installs Liftoff there, aligns v6 to v5 and
v5 to v6 with minimap2, and runs [`reproduce/restore_stored_results.sh`](reproduce/restore_stored_results.sh). That
last step unpacks the stored probe counts of every read file (`results/v5c2/read_test/counts/`) and the stored
result of the long-read test (`results/v5c2/long_read_test/`) into the data directory, so `run_v5c.sh` skips its two
download stages.

Stages A–D then rebuild release 1 (which release 2 starts from), the candidate differences, the allele probes and
their counts in v5, v6 and Mt4.0, the evidence per site, the two-pass decisions with the re-alignment check, and the
corrected genome with its VCFs, chain files and checks. Then compare:

```bash
D=~/mt_data/v5c2
# the probes are the ones the stored counts belong to
cmp <(gzip -dc results/v5c2/read_test/all.patterns.tsv.gz) $D/reads/all.patterns.tsv && echo "probes: identical"
# the genome is the released one (MtrunA17r5.0c2.genome.fa.gz, from Zenodo or left in ./rebuild_check by level 1)
cmp <(gzip -dc rebuild_check/MtrunA17r5.0c2.genome.fa.gz) $D/MtrunA17r5.0c2.genome.fa && echo "genome: identical"
# the checks that the build runs on itself
cat $D/validation_rebuild.tsv $D/validation_coordinate_map.tsv $D/validation_corrected_haplotypes.tsv
```

The steps are deterministic. Compressed files differ byte-wise between runs because gzip stores a timestamp, so
compare their content (`gzip -dc file.gz | md5sum`), not the `.gz` files.

## Level 3: the whole release

Stages E–G need two more things in the data directory: this project's gene set for the T2T v6 assembly
(`t2t/out/`), and the gene descriptions of r1.9 that it is built on. Both come from the earlier parts of the project:

```bash
conda activate medicago-v5c2 && conda activate --stack medicago-homology   # DIAMOND, see envs/
export PATH=~/mt_data/tools/bin:$PATH                                        # liftoff, minimap2, miniprot, gffread
# the archived AI-assisted review decisions (review_data/README.md)
mkdir -p ~/mt_data/t2t
tar -xzf review_data/v5_review.tar.gz -C ~/mt_data          # -> ~/mt_data/review/
tar -xzf review_data/t2t_review.tar.gz -C ~/mt_data/t2t     # -> ~/mt_data/t2t/review/
# 1. gene descriptions and TF calls for the r1.9 genes (downloads UniProt, Pfam, InterPro, PANTHER, ...: ~7 GB)
bash pipeline/run_all.sh ~/mt_data results 4
# 2. the gene set of the T2T v6 assembly (~/mt_data/t2t/out/)
bash pipeline/t2t/run_t2t.sh ~/mt_data results 4
# 3. every stage of the release, including the annotation (E), the validation (F) and the bundle (G)
bash pipeline/v5c/run_v5c.sh ~/mt_data 8
```

`run_all.sh` and `run_t2t.sh` write their outputs into `results/`. Because `results/` is under git, `git status` and
`git diff --stat results/` then show which stored outputs a re-run changed. The bundle is written to
`~/mt_data/v5c2/bundle/MtrunA17r5.0c2_bundle/`; compare its files with the Zenodo files by content, as above.
The RNA-seq part of the validation (stage F) runs only when the RNA-seq test set of
[`pipeline/compare_v5_v6/rnaseq/`](pipeline/compare_v5_v6/rnaseq/) is in `~/mt_data/cmp/rnaseq/fq`.

Do not run `pipeline/v5c/copy_to_results.sh` in this repository as it is: it was written for the original working
repository and rewrites a section of `README.md` and `docs/V5_ISSUES_REPORT.md` (published here as
`docs/ISSUES_REPORT.md`). Run it on a scratch copy if you want its output.

## Level 4: from the raw reads

Leave out the restore step, or delete `~/mt_data/v5c2/reads/counts/` and `~/mt_data/v5c2/hifi/`. Stage C then streams
the first bytes of each public Illumina file listed in
[`pipeline/v5c/reads/read_files.tsv`](pipeline/v5c/reads/read_files.tsv) (about 40 GB) through the probe counter, and
stage H streams byte ranges of the PacBio HiFi BAM of the v6 plant (GSA CRA027262, 21 GB) through the long-read
scanner. Nothing is stored. Because each file is read from its start for a fixed number of bytes or reads, the counts
are the same on every run, and the new count files can be compared with the stored ones in `results/v5c2/`.

## What cannot be re-run exactly

- **The AI-assisted reviews.** The gene descriptions were reviewed by AI reviewer, skeptic and judge agents, and
  releases 1 and 2 by independent AI reviewers. Re-running an agent gives different text, so the pipeline does not
  re-run them: it reads their archived decisions from [`review_data/`](review_data/),
  [`pipeline/v5c/data/`](pipeline/v5c/data/) and [`results/v5c2/review/`](results/v5c2/review/). The prompts are in
  [`docs/review/`](docs/review/) and the reports in [`docs/release2_review/`](docs/release2_review/).
- **Helper scripts with fixed paths.** About 20 scripts of the reviewers, the review workflows and a few evidence
  scripts contain absolute paths of the cloud workspace in which they ran
  (`/home/user/Medicago_truncatula_v5_fix_gene_description`, `/tmp/claude-0/...`). They are records of how the
  evidence tables in `pipeline/v5c/data/` and `results/audit/` were made; the build reads those tables and does not
  run these scripts. To re-run one, change its paths to your repository and data directory.
- **Inputs that may change.** UniProt, Pfam, InterPro and PANTHER "current release" files and the NCBI RefSeq
  annotation can be updated by their providers. The versions used are in
  [`docs/ISSUES_REPORT.md`](docs/ISSUES_REPORT.md) (section 7) and [`docs/PROJECT_NOTES.md`](docs/PROJECT_NOTES.md);
  stages A–D (level 2) read only the v5, v6 and Mt4.0 assemblies, which do not change. Stages E–G also read the
  RefSeq annotation release RS_2025_04, which `02_prepare_data_dir.sh` downloads and warns about if NCBI has replaced
  it.

## What is in `results/` and `review_data/`

| Folder | Content |
|---|---|
| `results/` (top level) | The r1.9 gene descriptions and TF calls: GFF3 with corrected descriptions, TSV and Excel tables, QC report, benchmarks, review decisions |
| `results/t2t/` | This project's gene set for the T2T v6.0 assembly (GFF3, proteins, descriptions, TF calls) and the v5 → v6 gene map. The v6 sequence itself is not redistributed; it is on figshare (doi:10.6084/m9.figshare.29665022) |
| `results/v5_vs_v6/` | The v5 versus v6 comparison: assembly statistics, telomeres, whole-genome alignment summaries, RNA-seq counts and differential expression on both genomes, the evidence dossier |
| `results/v5c/` | Release 1 (MtrunA17r5.0c), which release 2 starts from: its annotation, tables, genome companion files and evidence |
| `results/audit/` | The audit of release 1: the first read test, the six reviewer reports and their tables |
| `results/v5c2/` | Release 2 (this release): the probe counts of every read file and assembly (`read_test/`), the long-read test (`long_read_test/`), the independent review (`review/`), NCBI's records of the assembly (`ncbi_records/`), and the repository-sized part of the bundle (evidence, tables, genome companion files, annotation) |
| `review_data/` | Archives of the AI-assisted review of the descriptions (v5 and v6) and of the v5 versus v6 comparison workflow; [`review_data/README.md`](review_data/README.md) says how to restore them |
