# Pipeline

The code that produced MtrunA17r5.0c2 and the earlier parts of this project. It is published as a record of how
every file was made, so that each step can be read and checked. It is not a packaged tool: see
[Running the code](#running-the-code) before you try to run it.

Code license: MIT ([`LICENSE`](LICENSE)). Copied from the original working repository at commit `31014f1`
(13 November 2026), the commit that built the released files.

## What is where

| Folder | What it does | Described in |
|---|---|---|
| [`v5c/`](v5c/) | **Builds MtrunA17r5.0c2**: finds the v5/v6 differences, decides each one (reads, Mt4.0, class rules, long reads), writes the corrected genome, lifts and repairs the annotation, and packages and validates the release. Entry point: `v5c/run_v5c.sh` | [`v5c/README.md`](v5c/README.md), [`docs/ISSUES_REPORT.md`](../docs/ISSUES_REPORT.md) |
| [`audit/`](audit/) | The audit of release 1, including the read test (probe builder and probe counter, `audit/read_test/`) that release 2 relies on | [`audit/README.md`](audit/README.md), [`docs/AUDIT_REPORT.md`](../docs/AUDIT_REPORT.md) |
| [`compare_v5_v6/`](compare_v5_v6/) | Whole-genome comparison of v5 with the T2T v6.0 assembly, and the RNA-seq test on both genomes | [`compare_v5_v6/README.md`](compare_v5_v6/README.md), [`docs/V5_VS_V6.md`](../docs/V5_VS_V6.md) |
| Top-level scripts `00_download.sh` to `13_export_gff.py`, `run_all.sh` | The evidence-based gene descriptions and transcription-factor calls for the r1.9 genes (the first part of this project), which MtrunA17r5.0c2 carries | [`docs/METHODS.md`](../docs/METHODS.md) |
| `gff_to_gtf.py`, `gtf_resolve_overlaps.py`, `check_gtf.py`, `simulate_counting_test.py`, `make_bundle.py` | GTF conversion, the counting GTF (same-strand overlaps resolved) and its tests | [`docs/USAGE.md`](../docs/USAGE.md) |
| [`t2t/`](t2t/) | A gene set for the T2T v6.0 assembly (EviAnn models with the v5 labels). v5c uses it to replace and add gene models | [`docs/T2T_METHODS.md`](../docs/T2T_METHODS.md) |
| `review_tools.py`, `review_workflows/`, `archive_review.sh`, `v5c/review/`, `audit/briefs/`, `audit/reviewers/` | The AI-assisted expert review (reviewer, skeptic, judge) of descriptions, and the briefs and scripts of the independent AI reviewers of the audit and of release 2 | [`docs/review/`](../docs/review/), [`docs/release2_review/`](../docs/release2_review/) |

## Running the code

- **Inputs.** All inputs are public: the published v5 genome and r1.9 annotation, the T2T v6.0 assembly and its
  EviAnn annotation, Mt4.0, NCBI RefSeq, public A17 Illumina reads and the PacBio HiFi reads of the v6 plant. The
  accessions are in [`docs/ISSUES_REPORT.md`](../docs/ISSUES_REPORT.md), section 7, and in
  `v5c/reads/read_files.tsv` and `v5c/hifi/hifi_files.tsv`. `00_download.sh` fetches the inputs of the
  description pipeline.
- **Data directory.** The scripts expect one data directory, with the layout described in
  [`docs/PROJECT_NOTES.md`](../docs/PROJECT_NOTES.md). `v5c/run_v5c.sh <data_dir> [threads]` lists the inputs it
  needs from it.
- **Tools.** minimap2, Liftoff, miniprot, gffread, DIAMOND, subread (featureCounts), htslib/pysam and Python 3 with
  the usual scientific packages, at the versions in [`docs/ISSUES_REPORT.md`](../docs/ISSUES_REPORT.md), section 7.
  [`envs/`](../envs/) has them as conda environments, and `reproduce/02_prepare_data_dir.sh` installs Liftoff and
  makes the `tools/` layout that `v5c/run_v5c.sh` expects. Two small C programs (`audit/read_test/probecount.c`,
  `v5c/hifi/hifiscan.c`) are compiled with `gcc` by the scripts.
- **Stored intermediate results.** [`results/`](../results/) and [`review_data/`](../review_data/) hold the
  intermediate results of the release build, copied unchanged from the original working repository: release 1, the
  probe counts of every read file, the long-read test, the v6 gene set, the comparison tables and the archived review
  decisions. With them, the decisions can be rebuilt without downloading the reads. The `results/...` paths in the
  scripts and READMEs refer to this folder. [`REPRODUCE.md`](../REPRODUCE.md) gives the steps, from a quick
  check of the genome to a full rebuild.
- **Hard-coded paths.** About 20 helper scripts, mostly the independent reviewers' scripts, the review workflows
  and a few evidence scripts, contain absolute paths of the cloud workspace in which they were run
  (`/home/user/Medicago_truncatula_v5_fix_gene_description`, `/tmp/claude-0/...`). Change them to your own paths
  before running these scripts. The main entry points (`run_all.sh`, `t2t/run_t2t.sh`, `v5c/run_v5c.sh`) take the
  data directory as an argument.
- **Document names.** Inside the pipeline, `docs/V5_ISSUES_REPORT.md` is the report published here as
  [`docs/ISSUES_REPORT.md`](../docs/ISSUES_REPORT.md), and `review/` (in the release bundle) is
  [`docs/release2_review/`](../docs/release2_review/).

## How the code was written

The analyses and this code were written with an AI assistant (Claude, Anthropic) at the direction of the project
lead. Each step is checked by the validation scripts (`v5c/C9_validate.py`, `v5c/C9b_check_bundle.py`), whose
results are in [`evidence/`](../evidence/) as `validation_*.tsv`.
