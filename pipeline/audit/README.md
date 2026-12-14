# pipeline/audit: code of the audit of 2026-11-11

The audit is described in `docs/AUDIT_REPORT.md`; its results are in `results/audit/`. This folder holds the code that
produced them. Paths inside the scripts point to the session's data directory (layout in `docs/PROJECT_NOTES.md`) and
must be adapted before re-running.

| Folder | Contents |
|---|---|
| `briefs/` | The shared context (`AUDIT_CONTEXT.md`) and the brief given to each of the six reviewers |
| `reviewers/<name>/` | Each reviewer's own scripts, as left by the reviewer. The run order is at the end of each report in `results/audit/reviewer_reports/` |
| `read_test/` | The coordinator's read test (below) |
| `coordinator/` | Tables built from the reviewers' outputs and the read test; MtExpress checks; the RNA-seq mapping shared with the reviewers |

## read_test: which allele do other A17 stocks carry?

Public whole-genome Illumina reads of A17 are searched for exact probes of the v5 allele and of the v6 allele at every
v5/v6 difference. Nothing is aligned; a read counts when it contains a probe (or its reverse complement) exactly.

| Step | Script | Does |
|---|---|---|
| 1 | `build_probes.py` | Groups differences closer than the probe flank into clusters and writes, for each cluster, the v5 haplotype and the v6 haplotype over the full placement range plus 20 bp on each side (probes over 130 bp are not used). Also writes the v5c haplotype, to check that v5c carries the intended allele |
| 2 | `build_controls.py` | Control probes: random windows of 41–121 bp (expected depth), and homopolymers of 4–24 bp on which v5 and v6 agree, each with its length n, n − 1 and n + 1 (the error profile of the reads) |
| 3 | `junction_probes.py` | Probes of 41 and 61 bp across the chr4/chr8 junctions of v5 and of v6, and of the flanks |
| 4 | `probecount.c` | Counts exact matches of every probe on both strands in a FASTQ or FASTA stream (2-bit rolling hash of a 31-mer seed, then verification). Checked against a brute-force count. Also run on the v5, v6 and v5c genomes to find the probes unique to one assembly |
| 5 | `fetch_ordered.py`, `run_dataset*.sh`, `queue*.sh` | Stream each ENA FASTQ file through the counter (ordered range requests with retries) |
| 6 | `analyze_reads.py` | Per read set: depth and error-profile controls, verdict per site (likelihood ratio against the control profile for 1-bp homopolymer indels, else ≥ 4 reads and 80 %), agreement between read sets |
| 7 | `aggregate_reads.py` | Per read set: reads per class, and for 1-bp homopolymer differences the share of reads with the v5 length against the control share, by run length |
| 8 | `presence_reads.py`, `snv_presence.py` | Is each haplotype present at single-copy depth? Used where one allele is not unique (organelle-derived and multi-copy sites) |
| 9 | `pooled_sites.py` | One verdict per site over all read sets |
| – | `site_lookup.py` | Read counts at named positions |

Build the counter with `gcc -O2 -o probecount probecount.c`.

The probe counts of every read set are committed in `results/audit/read_test/counts/`, so steps 6–9 can be re-run without
downloading the reads: unpack them into `counts/<label>.counts.tsv` next to `probes.clusters.tsv` and the genome count
files. The genome count files (`genome_v5.counts.tsv`, `genome_v6.counts.tsv`) are made by running the counter with `-a`
on each genome FASTA.

## coordinator

| Script | Does |
|---|---|
| `build_site_evidence.py` | `results/audit/tables/site_evidence.tsv.gz`: every v5/v6 difference with reads per stock, pooled verdict, Mt4.0 allele (from `audit-seq`), like-for-like context and an audit call |
| `build_gene_flags.py` | `results/audit/tables/v5c_release1_gene_flags.tsv.gz`: the gene-level problems found in release 1, joined from the reviewers' outputs |
| `mtexpress_by_class.py`, `mtexpress_merges.py`, `extract_zip_range.py` | Expression of r1.9 genes by v5c class, and co-expression of merged pieces, in the INRAE MtExpress V3 atlas (the counts matrix is extracted from the atlas zip by HTTP range) |
| `map_rnaseq_v5c.sh` | The RNA-seq alignments on v5c shared with the reviewers |
