# pipeline/v5c/evidence_scripts: how the input evidence tables were made

These are the scripts, as they were run, that produced the three tables in `../data/`. `../data/README.md` says what each
table is and which script made it. They were run during the v5 vs v6 comparison: the `v5_base_errors` and `gene_content`
dimensions of the comparison workflow, archived in full in `review_data/v5_v6_comparison_workflow.tar.gz`.

| Folder | Table | Steps |
|---|---|---|
| `rna_votes_nm0/` | `rna_votes_nm0.tsv` | `01_events.py` (strict events from `v6_to_v5.paf`) → `05_sites.py` (exonic sites, ±200-bp windows of both versions) → `06_map_rna.sh` (RNA reads to the windows) → `08_org.py` (organelle-like flag) → `11_rna_adjudicate.py strict` (NM = 0 votes and verdicts). `03_stats.py` gives the summary statistics |
| `rna_votes_unique_probes/` | `rna_votes_unique_probes.tsv` | `v01_parse.py`, `v02_strict.py` (independent re-parse of the alignment) → `v10_kmers.py` (allele probes) → `v11_grep.sh` (exact search in the raw reads) → `v18_rna_tally.py` (votes) → `v19b_uniq.py` (probe copy number in v5 and v6; `v19_uniq.sh` is the slower first version) → `v20_uniq_tally.py` (verdicts on unique probes) |
| `new_gene_buckets/` | `new_pc_buckets.tsv` | `03_new_genes.py` (v6 protein-coding genes without a v5 counterpart) → `13_new_vs_v5locus.py` (what v5 has at the locus) → `16_buckets.py` (categories); `common.py` and `fam.py` are shared helpers |

The scripts contain the absolute paths of the session that ran them (`/tmp/claude-0/...scratchpad`). That directory is
the `<data_dir>` of `docs/PROJECT_NOTES.md`; adjust the paths to re-run them.
