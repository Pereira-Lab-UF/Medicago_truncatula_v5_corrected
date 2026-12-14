# pipeline/v5c/data: evidence tables used as inputs

## Tables from the v5 vs v6 comparison

These three tables were produced earlier in the project, during the v5 vs v6 comparison (`docs/V5_VS_V6.md`,
`results/v5_vs_v6/evidence_dossier.md`). The scripts that made them are in `../evidence_scripts/`. Those scripts contain the
absolute paths of the session in which they ran, under `/tmp/claude-0/...`; replace the scratchpad path with your
`<data_dir>` to re-run them.

| File | Rows | Produced by | Used by |
|---|---:|---|---|
| `rna_votes_nm0.tsv` | 2,021 sites | `evidence_scripts/rna_votes_nm0/`: windows of ±200 bp around each exonic v5/v6 difference, in both versions (`05_sites.py`); reads of 6 A17 root RNA-seq libraries (PRJNA554677, 3 M pairs each, mates as single reads) aligned to all windows with minimap2 splice:sr, secondary kept (`06_map_rna.sh`); per read, a vote for the version with the higher alignment score, counted only when that alignment has NM = 0 (`11_rna_adjudicate.py strict`) | `release1/C2_select.py` (veto); release 2 keeps the veto as a bar to class rules |
| `rna_votes_unique_probes.tsv` | 1,624 sites | `evidence_scripts/rna_votes_unique_probes/`: an independent re-implementation. A probe is the full equivalent-placement range of the difference plus 15-bp flanks, for each allele (`v10_kmers.py`); it is searched exactly in the raw reads (`v11_grep.sh`). Column `unique` is True when both probes occur once in their own genome and never in the other (`v19b_uniq.py`, `v20_uniq_tally.py`); the published RNA statistics use the unique probes only. The veto uses every `v5` verdict, unique or not, which errs toward keeping v5 | `release1/C2_select.py` (veto); release 2 keeps the veto as a bar to class rules |
| `new_pc_buckets.tsv` | 1,116 genes | `evidence_scripts/new_gene_buckets/`: every v6 protein-coding gene with no v5 counterpart, sorted into exclusive categories in this order: rDNA-array ORF, organelle-derived, transposon-derived, extra copy of a v5 gene, transcribed with named homology, transcribed otherwise, protein-only with named homology, protein-only otherwise (`16_buckets.py`) | `C6_assemble.py` (which new genes may be added) |

Site verdicts in both RNA tables need ≥ 3 votes. The verdict is `v6` when ≥ 80 % of the votes favour v6, `v5` when ≤ 20 % do,
and `mixed` otherwise; sites with fewer votes are `uninformative`. The `organelle_like` / `organelle_gene` flags mark sites
where organelle transcripts can carry the v5 base. `C2_select.py` ignores the veto there.

In release 2 the RNA-seq veto no longer decides a site by itself: a vetoed site is decided by the genomic reads or by
Mt4.0 like any other site, and is only barred from the class rules (`C2_select.py`).

## Tables from the audit of release 1 (used by release 2)

Made by `make_release2_tables.py` from the outputs of the audit (`pipeline/audit/`, `results/audit/`). The reviewers'
scripts that produced the underlying evidence are in `pipeline/audit/reviewers/`.

| File | Rows | Content | Used by |
|---|---:|---|---|
| `r19_independent_evidence.tsv.gz` | 44,594 genes | One row per r1.9 protein-coding gene: the NCBI RefSeq model at the locus (category, share of the CDS in the same reading frame, whether NCBI had to repair it, protein, product); in how many of soybean, chickpea and common bean a full-length homolog exists; INRAE transcript evidence (UTRs in the r1.9 GFF3); expression on the gene's own strand in the stranded libraries of the MtExpress V3 atlas; whether the gene lies antisense to an NCBI coding gene | `C6_assemble.py` (classes: independent coding evidence; transcribed short ORFs) |
| `merge_review.tsv` | 1,417 merges | Every split-gene merge of release 1: its pieces, the audit's evidence tier (A2/A1 supported, B1/B2 no independent support, C/D contradicted), the automatic verdict (FALSE, NOT_A_SPLIT) and the manual verdict | `C6_assemble.py` (which merges to make) |
| `merge_exclusions_release2.tsv` | 11 gene groups | Merges that the independent review of release 2 found to join different genes (6) or probably different genes (5), with the reason for each (`results/v5c2/review/review-annot.md`, E3) | `C6_assemble.py` (a merge that shares two pieces with a listed group is not made) |
| `refseq_split_candidates.tsv` | 310 groups | Groups of r1.9 genes that one RefSeq mRNA spans and that Mt4.0 has as one gene, not merged in release 1 | `C6_assemble.py` (step 2b) |
| `inrae_curator_models.tsv` | 86 genes | Gene models that the INRAE curator created by hand in r1.8 and r1.9 (from the release notes) | `C6_assemble.py` (never reclassified) |
| `release1_new_gene_ids.tsv` | 720 genes | v6 gene → the ID its projection got in release 1 | `C6_assemble.py` (IDs are stable between releases) |
| `label_fixes.tsv` | 59 rows | Label corrections: the four NF-YC subunits that the histone-fold rule missed; DAP-seq advice for 8 TF genes with truncated models; 35 descriptions revised in the expert review of the v6 gene set for genes whose v5 and v6 proteins are identical (`v6_review_backport_candidates.tsv`) | `C6_assemble.py` (step 7) |
| `manual_models.tsv` | 1 gene | Coding models entered by hand: the 58-aa NCR peptide at the MtNCR211 locus (`MtrunA17_Chr4g0018031`, annotated as ncRNA in r1.9; `docs/AUDIT_REPORT.md` 4.10) | `C6_assemble.py` (step 5b) |
| `v6_review_backport_candidates.tsv` | 152 genes | v5 genes whose v6 counterpart got a revised description in the expert review of the v6 gene set; the 35 with an identical protein are applied | `make_release2_tables.py` |
