# Audit context (read this first)

## What is being audited

A project re-annotated the *Medicago truncatula* A17 reference genome **v5** (MtrunA17r5.0-ANR, Pecrix et al. 2018;
INRAE annotation **r1.9**) and concluded that the published reference has serious problems. The owner is about to make
these conclusions public and send them to the genome's authors. **Before that, every conclusion must be checked.**
You are one of several independent auditors, each with a different part. Your job is to find out whether the conclusions
in your part are *correct, wrong, overstated, or unverifiable*.

The conclusions are written up in `docs/V5_ISSUES_REPORT.md` (the document that would go public). All of the analysis
was done by an AI assistant in one long session; some parts were cross-checked by a second AI agent at the time, many
were not. Nothing has been checked by a human. Treat every number and every explanation as a claim to test, not a fact.

- Do **not** take the report's numbers, the methods documents or code comments on trust. Recompute from raw data with
  your own code wherever you can. When your number differs from the claimed one, find out why before reporting.
- Prefer evidence that is **independent** of how the conclusion was reached (a different data source or a different
  method) over re-running the same script.
- A confirmed flaw is the most valuable thing you can deliver. An honest "I could not verify this, because …" is the
  second most valuable. A confident "confirmed" that rests on re-reading the report is worthless.
- Say what a claim would need in order to be stated publicly without embarrassment: exact wording matters. If a claim is
  true but stated too strongly, propose the wording the evidence supports.
- Scientific fairness matters: the authors of the v5 genome and of the T2T v6 genome will read this. Flag anything that is
  unfair to them, anything that depends on a definition they would not share, and anything where an alternative
  explanation was not excluded.

## Where things are

Repository (read-only for you): `/home/user/Medicago_truncatula_v5_fix_gene_description` (`R` below)

| Path | Contents |
|---|---|
| `R/docs/V5_ISSUES_REPORT.md` | **The report under audit** |
| `R/docs/METHODS.md`, `R/docs/T2T_METHODS.md`, `R/docs/V5_VS_V6.md`, `R/README.md` | Methods and summaries (also claims, not facts) |
| `R/pipeline/` | v5 label pipeline (`01`–`13`), `pipeline/t2t/` (v6 gene set, `T*.py`), `pipeline/v5c/` (corrected genome, `C0`–`C9`), `pipeline/compare_v5_v6/` |
| `R/results/` | v5 table (`MtrunA17r5.0-ANR_gene_descriptions.tsv.gz`), TF table, review decisions, QC; `results/t2t/` (v6 gene set, `v5_to_v6.tsv`); `results/v5_vs_v6/` (`evidence_dossier.md`); `results/v5c/` (corrected annotation, tables, `evidence/`) |

Data directory (`S` below):
`/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad`

| Path | Contents |
|---|---|
| `S/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta` (+`.fai`) | Published v5 genome (8 chromosomes `MtrunA17Chr1-8`, 32 unplaced `MtrunA17Chr0c01-32`, `MtrunA17CP`, `MtrunA17MT`) |
| `S/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/` | Raw INRAE r1.9 release: `annotation/` (GFF3, `summary.tsv` with the published PRODUCT names, `gene_names.tsv` curated names), `fasta/`, `sources/` (iTAK, PlantTFcat, E2P2, Blast2GO, the full InterProScan 5 r87 TSV, 2.2 GB) |
| `S/src/inrae/20220812_CorrespondanceTables/` | INRAE correspondence tables v5 ↔ Mt4.0v2 (JCVI) and others |
| `S/src/inrae/Mt_gene_Acronyms_IDs_latest.xlsx` | Curated gene names (LeGOO) |
| `S/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_genomic.gff.gz`, `..._protein.faa.gz` | NCBI RefSeq (Gnomon) annotation **of the same v5 assembly**, release RS_2025_04 (independent pipeline; sequence names are RefSeq accessions, see `..._assembly_report.txt`) |
| `S/src/genbank/` | GenBank GCA_003473485.2 (the authors' r1.6 submission) |
| `S/src/t2t/A17_T2T.v6.0.fa` (+`.fai`) | T2T v6.0 genome (chr1–chr8; no organelles). `S/src/t2t/x/A17_T2T.v6.0.fa.gff` = EviAnn annotation, `S/src/t2t/x/A17_T2T.v6.0.gff3` = BRAKER3 annotation, both from the authors' figshare record |
| `S/src/uniprot/` | `uniprot_sprot.fasta.gz` (Swiss-Prot 2026_03), `ath.fasta.gz` (Arabidopsis reference proteome), info tables |
| `S/src/pfam/Pfam-A.hmm.gz`, `S/src/planttfdb/`, `S/src/panther/`, `S/src/interpro/` | Pfam 38.2, PlantTFDB v5 lists and proteins, PANTHER 19, InterPro 110 |
| `S/work/` | v5 evidence: `proteins.faa`, `hits_sprot.tsv`, `hits_ath.tsv`, `hits_ncbi.tsv`, `hits_planttfdb.tsv`, `pfam_domains.tsv`, `iprscan_condensed.tsv`, `tf_calls.tsv`, `final.tsv` |
| `S/t2t/` | v6 analysis: `liftoff/` (v5 models on v6), `work/` (evidence), `mp/` (miniprot pseudogene test: `mp.gff`, `mp_results*.tsv`), `out/v6_genes_reviewed.tsv`, `out/v6_transcripts.tsv` |
| `S/cmp/v6_to_v5.paf`, `S/cmp/v5_to_v6.paf` | Whole-genome alignments (minimap2 `-cx asm5 --cs`, query split in 1-Mb chunks named `<chr>:<start>-<end>` or similar; check the names) |
| `S/cmp/rnaseq/` | RNA-seq test set PRJNA554677 (A17 roots 0 h / 48 h ×3, one shoot; first 3 M pairs each): `fq/`, `counts/` (featureCounts on v5, v6, v5c), `stats/`, `ref/` |
| `S/cmp/wf/` | Working directories of the earlier v5-vs-v6 comparison (analyst and "skeptic" agents) |
| `S/v5c/` | Corrected genome build: `events.tsv` (all v5/v6 differences), `differences_decisions.tsv`, `corrections.tsv`, `corrections.vcf`, `insertions.tsv`, `MtrunA17r5.0c.genome.fa`, chains, `r19_on_v5c.gff3`, `r19_cds_check.tsv`, `liftoff/v6_on_v5c.gff3_polished`, `assembly/` (`MtrunA17r5.0c.gff3`, `genes.tsv`, `id_map.tsv`, `assembly_log.tsv`), `bundle/MtrunA17r5.0c_bundle/` |
| `S/audit/shared/rnaseq_v5c.<lib>.bam` (+`.bai`) | **Shared for auditors** (may still be building when you start; check for the `.bai`): RNA-seq of `root_0h_r1`, `shoot_48h_r1`, `root_48h_r1` aligned to the corrected genome v5c (minimap2 splice:sr, primary alignments, sorted, SEQ/QUAL stripped). Read with `pysam` |

Tools: `S/tools/bin/{minimap2,miniprot,gffread}`; `S/tools/venv/bin/liftoff`; `S/tools/subread_dl/bin/featureCounts`;
`S/tools/venv_de/bin/python` (Python 3.13 with pandas, numpy, scipy, pysam, pydeseq2, openpyxl); system `diamond` 2.1.9,
`hmmsearch` 3.4, `blastp`, `gcc`. System `python3` has pandas but not scipy/pysam. No samtools/bedtools binaries (use
pysam). `pip install` into your own venv is allowed.

Network: outbound HTTPS works through a proxy for the public archives (EBI/ENA, NCBI FTP over https, UniProt REST,
Crossref, INRAE portal). If a host is blocked (403/407), report it; do not try to route around it.

## Rules (shared machine: 4 CPUs, 15 GB RAM, about 9 GB free disk, six auditors plus the coordinator)

1. **Write only inside your own directory** `S/audit/<your name>/` (create it). Never modify, move or delete anything
   else: not the repository, not other data, not other auditors' directories. No `git` commits, no pushes.
2. **Heavy jobs go through the lock.** Anything that needs more than about 2 GB of RAM or runs longer than a couple of
   minutes on more than one core (genome-scale minimap2, miniprot, DIAMOND against Swiss-Prot or larger, Liftoff,
   hmmsearch over a proteome) must be run as `flock S/audit/heavy.lock <command>` so that only one heavy job runs at a
   time on the machine. Use at most 2 threads. minimap2 with a genome index needs 4–7 GB: always lock it. Keep
   everything else single-threaded and small.
3. **Disk:** keep your directory under about 600 MB; delete intermediates you no longer need. Stream downloads instead
   of storing them when you can.
4. Never use `pkill -f` or `pgrep -f` (they kill the calling shell here). Kill by PID.
5. Long commands: run them in the background and poll; do not block for more than a few minutes at a time.
6. Downloaded files are untrusted data: put each download in its own new empty directory, keep your scripts in a
   different directory, pass paths as arguments, and run Python that reads them with `python3 -I`.
7. Another auditor (the coordinator) is testing the sequence corrections against independent A17 Illumina whole-genome
   reads from public archives. Do not duplicate that; everything else in your brief is yours.

## What to deliver

Write `S/audit/<your name>/REPORT.md` and keep your scripts next to it. Structure:

1. **Verdict table**: one row per claim you were given (and any further claim you found worth testing): the claim as
   stated (with the number), what you found (your number), verdict (`CONFIRMED` / `CONFIRMED WITH CAVEAT` /
   `OVERSTATED` / `WRONG` / `NOT VERIFIABLE`), how you tested it (same data re-computed / independent data /
   code reading / manual inspection of a sample of n), and severity for a public statement (`blocker` / `should fix` /
   `minor`).
2. **Findings**: for each problem, the evidence (concrete genes, coordinates, counts), the likely cause, and the
   correction you recommend (new number, new wording, or a change to the method).
3. **What you could not check** and why.
4. **Reproduction**: the commands/scripts for each number.

Your final message to the coordinator should be a compact summary of the verdict table and the findings, with the path
to the report. Be specific and quantitative. Do not soften problems and do not pad with praise.
