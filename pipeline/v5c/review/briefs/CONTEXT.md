# Review of MtrunA17r5.0c2 (release 2 of a corrected Medicago truncatula A17 v5 genome): shared context

You are an independent reviewer. Another AI session built this release; nobody has checked it yet. The project owner
will show it to the authors of the published genome, so errors found now matter. Your job is to find what is wrong,
overstated or unverifiable, with evidence. Agreeing with the build is not the goal; neither is inventing problems.

## What the release is
- The published genome: MtrunA17r5.0-ANR ("v5", Pecrix et al. 2018), annotation INRAE r1.9.
- A telomere-to-telomere assembly of the same accession ("v6", Shen et al. 2025) was used to FIND places where the
  assemblies differ (52,494 differences). It was not used to decide them.
- Each difference was decided, in this order: (1) exact-probe counts in whole-genome Illumina reads of four other A17
  read sets, (2) the older Mt4.0 assembly, (3) class rules validated with the reads, (4) a re-alignment check that
  withdraws some corrections. Rules: docstring of pipeline/v5c/C2_select.py, reads/read_evidence.py, C3e_realignment_veto.py.
- The annotation is the INRAE r1.9 annotation lifted to the corrected genome, with split genes merged, broken models
  replaced or re-fitted, genes added from v6, classes assigned. Rules: docstring of pipeline/v5c/C6_assemble.py.
- An audit of the previous release (docs/AUDIT_REPORT.md sections 1-8) is the background for many rules.

## Where things are
- Repository (code, documents): /home/user/Medicago_truncatula_v5_fix_gene_description  (pipeline/v5c/ = this release;
  pipeline/v5c/README.md describes every step; pipeline/v5c/run_v5c.sh runs them)
- Data directory: <data_dir>  (referred to as DATA)
  - DATA/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta     published v5 genome
  - DATA/src/t2t/A17_T2T.v6.0.fa                              v6 genome
  - DATA/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_*          NCBI RefSeq annotation of v5 (gff, proteins)
  - DATA/src/mt4/                                             Mt4.0 assembly
  - DATA/v5c/                                                 release 1 build (events.tsv = first-round differences)
  - DATA/v5c2/                                                release 2 build:
      reads/probes.clusters.tsv, reads/all.patterns.tsv        probe clusters and probe sequences (<cluster>.v5 / .v6)
      reads/genome_{v5,v6,mt4}.counts.tsv                      probe counts in the three assemblies
      reads/counts/<label>.counts.tsv                          probe counts per read file (lines '#reads', '#bases' give totals)
      reads/read_sets.tsv                                      which count file belongs to which read set
      reads/evidence.clusters.tsv, reads/evidence.summary.txt  evidence per cluster (output of read_evidence.py)
      pass1/                                                   first-pass decisions and the alignment of v6 to the first-pass genome
      realignment_veto.tsv, realignment_veto_by_rule.tsv       corrections withdrawn by the re-alignment check
      differences_decisions.tsv, corrections.tsv               the final decision for every difference; the corrections
      class_rule_support.tsv                                   support of every class rule
      MtrunA17r5.0c2.genome.fa, corrections.vcf.gz, edits.tsv, snvs.tsv, *.chain, masked_regions.bed
      r19_cds_check.tsv, r19_splice_check.tsv, refit/          r1.9 models on the corrected genome; re-fitted CDS
      liftoff/v6_on_v5c2.gff3_polished                         v6 models projected onto the corrected genome
      assembly/MtrunA17r5.0c2.gff3, genes.tsv, id_map.tsv, assembly_log.tsv, summary.txt, MtrunA17r5.0c2_on_original_v5.gff3
      check/v6_to_v5c2.paf                                     v6 aligned to the final genome (minimap2 asm5 --cs, 1-Mb chunks of v6)
      validation_*.tsv                                         the build's own checks
      bundle/MtrunA17r5.0c2_bundle/                            the deliverable (when present)
- Evidence tables used as inputs by the annotation: repository pipeline/v5c/data/ (README.md there).

## Rules for you
- Read-only: do not change anything under the repository or under DATA, except your own folder
  DATA/v5c2/review/<your name>/ (create it; put your scripts and outputs there).
- Do not use the network. Do not stop or kill any process (never use pkill -f or pgrep -f). Other jobs are running on this
  4-core machine: use at most 2 threads and keep memory under 4 GB.
- Tools: python3 (standard library; pandas is available); DATA/tools/venv_de/bin/python has pysam, pandas, scipy;
  DATA/tools/bin/ has minimap2, miniprot, gffread. bcftools, samtools and bedtools are not installed.
- Write your own code for the checks. Do not reuse the pipeline's functions to check the pipeline (you may read them
  to understand the intended rule, and you should report bugs you see in them).
- Prefer checking everything over sampling when it is cheap; when you sample, say how.
- Distinguish clearly: (a) errors (the files contradict the stated rules or the data), (b) questionable rules or
  judgement calls, (c) things you could not verify, (d) things you verified and found right. Give counts and examples
  (IDs, positions) for (a) and (b).
- Your final message must contain the complete report (the caller cannot read files you write). Start it with a
  summary table of findings ordered by severity. Keep it factual and specific.
