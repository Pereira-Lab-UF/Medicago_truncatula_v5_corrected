# Brief: audit-seq — the sequence-error conclusions and the corrected genome

First read `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/AUDIT_CONTEXT.md` (paths, rules, deliverable). Your directory is `S/audit/audit-seq/`.

## Claims in your part (report sections 2, 5.1 and the genome items of 5.3)

1. In confident one-to-one alignment blocks, v5 and the T2T v6 assembly differ at 46,103 sites; insertions in v6 outnumber
   deletions (37,542 vs 2,055), 34:1 inside homopolymers ≥ 4 bp. Conclusion drawn: these are bases **missing from v5**
   (PacBio RS II CLR consensus under-calls), not v6 errors and not real differences between seed stocks.
2. 36,955 such insertions (52,405 bp) were restored in the corrected genome "v5c", following a policy by sequence context,
   an RNA-seq veto and a "complex difference" rule (`pipeline/v5c/C1_events.py`, `C2_select.py`, `C3_genome.py`).
3. 845 SNVs lie in nuclear organelle-derived sequence where v5 carries the organelle base; conclusion: v5 homogenised these
   copies to the organelle genome (probably during short-read polishing); 835 were set to the v6 base.
4. 10 of the 32 unplaced contigs duplicate chromosome sequence and were hard-masked (`C0_redundant_contigs.py`), removing
   53 genes.
5. Deletions in v6 (2,055), SNVs outside organelle-derived copies (5,661) and indels ≥ 50 bp were left as in v5 because
   there is no directional evidence.
6. v5c is exactly v5 + the corrections VCF + the masking BED; the chain files convert coordinates correctly; re-aligning v6
   to v5c leaves 8,352 differences, all of them deliberately kept.

## Tests wanted (add your own; the point is to try to break the claims)

A. **Policy and bookkeeping.** From `S/v5c/events.tsv` and `R/results/v5c/evidence/v5_v6_differences_with_decisions.tsv.gz`
   recount every class with your own code. Check a sample of the context annotations that drive the policy
   (`homopolymer_run`, `tandem_copies`) against the v5 sequence. Look for decisions that violate the stated rules in either
   direction, and for rule interactions that produce odd results (the RNA veto, the 30-bp complex rule, adjacent events).

B. **Independent evidence 1: NCBI's own disagreement with the v5 sequence.** In the RefSeq (Gnomon) annotation of the v5
   assembly, models whose evidence disagreed with the genome carry notes such as "The sequence of the model RefSeq protein
   was modified relative to this genomic sequence to represent the inferred CDS: inserted 1 base in 1 codon" (also
   "deleted …", "substituted … at … genomic stop codon"). These were produced by NCBI from transcript and protein
   alignments, with no knowledge of v6. Do they coincide with the sites v5c corrected? Quantify in both directions:
   corrected insertions inside r1.9/RefSeq CDS that NCBI had flagged; NCBI-flagged insertions that v5c corrected / that v6
   also shows but v5c left / that v6 does not show; NCBI "deleted bases" versus the v6 deletions that were **not**
   corrected (does NCBI's evidence say some of those are v5 errors too?).

C. **Independent evidence 2: the older A17 assembly Mt4.0** (JCVI; BAC-based Sanger plus Illumina; NCBI assembly
   GCF_000219495.3 / GCA_000219495.2, downloadable over https from the NCBI genomes FTP). It was built with technologies
   that do not have the CLR homopolymer bias. For every difference (or a large random sample per class), ask which allele
   Mt4.0 carries, using exact allele probes (flanks plus the whole range over which an indel can be shifted) that are
   unique in v5 and v6. Report by class: corrected insertions (by context), uncorrected insertions, deletions in v6,
   SNVs (organelle-like and others). This tells us both whether the corrections are right and whether the differences left
   uncorrected are v5 errors, v6 errors or real stock differences.

D. **The 10 masked contigs.** Align all 32 unplaced contigs directly to the v5 chromosomes (and to v6). Is each masked
   contig a duplicate of v5 chromosome sequence (identity, coverage)? Is anything unique lost? Are any of the 22 kept
   contigs equally redundant? For the 53 removed genes: does each have a chromosomal twin gene in r1.9 (same protein)?

E. **Organelle-derived sites.** Test the reasoning as well as the result: sample the 835 corrected and the 10 vetoed
   sites; inspect v5, v6 and organelle sequence. Could the v6 assembly be the one that is wrong here? Confirm that the
   chloroplast and mitochondrial sequences themselves are untouched in v5c.

F. **The corrected genome.** With your own code: v5c == v5 + VCF + mask? At every corrected site, does v5c equal v6 in a
   ±20-bp window (use the v6 coordinates and strand in the decisions table), and at every kept site equal v5? Is the VCF
   well-formed (REF matches v5, indels left-aligned as claimed)? Test both chain files with an independent liftover
   implementation (e.g. `pyliftover` or CrossMap from pip) on ≥ 100,000 random positions spread over all sequences.

G. **Re-alignment claim.** From `S/v5c/check/events.tsv` (differences between v6 and v5c) recount section 5.1 and test
   "no isolated new difference was introduced".

H. **Look at the data.** Print v5 / v5c / v6 windows for 40 random corrected and 40 random uncorrected sites, stratified by
   class, and say for each whether the class and the decision look right.

I. **Alternative explanations.** State explicitly which alternatives to "v5 under-called homopolymers" the available
   evidence does and does not exclude.

The coordinator is testing the same sites against independent A17 Illumina reads; do not do that. Literature on how the
two assemblies were made is covered by another auditor (audit-facts), but read what you need.
