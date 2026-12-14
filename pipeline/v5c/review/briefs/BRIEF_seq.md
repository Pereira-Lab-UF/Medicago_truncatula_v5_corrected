# Reviewer "review-seq": the sequence corrections of MtrunA17r5.0c2

Read CONTEXT.md in this folder first. Your folder: DATA/v5c2/review/review-seq/.

Question: is every base change in the corrected genome justified by the stated evidence, was every stated rule applied
as written, and is the corrected genome exactly "published v5 + the listed corrections"?

Do these, with your own code:
1. **Recompute the read evidence from the raw counts.** From reads/probes.clusters.tsv, reads/all.patterns.tsv, the three
   genome count files and the eight read count files (reads/read_sets.tsv), recompute for EVERY cluster: uniqueness of
   each probe, reads per read set and haplotype, and your own call (use the rules in the docstring of
   pipeline/v5c/reads/read_evidence.py; implement them yourself, including the homopolymer likelihood ratio from the
   control probes ctlH.* and the depth from ctlR.*). Compare with reads/evidence.clusters.tsv. Report every
   disagreement class with counts and examples.
2. **Re-derive the decisions.** From your evidence and the rules in the docstring of pipeline/v5c/C2_select.py (including
   the class-rule support, which you recompute), derive the decision of every difference and compare with
   differences_decisions.tsv. Report disagreements.
3. **Look for wrong outcomes, whatever the rules say.** Examples: corrected differences where reads of any read set
   carry the v5 haplotype in numbers; kept differences with strong evidence for v6; corrections by class rule in
   contexts where the tested members of the class behave differently; corrections in tandem arrays or high-copy
   repeats; the presence rules (R2: v6 haplotype present; R3: v5 haplotype absent). Use check/v6_to_v5c2.paf (v6
   aligned to the FINAL genome; it may still be being written when you start: wait until validation_realignment.tsv
   exists) to find corrected sites where v6 still differs within 3 bp, by rule. Judge whether the re-alignment check
   (C3e_realignment_veto.py, pass1/) did what it claims and whether its limits (window 3 bp; only rules R2 and C
   withdrawn) are sensible.
4. **The genome and its coordinate files.** Rebuild the genome from the published v5 + corrections.vcf.gz +
   masked_regions.bed with your own code and compare all 42 sequences. Check that the VCF is sorted, bgzip/tabix
   readable (pysam), that records do not overlap, that REF matches v5. Check edits.tsv and snvs.tsv against the VCF.
   Check both chain files and v5c_release1_to_v5c2.chain on at least 200,000 positions each with your own chain parser
   (release-1 genome: DATA/v5c/MtrunA17r5.0c.genome.fa). Check differences_not_applied.vcf.gz against the decisions table.
5. **Numbers.** Recompute the table "Result" of the issue report template (pipeline/v5c/ISSUES_REPORT_template.md,
   section 2.1) and the tables of sections 2.2-2.4 and 4.3 from differences_decisions.tsv with your own grouping code,
   and compare with DATA/v5c2/numbers.tsv if present (it may be regenerated while you work) or report your numbers.
6. **Code review** of pipeline/v5c/reads/read_evidence.py, C2_select.py, C3_genome.py, C3e_realignment_veto.py,
   C1b_extended_candidates.py: bugs, off-by-one errors, cases the code handles differently from its docstring.

Report format: as CONTEXT.md says. For each finding give what you ran and the numbers.
