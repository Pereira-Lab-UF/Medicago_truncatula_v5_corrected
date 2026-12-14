# Reviewer "review-docs": the bundle and its documents (MtrunA17r5.0c2)

Read CONTEXT.md in this folder first. Your folder: DATA/v5c2/review/review-docs/.

The deliverable is the folder DATA/v5c2/bundle/MtrunA17r5.0c2_bundle/ (and its zip). The project owner will hand it to
the authors of the published genome. It contains three documents whose numbers are filled in from the build by
pipeline/v5c/C8b_readme.py: README.md (template pipeline/v5c/bundle_README_v5c.md), ISSUES_REPORT.md (template
pipeline/v5c/ISSUES_REPORT_template.md) and section 9 of AUDIT_REPORT.md (template
pipeline/v5c/AUDIT_section9_template.md). DATA/v5c2/numbers.tsv lists every number that was filled in.

Question: can a critical reader trust the documents? Is every number and every statement in them supported by the files
in the bundle, and do the files in the bundle agree with each other?

Do these, with your own code:
1. **Every number.** For README.md and ISSUES_REPORT.md in the bundle and for section 9 of AUDIT_REPORT.md: recompute
   each number and each table from the bundle's own files (genome/, annotation/, tables/, evidence/, sequences/,
   validation/) with your own code, not with C8b_readme.py. Report every number you could not reproduce, with your
   value and the file you used. Numbers that come from the audit of release 1 (docs/AUDIT_REPORT.md sections 1-8,
   results/audit/) may be checked against those sources instead. Say which numbers you did not check.
2. **Every statement.** Read the three documents as a sceptical genome scientist would. List statements that are
   stronger than the evidence shown, that are ambiguous, that contradict another part of the documents, or that a
   reader cannot verify from the bundle. Check that each file the documents name exists at that path in the bundle and
   contains what the text says (columns, units, coordinate system). Check the named examples (gene IDs, positions):
   look each one up in the tables and say whether the text describes it correctly.
3. **Consistency of the bundle.** With your own parsers: the genome FASTA against genome/*.chrom.sizes and
   per_sequence_lengths.tsv; the GFF3 against the three GTFs, the gene table, the id maps, the sequence files
   (transcripts, CDS, proteins: translate the CDS yourself) and tx2gene; the corrections VCF against
   evidence/differences_decisions (same corrections, same coordinates) and against the genome (apply the VCF to the
   published v5, DATA/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta, and compare); the chain files in both
   directions on at least 100,000 positions; the annotation on original v5 coordinates against the published genome;
   md5sums.txt against the files; the xlsx against the gene table. Report every disagreement.
4. **A user's first hour.** Follow the README as a new user would: is it clear which file to use for RNA-seq
   counting, for single-cell work, for variant coordinates, for converting coordinates from the published v5 and from
   release 1? Is anything a user needs missing from the bundle or described wrongly (GTF attributes, gene classes,
   column descriptions)? Try the documented recipes if they are runnable offline.
5. **Language and form.** The owner asks for plain, direct English that a non-native speaker reads easily: short
   sentences, defined terms, no jargon without explanation, no overstatement, no decorative phrasing. List the
   sentences that fail this (quote them, give the line), unclear table headers, broken Markdown (tables that do not
   render, lists that break), and typos.

The pipeline may be re-run while you work: the bundle folder is then deleted and rebuilt. If files vanish or change
under you, wait until DATA/v5c2/bundle/MtrunA17r5.0c2_bundle.zip is newer than every file in the folder, and say in
your report which build (see `build date` in README.md and the md5 of the genome FASTA) you reviewed.

Report format: as CONTEXT.md says. Start with a table of findings ordered by severity; for each: document, line or
section, what is wrong, your evidence (numbers, file), suggested correction.
