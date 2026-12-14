# Independent review of MtrunA17r5.0c2 (release 2)

Before release 2 was finished, a complete build of it was reviewed by two independent AI reviewers (Claude Fable 5.2,
run as separate agents without the context of the session that built the release). Each was asked to find what is
wrong, wrote its own code and used nothing of the pipeline's.

| File | Subject |
|---|---|
| `review-seq.md` (in the bundle: `review_of_the_sequence_corrections.md`) | The sequence corrections: the read evidence recomputed from the raw counts, the decisions re-derived from the rules, a search for wrong outcomes, the genome, the VCFs and the chain files rebuilt and tested, a code review |
| `review-annot.md` (in the bundle: `review_of_the_annotation.md`) | The annotation: structure of both GFF3 files, the merged genes, the models changed by corrections, the classes, new genes, isoforms and IDs, labels, a code review |

- **The reports describe the build that the reviewers saw** (36,216 corrections, 1,343 merged genes), not the final
  one. The final build was made after their findings.
- **What was done about each finding** is in `docs/AUDIT_REPORT.md`, section 9.5 (in the bundle: `AUDIT_REPORT.md`).
- **The briefs** given to the reviewers are in `pipeline/v5c/review/briefs/`, and the scripts they wrote in
  `pipeline/v5c/review/reviewers/`.
- **Limits.** The reviewers could not check the read counts against the reads, the derivation of the differences
  from the first alignment, or the construction of the probes. The documents and the bundle were not reviewed
  independently. The fixes made after the review were checked by the validation steps of the build, not by a second
  review.
- A third brief (`BRIEF_docs.md`, review of the bundle and its documents) was prepared and not run.
