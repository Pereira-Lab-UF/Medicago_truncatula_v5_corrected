# pipeline/v5c/release1: the genome rules of release 1, frozen

`C2_select.py` and `C3_genome.py` are the two scripts that decided and applied the sequence corrections of
MtrunA17r5.0c **release 1** (2026-10-22), unchanged from commit `f2b87a8`. Release 1 corrected whole classes of
differences between v5 and v6 on the direction of the comparison, with an RNA-seq veto.

They are kept because release 2 starts from release 1: the candidates outside the strict alignment blocks were found by
aligning v6 to the release-1 genome (`../C1b_extended_candidates.py`), and every release-2 decision is reported next to
the release-1 decision. `../run_v5c.sh` (stage A) runs them.

The rest of the release-1 pipeline (annotation, bundle, validation) is not needed for release 2. It is in the history
of this repository: `git show 29bd5e1:pipeline/v5c/` (as delivered) or `f2b87a8` (with the audit's notes).
