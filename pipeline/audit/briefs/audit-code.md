# Brief: audit-code — correctness of the code that built the corrected genome and annotation, and of its outputs

First read `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/AUDIT_CONTEXT.md` (paths, rules, deliverable). Your directory is `S/audit/audit-code/`.

Scope: `R/pipeline/v5c/` (`v5c_lib.py`, `C0`–`C9`, `run_v5c.sh`), `R/pipeline/gff_to_gtf.py`,
`R/pipeline/gtf_resolve_overlaps.py`, and the files they produced: `S/v5c/**` and
`S/v5c/bundle/MtrunA17r5.0c_bundle/**` (= what users received) and `R/results/v5c/**`.

The author validated the pipeline mostly by end-to-end outcomes (genome rebuilds from the VCF, r1.9 CDS re-translation,
no internal stops, GTF structural checks). Assume there are bugs those checks cannot see. Find them.

## What to do

A. **Read every script line by line** for logic errors that change results: off-by-one errors and 0-/1-based mix-ups
   (events are 0-based "insert before tpos", GFF is 1-based inclusive, PAF is 0-based half-open, the `cs` tag is on the
   target strand), strand handling of v6 coordinates, ties and ordering, stale variables, silent `except`/fallbacks,
   set/dict iteration order, string matching on free text (`change`, `fate`, flags) that can mis-fire, thresholds that
   differ from what the documentation says. For every suspected bug, **prove it with a concrete case from the data** (a
   gene ID, a coordinate) or with a small synthetic test; do not report speculation as a bug.

B. **Unit-test the coordinate machinery** (`Mapper.point/feature/back`, the chain writer, the gene-aware lifting in `C4`,
   the back-lift in `C7`) with synthetic sequences and insertions: feature boundaries exactly at an insertion slot, inside
   the equivalence interval of a homopolymer, adjacent insertions, insertion at position 0 and at the sequence end,
   features on masked contigs, minus-strand features.

C. **Invariants on the delivered files** (write checkers; report every violation with counts and examples):
   - GFF3s (v5c and original-coordinate versions): unique IDs, every Parent exists, children inside parents, same
     sequence and strand, CDS phases correct, CDS length multiple of 3 for protein-coding transcripts, start/stop codons
     on the genome (v5c genome for the v5c GFF3), UTRs consistent with exon minus CDS, no zero or negative-length
     features, coordinates within sequence length, gene feature types consistent with `gene_class`.
   - Genes: no two distinct protein-coding genes with overlapping CDS on the same strand (list them if any); no gene on a
     masked contig; every r1.9 gene accounted for exactly once in the id map with a fate consistent with the GFF3; merged
     genes list their pieces and the pieces are gone; new gene IDs unique and well-formed.
   - Original-coordinate GFF3: r1.9 transcripts identical to the published r1.9 GFF3 (exon and CDS coordinates); for
     v6-derived transcripts, translate the CDS on the published v5 genome and on v5c and report how many differ (the
     report says 141 need v5c-only bases and are flagged with `v5_cds_note`; are all such transcripts flagged, and only
     those?).
   - GTFs (all / counting / scRNA, both coordinate systems): gene and transcript records consistent with exons, attribute
     syntax valid for STAR/featureCounts/Cell Ranger, the same gene set as the GFF3 minus the documented exclusions,
     `counting_gtf_excluded.tsv` consistent with the rule in `gtf_resolve_overlaps.py` (re-derive the exclusions).
   - Sequence files: every protein = translation of its CDS on v5c; transcripts = spliced exons; `tx2gene.tsv`,
     `gene2go.*`, the gene tables and the xlsx agree with the GFF3 (gene counts, classes, IDs).
   - Tables: `gene_annotation.tsv.gz` and `MtrunA17r5.0c_gene_table.tsv.gz` row-by-row consistent with the GFF3
     attributes; description/TF fields of unchanged genes equal to the v5 table (`R/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz`).
   - `md5sums.txt` matches the bundle files.

D. **Re-derive selected numbers with independent code**: the 191 / 79 / 3 CDS statuses of `C4` (re-translate every r1.9
   CDS on v5 and on v5c yourself from the GFF3s and FASTAs), the 1,417 merges and 3,005 pieces, 720 new genes, 17,951
   isoforms on 8,899 genes, 53 genes removed on masked contigs, class counts.

E. **Isoforms and merges as built by `C6`**: for a random sample of 200 added isoforms and 100 merged genes, check that
   the transcript on v5c has the same intron chain as the source v6 transcript (through the Liftoff projection
   `S/v5c/liftoff/v6_on_v5c.gff3_polished`) and the same protein as in v6 (`R/results/t2t/MtA17_T2T_v6.0.proteins.faa.gz`
   or re-translate from the v6 GFF); report mismatches. Check the rule "an added isoform overlaps no other gene".

F. **`run_v5c.sh`**: would it reproduce the delivered files from a clean data directory (order of steps, paths, the
   Liftoff index-cache deletion, anything that was done by hand in the session and is missing from the script)? Do not
   re-run the heavy steps; reason from the script and the timestamps/contents of `S/v5c/`.

Report bugs by impact: (1) changes sequence or coordinates users rely on, (2) changes gene models/classes/IDs,
(3) changes tables or documentation numbers, (4) cosmetic. For each: evidence, affected count, fix.
