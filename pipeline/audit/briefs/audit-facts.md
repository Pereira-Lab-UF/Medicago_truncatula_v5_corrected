# Brief: audit-facts — numbers, external facts, assembly-level statements and overall logic of the report

First read `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/AUDIT_CONTEXT.md` (paths, rules, deliverable). Your directory is `S/audit/audit-facts/`.

You audit the report as a document that outside experts will read: `R/docs/V5_ISSUES_REPORT.md`, plus the v5c section of
`R/README.md`, `R/pipeline/v5c/bundle_README_v5c.md` and `R/docs/V5_VS_V6.md`.

## Part 1. Every number

Extract every quantitative statement in `V5_ISSUES_REPORT.md` (there are well over a hundred) into a table and recompute
each one from the files it is said to come from (`R/results/v5c/…`, `R/results/v5_vs_v6/…`, `R/results/t2t/…`, `S/v5c/…`).
Mark each as reproduced / differs (give your value) / cannot be recomputed from committed files (say what would be
needed). Check internal consistency: totals that should add up, the same quantity given with different values in
different places (report vs README vs bundle README vs V5_VS_V6.md), percentages, and units. Other auditors go deep on
the science of each section; you make sure the document is arithmetically and textually right.

## Part 2. External facts (web search, PubMed and bioRxiv tools are available to you; use them)

Check each against primary sources and give the source:
- The v5 paper (Pecrix et al. 2018, *Nature Plants* 4:1017): what was sequenced (platform, chemistry, coverage), how it
  was assembled, **how it was polished/corrected** (Quiver/Arrow? Illumina reads? which reads?), how unplaced contigs and
  organelle genomes were handled, how pseudomolecules were built (optical maps? genetic maps? Hi-C?). The report calls the
  errors "the error profile of PacBio CLR-era consensus" and suggests the organelle-derived copies were homogenised "most
  likely by polishing with short reads"; are these statements consistent with the published methods?
- The T2T paper (cited as Shen, Yi, Liu, Han & Feng 2025, *Mol. Plant* 18:1409–1412): check the citation; what data and
  assembler; how they annotated; what they say about differences from v5 (errors corrected in v5? the chr4/chr8
  arrangement? gene numbers?). Does anything in their paper contradict or already report what this report claims?
- The figshare record (doi:10.6084/m9.figshare.29665022): the report says the BRAKER3 GFF3 deposited there is defective
  (10,737 of 50,232 genes have only a 3-bp stop codon as CDS, no gene features). Verify this directly on
  `S/src/t2t/x/A17_T2T.v6.0.gff3`; is there an innocent explanation (a format the project misread)?
- The known A17 reciprocal translocation between chromosomes 4 and 8 (e.g. Kamphuis et al. 2007): which arrangement do
  Mt4.0 and v5 represent, and what would be expected of a new A17 assembly? Then test the report's section 4.5 on the
  data: recompute the breakpoints from `S/cmp/v5_to_v6.paf` / `v6_to_v5.paf`; use the Mt4.0 gene IDs of v5 genes
  (`mt4_gene_ids` in the v5 table) to see whether Mt4.0 agrees with v5 or with v6 in the swapped arms; is "both assemblies
  are contiguous across their own junctions" true (look for gaps (N runs) near the four junctions in both assemblies)?
  Say what can be concluded and what the report should say.
- Satellite names used in the report ("CentM168/CentM183"), the centromere and rDNA statements in section 4.1–4.2: where
  do the names and numbers come from (`R/results/v5_vs_v6/evidence_dossier.md`, the v6 TE annotation
  `S/src/t2t/A17_T2T.v6.0.TE.gff3`), and do they match the literature (MtR1/MtR2/MtR3)?
- Any other statement of fact about third-party tools or resources (PlantTFDB definition, iTAK/PlantTFcat, E2P2, LeGOO,
  EviAnn evidence classes, Gnomon notes).

## Part 3. Logic and fairness

Read the report as a sceptical referee who knows legume genomics. List every place where the conclusion goes beyond the
evidence, where an alternative explanation is not addressed, where a term is undefined or a definition is doing the work
(e.g. "not intact protein-coding genes", "split genes", "missing genes", "errors"), where the tone would be unfair to
the v5 or v6 authors, and where a reader could not reproduce or check a statement. Check also that the report's own
limitations section is complete. Propose concrete rewording.

## Part 4. Reproducibility of the deliverable

Without re-running the heavy pipeline: is everything the report cites actually present in the repository or the bundle
(file names, columns as described)? Do the example commands in the report work (`samtools` is not installed; use an
equivalent to verify the example coordinates and sequences in section 2.1 against both genomes)?
