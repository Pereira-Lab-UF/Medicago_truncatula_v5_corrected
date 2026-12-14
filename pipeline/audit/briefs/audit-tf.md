# Brief: audit-tf — the gene-description and transcription-factor conclusions about the published r1.9 annotation

First read `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/AUDIT_CONTEXT.md` (paths, rules, deliverable). Your directory is `S/audit/audit-tf/`.

## Claims in your part (report section 3.6; `R/README.md` sections "Your two examples", "Why the published descriptions go wrong", "Transcription factors (DAP-seq)", "How reliable…"; `R/docs/METHODS.md`; `R/results/summary.md`, `benchmarks.md`, `quality_control.md`)

1. In the INRAE r1.9 annotation a gene's published name comes from whichever automatic tool "wins"; a PlantTFcat or iTAK
   regulator call overrides the InterPro-based name.
2. Of 3,458 genes whose published name comes from a PlantTFcat/iTAK TF or regulator label, **1,383 are not DNA-binding
   transcription factors**: 494 "C2H2" (RING/SINA E3 ligases, U1-type fingers, enzymes), 295 WD40 scaffolds named
   "transcription factor WD40-like family", 130 CCHC zinc knuckles, 94 "Hap3/NF-YB" (histones, NC2, DNA polymerase ε
   subunits), 44 "GRF" (GRF-type zinc-finger proteins unrelated to growth-regulating factors).
3. The two worked examples: `MtrunA17_Chr4g0030951` published "Putative transcription factor Hap3/NF-YB family" is a
   histone H2B; `MtrunA17_Chr5g0424971` published "Putative transcription factor C2H2 family" is a SINA-like E3 ligase.
4. E2P2 enzyme names: 726 of 8,097 partly or not supported (examples "codeine 3-O-demethylase", "akuammiline synthase",
   "methanosarcina-phenazine hydrogenase" for chloroplast NdhE).
5. Curated (LeGOO) names: 42 of 4,403 are contradicted by the protein, "apparently ID-mapping errors" (18 of the 20
   "MtFIE" genes are other WD40 proteins; MtCYP96J18 is a VPS2/ESCRT-III protein; MtPDF2 is a PP2A A-subunit;
   MtHDMA4/5/7/8/9 are SWI3 proteins).
6. 2,421 placeholder-named genes now have an evidence-based function.
7. Benchmarks: corrected descriptions agree with NCBI RefSeq names for 81 % of 26,210 shared loci versus 58 % for the
   published ones; TF calls reach 95.8 % precision and 94.5 % recall against PlantTFDB, versus 54.5 % / 80.1 % for
   "published name contains transcription factor", 56.7 % / 95.7 % for PlantTFcat and 92.4 % / 94.7 % for iTAK.
8. 2,058 DNA-binding TFs in v5; DAP-seq recommendations per gene (`R/results/transcription_factors.tsv`).

## Tests wanted (add your own)

A. **Recompute from the raw INRAE release** (`S/src/inrae/…FunctionalAnnotation/annotation/summary.tsv`, `sources/iTAK`,
   `sources/PlantTFcat`, `sources/E2P2`, the raw InterProScan TSV) with your own code: how the PRODUCT name relates to
   each source, the precedence claim, the counts by source, and the two examples (print their raw rows from every source).

B. **Is "not a DNA-binding TF" fair for each sub-group?** iTAK distinguishes transcription factors (TF) from
   transcriptional regulators (TR), and PlantTFcat families include chromatin and co-regulator families by design. For the
   1,383: how many did the source tool itself label as a regulator (not a TF), and INRAE's naming turned that into
   "transcription factor"? How many are regulators of transcription in the broad sense (chromatin, co-regulators, general
   TFs) versus proteins with no relation to transcription (E3 ligases, histones, enzymes)? Verify each sub-count in
   claim 2 from raw domain evidence (the INRAE InterProScan output is independent of this project's Pfam scan). Does
   PlantTFDB's own *M. truncatula* list (`S/src/planttfdb/Mtr_TF_list.txt.gz`, Mt4.0 IDs; map with the INRAE
   correspondence table) contain any of the 1,383?

C. **Independent sample.** Fixed-seed random samples: 60 of the 1,383 "not TF", 40 TF-labelled genes confirmed as TFs,
   40 genes called TF by this project that the published name did not call TF, 40 E2P2 "not supported", all 42 curated
   contradictions. Judge each from raw evidence yourself (domains with coordinates and scores, homologs, what the family
   literature says) without looking at the project's rationale first; then compare. Report agreement with 95 % intervals
   and list every disagreement.

D. **The curated-name claim** is the most delicate (it says an expert-curated list is wrong). Open
   `S/src/inrae/Mt_gene_Acronyms_IDs_latest.xlsx` and `annotation/gene_names.tsv`: what exactly do the curated entries
   say for the 42 genes (acronym, full name, reference, any qualifier such as "-like" or a family numbering)? Is "MtFIE"
   really assigned to 20 genes as a specific name, or is it a family label? Is "ID-mapping error" supported, or are other
   explanations as likely? Give the fair wording.

E. **Benchmarks.** Re-derive claim 7 from the tables and scripts (`pipeline/09_evaluate.py`), check the denominators and
   what "agree" means, and whether the comparison is fair to the published names (e.g. RefSeq names are themselves
   automatic; does the corrected description get credit merely for copying RefSeq-like wording? The methods say RefSeq
   was never used to choose a name; verify in `pipeline/07_integrate.py`).

F. **False negatives and positives in the TF table.** PlantTFDB TFs that the table calls non-TF, and the reverse; TFs
   rejected because the v5 gene model is split or truncated (are they clearly flagged?). The project recently found that
   a later review round (on the v6 gene set) changed 107 labels for proteins identical in v5 and that 4 TF calls flip to
   "yes" (three MYB26-like genes `MtrunA17_Chr8g0342461/0342471/0342531` and bHLH `MtrunA17_Chr8g0336671`); these were
   never applied to the v5 files. Judge those four yourself.

G. **Wording.** For each headline claim, the statement the evidence supports. In particular: is "not DNA-binding
   transcription factors" the right framing, given that PlantTFDB's definition (sequence-specific DNA binding) was chosen
   by this project and the INRAE labels may have intended "transcription-related"?
