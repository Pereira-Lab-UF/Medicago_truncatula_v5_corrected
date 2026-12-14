# audit-facts — final report

**I could not write `S/audit/audit-facts/REPORT.md`.** The environment blocks subagents from writing report files. The full report is below; please save it at that path if you want the file. My 20 scripts are in `S/audit/audit-facts/scripts/` (`n01`–`n20`), downloads (all untrusted, one directory each) in `S/audit/audit-facts/dl/`. Directory size is 14 MB.

## Compact summary

**Overall.** About 190 quantitative statements; about 150 recomputed. About 125 reproduce exactly, about 20 differ or are mislabelled, about 25 cannot be recomputed from committed files.
- These reproduce exactly:
  - all headline counts: 36,955 / 52,405 bp; 835; 1,417 / 3,005; 720; 10,431; 17,951 / 8,899; 51,768 genes / 71,413 transcripts; genome 430,008,013 → 430,060,418 bp;
  - every number in the 5.1, 5.2 and 5.3 validation tables;
  - every count in the bundle README;
  - the coordinate convention, for **all 46,103** committed differences (100 % allele match in both genomes).

**Blockers (3).**
1. **Section 4.5 (chr4/chr8) is framed wrongly.**
   - The v5 junctions are exactly where Kaur et al. 2021 (*IJMS* 22:4326, doi:10.3390/ijms22094326) place the known A17 4/8 translocation versus R108 (v5 Chr4 46.93 / Chr8 37.03 Mb). Kamphuis et al. 2007 (*New Phytol* 174:299, doi:10.1111/j.1469-8137.2007.02039.x) documented this translocation genetically in A17.
   - Mt4.0 agrees with v5: Chr4-distal genes carry 1,814 `Medtr4g` IDs and 0 `Medtr8g`.
   - INRAE's v5→R108 table agrees too: Chr4-distal → R108 scaffold 8 (1,568 genes); Chr8-distal → scaffold 4 (1,163 genes).
   - **So v5 carries the documented A17 karyotype and v6 has the R108-like one.** The v6 plants very probably lack the A17 translocation, i.e. they likely come from a different lineage.
2. **The v6 gene models are not the v6 authors' annotation.**
   - The paper describes BRAKER3 + GSAMan ("50,237 high-confidence gene models").
   - The EviAnn file used here was added in figshare v3 on 2025-09-05, after publication, and is undescribed.
   - 861 of the 1,334 EviAnn-based merges rest on protein-only models.
   - The "defective" BRAKER3 GFF3 numbers are exact (10,737 / 50,232; no gene lines). But the authors' CDS FASTA holds full-length CDSs for 12,106 of the 12,367 affected transcripts, and their protein FASTA equals the transcripts that do have CDS rows. This is a file-format loss, not a wrong gene set.
3. **The section 3.4 reliability statement misdescribes its own QC.**
   - "95–100 % / 76 % confirmed" comes from a fresh sample of only the 4,318 genes whose class changed during rule tuning.
   - The stratified all-class sample (optimistic, because the rules were tuned on it) gives pseudogene coding-status error 4/38 (11 %) and class errors of 17–28 %.
   - "Not intact protein-coding genes" for 5,273 "unsupported ORFs" is a definition (absence of support), not evidence.

**Numbers that differ or are mislabelled.**
- The "563 : 0" row is an artefact: a deletion's own unit counts as a v5 copy. Like-for-like it is 563 : 143 (≈ 4 : 1), below the pipeline's own ≥ 7 : 1 rule. "1-bp non-repetitive" becomes 10–16 : 1 instead of 28 : 1. Homopolymer ≥ 4 is robust (35–39 : 1).
- The "unique probe" statistics are all-probe counts. Unique-only: 1-bp insertions 228/3/114 (not 259/7/119); ≥ 2 bp 18/2 (not 21/4); SNVs 8 v5 vs 3 v6 (not 26 vs 8; genes 8 vs 3, not 21 vs 5).
- "90 of 100 mixed in runs ≥ 12": 86 (v5 run) or 96 (v6 run).
- 14,797 of the 29,197 corrected 1-bp insertions (50.7 %) are in runs ≥ 12 bp, where nothing can adjudicate. Undisclosed.
- "8 of [22 gaps] are 20–86-kb centromeric placeholders": 12 gaps at 8 loci (261,112 N).
- "28.4 Mb collapsed copies": any-MAPQ figure, mostly satellite paralog hits; near-identical collapse is 1.45 Mb (per the project's own dossier).
- Section 3.4 table sums to 42,979, not 44,594. The true partition is 31,007 + 3,005 + 10,535 + 47.
- 221 broken genes, but the cited file has 222 rows (it includes the stop-loss `Chr7g0238201`).
- 826/833 organelle-base sites: 834/841 on the 845 SNVs actually corrected.
- Window statistics: 0.98 mismatches/kb and 47.6 % identical windows (report: 0/kb, 57 %); v5–v6 20/kb (report: 25). Method-dependent.
- "278 organelle-like genes": not reproducible; 75 genes contain an organelle-like SNV.
- MtARF1 example: both printed sequences are one TC unit short. The corrected protein is shorter (694 → 619 aa) and RNA is uninformative there.
- MtCMT2 piece: 180 aa, not 181.
- Liftoff: 1.6.3.2, not 1.6.3.
- "7–34× rarer in every context": 3.1× at ≥ 50 bp.
- README: "8,352 … all deliberately kept" contradicts the 92 unmatched differences.
- Masked contigs: only 2 of 53 genes have a named chromosomal copy; 8/47 proteins identical, 20/47 ≥ 99 %.

**Facts wrong or unsupported.**
- The NUPT mechanism ("most likely short-read polishing") is unsupported. The v5 methods were unreachable; GenBank lists "PacBio; BioNano; Illumina HiSeq" with Canu 1.3 / PBcR / FALCON. The claimed multi-mapping effect does not show in the project's own validation: mitochondrial MAPQ ≥ 10 pairs 650 → 640.
- "EviAnn models built from long-read and short-read transcripts" is unverifiable.
- TF framing: iTAK and PlantTFcat are designed to classify transcriptional and chromatin regulators too. The PlantTFDB benchmark uses PlantTFDB's own rules. The 81 % RefSeq agreement is partly circular (reviewers saw RefSeq names).

**Fairness, per the coordinator's additions.**
- r1.9 is still INRAE's current release. The only newer item is a hand-curated cellulase-fusion dataset (2026-06-08) that joins the same r1.9 piece pairs as 3 v5c merges.
- The release notes show 40 created / 60 deleted hand edits in r1.9 and 50 / 114 in r1.8. Mostly these are split-model merges, plus the MtEPP1-like read-through stop.
- v5c reclassifies 20 of these 90 hand-created models as non-coding and replaces MtEPP1-like.
- 2 of the 3 "invalid on both" CDSs are curator models.
- The ID conventions conflict: INRAE mints new locus tags for merges; v5c keeps the start-codon piece's ID.

**Independent support to add.** Among RefSeq proteins that NCBI Gnomon modified with "inserted N bases", 36 of 128 (28.1 %) contain an applied v5c insertion, against 0.2 % of unmodified proteins.

**Not checked.**
- Pecrix 2018 full text (nature.com blocked; not in PMC; no HAL file), so the polishing and organelle handling remain unverified.
- T2T supplementary tables (68 MB) and Hi-C figure images.
- Raw reads at the junctions.
- MtR1–3 sequences (not found in GenBank).
- About 25 numbers that exist only in the dossier's own runs.

---

## 1. Verdict table

Method codes: **R** = same data recomputed with my own code; **I** = independent data or source; **C** = code reading.

| # | Claim (section) | Found | Verdict | How | Severity |
|---|---|---|---|---|---|
| V1 | 4.5 junctions v5 Chr4 46.93 ↔ v6 chr8 44.35; v5 Chr8 37.03 ↔ v6 chr4 52.28; 30.5 Mb; 3,890 pc genes | Base-precise: v5 Chr4:46,925,617 / v6 chr8:44,346,387; v5 Chr8:37,031,548 / v6 chr4:52,279,218. 17.84 + 12.69 = 30.53 Mb. 3,890 is the gene-map count; 3,902 by position | CONFIRMED | R | – |
| V2 | "Both assemblies contiguous across their own junctions" | No N within 2 Mb in either genome. v6 paper: the 3 post-scaffolding gaps were on chr5 (2) and chr2 (1) | CONFIRMED | R, I | – |
| V3 | "A17 … reciprocal 4/8 translocation … which arrangement matches a given seed stock is open" | v5 = documented A17 karyotype (Kamphuis 2007; Kaur 2021 at identical v5 coordinates; Mt4.0 IDs; INRAE R108 table). v6 = R108-like | WRONG framing | I, R | **blocker** |
| V4 | "Reads spanning 46.93–47.00 / 37.00–37.03 / 44.31–44.42 would settle it" | These are 1-Mb chunk boundaries, not junctions. Reads show only their own stock's arrangement | OVERSTATED | R | minor |
| V5 | v6 models = "EviAnn … from long-read and short-read transcripts" | Paper: BRAKER3 + GSAMan, 50,237 models; no EviAnn. EviAnn appeared in figshare v3 (2025-09-05). Merges: 861 protein-only / 137 complete / 336 mixed | OVERSTATED; provenance unstated | I, R | **blocker** |
| V6 | README: BRAKER3 GFF3 "defective: 10,737 of 50,232 genes … only stop codon; no gene features" | Numbers exact (12,367 transcripts; 1 orphan mRNA). CDS FASTA has full CDSs for 12,106 of them. Protein FASTA (44,082 proteins / 39,493 genes) = the 44,079 transcripts with real CDS rows. 56,399/56,446 transcripts repeat the stop as an extra exon + CDS row | CONFIRMED WITH CAVEAT; unfair wording | R, I | **blocker** (fairness) |
| V7 | 3.4 "validated on a fresh sample … 95–100 % … 76 %" | That sample covers only the 4,318 genes changed by tuning. Stratified sample: pseudogene 4/38, fragment 1/39, TE 0/30, unsupported ORF 1/48, lncRNA candidate 3/40; class errors 17–28 % | WRONG scope | C, R | **blocker** |
| V8 | "10,431 … not intact protein-coding genes"; "over-called" | Count exact. 5,273 are defined by absence of support | OVERSTATED (definition) | R, C | **blocker** |
| V9 | 2.1 "2–49 bp non-repetitive 563/0" | Artefact; like-for-like 563 : 143 (3.9 : 1) or 551 : 138. Other rows: hp ≥ 4 35–39 : 1; 1-bp non-rep 10–16 : 1; "1–2 copies" 1.0–1.5 : 1 | WRONG (artefact) | R, C | should fix |
| V10 | Test 2 "only unique probes": 259/7/119; 21/4. 4.3 "unique … 26 v5 / 8 v6 (21 vs 5 genes)" | All-probe counts. Unique: 228/3/114; 18/2; SNVs 8 v5 / 3 v6 (8/3 genes) | WRONG label | R | should fix |
| V11 | "every 1-bp insertion" corrected | 14,797/29,197 (50.7 %) in runs ≥ 12; 21,463 (73.5 %) in runs ≥ 8. Undisclosed | OMISSION | R | should fix |
| V12 | 4.2 "28.4 Mb … extra copies of sequence v5 holds once" | Dossier: any-MAPQ, "20–30 Mb satellite paralogous hits"; near-identical 1.45 Mb (12.8 at q60) | WRONG scale | C | should fix |
| V13 | 4.1 / V5_VS_V6 "8 of [22 gaps] are 20–86-kb placeholders" | 22 runs, 574,260 N, 10 × 20,000. Centromeric: 12 gaps at 8 loci, 261,112 N | WRONG | R | should fix |
| V14 | 2.3 "53 genes duplicate chromosomal genes"; "copy named where known" | 53 genes (47 pc); a copy is named for 2. Proteins: 8 identical, 20 ≥ 99 %/≥ 90 % cov, 15 ≥ 90 %, 8 < 90 %, 4 no hit. Contig de to v6 0.0006–0.0052 vs chromosomal copy 0.0001–0.0004 | OVERSTATED | R | should fix |
| V15 | 2.2 "most likely by polishing with short reads"; organelle reads multi-map | Methods unverifiable; long-read correction or CLR polishing are equally possible. Validation: mito MAPQ ≥ 10 650 → 640; chloroplast 0.86 → 0.71 | UNSUPPORTED | I, R | should fix |
| V16 | 2.2 826/833; median 0/kb, 57 %; 25/kb; C→T 54 vs 33 % | On the 845 set: 834/841 (v6 6, neither 1); 0.98/kb, 47.6 %; 20/kb; 54.4 vs 33.8 % | CONFIRMED WITH CAVEAT | R | minor |
| V17 | "278 r1.9 genes organelle-like; 33 broken" | Definition not committed. Genes containing an organelle-like SNV: 75 (54 pc), 20 broken | NOT VERIFIABLE | R | should fix |
| V18 | 221 broken; file `v5_genes_with_cds_errors.tsv` | File has 222 (includes the stop-loss `Chr7g0238201`, 187 → 431 aa) | DIFFERS | R | minor |
| V19 | 3.1 44,321/79/191/3; 52/35/104; 85 (36/29/8/12); 13; 6 | All exact. 2 of the 3 "invalid on both" are INRAE hand-curated r1.9 models (MtEPP1-like read-through; MtHDA3) | CONFIRMED WITH CAVEAT | R, I | should fix |
| V20 | 3.2 2,828 → 1,334; 83 (177); 1,417/3,005; 55 = 23/12/8/5/4/3; 3; 1; 18 named genes | All exact. Joins not validated by QA. INRAE 2026 fusions match 3 merges (483 = 483 aa, 502 = 502 aa; 486 vs 470 aa) | CONFIRMED WITH CAVEAT | R, I | should fix |
| V21 | "Missing genes: 720" | Counts exact. Only 126/1,116 candidates are transcribed; 231/444 already in RefSeq; v6 paper already reports new genes (Suppl. Tables 15–16) | OVERSTATED wording | R, I | should fix |
| V22 | 3.6: 1,383 (494/295/94), 726, 42 (18/20 MtFIE), 2,421, 81 vs 58 %, 95.8/94.5 % | All reproduce. Framing issues (iTAK/PlantTFcat scope; benchmark not independent; RefSeq partly circular; "ID-mapping errors" is speculative) | CONFIRMED WITH CAVEAT | R, I, C | should fix |
| V23 | 3.4 table "r1.9 protein-coding genes" | Sums to 42,979. 32,444 = 30,953 + 1,417 merged + 74 adopted (incl. 20 ex-ncRNA) | MISLABELLED | R | should fix |
| V24 | README "8,352 … all of them ones deliberately kept" | 92 not matched (66 + 26) | WRONG | R | should fix |
| V25 | 4.4 "7–34× rarer in every context" | ≥ 50 bp: 3.1× | OVERSTATED | R | minor |
| V26 | 4.3 "48 % cluster in a few repeat arrays" | 47.7 % clustered (≥ 3 others within ±500 bp); 49.6 % in 43 of 4,321 100-kb windows | CONFIRMED WITH CAVEAT | R | minor |
| V27 | 46,103 = 37,542 + 2,055 + 6,506; 1/9.2 kb; 423 Mb | Exact; all events verified at both genome coordinates | CONFIRMED | R | – |
| V28 | 2.1 examples and commands | Expansin-A11, NUP214 exact (241 → 255; 1,351 → 1,831 aa). MtARF1 strings one TC short each; 694 → 619 aa | DIFFERS (ARF1) | R | should fix |
| V29 | 4.6 MtCMT2 "181-aa"; 826 aa = XP_013446277.2 | 180 aa; 826 identical (verified) | minor DIFF | R, I | minor |
| V30 | 5.1/5.2/5.3 and bundle README | All reproduce; bundle MD5s 51/51 OK; bundle copies identical to the repository | CONFIRMED | R | – |
| V31 | 7: MD5s, figshare file, tools | Both MD5s OK (v6 caf61140… = figshare). Liftoff is 1.6.3.2; pydeseq2 0.5.4 not stated | CONFIRMED (minor) | R | minor |
| V32 | Citations | Correct (PubMed 30397259; 40714838) | CONFIRMED | I | – |
| V33 | "PacBio CLR-era consensus" | RS II, 50 runs, 120.0 Gb; Canu/PBcR/FALCON; 109× | CONFIRMED | I | – |
| V34 | CentM168/CentM183; 48 Mb vs 0.2 Mb | Names from Shen 2025; 48 Mb = satellite-periodicity windows; MtR1–3 not cited | CAVEAT | I | minor |
| V35 | PRJNA554677 independent | 7 runs, WT A17; distinct from the v6 annotation's PRJNA552042 | CONFIRMED | I | – |
| V36 | INRAE curation unacknowledged | See F10 | OMISSION | I, R | should fix |
| V37 | (new) Gnomon corroboration | 36/128 vs 0.2 % | SUPPORTS 2.1 | I | add |

## 2. Findings

### F1. Section 4.5 is the A17 translocation, and v5 has the A17 configuration (blocker)

**Junctions** (`n07`):
- v5→v6: the Chr4 block to chr4 ends at 46,925,618 and the next block (to chr8) starts at 46,925,617. Chr8: 37,031,549 / 37,031,548.
- v6→v5: switches at chr4 52,279,217–220 and chr8 44,346,386–388.
- All blocks: de 1–2e-4, MAPQ 60, '+' strand.
- N runs: v5 Chr4 at 19.25 / 19.50 Mb, Chr8 at 22.20 Mb; none near the junctions. v6 has no N.

**Literature.**
- Kamphuis 2007: A17 F1 hybrids ≤ 50 % pollen viability; "apparent genetic linkage between the lower arms of [chromosomes 4 and 8]".
- Kaur 2021 (full text, PMC8122578): "translocation between chromosomes 4 and 8 of the A17 genome … A17 Mt5.0 chromosome 4 (46.93–64.75 Mb) and MedtrR108_hic chromosome 8 … A17 Mt5.0 chromosome 8 (37.03–49.69 Mb) and MedtrR108_hic chromosome 4". They also say Pecrix et al. identified breakpoints between A17 and R108.

**Data independent of v6.**
- Mt4.0 IDs (`n08`): v5 Chr4-distal genes are `Medtr4g` 1,814 / `Medtr8g` 0; Chr8-distal genes are `Medtr8g` 1,252 / `Medtr4g` 4.
- INRAE v5→R108-HiC table (`n09`): Chr4-distal → scaffold 8 (1,568 genes); Chr8-distal → scaffold 4 (1,163 genes).

**v6 paper.** It does not mention the translocation, and states "Hi-C contact maps confirmed accurate scaffolding".

**Conclusion.** The v6 plants most likely lack the A17 translocation. A v6 mis-join cannot be excluded without the raw reads (NGDC PRJCA042220). This turns "v6 may come from a different stock" into the likely case, which matters for the interpretation of the 5,661 SNVs.

**Proposed wording:**
> "The distal arms of chromosomes 4 and 8 are exchanged between the two assemblies (junctions v5 Chr4:46,925,617 / v6 chr8:44,346,387 and v5 Chr8:37,031,548 / v6 chr4:52,279,218; 30.5 Mb; 3,890 protein-coding genes). The v5 junctions coincide with the reciprocal translocation between the lower arms of chromosomes 4 and 8 known in A17 from genetic maps (Kamphuis et al. 2007), which comparisons with R108 place at these coordinates (Kaur et al. 2021). Mt4.0 has the v5 arrangement; v6 has that of R108. The plants sequenced for v6 therefore most likely lack the A17 translocation; a v6 assembly error cannot be excluded without its raw reads. v5c keeps the v5 (A17 reference) arrangement."

Apply the same change to V5_VS_V6 §1 and to Limitations. Phrase it to the v6 authors as a question about their seed stock.

### F2. v6 annotation provenance and the "defective" GFF3 (blocker)

- **Sources read.** Full text and supplement (ars.els-cdn.com mmc3/mmc1, CC BY): "We annotated 50,237 … high-confidence gene models … enhanced BRAKER3 pipeline integrated with GSAMan-guided curation". The RNA-seq used was their own data plus SRR9623130–SRR9623263 (PRJNA552042). There is no EviAnn.
- **Figshare history.**
  - v1 (2025-07-29): genome, `A17_T2T.v6.0.gff3` (69,325,382 bytes, the audited file), TE GFF3.
  - v2 (2025-08-21): + CDS and protein FASTA.
  - v3 (2025-09-05): + zips, including `A17_T2T.v6.0.fa.gff.zip` (EviAnn).
- **EviAnn content.** Evidence classes complete / protein_only / transcript_only = 40,073 / 44,465 / 87 transcripts. Transcript IDs are `MSTRG_`, source undocumented.
- **BRAKER3 GFF3** (`n05`, `n06`): all claimed numbers are exact, plus the innocent-explanation data in V6.

**Proposed wording:**
> "The v6 authors' annotation (BRAKER3 + GSAMan, 50,237 gene models) could not be used directly: in the deposited GFF3, 12,367 transcripts (10,737 genes) carry only the 3-bp stop codon as CDS and there are no gene lines, although the deposited CDS FASTA holds their full coding sequences. We used a second annotation from the same record (EviAnn, added in figshare version 3 and not described in the paper; 82 % of its coding transcripts are protein-only)."

Say "EviAnn models" everywhere instead of "the v6 annotation". Give the merge evidence mix (861 / 137 / 336).

### F3. Reclassification (blocker)

From `results/t2t/quality_control.md`:
- **§1, stratified sample** (tuned on, so optimistic). Post-tuning coding-status errors: pseudogene 4/38 (11 %; 4–24 %), fragment 1/39, TE 0/30, unsupported ORF 1/48, lncRNA candidate 3/40. Class errors: fragment 28 %, pseudogene 18 %, unsupported ORF 17 %.
- **§2, fresh sample.** Only genes changed by tuning (4,318). This is where "95–100 % / 76 %" comes from.

**Proposed wording:**
> "10,431 r1.9 protein-coding models are classified differently by this project's rules: 2,096 (+104) disabled copies of a known protein, 1,843 fragments, 635 transposon-derived ORFs, 584 lncRNA/candidates, and 5,273 ORFs without transcript, homology or domain support in the evidence used here. On a stratified review sample (used to tune the rules, hence optimistic) the coding-status call was wrong for 0–11 % per class and the specific class for 17–28 %. Genes are kept; the class is an attribute."

Drop "over-called" and "not intact".

### F4. Asymmetry artefact (should fix)

Table (ins/del; report → longer-allele → shorter-allele definitions):

| Context | Report | Longer allele | Shorter allele |
|---|---|---|---|
| hp ≥ 4 | 26,717/783 | 27,418/783 | 26,717/685 |
| hp 2–3 | 1,296/175 | 1,166/175 | 1,296/185 |
| 1-bp non-repetitive | 1,344/48 | 773/48 | 1,344/136 |
| ≥ 3 copies | 7,295/750 | 7,327/750 | 7,295/723 |
| single copy | 563/0 | 551/138 | 563/143 |
| 2 copies | 193/256 | 173/118 | 20/20 |

- The 473 "non-repetitive 2–49 bp" corrections (3,937 bp) fall below the pipeline's own ≥ 7 : 1 criterion (`C2_select.py` docstring). Justify them separately or drop them.
- Fix the "563:0" in the docstring and in the report.

### F5. RNA statistics (should fix)

- Relabel the test-2 numbers (V10).
- 4.3 should read: "26 v5 vs 8 v6 with all probes (21 vs 5 genes); at 123/158 sites the v5 31-mer occurs elsewhere in v6; with unique probes 8 vs 3", and conclude "uninformative".
- Replace "third A17 stock" with "an independent A17 study".
- Disclose the long-run share (50.7 % in runs ≥ 12). Consider a VCF flag for these.

### F6. Section 2.2 (should fix)

- Use 834/841 for the corrected set, and approximate figures for the window statistics.
- **Mechanism wording:** "Abundant organelle reads appear to have overwritten the nuclear copies during read correction or polishing; the published methods do not let us tell which step."
- Drop or correct the "Effect" bullet: v5c does not measurably change organelle MAPQ.
- Define or replace "278".

### F7. Section 2.3 (should fix)

- C0 measures alignment co-coverage (no identity filter; denominator = contig length).
- The contig copies are 0.06–0.5 % divergent from v6, against ≤ 0.04 % for the chromosomal copies.
- Gene-level duplication is shown for 20 of 47 genes.
- v6 used purge_dups.
- 7 of the 10 masked contigs map to v6 chr8 53–62 Mb (the swapped arm).

**Proposed wording:**
> "… their 53 genes are removed; a ≥ 99 %-identical chromosomal gene exists for 20 of the 47 protein-coding genes; the rest lose their model."

### F8. Section 4 (should fix)

- 4.1: "12 gaps at 8 centromeric loci (20–86 kb of N per locus)". Clarify that "48 Mb" refers to windows. Attribute the CentM names to Shen 2025. Relate them to MtR3 (functional centromere, also in R108) and MtR1/MtR2 (pericentromeric, absent from R108) (Kulikova et al. 2004, *Chromosoma* 113:276, doi:10.1007/s00412-004-0315-3). The correspondence was not tested by sequence.
- 4.2: "About 1.5 Mb near-identical extra copies (NCR, chr6:47.7 Mb UGT/TIR-NLR, DUF1645); up to 28 Mb counting divergent satellite copies".
- 4.4: qualify "7–34×".

### F9. Split genes (should fix)

- 861 of 1,334 merges are protein-only, and a long homolog can chain tandem paralogs.
- The QA tested coding status, not the joins. The RNA validation tests only counts.
- Cite the INRAE June 2026 cellulase fusions as independent agreement.

### F10. INRAE curation (should fix; coordinator additions 1 and 2)

**Release status.** The portal download web service (queried 2026-11-11) lists only release-1.9 files.
- The latest structural/functional annotation is `20220708_MtrunA17r5.0-ANR-EGN-r1.9_Annotation.zip`; there is no r1.10.
- The newest item is `20260605_CellulasesGeneFusionMtrunA17v5.zip` (2026-06-08). Its GFF3 has 3 fused genes:
  - `MtrunA17_Chr3g0136375` (483 aa)
  - `MtrunA17_Chr4g0018345` (486 aa)
  - `MtrunA17_Chr5g0397175` (502 aa)

**Release notes.**
- r1.8→r1.9: 40 created / 60 deleted by the INRAE curator (2021-05 to 2022-06). Mostly merges of split models: about 20 P450s, MtHDA3, MtSPX3, MtMATE31, MtNCR092, an ABC transporter and N-acetyltransferases. Also transcript dissociations, non-canonical splice sites, "truncated MtN1; possible pseudogene", and MtEPP1-like `Chr2g0302244` "1 SNP … creating a stop codon: set readthrough stop codon".
- r1.7→r1.8: 50 / 114.

**What v5c does with the 90 hand-created models** (`n10`):
- 50 unchanged, plus 9 with isoforms only;
- 20 reclassified non-coding (r1.9: 2 fragments, 2 pseudogenes, 1 unsupported ORF; r1.8: 11 unsupported ORFs, 3 pseudogenes, 1 TE);
- 5 merged;
- 1 replaced: MtEPP1-like. There is no v5/v6 difference in its span; v6 has the same stop.
- 4 not in the ID map.

**ID conflict.** INRAE mints new locus tags for merges (e.g. Chr3g0136375); v5c keeps the start-codon piece's ID (Chr3g0136381 for the same gene).

**Proposed text:**
> "INRAE curates the r1.x annotation by hand between releases: the r1.9 notes list 40 models created and 60 removed since r1.8, mostly merges of split models and case-by-case fixes (e.g. a read-through stop for MtEPP1-like), and INRAE released three hand-fused cellulase models in June 2026, which agree with merges proposed here. This work extends that curation genome-wide. Where our rules disagree with a hand-curated model (20 of the 90 models created by hand in r1.8–r1.9 are reclassified here as non-coding; MtEPP1-like is replaced), the curator's decision should prevail pending review; these genes are flagged."

Add a `curated_model` flag. Exempt these models from automatic reclassification, as is already done for LeGOO names. List INRAE-style IDs alongside.

### F11. Section 3.6 framing (should fix)

- iTAK classifies "TFs, transcriptional regulators, and protein kinases" (Zheng et al. 2016, *Mol Plant* 9:1667, doi:10.1016/j.molp.2016.09.014). PlantTFcat classifies "TF/TR/CR" (Dai et al. 2013, *BMC Bioinformatics* 14:321, doi:10.1186/1471-2105-14-321). The r1.9 naming turned those categories into "Putative transcription factor" labels.
- Call the PlantTFDB comparison "agreement", since it uses the same rules.
- RefSeq agreement: the reviewers' evidence cards showed RefSeq names (METHODS), so the 81 % is partly circular.
- MtFIE.1–.14 looks like family-level naming. Write "cause unknown" instead of "apparently ID-mapping errors".

### F12. Wording and consistency (minor unless noted)

- **"Missing genes" (should fix).** Write "genes absent from r1.9", noting the v6 paper's new genes, the 231 already in RefSeq, and that 126 of 1,116 candidates are transcribed.
- **Row 8 "one transcript per gene".** This is a design property of r1.9 (EuGene, one model per locus), not an error.
- **5.1 "Kept on purpose".** The criterion is "within 60 bp of an original difference".
- **2.1 rule 2.** The window is checked against indels only.
- **5.3.** These are "features", not "boundaries".
- **Cross-document numbers to harmonise:**
  - 2,828 / 2,878 / 2,881 / 2,885 split pieces;
  - 177 / 232 / 233 rebuilt pieces;
  - 10,431 / 10,619 / 10,691 reclassified;
  - 221 vs 222;
  - mito "460–1,234" covers root samples only (shoot 168);
  - bundle 272 MB (READMEs say ~280 and ~270);
  - ID map is `.tsv.gz` in the repository.
- **Bundle README.** "true nuclear base" → "v6 base".
- **"Every number can be recomputed with the scripts in `pipeline/v5c/`".** Not true for the comparison-level numbers: dossier and `evidence_scripts` contain hard-coded session paths, and "278", "7,741/60", "1,105/1,112", "62 Mb" and "48 Mb" are not produced by `pipeline/v5c`.
- **Limitations should add:**
  - the v6 lineage (F1);
  - EviAnn provenance and protein-only share;
  - long homopolymer runs;
  - QC scope and class error;
  - the RNA test covers about 1,500 exonic sites of 46,103 (≈ 3 %);
  - INRAE curation;
  - "expert" review was by AI only.

### F13. Gnomon corroboration (add to the report)

NCBI RefSeq RS_2025_04 on the same assembly, "model RefSeq protein was modified … inserted N bases" (`n20`):

| RefSeq proteins | n | with an applied v5c insertion | with a kept v6 deletion |
|---|---:|---:|---:|
| "inserted" only | 128 | 36 (28.1 %) | 4 |
| "deleted" only | 104 | 10 (9.6 %) | 4 |
| unmodified | 42,265 | 92 (0.2 %) | 14 |

## 3. External facts and sources

- **Pecrix et al. 2018**, *Nat Plants* 4(12):1017–1025, doi:10.1038/s41477-018-0286-7 (PubMed 30397259).
  - **Verified from other primary sources:**
    - SRA PRJNA431767: PacBio RS II, 50 runs, 120.0 Gb;
    - GenBank CM010651.1 comment: Assembly Date 19-NOV-2016; Canu 1.3 / PBcR wgs-8.3rc1 / FALCON 0.7; 109×; "PacBio; BioNano; Illumina HiSeq"; cultivar Jemalong A17, Australia;
    - INRAE-hosted Pecrix scripts show ALLMAPS-style scaffolding with *M. sativa* and *P. sativum* marker filters (Suppl. Notes I.6);
    - v5 FASTA: CP 124,033 bp, MT 271,618 bp, 32 Chr0 contigs, contig N50 23.31 Mb.
  - **Not verified:** the polishing method and how organelles were handled during polishing.
- **Shen, Yi, Liu, Han & Feng 2025**, *Mol Plant* 18(9):1409–1412 (Correspondence), doi:10.1016/j.molp.2025.07.016 (PubMed 40714838). Title: "Two complete telomere-to-telomere genome assemblies of Medicago reveal the landscape and evolution of its centromeres".
  - Data: HiFi ~81×, ONT ultra-long ~137×, Hi-C ~101×.
  - Assembly: hifiasm, HiFi+ONT backbone, purge_dups, organelle filtering, Chromap + YaHS + Juicebox, 3 gaps closed. 494.47 Mb; contig N50 63.90 Mb; BUSCO 99.19 %.
  - Annotation: BRAKER3 + GSAMan, 50,237 models; 75.08 % of v5 gene models in one-to-one mapping; new genes in Suppl. Tables 15–16; raw data at NGDC PRJCA042220.
  - Nothing about v5 errors, organelle copies or the 4/8 arms.
  - Satellites: CentM168 (CENH3 core), CentM183 (flanking, only in *M. truncatula*), CentM51 (cen8).
- **Figshare 29665022:** v3, CC BY, file 56630870 (MD5 caf61140… = local file); version history in F2.
- **Translocation:** Kamphuis et al. 2007, Kaur et al. 2021 (DOIs above).
- **Satellites:** Kulikova et al. 2004 (MtR1/2/3). 45S rDNA was used as a FISH landmark (Kulikova et al. 2001 *Plant J* 27:49, doi:10.1046/j.1365-313x.2001.01057.x); its chromosome is not stated in the abstract.
- **RNA-seq:** PRJNA554677 (Clemson; 7 WT A17 runs) is distinct from PRJNA552042, which the v6 authors used.
- **Tools:** iTAK and PlantTFcat (DOIs above). EviAnn classes as counted in V5 and F2.

Information from PubMed was retrieved via the PubMed tool (DOIs given above).

## 4. Part 4: reproducibility

- Every cited path exists in the repository and/or bundle (`n18`). The bundle's 51 MD5s all verify; its ISSUES_REPORT.md and README.md are identical to the repository copies.
- `samtools` is not installed. A faidx-equivalent extraction (`n13`) reproduces the Expansin-A11 and NUP214 strings. The MtARF1 strings are each one TC unit short.
- Four numbers cannot be reproduced from committed files: "278", 58/231/155, 7,741/60, and "45 % read past stop" (the last only in the dossier).
- The dossier itself is internally inconsistent in places: its bottom line says "0.74 Mb" v5 satellite against the corrected 0.14–0.29 Mb, and its line 210 says "4,510 genes" against 3,890.

## Appendix A. Every number

Codes: **R** = reproduced; **D** = differs (my value given); **N** = not recomputable from committed files; **C** = in the dossier only, not independently recomputed.

**Section 1**

| Statement | Value / status |
|---|---|
| 99.7 % alignable | 99.70 % (99.83 % of non-N) — R |
| 36,955 / 52,405 bp | R |
| 34 : 1 | R (hp ≥ 4; like-for-like 35–39 : 1) |
| 845 | R |
| 278 genes | N (75 under an SNV-containment definition) |
| 826/833 | D: 834/841 |
| 835 | R |
| 10 of 32 contigs, 276 kb, 53 genes | R (275,983 bp; 47 pc) |
| ≥ 95 % | R (fraction of contig length) |
| 191 | R |
| 221 | D: file has 222 |
| 52/35/104 | R (35 = 26 + 9) |
| 3,005 / 1,417 | R |
| 720 / 20 / 444 / 255 / 21 | R |
| 10,431 and breakdown | R (584 = 582 + 2) |
| 52,689 genes and transcripts | R |
| 17,951 / 8,899 | R |
| 1,383 | R |
| ≤ 8.5 kb | R (8,537) |
| 30,123 unchanged | R (22,054 pc + 8,069 non-coding) |
| ~62 Mb | C (61.9) |

**Section 2**

| Statement | Value / status |
|---|---|
| minimap2 2.30 | R |
| MAPQ 60, de < 0.001 | R (code) |
| 423 Mb | C (422.8) |
| 46,103 / 37,542 / 2,055 / 6,506 | R |
| 9.2 kb | R (9,175 bp) |
| 7,741 / 60 of 60 | N (all 46,103 committed events verified instead) |
| Asymmetry rows | Numbers R; 563/0 and 193/256 rows are artefacts |
| 91 % | R (91.0) |
| 6 × 3 M pairs | R |
| ≥ 3 votes / ≥ 80 % | N |
| 333/7/100 | R |
| "90" | D: 86 / 96 |
| 106/0 | R |
| 259/7/119 | R all-probe; D unique 228/3/114 |
| 36/21; 1/4 | R all-probe; unique 18/2 |
| 0.5 % | R (0.50) |
| 45 % | C (44.8) |
| Expansin-A11 / NUP214 coordinates, sequences, aa | R |
| MtARF1 strings | D (one TC short each) |
| 14 copies | R |
| 29,197 / 7,285 (19,271 bp) / 473 (3,937 bp) | R |
| Veto 16 + 10 | R |
| 244 | R |
| 4,969–8,537 | R |
| 845/6,506 = 13 % | R |
| Window rule | R (code) |
| 1,105/1,112 | C |
| 0/kb, 57 % | D: 0.98, 47.6 % |
| 25/kb | D: 20 |
| 54 vs 33 % | R (54.4 / 33.8) |
| 33 broken | N |
| rps4 163 → 201 aa | R |
| 53 / 2 | R |
| 10 vetoed | R |
| 18 remaining | R |
| Contig table (10 rows) | R |
| 0–0.56 | R (0.557) |
| 53 genes duplicate | D: 2 named; 8/47 identical; 20/47 ≥ 99 % |
| 275,983 bp | R |

**Section 3**

| Statement | Value / status |
|---|---|
| 113 rebuilt (v6) | C |
| Liftoff 1.6.3 | D: 1.6.3.2 |
| 0.95 / 98 % thresholds | N (code not audited) |
| 44,321 / 79 / 191 / 3 | R |
| 52 / 35 / 104 | R |
| 36 / 29 / 8 / 12 | R |
| 13 / 6 | R |
| 2,828 / 1,334 | R |
| 83 / 177 | R |
| 18 named genes | R |
| 1,417 / 3,005 | R |
| 55 = 23/12/8/5/4/3 | R |
| 3 partial / 1 single piece | R |
| 1,116 | R |
| 205 / 54 / 40 / 20 | R |
| 258 / 539 | R |
| 444 / 20 / 75 | R |
| 58/231/155 | sum R; split N |
| 255 / 21 | R |
| ±50 kb / 20 % | N |
| 44,594 | R |
| 32,444 (+444) | R, mislabelled |
| Table total | D: 42,979 |
| 5,273 / 2,200 / 1,843 / 635 / 582 / 2 | R |
| 95–100 / 76 % | D (scope) |
| 9,340 | R |
| 1,391 | R |
| 494 / 295 / 94 | R |
| 726 | R |
| 42; 18/20 | R |
| 2,421 | R |
| 81 / 58 % | R (81.1 / 58.4) |
| 95.8 / 94.5 % | R (from file) |

**Section 4**

| Statement | Value / status |
|---|---|
| 22 gaps / 574 kb | R |
| 8 centromeric gaps | D: 12 gaps at 8 loci |
| 5.4–12.9 Mb | C |
| 48 / 0.2 Mb | C |
| 28.4 Mb | D: near-identical 1.45 Mb |
| chr6 47.7 Mb | C |
| rDNA 95 units / 1 unit | C |
| 54 | R |
| 5,661 | R |
| 26/8; 21/5 | R all-probe; D unique 8/3 |
| 123/158 | R |
| 48 % | R (47.7) |
| 2,055 / 43 / 134 | R |
| 7–34× | D: 3.1× at ≥ 50 bp |
| Junction coordinates | R (exact values in F1) |
| 30.5 Mb | R |
| 3,890 | R (gene map; 3,902 by position) |
| Junction intervals | D (chunk boundaries) |
| Six models | R |
| 181 aa | D: 180 |
| 826 aa / XP_013446277.2 | R |
| 55 / 1,391 | R |
| 6 without ATG / 3 without stop | R |

**Section 5**

| Statement | Value / status |
|---|---|
| 5.1 table | R |
| 8,260 / 66 / 26 | R |
| Within 550 bp | N |
| 5.2 table, groups, r 0.9965, 35/720, 0.11 %, DE 1,002/998/985, J 0.97, r 0.9998 | R (from validation file) |
| 52,528 proteins, no internal stop | R |
| 42 sequences identical | R (file) |
| 42 chains | N |
| 342,774 / 342,884 / 110 / 1–6 bp | R |

**Section 7:** MD5, file ID and tool versions R (Liftoff and pydeseq2 notes above); database versions N.

**README / bundle / V5_VS_V6**

| Statement | Value / status |
|---|---|
| 87.7 vs 87.2 % | R |
| "all deliberately kept" | D |
| 430,008,013 → 430,060,418 | R |
| Bundle GTF/sequence counts | R (all) |
| 5,600 / 2,000 / 177 | R |
| 36,108 GO genes / 141 transcripts | N |
| 6,506 at 15/Mb; 39,597 at 94/Mb; 29,357 vs 1,006; 91 % | R |
| Contig N50 23.3 / 63.9 Mb | R / I |
| 66.6 / 34.8 / 97.6 % | C |
| 2,878 / 832 / 233 / 10,691 / 27,169 / 2,478 | C (inconsistent with README) |
| Mito 460–1,234 | D (root only) |
| Telomeres 16/16 | N |

## What I could not check, and why

- **Pecrix 2018 full text.** nature.com is outside the allowed network; not in PMC; HAL hal-04779324 has no file; the portal zip has only tables. Hence the polishing and organelle handling are unverified.
- **T2T Suppl. Tables (68 MB xlsx) and Hi-C figure images.** Not downloaded or inspected.
- **Junction reads.** v5 SRA is 120 Gb; v6 reads are at NGDC (not tested). Too heavy.
- **MtR sequences.** Not found in GenBank via eutils.
- **rDNA chromosome.** Not verifiable from the abstract.
- **Dossier-only numbers** (marked C above).
- **Genome rebuild from the VCF, and BAM-level RNA.** Not re-run; other auditors' scope.
- **Blocked or unresolvable hosts.** english.cas.cn and genetics.cas.cn (not resolvable from this session); cell.com, sciencedirect, Wiley, OUP and ResearchGate (proxy 403).

## Reproduction

All scripts are in `S/audit/audit-facts/scripts/`, run with `python3 -I`.

| Script | Section(s) |
|---|---|
| `n01` | §2 counts |
| `n02` | symmetric asymmetry |
| `n03`, `n04` | RNA votes |
| `n05`, `n06` | BRAKER3 GFF3 |
| `n07` | junctions and N runs |
| `n08` | Mt4.0 arms |
| `n09` | R108 arms |
| `n10` | INRAE curated-model fates |
| `n11`, `n12` | cellulase zip by HTTP range; locus comparison |
| `n13` | section 2.1 sequences |
| `n14` | annotation numbers |
| `n15` | masked-contig duplicates (DIAMOND, 1 thread) |
| `n16` | organelle SNVs (minimap2 asm20, 1 thread) |
| `n17` | alignability and clustering |
| `n18` | cited files |
| `n19` | coordinate convention |
| `n20` | Gnomon |

Inputs are the committed `R/results/...` files, `S/cmp/*.paf`, the `S/src` genomes and annotations, and the bundle in `S/v5c/bundle/`. No heavy-lock jobs were needed. Nothing was written outside `S/audit/audit-facts/`.
