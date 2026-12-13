# Audit of the conclusions on MtrunA17r5.0-ANR (v5, annotation r1.9) and of the corrected release MtrunA17r5.0c

- **Date:** 2026-11-11.
- **Audited:** `docs/V5_ISSUES_REPORT.md` as committed on 2026-10-22 (commit `29bd5e1`), the related statements in
  `README.md` and `docs/V5_VS_V6.md`, and the delivered bundle `MtrunA17r5.0c_bundle` (release 1).
- **Question:** were the conclusions reached correctly, and can they be made public as written?
- **Who:** the audit was run by AI agents (section 2). No human has checked it. Every verdict below names its evidence so
  that it can be checked.

**Status on 2026-11-12.** The project owner decided to build a second release with every fix. **Release 2
(MtrunA17r5.0c2) replaces release 1**; section 9 goes through the findings of this audit and says what release 2 does
about each. Sections 1 to 8 are the audit as written on 2026-11-11: they describe release 1 and the issue report of
2026-10-22, and are kept unchanged as the record.

## 1. Bottom line

1. **The central conclusion is right, and it is now confirmed by data that were not used to reach it.** The v5 sequence
   lacks bases at tens of thousands of homopolymers and short tandem repeats.
   - Whole-genome Illumina reads of four other A17 read sets (two from the USA, one from France, one from Japan; none
     used for either assembly) decide 13,403 of the corrected insertions. They carry the corrected sequence at **13,339 (99.5 %)** and the v5
     sequence at 64.
   - The older Mt4.0 assembly, a third A17 assembly, carries the corrected allele at 94.9 % of 23,666 testable sites.
   - NCBI's own gene models of v5 insert a base at the same position in 26 of the 191 gene models that the corrections
     break.
2. **v5 has more errors than release 1 corrects.** The differences that release 1 left as in v5 were described as having
   "no directional evidence". The reads show that most of them are v5 errors too: 190 of 221 decided deletions, 69 of 78
   decided insertions, and most single-base differences outside organelle-derived copies (the v6 base is present in the
   reads at 77 % of 939 testable sites).
3. **A small part of the corrections is wrong or cannot be verified.**
   - 64 corrected sites carry the v5 sequence in the independent reads. They are specific to v6 and should be reverted.
   - In dinucleotide repeats (6,013 corrected sites) about one correction in ten is not supported.
   - 1,662 corrections are in homopolymers of 20 bp or more. Reads support them in aggregate up to about 22 bp. Nothing
     can test the longer ones, and for runs of 30 bp or more (161 sites) the v5/v6 comparison gives no direction at all.
4. **The chr4/chr8 "discrepancy" was framed wrongly: v5 is right.** The v5 arrangement is the reciprocal 4/8
   translocation long known in A17. All four A17 read sets contain reads across the v5 junctions (4 to 105 per junction)
   and none contains a read across a v6 junction. At this point v6 does not represent these A17 stocks: either the v6
   plants lack the translocation or the v6 contigs are mis-joined there.
5. **Three annotation conclusions are overstated, and release 1 contains errors of its own.**
   - *Split genes.* At least 79 of the 1,417 merges are false (mostly two tandem copies of a gene fused into one model),
     and 8 more are not split genes. 718 merges are well supported. Two of the named examples (MtEF1, MtLOX3) are false.
   - *Coding status.* "10,431 genes are not intact protein-coding genes" is too strong. NCBI's independent annotation
     agrees for about 90 % of them, but about 1,080 have independent evidence of coding. "Unsupported ORF: no transcript
     support" is false for 63 % of the 5,273 genes in that class, and the transposon rule misclassifies real genes such
     as RNase H2 subunit B and telomerase.
   - *Transcription-factor labels.* None of 60 sampled genes is a DNA-binding TF, so the biology holds. But only 1,094 of
     the 1,383 published names say "transcription factor"; one of the cited examples and one explanation are wrong.
6. **The report was unfair in two places.** It called the v6 authors' published annotation "defective" (the deposited
   GFF3 lost CDS rows; their CDS file is complete), and it did not acknowledge that INRAE curates r1.9 by hand. Release 1
   overrides 20 of INRAE's 86 hand-made models.
7. **The delivered files.** The genome is exactly the published v5 plus the listed corrections, and the chain files are
   correct. The corrections VCF cannot be read by standard tools as shipped, four splice sites were broken by the placement
   of a correction, and the annotation on original coordinates is incomplete (section 4.12).

**What this means for going public.** The sequence findings are ready to be shown to the genome authors, in the corrected
wording and with the read evidence. The annotation findings should be presented as proposals with stated error rates,
not as established errors, and release 1 should not be distributed as final. Section 7 lists the decisions that are the
project owner's.

## 2. How the audit was done

**Six independent reviewers.** Each was an AI agent (Claude Opus 5.5 at maximum reasoning effort) started with no knowledge
of the session that produced the results. Each got one group of claims, the raw data and these instructions: recompute
with your own code, prefer evidence that is independent of how the conclusion was reached, and report what is wrong,
overstated or unverifiable. The briefs are in `pipeline/audit/briefs/`, the reports as returned are in
`results/audit/reviewer_reports/`, and their scripts are in `pipeline/audit/reviewers/`.

| Reviewer | Claims | Independent evidence it brought in |
|---|---|---|
| `audit-seq` | Sequence errors, correction policy, redundant contigs, the corrected genome | Mt4.0 assembly (exact allele probes); NCBI Gnomon models and their frameshift corrections |
| `audit-merge` | Split genes, models broken by the corrections | RefSeq structure, Mt4.0, BRAKER3, homology end to end, RNA-seq reads across the joins |
| `audit-class` | Coding-status classes, missing genes | NCBI models, three other legume proteomes, INRAE transcript evidence (UTRs), the MtExpress V3 atlas (1,941 libraries), BUSCO, 172 genes read by hand |
| `audit-tf` | Descriptions and transcription-factor labels | Raw INRAE InterProScan, PlantTFcat and iTAK outputs; own BLAST searches; blind samples |
| `audit-facts` | Every number in the report; external facts | Literature, SRA and GenBank metadata, the v6 paper and its figshare history, INRAE release notes |
| `audit-code` | The pipeline code and the delivered files | Own parsers and re-implementations; htslib |

**An independent read test by the coordinator** (the main session). Public whole-genome Illumina reads of A17 were searched
for exact probes of the v5 allele and of the v6 allele at every difference (section 4.1). Code:
`pipeline/audit/read_test/`; results: `results/audit/read_test/`.

**Verification of the reviewers.** The coordinator re-checked the reviewers' most consequential findings against the raw
data before accepting them: the false merges (own length criterion: 67 of 70 flagged merges are in the reviewer's list),
the translocation (Mt4.0 gene IDs and the read test), the TF-label wording counts, the broken splice sites, the VCF format,
the misclassified genes, the BRAKER3 file contents and the NCR211 locus. Where a number below comes from a reviewer and was
not re-derived, the section says so.

**Limits.** All reviewers and the coordinator are AI systems of the same family, so shared blind spots are possible. No
laboratory work was done. The read test reaches sites that 100- to 150-bp reads can span with an exact match; long
homopolymers and long repeats are covered only in aggregate.

## 3. Verdict for each conclusion

Numbering follows the summary table of the audited report.

| # | Conclusion as published | Verdict | What the evidence supports |
|---|---|---|---|
| 1 | Bases missing from homopolymers and short tandem repeats: 36,955 sites, 52,405 bp, corrected | **Confirmed**, with limits | Confirmed by reads at 99.5 % of 13,403 decided sites and by Mt4.0 at 94.9 %. Not verifiable in homopolymers longer than about 22 bp. About 10 % doubtful in dinucleotide repeats. 64 sites are v6-specific. The published justification table was not like for like (4.1) |
| 2 | Organelle-derived nuclear copies homogenised: 845 SNVs, 835 corrected | **Confirmed** (pattern and corrections); mechanism **not established** | The v6 haplotype is present in the reads at 234 of 235 testable sites. "Polishing with short reads" is a guess. "278 organelle-like genes" cannot be reproduced (4.3) |
| 3 | 10 unplaced contigs duplicate chromosome sequence | **Confirmed**, one blind spot | Each is a lower-quality second copy of one chromosome locus. The chromosome copy of contig 12 was never corrected (4.6) |
| 4 | 191 gene models fitted around sequence errors; 221 genes broken relative to v6 | **Count confirmed**; some outcomes doubtful | For 12 of the 104 resulting pseudogene calls the evidence points to an intact gene or the call is doubtful; 29 rest only on a base added to a long homopolymer (4.7) |
| 5 | 3,005 r1.9 genes are pieces of 1,417 genes | **Overstated** | 718 merges well supported, 293 with one independent support, 119 with none, 287 with contradicting evidence, of which at least 79 are false and 8 are not splits (4.8) |
| 6 | 720 missing genes; 20 "ncRNA" genes are protein-coding | **Counts confirmed**; wording too strong | "Absent from r1.9", not "missing from v5": 314 of the 444 protein-coding ones are already in NCBI RefSeq. One known symbiosis gene still has no coding model (4.10) |
| 7 | 10,431 r1.9 protein-coding genes are not intact protein-coding genes | **Overstated** | About 90 % agree with NCBI. About 1,080 have independent coding evidence. The definition of one class and the stated reliability are wrong (4.9) |
| 8 | One transcript per gene | **Not an error of r1.9** | A design property of the EuGene annotation. Adding isoforms is an extension (4.10) |
| 9 | 1,383 genes labelled as TFs are not DNA-binding TFs | **Biology confirmed; count and wording overstated** | 1,094 names say "transcription factor"; 214 say "interactor and regulator"; the classes are PlantTFcat's, copied by INRAE (4.11) |
| §4.3 | SNVs outside organelle-derived copies: "no reason to prefer either base" | **Wrong** | Most are v5 errors: the v6 base is in the reads at 77 % of testable sites, absent at 15 % (4.2) |
| §4.4 | Deletions in v6: "consistent with real polymorphism or v6 error" | **Wrong for most** | Reads: 190 v5 errors against 31 v6-specific (4.2) |
| §4.5 | chr4/chr8 arms: "which arrangement matches a given seed stock is open" | **Wrong framing** | v5 has the documented A17 translocation, and so do all four A17 read sets (4.4) |
| §5 | Validation | **Numbers reproduce**; three statements wrong | "All remaining differences deliberately kept" (104 are changes of the alignment, not kept differences); "standard tools should give the same genome" (the VCF cannot be read); "nothing is deleted" (4.12) |
| README | The v6 authors' BRAKER3 annotation is "defective" | **Unfair** | A GFF3 export loss; the deposited CDS file holds the full coding sequences (4.5) |

## 4. Findings

### 4.1 Bases missing from homopolymers and short repeats: confirmed

**The independent read test.**
- **Read sets** (`results/audit/read_test/datasets.tsv`). None was used to build v5 or v6. They are called "stocks" below;
  the two US sets may go back to the same seed source.

| Read set | Run | Source | Reads used | Depth |
|---|---|---|---:|---:|
| HM101 | SRR1028837 | US Medicago HapMap, "Jemalong A17, Texas 1998"; 2 × 151 bp | 59.3 M | 20.8× |
| EMS | SRR8468999 | A17 EMS mutant line, INRA Toulouse (the institute that built v5); 2 × 100 bp | 93.8 M | 21.8× |
| IBRC | DRR030129 | Mt-A17, Japan; 2 × 100 bp | 27.9 M | 6.5× |
| JCVI | SRR965430 | A17, JCVI; 2 × 101 bp (first 35 M reads of mate 1) | 35.0 M | 8.2× |

- **Method.** For each difference, one probe carries the v5 allele and one the v6 allele: the full range over which the
  difference can be placed, plus 20 bp on each side. Nearby differences share one probe pair. Reads are searched for exact
  matches on both strands. A site counts only when each probe occurs once in its own assembly and never in the other.
- **Controls.** Random windows identical in v5 and v6 give the expected depth. Homopolymers of 4 to 24 bp on which v5 and
  v6 agree give the rate at which reads themselves are one base short or long. In runs of 16–19 bp that rate is 5–12 %
  in the HiSeq read sets and 20–40 % in the older HM101 library, which is why long runs need this control.
- **Verdict per read set.** For 1-bp differences in homopolymers, a likelihood ratio against the control error profile;
  otherwise at least 4 reads with 80 % agreement. A site is decided when every read set that gives a verdict agrees.

**Result for the 36,955 corrected insertions**, by repeat context measured on the shorter allele (so that insertions and
deletions are compared like for like; `results/audit/tables/site_evidence.tsv.gz`):

| Context of the corrected insertion | Sites | Insertions : deletions in this context | Mt4.0 has the v6 allele | Reads: v6 allele / v5 allele |
|---|---:|---:|---:|---:|
| 1 bp, no repeat | 731 | 773 : 48 | 94.6 % | 191 / 3 |
| 1 bp, run of 1 | 546 | 571 : 88 | 90.9 % | 93 / 5 |
| 1 bp, run of 2–3 | 1,243 | 1,296 : 185 | 97.5 % | 230 / 5 |
| 1 bp, run of 4–7 | 5,214 | 5,235 : 47 | 99.7 % | 2,685 / 4 |
| 1 bp, run of 8–11 | 6,666 | 6,675 : 40 | 98.6 % | 4,637 / 11 |
| 1 bp, run of 12–19 | 13,135 | 13,145 : 138 | 96.2 % | 5,147 / 21 |
| 1 bp, run of 20–29 | 1,501 | 1,501 : 337 | 81.0 % | 1 / 0 (see below) |
| 1 bp, run of 30 or more | 161 | 161 : 123 | 56.6 % | none testable |
| 2–49 bp added to a homopolymer | 861 | 869 : 239 | 79.1 % | 31 / 1 |
| 2–49 bp, dinucleotide repeat, ≥ 3 copies | 6,013 | 6,014 : 457 | 87.0 % | 91 / 10 |
| 2–49 bp, unit of 3–6 bp, ≥ 3 copies | 419 | 422 : 24 | 98.5 % | 118 / 1 |
| 2–49 bp, no copy of the unit present | 465 | 673 : 146 | 92.1 % | 115 / 3 |
| **All** | **36,955** | | **94.9 %** (22,457 / 1,209) | **13,339 / 64 (99.5 %)** |

- **Agreement between stocks.** Where two read sets both decide a corrected site they agree in 7,984 of 7,987 pairwise
  comparisons. The EMS stock, from the institute that built v5, carries the corrected sequence at 9,996 of 10,043 sites
  it decides.
- **Long homopolymers, in aggregate.** For each v6 run length, the share of reads showing the v5 length was compared with
  the share of reads that are one base short at control runs of that length. If v6 is right, the two are equal. In the EMS
  reads:

| v6 run length | 8 | 12 | 16 | 18 | 19 | 20 | 21 | 22 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Reads showing the v5 length | 0.26 % | 1.70 % | 5.9 % | 11.7 % | 12.0 % | 14.8 % | 18.9 % | 23.9 % |
| Control: reads one base short | 0.11 % | 1.84 % | 6.1 % | 8.1 % | 11.0 % | 12.0 % | 18.2 % | 16.2 % |
| Reads | 6,867 | 10,699 | 3,856 | 1,356 | 657 | 297 | 106 | 71 |

  The other three read sets show the same (`results/audit/read_test/aggregate_by_class_and_run_length.txt`). If the v5
  length were the true one, about 80–90 % of the reads would show it. So the corrections are right for the large majority
  of sites up to v6 runs of about 22 bp. Above 24 bp there are no reads.
- **The named examples.** Expansin-A11: 24 reads with the v6 base, none with the v5 base. NUP214: 27 against 0. MtARF1
  (a 14-copy TC repeat): 5 against 3, undecided; the printed sequences were also each one TC unit short, and the corrected
  protein is shorter (694 → 619 aa). MtARF1 should not be used as an example.

**Further independent support** (reviewers `audit-seq`, `audit-facts`, `audit-merge`).
- Among RefSeq proteins that NCBI Gnomon had to repair by inserting bases, 36 of 128 (28 %) contain a v5c correction,
  against 0.2 % of the 42,265 unrepaired proteins.
- NCBI inserts a base at the same site in 26 of the 191 models broken by the corrections.
- The v5 reads are PacBio RS II (SRA PRJNA431767: 50 runs, 120 Gb), assembled with Canu, PBcR and FALCON. "CLR-era
  consensus" is therefore correct as a description; the data are consistent with that error mechanism but do not prove it.

**What was wrong in the published justification.**
- **The asymmetry table was not like for like.** Repeat context was counted on the v5 allele, which is the short allele
  for an insertion and the long one for a deletion. A deletion's own unit then counts as a copy, so no deletion can ever
  be "non-repetitive" and "563 : 0" is true by construction. Like for like it is about 4 : 1. The corrected table is
  above.
- **3,355 corrections (8,059 bp) are in contexts below the policy's own 7 : 1 threshold**: runs of 20 bp or more (1,662),
  a run of 1 (546), several bases added to a homopolymer (861) and non-repetitive insertions with a unit of 3 bp or more
  (286). The reads nevertheless support most of them, except in long runs.
- **"Every 1-bp insertion" hides the long runs.** 14,797 of the 29,197 corrected 1-bp insertions are in runs of 12 bp or
  more, where neither RNA-seq nor Mt4.0 can decide single sites.
- **The RNA statistics were mislabelled.** The numbers said to use "only unique probes" were all-probe counts. With the
  uniqueness filter they are 228 / 3 / 114 (not 259 / 7 / 119) for 1-bp insertions and 18 / 2 (not 21 / 4) for longer
  ones. The direction is unchanged. "90 of 100 mixed in runs ≥ 12" is 86.
- **The complex-difference rule is not what the code does.** The code only looks at nearby indels: 576 corrected
  insertions lie within 30 bp of an uncorrected SNV.
- **The RNA veto.** Two sites with RNA votes for v5 were corrected anyway (flagged organelle-like). At the 16 vetoed
  insertions the reads side with the veto at 3 of 4 testable sites.

### 4.2 The differences left as in v5 are mostly v5 errors too

Release 1 left 8,313 differences uncorrected. The audited report gave three reasons: no directional signal for deletions,
RNA favouring v5 at SNVs, and the complex-difference rule. The reads contradict the first two.

| Left as in v5 | Sites | Reads: v5 error (v6 allele) | Reads: v6-specific (v5 allele) | Also: v6 allele present, v5 allele not testable |
|---|---:|---:|---:|---:|
| Deletions in v6 (v5 has extra bases) | 2,055 | 190 | 31 | 15 |
| – of which 3–6-bp units next to 1–2 copies (v5-only duplications) | 81 | 56 | 0 | 1 |
| Insertions in complex differences | 244 | 45 | 1 | 0 |
| Insertions next to 1–2 tandem copies | 193 | 23 | 5 | 1 |
| Insertions vetoed by RNA-seq | 16 | 1 | 3 | 0 |
| SNVs outside organelle-derived copies | 5,661 | 393 | 141 | 632 |

- **Deletions.** v5 does not only lack bases; it also has extra ones. Mt4.0 agrees (443 : 183 for the v6 allele), and NCBI's
  models remove v5's extra bases at 7 coding sites in 5 genes. At the site checked in each gene the reads carry the v6
  allele 14 to 24 times and the v5 allele never: spermidine hydroxycinnamoyl transferase (Chr3:22,564,068), CCR4-NOT
  subunit 10 (Chr4:55,760,272), lysine–tRNA ligase (Chr4:61,269,812), acetyl-CoA acetyltransferase 1 (Chr4:64,306,504)
  and TFIIE subunit 2 (Chr8:44,836,051).
- **SNVs.** At most of these sites the v5 allele is not unique: it is the sequence of another copy of the same repeat or
  gene family. Tested on its own, the v6 allele is present in the reads at about single-copy depth at 725 of 939 testable
  sites (77 %) and absent at 145 (15 %); the v5 allele is absent at 280 of 486 (58 %). So most of these SNVs are v5
  errors of the same kind as the organelle-derived ones (reads of a similar copy overwrote the locus), and a minority are
  specific to v6. The statement "RNA from a third A17 stock supports the v5 base at 26 sites and the v6 base at 8" was an
  all-probe count confounded by those copies; with unique probes it is 8 against 3.
- **v6-specific alleles exist in every class.** They are scattered over all chromosomes (145 SNV sites in 117 different
  1-Mb windows), as expected for assembly errors or new mutations in the v6 plants, not for introgressed blocks.

Keeping these differences was a cautious choice and did no harm. But the report must not say they are probably real
polymorphism or v6 errors, and a later release can correct the sites the reads decide.

### 4.3 Organelle-derived nuclear copies: confirmed, mechanism open

- **Pattern.** Reproduced: on the 845 SNVs, v5 carries the organelle base at 834 of 841 resolvable sites and v6 at 6.
- **The v6 alleles are real.** These sites cannot be tested with two probes, because the v5 allele equals the organelle
  genome. Tested on its own, the v6 haplotype is present in the pooled reads at **234 of 235** testable sites and absent
  at none. Mt4.0 carries the v6 base at 78 % of its testable sites; Mt4.0 was built partly from short reads and may share
  the artefact.
- **Mechanism.** "Most likely polishing with short reads" has no support. The published v5 methods could not be read
  (the paper is not open access), and read correction or long-read polishing would give the same result. The supported
  wording is: abundant organelle reads appear to have overwritten the nuclear copies during read correction or polishing.
- **Effect claims to drop.** "278 organelle-like genes, 33 broken" cannot be reproduced (75 genes contain such an SNV; 20
  are broken). Release 1 does not measurably change how organelle reads map (mitochondrial pairs at MAPQ ≥ 10: 650
  before, 640 after).

### 4.4 The chr4/chr8 arms: v5 carries the known A17 translocation

- **Literature** (`audit-facts`). A17 carries a reciprocal translocation between the lower arms of chromosomes 4 and 8
  relative to other accessions (Kamphuis et al. 2007, *New Phytol.* 174:299,
  [doi:10.1111/j.1469-8137.2007.02039.x](https://doi.org/10.1111/j.1469-8137.2007.02039.x)). Kaur et al. 2021 (*Int. J.
  Mol. Sci.* 22:4326, [doi:10.3390/ijms22094326](https://doi.org/10.3390/ijms22094326)) place it against R108 at v5
  Chr4 46.93 Mb and Chr8 37.03 Mb, exactly the junctions found here. Both retrieved through PubMed.
- **Other assemblies and maps.** Mt4.0 agrees with v5: genes on the distal part of v5 Chr4 carry 1,814 `Medtr4g` and 5
  other IDs; on the distal part of Chr8, 1,252 `Medtr8g` and 4 `Medtr4g`. INRAE's own v5-to-R108 table puts the same arms
  on the other chromosome in R108.
- **Reads across the junctions** (`results/audit/read_test/junction_read_counts.tsv`). Probes of 41 and 61 bp centred
  on each junction, all unique to their own assembly:

| Read set | v5 Chr4 junction | v5 Chr8 junction | v6 chr4 junction | v6 chr8 junction |
|---|---:|---:|---:|---:|
| HM101 (USA) | 0 (right flank not covered in this library) | 101 | 0 | 0 |
| EMS (France) | 87 | 72 | 0 | 0 |
| IBRC (Japan) | 19 | 4 | 0 | 0 |
| JCVI (USA) | 79 | 105 | 0 | 0 |

- **Conclusion.** v5 has the arrangement of the A17 stocks; v6 has the arrangement of accessions without the
  translocation. Both v6 chromosomes are single contigs across their junctions. Either the plants sequenced for v6 lack
  the A17 translocation, or v6 is mis-joined at both points; only the v6 raw reads (NGDC PRJCA042220) can tell. This is a
  question for the v6 authors, not an open question about v5. It also turns "v6 may come from a different seed stock"
  from a caveat into the likely case, which is why the read test above matters: it validates the corrections without
  relying on v6 being the same line.

### 4.5 What v6 and its annotation are

- **The gene models used here are not the published v6 annotation** (`audit-facts`). The v6 paper describes BRAKER3 plus
  GSAMan curation with 50,237 gene models. The EviAnn file this project used was added to the figshare record in its
  third version (2025-09-05) and is not described in the paper. 82 % of its coding transcripts are protein-only
  projections, and 997 of the 1,334 EviAnn-based merges were made by such a projection.
- **"Defective" is unfair.** In the deposited BRAKER3 GFF3, 12,367 transcripts (10,737 genes) have only the 3-bp stop codon
  as CDS and there are no gene lines; this was verified. But the authors' CDS FASTA holds the full coding sequence for
  12,106 of those transcripts (median 657 nt). The gene set is complete; the GFF3 export lost rows.
- **v6 is the best available guide to v5's base errors**, but it is not an error-free copy of the same plant (4.2, 4.4).

### 4.6 Redundant unplaced contigs: confirmed

- All 10 masked contigs align end to end to one chromosome locus and to a single v6 locus; they differ from it mostly by
  small indels, the profile of one locus assembled twice. Nothing unique is lost (`audit-seq`).
- **Blind spot.** The chromosome copy of contig 12 (Chr4:64,639,676–64,682,834) lies mostly outside the strict alignment
  blocks, so release 1 did not correct it: it still has 127 differences from v6, more than the masked contig had (57).
- **Genes.** "The 53 genes duplicate chromosomal genes" is only partly shown. A chromosomal gene at least 95 % identical
  exists for 23 of the 47 protein-coding ones; the fate table names the chromosomal copy for 2. 21 v6 gene links that
  pointed to masked-contig genes were dropped instead of being moved to the chromosomal gene.
- **Wording.** v5 has 22 gaps; 12 of them, at 8 loci, are the centromeric placeholders (not "8 of 22"). "28.4 Mb of
  collapsed copies" counts divergent satellite hits; near-identical collapsed sequence is about 1.5 Mb.

### 4.7 Gene models broken by the corrections

- **Confirmed.** The same 191 genes are found from the raw r1.9 GFF3, the v5 genome and the VCF alone. Their fates (52
  replaced, 35 merged, 104 pseudogene) reproduce.
- **"79 changed, still valid" should be 33.** 46 of the 79 are genes on the masked contigs, whose "protein" is all X.
- **Doubtful pseudogene calls.** Besides the six listed in the report, the evidence says these genes are intact and the
  model only needs the corrected base: the DExH7-like helicase pair `MtrunA17_Chr4g0077051`/`0077061`, UGT85K5-like
  `MtrunA17_Chr3g0118751`, the PPR gene `MtrunA17_Chr4g0069231`, the terpene-synthase piece `MtrunA17_Chr7g0237061` and
  curated MtNCR327 `MtrunA17_Chr7g0243991`. 29 of the 104 calls rest only on one base added to a homopolymer of about
  10 bp or more.
- **221 or 222.** The cited file has 222 rows; one is a stop-loss gene.

### 4.8 Split genes: 718 solid, at least 87 wrong

Reviewer `audit-merge` tested every merge against five lines of evidence and read 129 merges by hand
(`results/audit/tables/merges_all_with_evidence_tiers.tsv.gz`).

| Evidence not used to accept the merge | Merges |
|---|---:|
| Two or more independent supports, nothing against | 718 |
| One independent support, nothing against | 293 |
| No independent support, nothing against | 119 |
| One contradicting line | 166 |
| Two or more contradicting lines, or a tandem-duplicate signature | 121 |

- **False merges: at least 79 (179 r1.9 genes), plus 8 that are not split genes**
  (`results/audit/tables/merges_false_or_not_a_split.tsv`).
  - 72 fuse two or more full-length tandem copies into one model as long as a single copy. Examples: MtEF1 (447 + 447 →
    447 aa; no read crosses the supposed intron, while each copy has more than 18,000 unique reads), MtLOX3, MtFLOT4 with
    MtFLOT2, four MtVRN1 genes, MtPR10-1/-2/-3, the peroxidase pairs, RBCS, CHS.
  - 7 fuse different neighbouring genes, for example curated MtNCR439 with MtNCR210.
  - 8 replace a complete r1.9 model by one that swaps an exon with a neighbouring duplicate. MtSYP132 is one of them.
- **Cause.** One acceptance rule took a merge when the joined protein was at least 95 % identical to any RefSeq protein,
  without checking that this protein spans the pieces. A fusion of two near-identical copies passes on the protein of one
  copy. 70 of the 79 false merges rest on this rule alone.
- **Independent check by the coordinator.** A merged protein no longer than 1.15 times its longest piece, with a second
  piece of at least 60 % of that length, flags 70 merges; 67 are in the reviewer's list.
- **Names.** 92 curated genes are merged into another gene's ID, 20 of them in false merges. In 14 merges the kept ID now
  carries the name of the other copy (MtFLOT4 → MtFLOT2, MtPUB3 → MtPUB4, MtNCR439 → MtNCR210).
- **Missed splits.** About 50 groups that both RefSeq and Mt4.0 model as one gene were not merged.
- **Agreement with INRAE.** Three cellulase genes that INRAE fused by hand in June 2026 are among the merges, with the same
  or nearly the same protein.

Supported wording: "release 1 merges 3,005 r1.9 models into 1,417 genes; about 720 merges have two or more independent
supports and none against, about 290 have one, about 120 have none, and at least 87 are wrong."

### 4.9 Coding-status classes: mostly right as "no coding evidence", wrong as stated

Reviewer `audit-class` compared the 10,431 reclassified genes with evidence the rules never used.

| Class in release 1 | Genes | NCBI models an intact protein in the same frame | Full-length homolog in ≥ 2 other legumes | Coding status right in a manual sample of 30 |
|---|---:|---:|---:|---:|
| Unsupported ORF | 5,273 | 191 | 66 | 30 |
| Pseudogene | 2,096 | 183 | 142 | 27 (2 uncertain) |
| Gene fragment | 1,843 | 284 | 32 | 26 (4 uncertain) |
| Transposon-derived | 635 | 174 | 78 | 24 (5 uncertain) |
| lncRNA candidate | 582 | 14 | 21 | 29 |
| Kept protein-coding (for comparison) | 30,953 | 26,420 | 25,032 | – |

- **What holds.** NCBI's independent annotation of the same assembly does not model 90 % of the 10,431 as protein-coding
  in the same frame. Each class has far fewer full-length homologs in soybean, chickpea and common bean than kept genes
  of the same length.
- **1,080 genes (10.4 %) have independent evidence of coding** (an intact NCBI model in the same frame, or a full-length
  homolog in two or more legumes). They should be treated as uncertain.
- **"Unsupported ORF: no transcript, homology or domain support" is wrong for most of the class.** The rules counted only
  the transcript evidence of the v6 EviAnn models. INRAE's own annotation records transcript evidence as UTRs: 72 % of
  these genes have them. With the MtExpress atlas and NCBI's lncRNA models, 3,322 of the 5,273 (63 %) are transcribed on
  their own strand, 838 (16 %) lie antisense to a real gene, and 1,113 (21 %) show no transcription anywhere. Most are
  therefore transcribed loci with a short ORF: lncRNA candidates under the project's own definition, not "unsupported".
- **Under the project's own rules with INRAE's transcript evidence**, about 1,375 of the 10,431 would stay
  protein-coding and about 3,150 unsupported ORFs would be lncRNA candidates.
- **Rule errors** (the transposon, own-template and organelle cases were re-checked by the coordinator in the gene table).
  - The transposon rule catches real genes: RNase H2 subunit B (`MtrunA17_Chr3g0139161`), chloroplast EF-Ts
    (`Chr6g0486531`), telomerase reverse transcriptase (`Chr3g0088391`), KCR1 (`Chr3g0123201`), and domesticated
    transposase families (HARBI1/ALP1, DAYSLEEPER, FAR1-related). 46 transposon-class genes have a non-transposon RefSeq
    name. 51 Arabidopsis genes now have their only Medicago counterpart among reclassified genes.
  - Six pseudogene calls used the gene's own protein as the "closest known protein" although the ORF is intact, for
    example the AT-hook protein `MtrunA17_Chr4g0054661`.
  - 55 fragments were judged against NCBI's longer model of the same locus: they are truncated models of real genes.
  - Eight organelle genes were classified through their nuclear copies in v6.
  - When a gene has several v6 counterparts with different classes, the first one listed decides (88 to 162 genes,
    depending on how conflicts are counted).
- **INRAE's hand-made models.** 20 of the 86 models that the INRAE curator created in r1.8 and r1.9 are reclassified as
  non-coding. Read one by one, 19 of the 20 non-coding calls are defensible (several carry the curator's own note "likely
  pseudogene"), but the class is wrong for at least 7: the four MtN1 copies are pseudogenes, not "unsupported"; the P450
  `MtrunA17_Chr4g0046634` is a pseudogene, not a "fragment".
- **The reliability statement was wrong.** "Confirmed in 95–100 % … and 76 %" came from a sample of the 4,318 genes whose
  class changed while the rules were tuned, not from the reclassified genes. The manual sample above is the measured
  figure: 80–100 % depending on the class.

Supported wording: "Under our rules, 10,431 of 44,594 r1.9 protein-coding models (23 %) lack evidence of encoding an
intact protein. NCBI's independent annotation treats 90 % of them as non-coding or does not annotate them; about 1,000
have independent evidence of coding and are uncertain. These are evidence-based calls kept as an attribute."

### 4.10 Genes absent from r1.9, and isoforms

- **Counts confirmed.** 444 protein-coding genes were added; one overlaps an r1.9 CDS on the same strand. 314 (71 %) are
  NCBI RefSeq models at the same locus and frame, so "missing from r1.9", not unknown. 386 come from protein-only EviAnn
  models and only 39 have 10 or more reads in roots or shoot.
- **One known gene is still not modelled.** INRAE names `MtrunA17_Chr4g0018031` MtNCR211; NCR211 is the product of *DNF4*
  and is essential for bacteroid survival (Kim et al. 2015, *PNAS* 112:15238,
  [doi:10.1073/pnas.1500123112](https://doi.org/10.1073/pnas.1500123112); abstract retrieved through PubMed). The locus
  is an "ncRNA" in r1.9, in NCBI and in release 1. Exons 1 and 2 of INRAE's transcript-supported model hold an intact
  58-aa ORF with a signal peptide and four cysteines (v5 Chr4:13,134,372–13,134,634 with one 86-nt intron;
  `MAEILKFVYNAILFVSLYLLVIYGDRECDTDTECQKKFPGVNAHHLWCDNGNCVSYPK`; verified by the coordinator). The INRAE curator placed an
  86-aa ORF further downstream (`Chr4g0018034`), which release 1 calls "unsupported". Whether the 58-aa ORF is the
  published NCR211 peptide must be confirmed against the paper, which could not be read in full.
- **One transcript per gene** is how EuGene annotations are made, not an error. The isoform rules are weaker than the
  report says: there is no protein-identity test for isoforms, and overlap is tested on the same strand only (75 added
  isoforms create an antisense overlap that r1.9 did not have).

### 4.11 Descriptions and transcription-factor labels

Reviewer `audit-tf` recomputed everything from INRAE's raw files and judged blind samples.

- **Counts reproduce exactly**, and the biology holds: none of 60 sampled genes of the 1,383 is a sequence-specific
  DNA-binding TF. Most are RING or SINA E3 ligases, core histones, β-propeller proteins and retroelement or RNA-binding
  proteins.
- **"1,383 genes labelled as TFs" is not accurate.** 1,094 published names say "transcription factor <family> family". 214
  say "transcription factor interactor and regulator" (all 130 CCHC and all 24 Aux/IAA genes), which is not a TF claim
  and, for Aux/IAA, is correct. 75 carry compound classes. The classes are PlantTFcat's own, copied verbatim by INRAE;
  the tools are designed to classify transcriptional and chromatin regulators as well as TFs.
- **"Apparently ID-mapping errors" is wrong** for 25 of the 42 contradicted curated names. They are numbered family names
  taken faithfully from two published genome-wide surveys (MtFIE.1–.20, MtHDMA, MtHAG). About 16 could be ID errors. The
  supported wording is "cause unknown; for most, the name comes from a published family survey".
- **One example is wrong.** "Akuammiline synthase" is not an INRAE name (0 occurrences; verified). "Codeine
  3-O-demethylase" (31 genes) and "methanosarcina-phenazine hydrogenase" (3) are real.
- **"2,421 placeholder genes have an evidence-based function" is overstated.** In a blind sample of 25, 13 names rest
  only on a PANTHER or TAIR family label without domain or homology support ("Ephrin-A3 protein", "Son of sevenless
  protein").
- **The benchmarks are computed correctly but are not independent.** PlantTFDB was both an input to the TF calls and the
  reference (1,460 of 1,851 evaluable calls match by construction; the 391 reviewed calls score 80 %). The reviewers of
  the descriptions saw the RefSeq names that the 81 % agreement is measured against.
- **Errors in the project's own TF table.** MtNF-YC1, -C2, -C3 and -C4 are called non-TF by a rule that compares two domain
  scores at margins of 0–3 bits. Eight TF genes with truncated models get the advice "exclude" instead of "clone from
  the full-length model".

### 4.12 The delivered files and the code

Reviewer `audit-code`; the first four points were re-checked by the coordinator.

- **Correct.** The genome equals the published v5 plus the 37,790 VCF records plus the 10 masked contigs (three independent
  rebuilds). Both chain files are correct (more than 230,000 positions, no error). The v5c GFF3, the five GTFs, the
  sequence files and the tables pass every structural check.
- **The corrections VCF cannot be used with standard tools.** It lists SNVs before insertions on each sequence (not
  sorted), it is plain gzip (not BGZF), and some INFO values contain `=` or `,`. Its content is right.
- **Four splice sites were broken.** An insertion that could sit on either side of an exon boundary was placed in the
  intron, changing GT to GG or AG to GG. Two of the genes were kept as unchanged protein-coding models:
  `MtrunA17_Chr1g0177771` and `MtrunA17_Chr6g0457361`.
- **The annotation on original v5 coordinates is weaker than the main one.** 7,036 non-coding transcripts have no exon
  features, and the 141 transcripts whose CDS spans a correction have broken reading frames there (flagged in the GFF3,
  not in the GTFs).
- **`r19_biotype` is wrong** for the 20 r1.9 ncRNA genes re-annotated as coding (it says `protein_coding`).
- **Statements that do not hold.** "GO terms are the INRAE r1.9 terms" (the TF term GO:0003700 was added to 1,196 genes
  and removed from 221); "nothing is deleted" (the CDS of 2,200 pseudogenes was dropped); "all 8,352 remaining
  differences are deliberately kept" (8,225 are; 23 lie near one; 104 are alignment changes in telomeric and
  tandem-array regions).
- **The table of classes mixed units.** With the 44,594 r1.9 protein-coding genes as the unit: 34,012 protein-coding
  (30,953 kept, 3,005 in merged genes, 54 replaced), 5,273 unsupported ORFs, 2,200 pseudogenes, 1,843 fragments, 635
  transposon-derived, 582 lncRNA candidates, 2 lncRNA and 47 removed.

## 5. Fairness to the authors of v5, r1.9 and v6

- **INRAE curates r1.9 by hand** and this was not said. The release notes list 90 models created by the curator in r1.8
  and r1.9, mostly merges of split models, and three more hand-fused genes were released in June 2026. r1.9 is still the
  current release. This project extends that curation genome-wide; where it disagrees with a hand-made model the
  curator's model should stand until reviewed.
- **Many "errors" are choices of definition.** Short ORFs in transcribed loci, tool-derived regulator classes and one
  transcript per gene are properties of the annotation method. They are worth changing, but they are not mistakes of the
  authors.
- **NCBI's annotation of the same assembly** already contains much of what is proposed here (the frameshift repairs,
  71 % of the added genes, most merges). It should be cited as prior independent evidence.
- **The v6 authors** should be asked about the chr4/chr8 arrangement and their seed stock as a question, with the read
  evidence. Their annotation should not be called defective.
- **Gene IDs.** INRAE gives a merged gene a new locus tag; release 1 keeps the ID of the piece with the start codon. This
  conflict of conventions should be stated.

## 6. State of release 1 and what a second release should change

Release 1 is usable for gene-level RNA-seq with these known problems. `results/audit/tables/v5c_release1_gene_flags.tsv.gz`
lists every affected gene (5,568 genes with at least one flag) and `results/audit/tables/site_evidence.tsv.gz` gives the
evidence for every sequence difference.

**Sequence.**

| Change | Sites | Basis |
|---|---:|---|
| Revert corrections that the reads contradict | 65 (64 insertions, 1 SNV) | Reads carry the v5 allele |
| Revert or flag corrections in homopolymers of 30 bp or more | 161 | No direction in the comparison; nothing can test them |
| Correct kept differences that the reads decide for v6 | 653 (190 deletions, 69 insertions, 394 SNVs) | Reads carry the v6 allele and not the v5 allele |
| Consider the kept SNVs whose v6 allele is in the reads and whose v5 allele is the sequence of another copy | 632 | v6 allele present at single-copy depth |
| Correct the chromosome copy of contig 12 | 127 differences | Now aligns unambiguously |
| Ship the VCF sorted, BGZF-compressed and indexed | – | Format only |

More read depth would decide more sites: only a quarter of the largest read set was used.

**Annotation.**

| Change | Genes |
|---|---:|
| Undo the 79 false merges and the 8 non-splits; add the guards against tandem copies to the merge rule | 87 merges, about 190 genes |
| Flag every remaining merge with its evidence tier | 1,330 |
| Restore curated names to their own IDs | 14 |
| Keep protein-coding the genes with independent coding evidence, or flag them | 1,080 |
| Call transcribed "unsupported ORFs" lncRNA candidates; keep "unsupported" for those without any transcription | about 3,150 |
| Fix the transposon rule (domesticated families, RNase H2B, telomerase, EF-Ts) | at least 46 |
| Fix own-template and same-locus pseudogene and fragment calls; classify organelle genes on their own sequence | about 70 |
| Give the class by an explicit precedence when v6 counterparts disagree | 88–162 |
| Exempt INRAE's hand-made models from automatic reclassification and flag them | 86 |
| Keep the 12 genes broken only by a corrected base as protein-coding with the corrected model | 12 |
| Place corrections at exon boundaries inside the exon; re-test splice sites | 4 |
| Add a coding model for the MtNCR211 locus after confirmation | 1 |
| Complete the annotation on original coordinates; correct `r19_biotype`; move v6 links of masked-contig genes | – |
| TF table: NF-YC rule, advice for truncated TF genes | 12 |

## 7. Decisions for the project owner

1. **Change the genome sequence again?** Reverting 65–226 sites and adding up to about 1,400 read-supported corrections
   makes the sequence better founded, but anything already aligned to release 1 would have to be aligned again.
   Recommended: yes, in one second release, with each site decided by the independent reads.
2. **How to label transcribed short ORFs.** Recommended: lncRNA candidate, as the project's own rules already define it.
3. **What to send to the authors, and when.** Recommended: the sequence findings now (they are independently confirmed),
   with the question about chr4/chr8 for the v6 authors; the annotation proposals after the second release.
4. **The earlier open question:** whether to carry the 107 label corrections from the v6 review back to the label-only v5
   files.

## 8. Where everything is

| Item | Location |
|---|---|
| This audit | `docs/AUDIT_REPORT.md` |
| The corrected issue report | `docs/V5_ISSUES_REPORT.md` |
| Reviewer reports, as returned | `results/audit/reviewer_reports/` |
| Read test: read sets, per-set and pooled results, junction counts, probe counts per read set | `results/audit/read_test/` |
| Evidence for every v5/v6 difference (reads per stock, Mt4.0 allele, context, audit call) | `results/audit/tables/site_evidence.tsv.gz` |
| Gene-level problems in release 1 | `results/audit/tables/v5c_release1_gene_flags.tsv.gz` |
| False merges; every merge with its evidence | `results/audit/tables/merges_false_or_not_a_split.tsv`, `merges_all_with_evidence_tiers.tsv.gz` |
| Other reviewer tables (name crossovers, curated genes merged away, splice sites, INRAE hand-made models, manual samples) | `results/audit/tables/` |
| Code of the read test, of the coordinator's tables and of each reviewer; the briefs | `pipeline/audit/` (see its `README.md`) |

<!-- section 9 is generated from pipeline/v5c/AUDIT_section9_template.md by pipeline/v5c/copy_to_results.sh -->
## 9. Release 2: what was done about each finding

The project owner answered decisions 1 and 2 of section 7 with "perform all fixes". MtrunA17r5.0c2 (built 2026-11-13)
is described in `docs/V5_ISSUES_REPORT.md` and built by `pipeline/v5c/run_v5c.sh`. This section was written by the
same AI assistant that coordinated the audit; its numbers are filled in from the build
(`pipeline/v5c/AUDIT_section9_template.md`). Release 2 was checked by its own validation steps (issue report,
section 5) and by two independent reviewers, whose findings are in section 9.5. It has not been through a second
audit of the depth of this one. The build described here is the third build of release 2. The second build added the
long reads of the v6 plant as evidence (section 9.6); the third adds a sixth read set that decides many sites one by
one which the second build had left to rules (section 9.7). Neither addition was reviewed independently.

### 9.1 Sequence

| Finding (section) | In release 2 |
|---|---|
| Corrections were chosen by class, on the direction of the comparison (4.1) | Every difference is decided on site-level evidence first: reads of six A17 read sets, then Mt4.0. A class rule is used only where neither decides and only for classes in which at least 90 % of at least 20 read-decided members are v5 errors (lower 95 % confidence bound at least 80 %); the support is recomputed in every run. The long-read rule (section 9.6) adds the long reads of the v6 plant as evidence at the site. 36,398 corrections: 29,257 on reads, 3,997 on Mt4.0, 2,177 by class rules, 967 by the long-read rule |
| More read depth would decide more; a quarter of the largest read set was used (6) | 1258 M reads (401-fold) instead of 216 M (57-fold): second mates, more of the files, and a fifth read set from the laboratory that built v5. Presence tests were added for clusters with one non-unique probe, with the limits that the review of release 2 asked for (section 9.5). The reads now decide 29,968 differences |
| 64 corrected insertions and 1 single-base correction carry the v5 sequence in the reads (4.1) | Withdrawn, with every other correction that the reads (349) or Mt4.0 (321) contradict |
| Corrections in homopolymers of 22 bp and more cannot be verified; runs of 30 bp and more have no direction (4.1) | Runs of 20 bp and more are corrected where the reads at the site carry the v6 length (809 sites; the reads of the Hi-C library, at 316-fold, span such runs often enough to decide them) or Mt4.0 does (339), and runs of 20–29 bp also by the class rule (355), which these read-decided sites now validate (98 of 99 at 20–21 bp and 55 of 57 at 22–29 bp are v5 errors). Runs of 30 bp and more, which no read crosses, are corrected only on Mt4.0. In runs of 22 bp and more, 140 corrections of release 1 are withdrawn |
| About one correction in ten in dinucleotide repeats is not supported (4.1) | The class fails the validation of the class rules (82 % among the read-decided sites that Mt4.0 does not decide) and that of the long-read rule (85.0 % in repeats of 3–19 copies, 76.9 % at 20–29). No rule is applied: a repeat is corrected only where the reads at the site or Mt4.0 carry the v6 length. 3,349 of 6,015 are corrected; 469 kept on evidence; 2,182 unresolved |
| The differences left as in v5 are mostly v5 errors too (4.2) | 2,347 of them are now corrected (1,390 single-base, 720 deletions, 237 insertions): 1,509 on reads, 491 on Mt4.0, 15 by a class rule, 332 by the long-read rule |
| The chromosome copy of contig 12 was not corrected (4.6) | A second alignment found 6,391 further differences in sequence outside the strict blocks; 1,698 are corrected (1,113 on reads, 103 on Mt4.0, 482 by the long-read rule; the class rules are not applied to them), among them 154 of the 156 differences in that copy |
| The asymmetry table was not like for like (4.1) | Replaced by a table with the context measured on the shorter allele. It no longer decides anything |
| The RNA-seq veto was confounded at multi-copy sites (4.2) | RNA-seq no longer decides a site; a site where it favoured v5 is only barred from the class rules |
| chr4/chr8: v5 is right (4.4) | The genome always had the v5 arrangement. The documents are corrected, and the junction reads were counted again with all reads: every read set crosses both v5 junctions, none a v6 junction |
| The VCF is unsorted, plain gzip, with unsafe INFO values (4.12) | Sorted, bgzip-compressed, tabix-indexed and read back with htslib. Corrections whose ranges touch are one record. A second VCF lists the differences that were not applied |
| (new in release 2) | A re-alignment check: after a first pass, v6 is aligned to the corrected genome, and corrections made without a direct comparison of two unique haplotypes are withdrawn when the alignment does not confirm them: a difference remains within 3 bp, no alignment covers the site, or more than one does (448 differences). It showed that the presence tests in multi-copy sequence are the least reliable rules (issue report, section 2.1) |

Of the 37,790 corrections of release 1, 32,353 are confirmed and kept and 5,437
are withdrawn (701 on evidence, 4,736 for lack of it). 4,045 corrections are
new.

### 9.2 Gene models

| Finding (section) | In release 2 |
|---|---|
| 79 false merges and 8 that are not split genes (4.8) | Not made (79 and 8); the r1.9 models stand. 35 further merges that evidence contradicts and the review did not confirm are not made either. A guard rejects candidates whose pieces look like tandem copies, one copy swallowed by the other or two near-identical copies joined end to end (5 more) |
| Each merge should carry its evidence (6) | `merge_support` on every merged gene: 1,037 of 1,322 have independent support and nothing against them, 115 rest on the v6 model alone, 159 have a line of evidence against them, 11 were not assessed |
| Curated names crossed to another ID in 14 merges (4.8) | The kept ID keeps its own name; the names of all pieces are listed in `merged_curated_names` |
| Splits that one RefSeq mRNA spans and v6 did not resolve (reviewer `audit-merge`) | 32 are merged with the RefSeq model, where Mt4.0 also has one gene and the model is valid on the corrected sequence |
| Four splice sites broken by the placement of a correction (4.12) | A correction that can be written on either side of an exon boundary goes into the exon when the intron would lose its GT or AG (4 introns). All 143,556 canonical r1.9 introns stay canonical |
| 104 broken models made pseudogenes, 12 of them doubtful (4.7) | 213 r1.9 CDS are broken by the release-2 corrections. Beyond the v6 model, the RefSeq model of the locus and a CDS re-fitted by protein-to-genome alignment are now tried: 59 replaced by the v6 model, 1 by the RefSeq model, 4 re-fitted, 57 merged, 92 pseudogenes. Each remaining pseudogene carries the evidence of the corrections in its CDS and any independent evidence of coding |
| MtNCR211 is not modelled (4.10) | The 58-aa CDS is entered by hand and flagged for confirmation against the published peptide |
| No protein-identity test for isoforms (4.10) | Added (≥ 98 % identical to the v6 protein) |
| Masked-contig genes: the chromosome copy is named for 2; 21 v6 links were dropped (4.6) | The v6 links are moved to the chromosomal gene, and 17 removed genes are linked to their chromosomal twin |

### 9.3 Classes and labels

| Finding (section) | In release 2 |
|---|---|
| About 1,080 reclassified genes have independent evidence of coding (4.9) | A gene with an intact ORF stays protein-coding when NCBI models an intact protein in the same frame or two other legumes have a full-length homolog: 930 genes |
| "Unsupported ORF" ignored transcript evidence (4.9) | An unsupported ORF under 100 aa that is transcribed on its own strand is a lncRNA candidate (2,549 genes). `unsupported_orf` keeps 2,488 genes: without transcript evidence, antisense to an NCBI gene, or with an ORF of 100 aa or more |
| Transposon rule catches host genes (4.9) | The RNase H2 subunit B domain no longer counts; telomerase, EF-Ts and RNase H2 names are excluded; a gene that RefSeq names as a host gene and that two legumes have is kept |
| Own-template pseudogene calls; fragments judged against NCBI's longer model (4.9) | A pseudogene call that rested on the gene's own protein is dropped when the ORF is intact; the coding-evidence rule covers genes with an intact RefSeq model in the same frame |
| Organelle genes classified through their nuclear copies (4.9) | Organelle-genome genes keep their r1.9 class |
| 20 of INRAE's 86 hand-made models reclassified (4.9) | None is reclassified by a class rule: 85 of the 86 are protein-coding and flagged as curator models; the others have a reading frame that a correction breaks |
| The first v6 counterpart listed decided the class (4.9) | A fixed order of classes decides |
| NF-YC1 to -C4 missed; wrong DAP-seq advice for 8 truncated TF genes (4.11) | Corrected (`evidence/label_corrections.tsv`), with 35 descriptions revised in the expert review of the v6 gene set and carried back to v5 genes with an identical protein |
| The annotation on original coordinates had no exons for 7,036 transcripts and broken reading frames for 141 (4.12) | Every transcript has exons. A CDS that spans a corrected insertion or deletion is left out on the original coordinates (186 transcripts, flagged) |
| `r19_biotype` wrong for 20 genes (4.12) | Corrected |
| Statements that did not hold (4.12) | The README and the issue report are filled in from the build, so their numbers follow the files |

### 9.4 What was not changed

- **The label-only v5 files** of the first deliverable (`results/MtrunA17r5.0-ANR_gene_descriptions.*`). Release 2 carries
  the label corrections listed above; the label-only files are as they were (decision 4 of section 7 is still open).
- **Wording findings on the descriptions and TF labels** (4.11) were already taken into the issue report on 2026-11-11.
- **The findings about v6 and its annotation** (4.5) and about fairness (5) concern the documents, which were corrected
  on 2026-11-11 and kept in release 2.

### 9.5 Independent review of release 2

Before release 2 was finished, a complete build of it was given to two independent AI reviewers (Claude Fable 5.2,
separate sessions without the coordinator's context). One reviewed the sequence corrections, the other the
annotation. Each wrote its own code, used nothing of the pipeline's, and was asked to find what is wrong. Their
reports are in `results/v5c2/review/` (in the bundle: `review/`), their briefs in `pipeline/v5c/review/briefs/`.
The first build of release 2 was made after their findings; the build in this bundle adds the long-read test to it
(section 9.6).

**What they confirmed.** The corrected genome is exactly the published v5 plus the listed corrections (rebuilt in
two ways, 42 of 42 sequences). All 44,951 clusters of evidence, all 52,494 decisions and the class-rule support
were recomputed from the raw read counts without a disagreement. The VCFs, the three chain files (tested on
470,000 to 577,000 positions each) and the tables of the report reproduce. The annotation has no structural error,
every fate in the ID map is consistent, and the classes follow the stated rules.

**What they found, and what was done.**

| Finding | Scale in the reviewed build | In this build |
|---|---|---|
| The presence test "v6 haplotype present" was applied in duplications that v5 holds once: v6 itself carries the v5 haplotype in the other copy, and the reads carry both. The "correction" swaps one real copy for the other | 365 differences in 301 clusters | The test is applied only where v5 holds more copies of its haplotype than v6. The same condition bars a class rule. Corrections by this test: 442 |
| "v6 haplotype absent, v5 seen: keep v5" was only applied inside one branch; elsewhere a class rule could correct such a site | 21 differences | Applied before Mt4.0 and the class rules, whatever the copy number |
| The presence test "v5 haplotype absent" counted sites at which no read carries either haplotype (low-complexity sequence) | 72 differences | The v6 haplotype must be seen in the reads. Corrections by this test: 3,642 |
| A read set with both haplotypes was ignored when another set called; a likelihood ratio decided 1-bp differences outside homopolymers by simple majority | 32 differences; 4 clusters | The pooled reads must agree with the call; mixed reads or disagreeing read sets leave the site unresolved; the likelihood ratio is used for runs of 4 to 24 bp only |
| Class rules without any site evidence in high-copy sequence, in clusters too long for a probe, and for runs of 20–21 bp (corrected on an aggregate test) | 788, 496 and 164 differences | In sequence with more than 20 copies a rule is applied only to 1-bp insertions in homopolymers of 4 bp or more, where the direction of the differences is as one-sided as in unique sequence. A cluster without a probe needs every difference to be of a passing class. The aggregate test is dropped. A class now also needs a lower 95 % confidence bound of 80 % |
| Corrections by rule close to a difference of 50 bp or more, outside its cluster | 38 class-rule and 5 presence-test corrections within 200 bp | A class rule and the first presence test are not applied closer to such a difference than it is long |
| The re-alignment check exempted the second presence test and counted a site without alignment as confirmed | 64 corrections with a remaining difference | The check covers both presence tests and the class rules, and withdraws a correction that no alignment, or more than one, covers (448 differences withdrawn) |
| 11 of the 102 pseudogenes made by a correction form one complete reading frame with the adjacent gene: the correction heals a split gene (among them the curated MtCMT2) | 11 genes | Such pairs are merged when the neighbour is protein-coding by other evidence (5 genes: `MtrunA17_Chr1g0165271`, `MtrunA17_Chr3g0108441`, `MtrunA17_Chr4g0015391`, `MtrunA17_Chr4g0064331`, `MtrunA17_Chr8g0369351` (MtCMT2)); the others are flagged (9) |
| 2 broken models were not replaced by their v6 model, because the v6 gene was linked to a copy on a masked contig | 2 genes | The chromosomal gene inherits the link in every step |
| 6 merges join two different genes, 5 more probably do | 11 genes | Not made (`evidence/merges_excluded_by_the_review_of_release2.tsv`). A merge that shares two pieces with a merge the audit found false is refused, and so is one whose protein is shorter than a piece (12 candidates) |
| An adopted RefSeq model kept a 3-bp "intron" left over from a frameshift repair; 6 genes recorded as merged had a single piece; 2 new lncRNA genes overlapped a coding sequence; a lost stop codon was not detected; 205 added isoforms had a coding sequence in another reading frame than their gene | 1, 6, 2, 1 and 205 | Fixed: short gaps are joined before the reading-frame test; single-piece cases are replacements; non-coding new genes are tested against coding sequence; a lost start or stop codon counts as a broken model; an added isoform must share 30 bp in the gene's reading frame (279 candidates refused) |
| Annotation on the published coordinates: re-fitted genes carried the r1.9 coding sequence under a "re-fitted" label; 7 transcripts kept a coding sequence that encodes another protein there | 5 and 7 transcripts | Re-fitted and read-through models are mapped back like the other changed models; a coding sequence with a corrected base carries a note |

**Not taken up.**
- Merged models whose join is a non-canonical intron (24 merges) and merged genes without a homolog across every
  junction (48) are kept, with their evidence tier in `merge_support`. The reviewer judged most of them to be one
  gene by homology.
- Genes kept as `transposable_element` although NCBI models an intact protein (128), and protein-coding genes
  without evidence of their own beyond the v6 call (254), follow the stated rules and are unchanged.
- The start-codon choice of the re-fit step and its 2-kb flank were not changed.

**Limits of this review.** The reviewers could not check the read counts against the reads, the derivation of the
differences from the first alignment, or the construction of the probes. The documents and the bundle were not
reviewed independently. The fixes made after the review were checked by the build's validation steps (issue report,
section 5), not by a second review; the numbers in the reviewers' reports describe the build they saw, which had
36,216 corrections and 1,343 merged genes.

### 9.6 Second build: the long reads of the v6 plant

After the first build of release 2 (12 November 2026) the project owner asked that the probable errors which were
left unresolved be corrected where the evidence is sufficient, and that the sequencing data of the v5 and v6 projects
be used for this, except the PacBio reads of v5, which are the source of its errors. This build adds the following.

- **A long-read test** (`pipeline/v5c/hifi/`). The PacBio HiFi reads from which v6 was assembled (2,074,971 reads,
  93-fold coverage) were searched for the v5 and the v6 haplotype of every cluster of differences. A read is
  used only when unique sequence next to the site places it at the locus. The long reads carry the v6 haplotype at
  40,736 clusters, the v5 haplotype at 56, both at 106 and a third haplotype at 578. The v6 project also sequenced R108 and deposited both sets of reads together; the run used (CRR1954560) is the A17 run, as a test against an independent R108 assembly shows (it holds the A17 sequence at all 2,373 control windows at which R108 differs; the project's other HiFi run holds it at 7).
- **What it showed about v6.** Where independent reads carry the v6 haplotype, the long reads agree at 23,883
  of 23,925 clusters: the v6 assembly is almost always right about its plant. Where independent reads carry the
  v5 haplotype, the long reads carry the v6 haplotype at 470 of 491 clusters: these are real
  differences between the v6 plant and the other A17 plants, not errors of v6. So v6 was not made from the same plant
  line as v5, Mt4.0 and the Illumina read sets. This also settles the question that section 4.4 left open, whether
  the plant of v6 lacks the chr4/chr8 translocation or v6 is mis-joined. The long reads of the v6 plant decide between the two. In the first third of the HiFi reads (31-fold coverage) every probe across the v6 chr4 junction is matched by 19–20 reads and every probe across the v6 chr8 junction by 20–28 reads (control windows of the same lengths: 27 reads, median), and no read matches a probe across a v5 junction (`results/v5c2/long_read_test/chr4_chr8_junction_probe_counts.tsv` in the repository). So v6 is not mis-joined: the plant that was sequenced for v6 has the arrangement without the translocation. In this it differs from the plant of v5, from Mt4.0 and from all the Illumina read sets, although its sequence is otherwise that of A17. R108, which the same project sequenced, has the arrangement without the translocation as well, so it was checked that these are not R108 reads: none of the 19 probes across the v6 chr4 junction occurs in an independent R108 assembly or in the R108 reads of the project (6 of the 19 across the chr8 junction do), while the reads used here match every one of them; and v5 and v6 differ no more often next to the junctions (106 differences per Mb within 500 kb) than on the two chromosomes as a whole (115 per Mb), so no foreign segment lies there (`evidence/long_read_test_genotype_check_junction_probes.tsv`).
- **The long-read rule.** A difference that independent reads and Mt4.0 do not decide is corrected when the long
  reads carry the v6 haplotype at the locus (log-likelihood ratio of 20 or more) and at least 90 % of the
  read-decided members of its class (20 or more) are v5 errors (`evidence/long_read_rule_support.tsv`). It corrects
  967 differences at 223 sites: clusters of differences (915
  differences in 171 clusters) and 52 single differences; 482 of the
  differences are from the second alignment. Single-base differences on their own are not corrected:
  77 of 114 are v5 errors. (The numbers of this section are those of the third build. The
  second build had also corrected 363 repeats of 2-bp units by this rule; section 9.7.)
- **What the rule leaves alone.** A class is corrected only on its own tested members or on those of neighbouring
  classes of the same kind of repeat. Repeats of 2-bp units fail on their tested members (85.0 % v5
  errors at 3–19 copies, 76.9 % at 20–29), as do several bases added to a homopolymer
  (26 of 39); homopolymers of 30 bp and more and repeats of 30 copies and more have
  no tested member. They stay unresolved and are listed with the verdict of the long reads, 1,480 of them
  with the flag `LRC` (nothing at the site speaks against a correction; about 75 % are expected
  to be v5 errors). A first version of the rule had corrected them on the numbers of all insertions in repeats
  taken together; a check of the corrections against the raw long-read counts and against Mt4.0 showed that
  pooling to be unsound before the second build was finished. The same check added a bar for loci with more than
  twice the expected number of placed long reads (177 clusters: copies that the assemblies hold once).
- **Expected errors of the rule.** From the measured shares, about 3 of the
  223 sites (1 %) are expected to be real
  differences between the plants. The corrections are
  marked (`EVID=long_reads`), so a genome without them can be built from the VCF.
- **Other uses of the long reads.** They bar the presence tests and the class rules where they do not carry the v6
  haplotype, and v5 is kept on their evidence at 50 differences (errors of v6).
- **A fifth Illumina read set**: input DNA of ChIP-seq experiments on A17 from the laboratory that built v5, deposited in the BioProject of the v5 assembly (75 M reads of 76 bp, 13.3-fold). It is the closest public short-read data to the plant of v5.
- **Mt4.0 in multi-copy sequence.** The scanner of the long-read test was also run on the Mt4.0 assembly. It gives
  the Mt4.0 allele in the copy that unique sequence places at the locus, also where the exact probes of the read
  test are not unique. Where independent reads decide, they agree with a v6 allele of the placed copy at
  21,062 of 21,110 clusters. 1,551 differences are corrected on this evidence and 315 are kept
  (rule M2; subject to the re-alignment check).
- **An annotation gap closed.** Three genes of the masked contig 12 (elongation factor 1-gamma, a prolycopene
  isomerase and a DExH-box RNA helicase) had only broken pieces as their chromosome copy, in release 1 and in the
  first build of release 2, although one intact v6 model covers each set of pieces on the corrected sequence. Pieces
  that all lose their reading frame and share one intact v6 model are now merged (3 genes:
  `MtrunA17_Chr4g0077001` (Elongation factor 1-gamma; from MtrunA17_Chr4g0077001, MtrunA17_Chr4g0077011); `MtrunA17_Chr4g0077021` (Prolycopene isomerase-like; from MtrunA17_Chr4g0077021, MtrunA17_Chr4g0077031, MtrunA17_Chr4g0077041); `MtrunA17_Chr4g0077061` (DExH-box ATP-dependent RNA helicase, chloroplastic (DExH7-like); from MtrunA17_Chr4g0077051, MtrunA17_Chr4g0077061)).
- **Checks.** The re-alignment check withdrew 145 first-pass corrections of the rule (a remaining difference
  at 5.72 % of them, against 0.36 % for the class rules and 0.18 % for the
  two-probe read verdicts). The validation of the final genome is in the issue report, section 5.
- **Limits.** This addition was made after the independent review and was not reviewed. The tested members of a
  class are the ones a short read can span in unique sequence; for clusters too long for a short-read probe and for
  sites in multi-copy sequence the measured rate is assumed to hold. Every correction of this rule makes v5
  identical to the v6 plant, which is what an error of v5 and a real difference between the plants have in common.

### 9.7 Third build: a sixth read set decides sites one by one

The second build said that about 35 of the 675 sites corrected by its long-read rule were expected to be real
differences between the plants, and could not say which ones. The project owner asked for them to be found. That
takes independent reads at the sites, and more of them than the five whole-genome sets hold.

- **The read set.** The reads of a Hi-C library of A17 from Lanzhou University (SRR20307482, BioProject
  PRJNA771923): the first 905 million reads of 150 bp, 316-fold before duplicates are removed. A Hi-C library
  is genomic DNA that was cut, re-ligated and amplified; a read across a ligation simply matches no probe. That the plant is A17 of the usual kind was checked as for the long reads (`evidence/long_read_test_genotype_check_junction_probes.tsv`): its reads match the control probes that an R108 assembly lacks (a median of 114 matches per 41-bp probe; 155 for the probes that R108 shares), every one of the 38 probes across the two junctions of the v5 arrangement of chromosomes 4 and 8, and none of the probes across the junctions of the v6 arrangement. The plant carries the A17 translocation, as v5 does.
- **Two precautions.** Duplicate read pairs are counted once (17 % of the matches to the control repeats were duplicates).
  The coverage of such a library is uneven, so no haplotype is called absent on these reads: the presence tests
  keep the expected depth of the five whole-genome sets, and the Hi-C reads only add that a haplotype was seen.
- **Read slippage in tandem repeats.** Reads of this depth showed what the shallow sets had hidden: in a repeat of
  2-bp units a good part of the reads has one unit less or more than the plant (15 % of the reads of an
  AT repeat of 10 copies in this library, 42 % at 20 copies; the whole-genome libraries slip too). With
  the threshold of the earlier builds, 80 % of the reads for one haplotype, 1,498 clusters would have counted as
  carrying both haplotypes. The call in these repeats is now a likelihood ratio with the slippage measured per read
  set on control repeats on which v5 and v6 agree, as it has been for homopolymers since the audit;
  306 clusters are left with both haplotypes. (The 1,498 are from `read_evidence.py` run without the
  control repeats.)
- **Agreement with the other read sets.** Where this set and another both call a cluster, they agree at
  14,531 of 14,544 (99.91 %).
- **What the reads now decide.** A verdict at 24,665 clusters, against 17,715 in the second build: the v6
  haplotype at 24,111 and the v5 haplotype at 554. 29,257 of the 36,398 corrections now rest
  on reads at the site (80 %; 22,017 of 35,729 in the second build).
- **What became of the second build's rule-based decisions** (issue report, section 10, has the full table).
  Of the 675 sites of the long-read rule, the reads decide 289:
  266 carry the v6 haplotype and 23 the v5 haplotype
  (8.0 %, where the second build had expected 5 %); the latter are v5 again. Of the
  1,950 candidates the reads decide 301: v6 at 263, v5 at
  38 (12.6 %). Of the differences corrected on Mt4.0 they decide
  5,348, with the v5 haplotype at 34 (0.6 %); of those corrected by
  class rules 823, with the v5 haplotype at 27 (3.3 %). In
  total 574 corrections of the second build are withdrawn and 1,243 differences that it
  kept are corrected.
- **The rules after the test.** With more tested members, three classes changed sides. Homopolymers of 20–29 bp
  now pass the class rule on read-decided sites (98 of 99 and 55 of
  57 are v5 errors); the second build had left them as candidates. Repeats of 2-bp units of 3–19 copies
  no longer pass the long-read rule (272 of 320, 85.0 %; it was 28 of 31), and
  neither do the clusters of single-base differences of the second alignment. No repeat of 2-bp units is corrected
  by a rule any more. The classes of these repeats are also split by their number of copies (3–19, 20–29, 30 or
  more), so that short repeats cannot speak for long ones.
- **One exception added.** Where the reads carry both haplotypes, nothing weaker was used before. Now such a
  cluster is corrected when most of its reads carry the v6 haplotype, Mt4.0 carries it (exact unique probes) and
  the long reads of the v6 plant carry it at the locus: 138 differences, marked by their reason.
- **Two errors of the first run of this build, found by comparing it with the second build and corrected.**
  A handful of reads with the v5 haplotype among several hundred had counted as "the v5 haplotype is present" and
  taken the read evidence from about 530 corrections of rule R3, about 70 of which were left unresolved; the Hi-C
  reads now speak against an absence only from 3 reads and 10 % of their expected number. And the expected depth of a probe across a tandem repeat was that of ordinary
  sequence, so "no read where 9 are expected" barred about 250 corrections at repeats that reads rarely span; the
  expectation now comes from control repeats of the same length.
- **Limits.** The read file is one stream of 61 GB that cannot be resumed, and the stream of this build ended after
  80 % of it; the remaining fifth was not counted. 9,653 clusters are decided by this read set alone, from
  one seed stock and one library. The slippage model and this build as a whole were not reviewed independently.

