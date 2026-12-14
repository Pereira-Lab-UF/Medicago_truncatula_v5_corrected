# audit-seq report: sequence-error conclusions and the corrected genome v5c

**`REPORT.md` was not written.** The harness refused it: subagents may not write report `.md` files. This message is the full report. Please save it as `S/audit/audit-seq/REPORT.md`. All scripts (`scripts/`) and outputs (`out/`) are in `S/audit/audit-seq/` (270 MB, no jobs left running).

Independent data I used:
- the older A17 assembly **Mt4.0** (GCF_000219495.3, Sanger BAC + 454 + Illumina, AllPaths; a third A17 stock);
- **NCBI RefSeq Gnomon** models of the same v5 assembly, including the RefSeq transcript sequences.

Both were downloaded and md5-checked. No Illumina WGS reads were used (that is the coordinator's part). Everything below I verified myself in this session.

## Bottom line
- **The core claim holds.** v5 really lacks bases at most corrected sites. Of the 23,666 corrected insertions Mt4.0 can adjudicate, **94.9 % have the v6 allele in Mt4.0** (22,457 v6 vs 1,209 v5). By homopolymer run length: 99.7 % for 4–7 bp, 98.6 % for 8–11 bp, 96.2 % for 12–19 bp.
- **The policy's justification is flawed.** Insertion and deletion contexts are both measured on the v5 allele, so the two directions are not compared like for like, and "563 : 0" is true by definition. Compared fairly, **3,355 applied corrections (8,059 bp) fall in contexts below the policy's own 7:1 threshold**. Examples: runs ≥30 bp, where the ratio is 1.3:1 and Mt4.0 agrees with v6 at only 57 %; runs 20–29 bp, 4.5:1 and 81 %.
- **"Deletions in v6: no directional evidence" is wrong for identifiable subsets.** Mt4.0 supports the shorter v6 allele at 443 of 626 informative uncorrected deletions. One class is single-unit 3–6-bp duplications found only in v5: **54 : 0** in favour of v6. NCBI's models independently remove v5's extra bases at 7 coding sites in 5 genes, and Mt4.0 agrees at 7/7. v5 therefore has extra bases too, and v5c leaves some of them in coding sequence.
- **The complex rule as written is not what the code does.** The code only looks at nearby indels, so **576 corrected insertions sit within 30 bp of an uncorrected SNV**.
- **v5c is exactly v5 + VCF + mask** (my own rebuild matches all 42 sequences), and **the chain files are correct** (257,793 positions tested, 0 errors). But **the VCF cannot be used by standard tools as shipped**: it is unsorted, plain gzip rather than BGZF, and has `=` and `,` inside INFO values.
- **Organelle-like SNVs:** the pattern reproduces (v5 carries the organelle base at 834/841 sites). Mt4.0's orthologous nuclear copy carries the v6 base at **78 %** (271 : 76 with strict orthology), so roughly one corrected site in five is not supported.
- **Masked contigs:** all 10 are lower-quality duplicates of one chromosome locus, and nothing unique is lost. The exception is the chromosome copy of Chr0c12 (Chr4:64.64–64.67 Mb). It lies outside the strict alignment blocks, so v5c never corrected it: it still has 127 differences from v6, more than the masked contig had (57).

## 1. Verdict table
| # | Claim (number) | My finding | Verdict | Test | Severity |
|---|---|---|---|---|---|
| 1a | 46,103 differences (37,542 INS / 2,055 DEL / 6,506 SNV), 423 Mb, 1 per 9.2 kb | Identical event set from my own cs walk of `cmp/v6_to_v5.paf`; 422.83 Mb at depth 1; 1 per 9,171 bp | CONFIRMED | same data, own code (`a0`) | – |
| 1b | Insertion:deletion ratio by context: 34:1 (hp ≥4), 7:1, 28:1, 10:1, 563:0, 0.8:1 | Numbers reproduce. But context is measured on the v5 allele, which is the short allele for an insertion and the long one for a deletion; a deletion can never be "non-repetitive" (0/1,006 have copies = 0). Like for like (shorter allele): run 0 16:1; run 1 6.5:1; runs 2–3 7.0; 4–7 111; 8–11 167; 12–19 95; **20–29 4.5; ≥30 1.3**; 2–49 bp "0 copies" **4.6 (685:150)**; homopolymer multi-base **3.6** | OVERSTATED (method) | own re-implementation (`a3`, `a3b`) | should fix |
| 1c | These are bases missing from v5, not v6 errors, not stock differences | Mt4.0 has the v6 allele at 94.9 % (29,057 valid probes). 1 bp: runs 0–3 91–97 %, 4–7 99.7 %, 8–11 98.6 %, 12–19 96.2 %, **20–29 81 %, ≥30 57 %**. Dinucleotide repeats 87 %; truly unique 2–49 bp insertions 51:0 | CONFIRMED WITH CAVEAT | **independent** (Mt4.0 exact allele probes, `c1`–`c4`; scanner checked by brute force, 40/40) | should fix (qualify long runs) |
| 1d | (implicit) v5's errors are one-sided: bases missing | Mt4.0 carries the shorter v6 allele at 71 % of informative uncorrected deletions (443:183) | OVERSTATED | independent | should fix |
| 2a | 36,955 insertions / 52,405 bp restored | Reproduced (29,197 / 7,285 / 473; 19,271 and 3,937 bp); 35,688/35,688 isolated corrected sites give v5c = v6 in a ±20-bp window | CONFIRMED | own code (`a1`, `f1`) | – |
| 2b | Policy: correct a context when insertions ≥7× deletions | Decisions match the code exactly (my re-implementation gives the same 37,790). But 3,355 corrections (8,059 bp) are in like-for-like bins below 7:1: 161 in runs ≥30, 1,501 in runs 20–29, 546 at run 1, 861 multi-base homopolymer, 286 non-repetitive with unit ≥3 | OVERSTATED | own code + Mt4.0 per bin (`a3c`, `a4`) | should fix |
| 2c | Veto: "no correction where either RNA test supports v5: 16 insertion sites + 10 SNV sites" | 18 insertion sites have an RNA vote for v5. **2 were corrected anyway** (Chr7:7,379,367 and 7,379,373), because the RNA table flags them as organelle-like (3 votes each). Mt4.0 supports the veto at only 4/10 informative vetoed insertions and 2/9 vetoed SNVs | CONFIRMED WITH CAVEAT | own matching (`a2`) | minor |
| 2d | "An insertion within 30 bp of a *difference* that is not corrected is left as in v5 (244)" | Code checks nearby **indels only**: 576 corrected insertions are within 30 bp of an uncorrected SNV, creating sequence found in neither assembly. The window is measured from the start coordinate, which misses 5 cases next to kept deletions. 38 of the 244 were dropped only in a cascade from other dropped insertions; Mt4.0 supports v6 at 9/9 testable dropped sites | WRONG as worded | code reading + re-implementation (`a4`, `a6`) | should fix |
| 3a | 845 organelle-like SNVs; v5 = organelle base at 826/833; C→T 54 % vs 33 % | My own windows and alignment: 845 flagged (none of the other 5,661 pass the threshold); 834/841 v5 = organelle, 6 v6, 1 neither; C>T or G>A 54.4 % vs 33.8 % | CONFIRMED | same data, own code (`e1`, `a7`) | – |
| 3b | Conclusion: v5 homogenised these copies; v6 holds the decayed copy; 835 set to the v6 base | Mt4.0 locus anchored by ≥2 kb of nuclear flank: v6 base 509, organelle base 151 (77 %). Strict orthology (MAPQ 60, same chromosome): **271 : 76**. Of 43 clusters, 26 are ≥80 % v6 and 9 mostly organelle base. All 290 isolated SNV corrections give v5c = v6; CP and MT unchanged | CONFIRMED WITH CAVEAT | **independent** (`e2`, `e3`) | should fix ("most", not all) |
| 3c | 10 window-organelle-like sites keep their RNA veto | True; Mt4.0 carries the v6 base at 7/9 informative, so the veto is probably wrong there (it errs towards v5) | note | Mt4.0 | minor |
| 4a | 10 contigs duplicate chromosome sequence (0.978–1.000); 275,983 bp masked | Each aligns end to end to one chromosome locus at MAPQ 60 and to a **single v6 locus** (v6 holds no second copy). Differences: 0–14 SNVs but 37–213 small indels per contig, the profile of one locus assembled twice. Against v6, the chromosome copy has 2–20 differences vs 20–143 for the contig (one tie), and v5c brings it to 0–4. **Exception Chr0c12**: its copy Chr4:64,639,676–64,682,834 is only 37 % inside strict blocks; v5c still has 127 differences there (117 missing bases) vs 57 for the masked contig | CONFIRMED WITH CAVEAT | direct alignment to v5 chromosomes and to v6 (`d1`–`d3`) | minor |
| 4b | The other 22 contigs score 0–0.56 and "hold sequence not on the v5 chromosomes" | None is ≥0.95 redundant. But by direct alignment c15 0.79, c16 0.72, c18 0.72, c17 0.66 and c26 0.60 are covered by chromosome sequence at ≥99 % identity. C0 cannot score c16 at all (it has no v6 alignment) | CONFIRMED WITH CAVEAT | direct alignment | minor |
| 4c | 53 genes removed; they "duplicate chromosomal genes" | 48/53 have an r1.9 gene at the corresponding chromosomal locus: 8 with an identical protein, 36 different (mostly the contig copy's indel errors), 4 non-coding. 1 has a gene only on the other strand; 4 have no counterpart (models of 44–74 aa or non-coding). The fate table names the twin for only 2 | CONFIRMED WITH CAVEAT | locus projection + DIAMOND (`d4`) | minor |
| 5a | Deletions in v6 (2,055) kept: "no directional evidence … polymorphism or v6 error" | Mt4.0 has the v6 allele at 443 vs 183. Subsets: single-unit 3–6-bp duplications (v5 2 copies, v6 1; 76 events, 43 on the distal Chr4 arm) **54 : 0**; "1–2 copies" class 60 : 4; 1 bp in homopolymer ≥4: 277 : 61. Dinucleotide-repeat deletions favour v5 (42 : 102) | WRONG for subsets | **independent** (`c3`, `c4`, `b3`) | should fix |
| 5b | SNVs outside organelle copies (5,661) kept | Mt4.0: v5 base 129 vs v6 base 128. No direction, so the decision is right; it also means v5 is the odd one out at about half | CONFIRMED | independent | – |
| 5c | Indels ≥50 bp kept (structural) | Mt4.0: insertions 19 v6 : 8 v5; deletions 7 : 2 (small n). Not applying them for structural reasons is fair | CONFIRMED (note) | independent | – |
| 6a | v5c = v5 + VCF + BED | Own rebuild matches 42/42 sequences of the distributed `MtrunA17r5.0c.genome.fa.gz` | CONFIRMED | own code (`f1`) | – |
| 6b | VCF well-formed (REF = v5, left-aligned); "bcftools consensus … should give the same result" | REF = v5 at 37,790/37,790; all insertions left-aligned; SLOTR correct. **But**: 9 sequences list SNVs before insertions, so the file is not position-sorted; it is plain gzip, which htslib/pysam cannot open; indexing fails ("Unsorted positions on sequence #3"); INFO values contain `=` and `,`, so htslib splits `CLASS` in 473 records. After sorting and BGZF compression it indexes | CONFIRMED (content) / WRONG (format) | htslib via pysam (`f3`) | should fix |
| 6c | Chain files convert coordinates correctly | pyliftover on 128,889 forward and 128,904 backward positions (all 42 sequences plus both sides of every 50th insertion): 0 errors; inserted bases correctly unmapped | CONFIRMED | independent implementation (`f2`) | – |
| 6d | Re-alignment leaves 8,352 differences, all deliberately kept; 8,260 within 60 bp of a kept difference; 66 + 26 others | Class counts exact. 8,225 are the same as a kept original difference; 23 lie near one. **12 lie near corrected differences only**: C9 checks closeness to *any* original difference, not to kept ones. 92 have no original within 60 bp and are 61–1,758 bp away (Chr3/Chr6 ends, Chr2 319-bp array); the "within 550 bp" statement covers only the 26. 81 kept originals dropped out of the strict re-alignment. No difference can come from a correction (v5c = v5 + VCF, isolated corrected sites match v6) | CONFIRMED WITH CAVEAT | own mapping (`g1`–`g3`) | minor |
| X1 | RNA test 2 "uses only unique probes": 259/7/119; ≥2 bp 21/4; §4.3 SNVs 26 v5 : 8 v6 | Those numbers have **no** uniqueness filter. With it: 228/3/114, 18/2, SNVs 8 : 3 (direction unchanged). Test 1 reproduces (333/7/100; 106/0); I count 86 "mixed" in runs ≥12, not 90 | WRONG (description) | same data (`a7`) | minor |
| X2 | (new) NCBI evidence | NCBI inserts a base (as N) at 182 sites: v6 has the same or a frame-equivalent indel at 48, and v5c corrected 46. NCBI deletes bases at 132 sites: v6 shows 15, and v5c **kept 7** of them. Mt4.0 supports v6 at all 34 + 7 testable. At 221/299 assessable NCBI sites v6 = v5, so most NCBI frame fixes are not v5/v6 differences. 59 corrected frameshifts lie inside *unmodified* RefSeq CDS: 35 in the last 15 % of the CDS (models fitted around the error); Mt4.0 has v6 at 23/25 informative. **2 conflicts** where NCBI and Mt4.0 both side with v5: HKT6 Chr6:42,562,170 (T14→15) and Chr2:48,849,849 (C17→18) | new | **independent** (`b1`–`b3`) | should add |
| X3 | (new) "2–49 bp non-repetitive" class | Of 563 events: 116 are junctions of two homopolymer runs (e.g. `CCAA` = +2 C +2 A), 65 add fractional units to a microsatellite (`GAGAGAG` in a GA repeat), 105 are imperfect tandem duplications; only 277 are truly unique (Mt4.0 51:0 for v6) | OVERSTATED (label) | own classification (`a5`) | minor |

## 2. Findings and recommended corrections

**F1 – asymmetry not like for like (claims 1, 2).**
- `C1_events.py` counts `hp` and `str_copies` on the v5 sequence for both directions; my independent re-implementation reproduces all 39,597 values.
- minimap2 placed every insertion at its leftmost equivalent slot, so placement is not the problem; the definition is.
- Recommendations:
  - Report the context table on the shorter allele and replace "563:0" with "685:150 (4.6:1)".
  - Apply the 7:1 rule to that table, and either drop or confidence-tag the 3,355 corrections below it, at least runs ≥20 bp and multi-base homopolymer changes.
- Suggested wording: *"In homopolymers of 4–19 bp, v6 is longer than v5 95–167 times more often than shorter, and a third assembly (Mt4.0) agrees with v6 at 96–99.7 % of testable sites. In runs ≥20 bp the direction is weak (4.5:1 for 20–29 bp, 1.3:1 for ≥30 bp), and those corrections are uncertain."*

**F2 – independent support from Mt4.0.**
- Method: exact probes covering the full equivalent-placement range plus 20-bp flanks, for each allele. A probe pair counts as valid only if each probe occurs once in its own genome and never in the other.
- Coverage: 41,338 isolated differences probed, 30,833 valid pairs.
- Where Mt4.0 carries the v5 allele, the sites cluster in runs ≥20 bp and in dinucleotide repeats, where Mt4.0 (454/Illumina) is itself unreliable. Those sites are unresolved, not proven wrong.

**F3 – v5 also has extra bases (claims 1d, 5a).**
- The 3–6-bp duplications look like target-site duplications (`TACAGTACAG` in v5 vs `TACAG` in v6 and Mt4.0). Over half are on the distal Chr4 arm, the arm that sits on chr8 in v6. Whether they are assembly artefacts or transposon footprints in the v5 stock is unresolved.
- NCBI and v6 agree that v5 carries extra bases at 7 coding sites, and Mt4.0 agrees at 7/7. v5c kept all of them:
  - spermidine hydroxycinnamoyl transferase XM_003599880.4 (Chr3:22,564,068 / 22,564,128 / 22,564,337);
  - CCR4-NOT subunit 10 (Chr4:55,760,272, 5-bp duplication);
  - lysine–tRNA ligase (Chr4:61,269,812);
  - cytosolic acetyl-CoA acetyltransferase 1 (Chr4:64,306,504);
  - TFIIE subunit 2 (Chr8:44,836,051).
- Two further sites match only in frame (NCBI and v6 shift the reading frame the same way, by different indels):
  - XTH23: NCBI +1, v6 −5;
  - CSC1: NCBI +2, v6 +17; the v6 insertion was dropped by the complex rule.
- Recommended wording: *"The v5–v6 comparison alone gives no direction for deletions in v6. Independent evidence shows subsets are v5 errors (extra bases) that were not corrected."* Delete "consistent with real polymorphism or v6 error".
- Consider correcting the duplication class and the coding sites NCBI supports.

**F4 – complex rule.**
- Either describe the rule as implemented ("within 30 bp of an indel that is not applied"), or extend it to SNVs and measure from both ends of each event.
- Note the cascade.

**F5 – organelle-derived SNVs.**
- The homogenisation interpretation is supported at most sites.
- Not excluded at the ~22 % where Mt4.0 also carries the organelle base: either v6 is wrong there, or Mt4.0 (Illumina-based AllPaths) was homogenised the same way.
- Wording: *"at about four in five testable sites, a third assembly carries the v6 base."*

**F6 – masked contigs.**
- Masking is sound and nothing unique is lost.
- Flag the Chr0c12 blind spot: 27 kb of Chr4 near 64.64 Mb is still uncorrected in v5c. Either note it or correct it from v6, now that the alignment there is unambiguous.
- Restate the gene sentence: *"48 of the 53 have an r1.9 gene at the corresponding chromosomal locus (8 with an identical protein); 5 small models have no counterpart, but their sequence remains on the chromosome."*
- Kept contigs c07, c08 and c25 have no ≥99 % match anywhere. They are ~2 %-divergent repeat arrays matching v6 chr2 pericentromeric regions (GC 42–44 %), not contamination, so keeping them is reasonable.

**F7 – VCF.**
- Sort records by position, compress with bgzip, build an index, and use INFO-safe class names (no `=` or `,`).
- Change the sentence about standard tools: as shipped they cannot read the file.

**F8 – re-alignment wording.** *"8,225 are kept differences, 23 lie near kept differences, and 104 are alignment changes in telomeric and tandem-array regions."*

**F9 – RNA descriptions.**
- Correct the uniqueness statement in §2.1 and §4.3 (the published test-2 numbers have no uniqueness filter).
- The same RNA data also drove the veto, so they are not an independent validation of the corrections.

**Test H (look at the data).**
- Stratified random sample of 80 sites, in `out/h1_sample.txt`.
  - 40 corrected: 39 match v6 in a ±20-bp window; the 40th differs only because a neighbouring difference was kept. Mt4.0: 13 v6, 1 v5, 6 neither.
  - 40 kept: all match v5.
- Classes and decisions follow the stated rules, except that 3 of the 9 sampled "non-repetitive" insertions are repeat-associated (`GAGAGAG`, `CCAA`, `CA`).
- Two vetoed sites are contradicted by Mt4.0: Chr4:4,506,672 (an AA insertion in a run of 17 A) and the organelle-like SNV at Chr2:46,150,993.

**Test I (alternative explanations).**
- *v6 over-calls:* excluded for runs ≤19 bp (Mt4.0 96–99.7 %; RNA 106:0 in runs 4–7). **Not excluded for runs ≥20 bp.**
- *Seed-stock differences:* Mt4.0, a third stock, sides with v6 at 95 %, which leaves v5 as the outlier; ~37k one-directional contractions specific to one stock is implausible. Excluded as a general explanation, not for individual sites.
- *Both assemblies wrong:* Mt4.0 matches neither allele at 18 % of valid corrected sites, mostly in long runs. Unresolved.
- *Alignment or coordinate artefact:* excluded (my own walk reproduces the events; windows match v6).
- *CLR mechanism specifically:* consistent with the data, but not demonstrated by them.
- *v6 deletions:* "v6 error / polymorphism" is contradicted for the subsets in F3.
- *Organelle SNVs:* v6 errors or shared homogenisation remain open for ~22 % of sites.
- *Masked contigs as a real segmental duplication:* excluded. The differences are dominated by indels, and the contig and its chromosome copy map to the same single v6 locus.

## 3. What I could not check
- `bcftools consensus` itself: not installed, and pysam 0.24 does not bundle it. I checked the equivalent with my own code and indexing with htslib.
- Probe coverage is incomplete: the Mt4.0 test covers only isolated events with probes unique in both v5 and v6. That is 29,057 of 36,955 corrected insertions, 1,327 of 2,055 deletions and 297 of 6,506 SNVs. 4,765 clustered events were skipped, and sites where Mt4.0 matches neither allele are not adjudicated.
- How accurate Mt4.0 is in homopolymers ≥20 bp.
- Whether Mt4.0 shares the homogenisation of organelle-derived copies.
- The origin of the v5-only 3–6-bp duplications.
- The 221 NCBI frame fixes where v5 = v6.
- RNA at the two conflicting corrections and at the NCBI-supported uncorrected deletions: 0 reads in the three shared v5c BAMs.
- Literature on how v5 and v6 were built (audit-facts) and Illumina WGS reads (coordinator).

## 4. Reproduction
Run from `S/audit/audit-seq/` with `python3 -I`.
- **Environments:** `venv/` has pyliftover and edlib; `S/tools/venv_de/bin/python` provides pysam; `scripts/common.py` holds shared helpers.
- **Downloads:** the Mt4.0 genome is in `dl_mt4/`, the RefSeq transcripts in `dl_refseq/`.
- **Scripts:**
  - `a0_paf_events.py`: 46,103 events.
  - `a1_recount.py`: class and decision counts.
  - `a2_veto.py`: RNA veto.
  - `a3_context.py`, `a3b_ratios.py`, `a3c_corrected_bins.py`: like-for-like ratios and the 3,355.
  - `a4_complex.py`: rule checks and the 576.
  - `a5_nonrep.py` (venv): non-repetitive sub-classes.
  - `b1_ncbi.py`, `b2_ncbi_match.py`: NCBI comparison.
  - `c1_probes.py` (5 min, single thread), then `c2_summary.py`, `c3_breakdown.py`, `c4_pipeline_classes.py`: Mt4.0 test.
  - `chunk_stream.py` piped into `minimap2 -cx asm10 --cs -t 1` with the contigs as target, then `d1_contigs.py`, `d3_masked_vs_v6.py`, `d4_gene_twins.py`: contigs.
  - `e1_organelle_base.py`, `e2_mt4_nupt.py prepare|call`: organelle-derived SNVs.
  - `f1_rebuild_windows.py`: rebuild, VCF checks, windows.
  - `f2_chain.py` (venv): chains.
  - `g1_realign.py`, `g2_residual.py`: re-alignment.
  - `h1_sample.py` (seed 20261111): site sample.
- Each script's output is in `out/` under the same prefix (`out/f3_vcf_htslib.txt` for the htslib check).
