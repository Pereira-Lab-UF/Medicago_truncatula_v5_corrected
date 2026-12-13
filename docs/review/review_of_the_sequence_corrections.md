# Review "review-seq": sequence corrections of MtrunA17r5.0c2

**Verdict.** The corrected genome is exactly "published v5 + the listed corrections", and every table reproduces from the raw counts with my own code. No file contradicts the code. The problems are in the rules: about 1,000 corrections (of 36,216) rest on evidence that does not show v5 to be wrong at that site, and one rule is applied differently from its docstring, with 21 differences corrected against it. The two same-day fixes hold as coded, but both leave the same mechanism open nearby.

**Brief items.** 1, 2, 4 and 5 are complete. 3 is complete for the searches listed below; I could not re-derive the differences from the original alignment or rebuild the probes from the differences. 6 was done by reading the five scripts; I ran no synthetic tests.

## Summary of findings

| # | Type | Finding | Size |
|---|---|---|---|
| 1 | (a) rule not applied as written | "v6 haplotype absent from the reads → kept as v5" is only implemented inside the R2 branch. Elsewhere the class rule corrects such sites. | 21 differences in 20 clusters |
| 2 | (a) docstring ≠ code, no wrong file | Six conditions in the code are missing from, or differ from, the docstrings (list in section 2). | 4 clusters corrected as a result |
| 3 | (b) wrong outcome the rules allow | R2 in collapsed duplications: v6 itself carries the v5 haplotype in another copy, and the reads carry both. The correction swaps one real copy for the other. | 365 differences in 301 clusters; clearest 191 in 161 |
| 4 | (b) | R3 where the reads carry neither haplotype: "v5 absent" is not evidence there. | 72 differences in 53 clusters |
| 5 | (b) | Read verdict "v6" although a read set is mixed; mixed sets are ignored. | 32 differences in 24 clusters; 22 have under 80 % v6 reads pooled |
| 6 | (b) | Class rule without any site evidence: clusters with no probe, high-copy repeats, and the 20–21-bp class. | 496, 788 and 164 differences (overlapping) |
| 7 | (b) | Class-rule, R2 and R3 corrections close to a difference of 50 bp or more, outside its probe cluster. | 38, 5 and 30 within 200 bp |
| 8 | (b) | Re-alignment check: R3 is exempt and keeps remaining differences; the check cannot see finding 3. | 64 R3 corrections with a difference within 3 bp |
| 9 | latent bugs | Five code paths that would misbehave but have no case in this build. | 0 now |
| 10 | (c) not verifiable | Read counts per FASTQ; derivation of differences from the first alignment; probe construction. | — |

## 1. "v6 haplotype absent" is ignored outside R2 (error)

The C2 docstring says "reads carry the v5 haplotype, or the v6 haplotype is absent → kept as v5". The code applies the "absent" half only when the v5 probe is not unique, no 1-bp run is 8 bp or longer, and the v5 probe has at most 20 copies. Otherwise the site falls through to Mt4.0 and the class rule.

- Class-rule corrections whose unique v6 probe has 0 reads where at least 8 are expected: 168 differences in 140 clusters.
- In 120 of these clusters the v5 haplotype is absent too, so the reads say nothing.
- In 20 clusters (21 differences) the v5 haplotype is seen and the v6 haplotype is not:
  - **c11053**, Chr2:42001196, 21-bp insertion. The v5 probe occurs 1,750 times in v5 and has 51,936 reads; the v6 probe has 0 reads where 19.2 are expected. The copy cap meant to stop corrections in high-copy repeats here disables the "keep" branch.
  - **c17575**, Chr3:58925753 (2 differences): v5 probe 276 copies, v6 0 of 13.8 expected.
  - **c13899**, Chr3:18167827: v6 0 of 12.7 expected, v5 3 reads.
  - 17 single insertions with both probes unique, v6 0 of 10–29 expected, v5 1–3 reads; for example c14032 Chr3:19597500 (3 v5, 0 v6, pooled log-likelihood ratio −8.7), c1120 Chr1:3624192, c8227 Chr2:22743110.

## 2. Docstring and code differ (no file is wrong)

- **R2** has an extra condition in the code: no 1-bp difference in a run of 8 bp or more.
- **Class support** counts R2 and R3 decisions as "read-decided", and is taken only from sites Mt4.0 does not decide. Read literally, the docstring would also activate "insertion 2–49 bp, 3–6-bp unit, no copy present" (20 of 22 overall; 13 of 15 in the group used). The code is the more conservative.
- **Clusters with a difference of 50 bp or more**: the docstring bars only class rules; the code also ignores reads and Mt4.0 (199 small differences kept).
- **Likelihood ratio** is used for every single 1-bp insertion or deletion, including runs of 0–3 bp, with the 4-bp control profile. There it is a majority vote: one net read gives |LLR| ≈ 7. Four clusters are corrected with under 80 % v6 reads:
  - c27760, Chr5:32273323: pooled 15 v5 against 9 v6, summed LLR −48.9, corrected because EMS has 6 against 5.
  - c4108, c17090, c9524.
- **Mt4.0 exception** also covers multi-base insertions into homopolymers of 8 or more copies.
- **"too few reads"** also labels sites with enough reads and an undecided likelihood ratio.

## 3. R2 in collapsed duplications

R2 shows that the v6 haplotype exists in A17. It does not show that the v5 haplotype at the locus is wrong. I counted every probe in v5, v6, the v5 organelles and the corrected genome and split the 812 R2 clusters:

| R2 clusters | Clusters | Differences |
|---|---:|---:|
| v5 haplotype is the organelle genome sequence (defensible: nuclear copy overwritten) | 403 | 591 |
| One-to-one: v5 has exactly one copy of the v5 haplotype more than v6 | 72 | 78 |
| v5 has two or more copies more than v6 | 36 | 65 |
| **v6 has at least as many copies of the v5 haplotype as nuclear v5** | **301** | **365** |

In the last group, 161 clusters (191 differences) have the v5 haplotype once in nuclear v5. The correction removes it, yet the reads carry it at a median 1.19 times single-copy depth (155 of 161 at 0.5 times or more), and v6 carries it too. Of the 219 clusters with up to 20 copies in v6, the v6 copy with the v5 haplotype lies within 200 kb of the v6-haplotype copy in 199.

Worked example, Chr1:25,812,160–25,822,921:
- Eight single-base differences are corrected by R2 (c3410, c3416, c3417, c3420, c3421 with two, c3427, c3430, c3431).
- They sit just upstream of a 54,711-bp insertion in v6 at Chr1:25,823,832, which is kept as structural.
- Each sampled 31-mer of this v5 segment (every 250 bp) occurs twice in v6, at the collinear position and 54.7 kb further on: a tandem duplication that v5 holds once.
- The single v5 copy carries the alleles of the second v6 copy. The reads carry both alleles at about 30 reads each (c3416: 34 against 33).
- The "corrections" switch the one v5 copy from one paralogue to the other. Placing the insertion before the segment instead of after it would leave no single-base difference at all.

The same pattern is at Chr4:9,803,606–9,812,692 (c18495, c18496, c18498–c18501).

- 101 of the 365 differences are closer to a difference of 50 bp or more than that difference is long; 247 are within 100 kb.
- The re-alignment check cannot detect these: once every paralogous variant is converted, the aligned v6 copy matches (0 remaining within 3 bp).

**Fix 2 (R2 in tandem arrays):** the cap is enforced (the largest v5 copy number among R2 corrections is 20) and all 49 first-pass R2 hits were withdrawn. The same mechanism at 1–20 copies is still there.

## 4. R3 where neither haplotype is in the reads

"Absent" means 0 reads where at least 8 are expected, with the expectation taken from random control windows. In low-complexity sequence that expectation is too high:

- Take the 13,977 clusters where Mt4.0 and v6 share the v6 haplotype, both probes are unique and the v6 probe is testable. That haplotype has 0 reads in 1,140 (8.2 %).
- By class: 42 % for 2–49-bp insertions in tandem repeats of 3 or more copies (906 of 2,137), 41 % for deletions there, 1.3 % for 1-bp insertions in homopolymers.
- 2,335 clusters with both probes unique have both haplotypes "absent".

Among the 3,105 R3-corrected clusters, 53 (72 differences) have fewer than 3 reads of the v6 haplotype as well; 41 have none. Most are dinucleotide repeats (25 differences) and multi-base homopolymer changes (17). Examples: c184 Chr0c02:206520, c3228 Chr1:23286093, c7222 Chr2:12244948, c14726 and c14727 Chr3:27157218 and 27157626.

R3 "kept: v5 present" is also weak in long homopolymers, because reads one base short of a longer true run make the v5 length look present. Among R2/R3-decided members of the 12–19-bp class that Mt4.0 does not decide, 13 of 51 are "specific to v6", against 2 of 576 for two-probe verdicts. This only makes the class support more conservative.

## 5. Mixed read sets are ignored

The pooled verdict needs only that the read sets that call agree. A set with both haplotypes in numbers is "mixed", which is not a call. Among the 1,096 read-corrected clusters that are not single 1-bp changes, 24 (32 differences) have a mixed set and 18 (22 differences) have under 80 % v6 reads pooled:

| Cluster | Position | Pooled v5 / v6 reads | Note |
|---|---|---|---|
| c8201 | Chr2:22243096 | 48 / 35 | HM101 43/13, EMS 3/15, JCVI 2/4 |
| c39185 | Chr7:47430868 | 27 / 28 | |
| c29543 | Chr6:5454410 | 28 / 38 | |
| c42338 | Chr8:22127966 | 21 / 30 | covered by 15 alignments; a difference remains within 3 bp |

Read sets do differ at real sites: in 8 of the 18 conflicts the EMS set has only v5 reads (4–11, no v6) while others have only v6, for example c11094 Chr2:42346536 (EMS 11/0, JCVI 0/5). The "EMS decides" rule keeps v5 there, which is sensible.

## 6. Class rule without site evidence

- **Where single-difference class rules are applied** (3,934): 1,066 at sites with both probes unique and too few reads, 4 with a mixed verdict, 2,844 where one or both probes are not unique (1,984 neither), 20 with no probe.
- **High-copy sequence**: 744 clusters (788 differences) have a probe with more than 20 copies in its assembly; 141 clusters more than 1,000. R2 is barred there "because a locus cannot be told from its copies"; the class rule has no cap. Example: 21 or more "1-bp insertion, run of 0" sites share one probe pair with 21,072 copies in v5 and 26,087 in v6 (c6112, c3929, c26225 and others).
- **Clusters of several differences** (351 clusters, 1,161 differences): 86 clusters (476 differences) have no probe at all, with up to 28 differences each (c30250 Chr6:12390382–12390705; c18182 Chr4:6612191–6612473, 22 single-base differences in 283 bp; c39268 Chr7:48040859). The support (693 of 700) comes from clusters small enough for a probe, 94 % of them with 2–3 differences (675 of 716 read-decided clusters).
- **Runs of 20–21 bp** (164 corrections): the class is active on a summed LLR of 388 over 383 reads at 563 sites. Of the 243 sites with reads, 184 lean to v6 and 58 to v5 (34 at −1 or below). The aggregate test shows that v6 fits better overall, not that 90 % of sites are v5 errors.
- **Site evidence against the rule is rare**: 13 class-rule clusters have a pooled LLR of −3 or below and 4 have a mixed verdict (c37207 Chr7:27726523, 5 v5 and 8 v6).

## 7. Near differences of 50 bp or more

**Fix 1 holds as coded:** no small difference is corrected in a cluster that contains a difference of 50 bp or more (all 199 are kept). A cluster reaches only about 40 bp, though:

| Rule | Within 100 bp | Within 200 bp | Closer than the large difference is long |
|---|---:|---:|---:|
| Class rule | 12 | 38 | 365 |
| R2 | 2 | 5 | 128 |
| R3 | 11 | 30 | 687 |

Examples: c26225 Chr5:19042507, 40 bp from a 77-bp insertion; c1119 Chr1:3623930–3624006, a no-probe cluster of 1-bp insertions 82–158 bp from a 165-bp insertion. Corrections are 5.3 times enriched within 5 kb of such a difference (3.3 % against 0.63 % of the genome); R2 is at 10 %.

## 8. Re-alignment check

I re-derived the veto list from `pass1/v6_to_pass1.paf` with my own cs parser and coordinate map. It is identical: 71 rows, same descriptions, same table by rule. In the final genome the check has converged.

| Rule | Corrected | Remaining within 3 bp | Within 20 bp | Within 50 bp | Covered by 2 or more alignments | Not covered |
|---|---:|---:|---:|---:|---:|---:|
| Class rule | 5,095 | 0 | 5 | 36 | 32 | 0 |
| Mt4.0 | 8,078 | 0 | 0 | 1 | 0 | 0 |
| R (two probes) | 17,902 | 41 | 46 | 68 | 49 | 2 |
| R2 | 1,099 | 0 | 3 | 31 | 4 | 6 |
| R3 | 4,042 | 64 | 99 | 197 | 198 | 46 |

- The 3-bp window is adequate: using the full placement range adds one correction.
- Exempting R and Mt4.0 is reasonable. Exempting R3 is not obviously so: 64 corrections leave a hybrid sequence, and 198 sit where two v6 regions align to one v5 locus.
- A site with no qualifying alignment counts as confirmed.
- The check is blind to finding 3 by construction.

## 9. Latent code bugs (no case in this build)

- `C3d_not_applied_vcf.py`: the anchor `seq[p - 2]` wraps to the last base for a difference at position 1.
- `C3_genome.py`: corrections on a masked contig are skipped silently but stay "corrected" in the tables.
- `C3_genome.py`: insertions merged at one slot take the larger of the two right-hand limits, which is not the range of the merged insert.
- `C2_select.py`: the "unclustered" path can correct by class rule a difference the probe builder dropped for a reference mismatch.
- `read_evidence.py`: a probe count of −1 (invalid probe) would be summed as a count; run length is taken as probe length minus 40, wrong if a window is cut at a sequence end.

Other code notes:
- `C1b_extended_candidates.py` writes `organelle_like = False` for all 4,333 candidate single-base differences; this affects reporting only, as candidates are never corrected by rule.
- `C3e_realignment_veto.py` uses only the start of a remaining deletion and the first hit.
- Control profiles for runs of 22–24 bp rest on 5–48 reads per read set.

## 10. Not verifiable here

- The eight read-count files (no reads, no network).
- The differences themselves: I did not re-derive them from `cmp/v6_to_v5.paf`, nor run `C1b`. I did recompute run length, unit and tandem copies for all 52,494 from the v5 sequence (identical) and checked every reference base.
- Probe sequences were not rebuilt from the differences.
- Fixed numbers in the report template text (for example "834 of 841") were not checked.

## Recommended changes

1. Apply "v6 haplotype absent, v5 seen → kept" before Mt4.0 and the class rules, independent of the copy cap (finding 1).
2. Restrict R2 to clusters where the v5 haplotype is organelle sequence or where nuclear v5 has exactly one copy more than v6; keep the other 301 clusters as unresolved, or mark them as paralogue switches.
3. For R3, require that the v6 haplotype is seen in the reads, or take the expectation from controls of the same repeat type.
4. Treat a mixed read set as blocking, or require 80 % pooled; use the 80 % rule instead of the likelihood ratio for runs under 4 bp.
5. Give the class rule the same copy cap as R2, and do not apply the cluster rule to clusters without a probe.
6. Widen the "next to a structural difference" bar beyond the probe cluster, for example to the length of the large difference, for rules C, R2 and R3.
7. Include R3 in the re-alignment veto, or flag those 64; report uncovered sites separately.
8. Bring the two docstrings in line with the code (section 2).

## Verified and found correct

- **Evidence (item 1):** all 44,951 clusters recomputed from the raw counts; every column of `evidence.clusters.tsv` matches (0 differences). My own counter reproduces the four genome count files byte for byte.
- **Decisions (item 2):** all 52,494 decisions, evidence levels and reasons match for both passes (0 disagreements); `class_rule_support.tsv` matches on all 120 rows; `corrections.tsv` equals the corrected rows.
- **Genome (item 4):** rebuilt from v5 + `corrections.vcf.gz` + `masked_regions.bed`, and again from `snvs.tsv` + `edits.tsv`: 42 of 42 sequences identical both ways.
- **Corrections VCF:** 36,011 records, sorted, no overlapping spans, 0 reference mismatches, readable by htslib and tabix, annotations consistent with the decisions; NDIFF sums to 36,216.
- **Chains:** the two v5 chains were tested on 470,119 and 507,245 positions and the release-1 chain on 576,978, with my own parser; no disagreement and no unexplained base difference.
- **Not-applied VCF:** 16,278 records, exactly the non-corrected differences.
- **Numbers (item 5):** the Result table, the tables of sections 2.2–2.4 and the 4.3 total reproduce. All 46 scalar keys I compared in the regenerated `numbers.tsv` agree, including two that needed the build's definition (`ems_v6`/`ems_n` 10,868 of 10,920; `mt5_agree` 203 of 210).

Result table (my grouping):

| Decision | Evidence | Insertions | Deletions | Single-base | All |
|---|---|---:|---:|---:|---:|
| corrected | reads | 20,694 | 376 | 1,973 | 23,043 |
| corrected | Mt4.0 | 7,658 | 306 | 114 | 8,078 |
| corrected | class rule | 4,632 | 69 | 394 | 5,095 |
| kept | reads | 187 | 55 | 213 | 455 |
| kept | Mt4.0 | 405 | 140 | 2 | 547 |
| kept | unresolved | 5,667 | 1,230 | 8,143 | 15,040 |
| kept | 50 bp or more | 160 | 76 | 0 | 236 |

## What I ran

Everything is in `<data_dir>/v5c2/review/review-seq/`. All scripts are my own, single-threaded, and import nothing from the pipeline.

| Script | Purpose |
|---|---|
| `s1_evidence.py`, `s1b_count.py` | evidence per cluster; probe counts in v5, v6, Mt4.0, corrected genome, organelles |
| `s2_decide.py` | decisions and class support, both passes |
| `s3_paf.py`, `s3_veto.py` | remaining differences from both PAFs; veto list; table by rule |
| `s3_merge.py`, `s3a_reads.py`, `s3b_class.py`, `s3c_m_r2_r3.py`, `s3d_copies.py`, `s3e_locate.py`, `s3f_r2dup.py`, `s3g_region.py`, `s3h_struct.py`, `s3i_class2.py`, `s3j_r3_kept.py`, `s6_last.py` | searches for wrong outcomes |
| `s4_genome.py`, `s4b_ranges.py`, `s4_chain.py` | genome rebuilds, VCFs, edit ranges, chains |
| `s5_numbers.py` | report numbers |

Logs are the `*.log` files beside them; `merged.pkl` holds one row per difference with all evidence.
