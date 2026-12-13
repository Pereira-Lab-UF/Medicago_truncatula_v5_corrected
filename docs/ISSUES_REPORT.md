# Issues in the *Medicago truncatula* A17 reference MtrunA17r5.0-ANR (v5) and its r1.9 annotation, and how MtrunA17r5.0c2 handles them

This report lists the problems found in the published A17 v5 genome (Pecrix et al. 2018, *Nat. Plants* 4:1017; INRAE
annotation r1.9). For each problem it gives the evidence, how it was detected, its scale and what the corrected release
**MtrunA17r5.0c2** (release 2, built 2026-11-13) does about it.

- **Release 2 replaces release 1** (MtrunA17r5.0c of 2026-10-22). Release 1 corrected whole classes of differences
  between v5 and the telomere-to-telomere assembly v6.0. An audit (`docs/AUDIT_REPORT.md`) then tested its conclusions
  with data that had not been used before. It confirmed the main findings and found errors in release 1. In release 2
  every base change rests on reads or on a second assembly, and on rules whose error rate was measured with reads that
  are independent of v5 and v6 (section 2.1). The annotation rules that the audit found wrong were changed. Section 9
  lists what differs between the two releases.
- **This build replaces the first build of release 2** (made on 12 November 2026 without the long-read test). It adds
  two sources of evidence, the PacBio HiFi reads of the plant that was sequenced for v6 and a read set from the
  laboratory that built v5. With them 967 differences are corrected by a new rule, the long-read rule
  (section 2.1, point 4), and 1,551 on the Mt4.0 copy that unique sequence places at a locus (point 2). The
  coordinates of the two builds differ.
- The analyses, the audit and both releases were made by an AI assistant (Claude) at the direction of the project owner.
  No human has checked them.
- No reads or data were generated for this work. Everything comes from public resources (section 7).
- The record of every change is in the `evidence/` folder of the bundle and in `results/v5c2/` of the repository, in
  **original v5 coordinates** unless a column says otherwise.
- The first build of release 2 was reviewed by two independent AI reviewers. Their findings are fixed
  (`AUDIT_REPORT.md` section 9.5; the reports are in `review/`). What this build adds (the long-read test, the
  long-read rule, the Mt4.0 copies placed at a locus, the fifth read set) was made after that review and has not been
  reviewed independently (section 8).
- How new the corrections are, compared with the NCBI release of the same assembly, is the subject of a separate
  short report, `NCBI_COMPARISON.md`. In brief: NCBI's sequence is the published one, so none of the sequence errors
  is fixed there; NCBI's own annotation already avoids most of the annotation problems of r1.9.
- The numbers in this report are filled in from the build by `pipeline/v5c/C8b_readme.py`
  (template: `pipeline/v5c/ISSUES_REPORT_template.md`).

## Contents

1. [Summary](#1-summary)
2. [Sequence issues](#2-sequence-issues)
3. [Annotation issues](#3-annotation-issues)
4. [What was not changed](#4-what-was-not-changed)
5. [Validation](#5-validation)
6. [Where to find each record](#6-where-to-find-each-record)
7. [Data, methods and reproduction](#7-data-methods-and-reproduction)
8. [Limitations](#8-limitations)
9. [From release 1 to release 2](#9-from-release-1-to-release-2)

## 1. Summary

Four sources were used.
- **The telomere-to-telomere A17 assembly v6.0** (Shen et al. 2025, *Mol. Plant* 18:1409), built from PacBio HiFi, ONT
  ultra-long and Hi-C data. 99.7 % of v5 aligns to it. It was used to **find** candidate errors: every place where the
  two assemblies differ. The assembly does not decide them, because it has errors of its own and because its plant
  differs from the other A17 plants at hundreds of places (sections 2.1 and 4.5).
- **Illumina reads of six other A17 read sets**, from five laboratories. Two of them come from the laboratory that built v5: an EMS mutant line, and the input DNA of ChIP-seq experiments that is deposited in the BioProject of the v5 assembly.
  They decide, site by site, which assembly is right.
- **The Mt4.0 assembly and the NCBI RefSeq annotation of v5**, both independent of v5's errors and of v6.
- **The PacBio HiFi reads of the plant that was sequenced for v6** (93-fold coverage). They show what that
  plant carries at each difference. This separates three things that a comparison of two assemblies cannot separate:
  errors of the v6 assembly, real differences between the v6 plant and the other A17 plants, and errors of v5. They
  are used to correct v5 only in classes of differences in which, where independent reads decide, at least 90 % are
  errors of v5 (the long-read rule).

| # | Issue | Scale in v5 / r1.9 | Evidence | In MtrunA17r5.0c2 |
|---|---|---|---|---|
| 1 | Bases missing from homopolymers and short tandem repeats | 39,243 places where v6 is 1–49 bp longer | The reads carry the longer sequence at 98.6 % of the 26,946 sites they decide in the first alignment; Mt4.0 and NCBI's frameshift repairs agree | **32,884 corrected** (41,467 bp): 27,250 on independent reads, 3,237 on Mt4.0, 2,042 by validated class rules, 355 by the long-read rule. 701 kept on evidence, 5,658 unresolved |
| 2 | Extra bases | 2,176 places where v6 is 1–49 bp shorter | The reads carry the shorter sequence at 81 % of the sites they decide | **772 corrected** (2,119 bp). 227 kept on evidence, 1,177 unresolved |
| 3 | Nuclear organelle-derived copies carrying the organelle sequence | 845 single-base differences | v5 has the organelle base at 834 of 841 sites; the reads decide 264 sites, 264 of them for v6 | **670 corrected** |
| 4 | Other single-base errors, mostly where a similar copy exists elsewhere | 9,994 single-base differences | The reads decide 1,447 sites, 1,233 of them for v6 | **2,072 corrected**. 459 kept on evidence, 7,463 unresolved (mostly multi-copy sequence) |
| 5 | Unplaced contigs that duplicate chromosome sequence | 10 of 32 `Chr0` contigs (276 kb, 53 genes) | Each is a second, lower-quality copy of one chromosome locus | **Hard-masked**; genes removed and linked to the chromosome copy |
| 6 | Gene models fitted around sequence errors | 213 r1.9 coding sequences lose their reading frame on the corrected sequence | CDS re-translated; NCBI's models repair some of the same frameshifts | 59 replaced by the v6 model, 1 by the RefSeq model, 4 re-fitted, 57 merged with a neighbour, 92 kept as pseudogenes with a flag |
| 7 | Split genes | 2,792 r1.9 models are pieces of 1,322 genes | v6 models, RefSeq, Mt4.0, homologs across the join, RNA-seq across the join | **Merged**, each with its evidence tier. The merges the audit found false are not made |
| 8 | Genes absent from r1.9 | 717 added; 21 "ncRNA" models are protein-coding | v6-only models with transcript, RefSeq or homology + domain evidence | **Added** (444 protein-coding, 273 lncRNA and candidates) |
| 9 | Protein-coding models without evidence of an intact protein | 9,588 of the 44,594 r1.9 protein-coding models | Disablement test against the closest protein; fragment, transposon and support rules; overruled by independent coding evidence | **Reclassified, kept** in the annotation |
| 10 | One transcript per gene (a property of the annotation, not an error) | 52,689 genes, 52,689 transcripts | Transcript-supported v6 isoforms | **17,753 isoforms added** to 8,841 genes |
| 11 | Gene descriptions and TF labels | e.g. 1,383 genes with a regulator label from PlantTFcat or iTAK are not DNA-binding TFs | Independent evidence per protein and expert review | **Corrected** (earlier part of this project) |

MtrunA17r5.0c2 keeps the v5 assembly structure and the v5 gene IDs.
- Chromosome and contig names are unchanged.
- Coordinates shift by at most 7.0 kb per chromosome. Chain files convert in both directions.
- 31,327 r1.9 genes are unchanged (model, ID and class). Every other r1.9 gene has a recorded fate.

## 2. Sequence issues

### 2.1 How the differences were found and decided

**Finding the differences.** v6 was aligned to v5 twice (minimap2 2.30 `-cx asm5 --cs`, v6 split into 1-Mb chunks).
- **First alignment, to the published v5** (`pipeline/compare_v5_v6/run_aln.sh`). Only confident one-to-one blocks were
  used: primary alignments with MAPQ 60 and per-base divergence under 0.1 %, over v5 sequence covered by exactly one
  such block. They cover 423 Mb of v5 and hold **46,103 differences**: 37,542 insertions in v6 relative
  to v5, 2,055 deletions in v6 and 6,506 single-base differences. That is one difference per 9.2 kb.
- **Second alignment, to the genome after the first round of corrections** (the release-1 genome, with the redundant
  contigs masked). Sequence that was ambiguous or too divergent for the strict blocks now aligns uniquely. Every
  difference in primary MAPQ-60 alignments with divergence under 2 %, over sequence covered once and at least 60 bp
  from a first-round difference, was mapped back to v5 coordinates: **6,391 further differences** (1,861
  insertions, 197 deletions, 4,333 single-base differences; `pipeline/v5c/C1b_extended_candidates.py`).

The coordinate convention was verified for all first-round differences in both genomes.

**Deciding each difference.** Differences closer together than 20 bp form a cluster (44,951 clusters) and are
decided together. The order of the evidence is fixed (`pipeline/v5c/C2_select.py`):

1. **Reads.** For each cluster, two exact probes were built: the v5 haplotype and the v6 haplotype over the full range
   of equivalent placements, plus 20 bp on each side. The probes were counted in the raw reads of six A17
   read sets that were not used to assemble v5 or v6. Two of them come from the laboratory that built v5: an EMS mutant line, and the input DNA of ChIP-seq experiments that is deposited in the BioProject of the v5 assembly. Nothing is aligned, so no aligner can favour one
   assembly.

   | Read set | Accession | Reads used | Coverage |
   |---|---|---:|---:|
   | HapMap "Jemalong A17" (HM101), USA; 2 × 151 bp | SRR1028837 | 59.4 M | 20.8× |
   | A17 EMS mutant line, INRA Toulouse (the institute that built v5); 2 × 100 bp | SRR8468999 | 105.7 M | 24.6× |
   | A17, input DNA of ChIP-seq experiments on nodules and roots, INRA-CNRS Toulouse, in the BioProject of the v5 assembly (PRJNA431767); 1 × 76 bp | SRR6687522, SRR6687532, SRR6687534, SRR6687523 | 75.0 M | 13.3× |
   | Mt-A17, Japan; 2 × 100 bp | DRR030129 | 27.8 M | 6.5× |
   | A17, JCVI (the institute that built Mt4.0); 2 × 101 bp | SRR965430 | 85.3 M | 20.0× |
   | A17, reads of a Hi-C library, Lanzhou University, China (PRJNA771923); 2 × 150 bp; duplicate read pairs counted once | SRR20307482 | 905.0 M | 315.7× |

   - **The sixth set is of another kind.** It holds the reads of a Hi-C library of A17 (316-fold before duplicates are removed), which are ordinary genomic sequence except where two fragments were ligated; such a read simply matches no probe. Two properties are allowed for. The library was amplified, so duplicate read pairs are counted once (17 % of its matches to the control repeats were duplicates). Its coverage is uneven, so no absence of a haplotype is concluded from it: the presence tests take their expected depth from the five whole-genome sets, and the Hi-C reads only add that a haplotype was seen (from 3 reads and a tenth of their own expected number: a few reads among several hundred are read errors). Where this set and another set both call a cluster, they agree at 14,531 of 14,544 clusters (99.91 %). 9,653 clusters are decided by this set alone (9,343 for v6, 310 for v5). That the plant is A17 of the usual kind was checked as for the long reads (`evidence/long_read_test_genotype_check_junction_probes.tsv`): its reads match the control probes that an R108 assembly lacks (a median of 114 matches per 41-bp probe; 155 for the probes that R108 shares), every one of the 38 probes across the two junctions of the v5 arrangement of chromosomes 4 and 8, and none of the probes across the junctions of the v6 arrangement. The plant carries the A17 translocation, as v5 does.
   - **Both probes unique to their assembly** (the direct comparison). A read set calls a cluster when it has at
     least 4 reads and at least 80 % of them carry one haplotype. For single 1-bp differences in homopolymers of 4 to
     24 bp the call is a likelihood ratio instead: the rate at which reads are themselves one base short or long is
     measured, per read set and run length, on control homopolymers on which v5 and v6 agree. For single differences of one or two units in tandem repeats (units of 2 to 6 bp) the call is the same likelihood ratio, with rates measured on control repeats of the same kind of unit and the same number of copies on which v5 and v6 agree. Reads of such a repeat come out a unit short or long when the library was amplified, the more so the longer the repeat: in the Hi-C library, 15 % of the reads of an AT repeat of 10 copies and 42 % at 20 copies do not have the true length. A fixed share of the reads is therefore not a valid threshold there (5,722 clusters are tested with these rates). The depth expected for a probe across a repeat, which the presence tests below use, is taken from the same control repeats. The cluster is corrected
     when at least one read set calls the v6 haplotype, none calls the v5 haplotype and the pooled reads agree
     (25,173 differences). Where the reads carry both haplotypes in numbers that read errors do not explain, or
     the read sets call different haplotypes, nothing is changed and no weaker evidence is used. One exception:
     where most of the reads carry the v6 haplotype and both Mt4.0 and the long reads of the v6 plant carry it at
     the site, the cluster is corrected (138 differences; their reason in the table says so).
   - **The v5 probe is not unique** (its sequence also occurs elsewhere). The v6 haplotype is tested for presence at
     the depth expected from control windows. If it is present, v5 is corrected, but only where v5 holds more copies
     of the v5 haplotype than v6 does. The extra copy is then this locus: v5 carries here the sequence of another
     copy, or of the organelle genome (section 2.4). Where v6 holds as many copies or more, the two assemblies differ
     in the number of copies of a duplication, and the difference may be one between copies: v5 is kept. The rule is
     also not applied in high-copy repeats (more than 20 copies), in homopolymers of 8 bp or more, or close to a
     difference of 50 bp or more (442 differences corrected).
   - **The v6 probe is not unique.** The v5 haplotype is tested for presence. If no read carries it where 8 or more
     are expected, while the v6 haplotype is seen in the reads, v5 is wrong and is corrected (3,642
     differences).
   - The read sets agree with each other: of 14,727 clusters called by two or more read sets, 14,692 get
     the same call.
2. **Mt4.0**, the earlier A17 assembly (Sanger BAC, 454 and Illumina), where the reads do not decide: it is searched
   for the same probes. Its reliability was measured on the clusters that the reads decide as well:
   - where Mt4.0 carries the v6 haplotype, the reads agree at 20,844 of 20,876 clusters (99.8 %);
   - where Mt4.0 carries the v5 haplotype, the reads agree at 338 of 399 sites (85 %), with
     one exception: where v6 has one more base in a homopolymer of 8 bp or more, Mt4.0 has the short v5 length at
     493 read-decided sites, and the reads show 465 of them to be v5 errors (84 % in runs
     of 8–11 bp, 96 % in runs of 12–19 bp). Mt4.0 under-calls long homopolymers as v5 does, so there its
     agreement with v5 is not used.
   - **Where the probes cannot be used** (a probe is not unique, or the haplotypes are too long for a probe pair) the
     Mt4.0 allele is read between the two anchors of the long-read test (point 4), in the one Mt4.0 copy that unique
     sequence places at the locus (`pipeline/v5c/hifi/H3_mt4_check.py`;
     `evidence/mt4_alleles_of_the_placed_copies.tsv.gz`). Where independent reads decide the same clusters, they
     agree with a v6 allele in the placed copy at 21,062 of 21,110 clusters (99.77 %), and at
     916 of 923 in sequence where a probe is not unique. **1,551 differences are corrected on
     this evidence**, unless the long reads of the v6 plant speak against it or the site is close to a difference of
     50 bp or more, and only when the re-alignment check confirms the correction (point 6). 315 differences are
     kept because the placed copy carries the v5 allele (not in homopolymers of 8 bp or more, as above).
3. **Class rules**, for first-round differences that neither decides. A class is a repeat context ("v6 has one more
   base in a homopolymer of 8–11 bp"). A class is corrected only when at least 90 % of at least 20 members that the
   reads decide are v5 errors, and the lower 95 % confidence bound of that share is at least 80 %, so that no class
   passes on a handful of sites. The support of every class is computed from the read test in each run
   (`evidence/class_rule_support.tsv`; shown for the classes with at least 20 read-decided members among the sites
   that Mt4.0 does not decide):

   | Class | Read-decided: v5 errors | Specific to v6 | Share of v5 errors | Lower 95 % bound | Corrected by rule |
   |---|---:|---:|---:|---:|---|
   | SNV in a nuclear organelle-derived copy | 73 | 0 | 100.0 % | 95.0 % | yes |
   | Insertion in v6: 1 bp, not in a repeat | 164 | 2 | 98.8 % | 95.7 % | yes |
   | Insertion in v6: 1 bp, next to one identical base | 202 | 2 | 99.0 % | 96.5 % | yes |
   | Insertion in v6: 1 bp, run of 2–3 | 489 | 3 | 99.4 % | 98.2 % | yes |
   | Insertion in v6: 1 bp, run of 4–7 | 1,266 | 5 | 99.6 % | 99.1 % | yes |
   | Insertion in v6: 1 bp, run of 8–11 | 584 | 1 | 99.8 % | 99.0 % | yes |
   | Insertion in v6: 1 bp, run of 12–19 | 1,046 | 19 | 98.2 % | 97.2 % | yes |
   | Insertion in v6: 1 bp, run of 20–21 | 98 | 1 | 99.0 % | 94.5 % | yes |
   | Insertion in v6: 1 bp, run of 22–29 | 55 | 2 | 96.5 % | 88.1 % | yes |
   | Insertion in v6: 2–49 bp, 2-bp unit, no copy present | 26 | 1 | 96.3 % | 81.7 % | yes |
   | Insertion in v6: 2–49 bp, 3–6-bp unit, ≥ 3 copies | 49 | 3 | 94.2 % | 84.4 % | yes |
   | Insertion in v6: 2–49 bp, 2-bp unit, 20–29 copies | 98 | 29 | 77.2 % | 69.1 % | no |
   | Insertion in v6: 2–49 bp, 2-bp unit, 3–19 copies | 281 | 51 | 84.6 % | 80.4 % | no |
   | Insertion in v6: 2–49 bp, added to a homopolymer, ≥ 3 copies | 27 | 21 | 56.2 % | 42.3 % | no |
   | SNV outside organelle-derived copies | 81 | 41 | 66.4 % | 57.6 % | no (never by rule: the tested sites are in unique sequence, the untested ones are not) |

   Classes with fewer tested members are not corrected by a class rule: homopolymers of 20 bp and more (short reads
   can hardly test them), deletions, and the rarer repeat contexts. A cluster of several differences is corrected by rule when it
   holds a difference of a passing class; such clusters carry the complete v6 haplotype in 687 of the
   697 cases the reads decide. A cluster too long for a probe pair is corrected only when every difference
   in it is of a passing class.

   A class rule says something about a class, not about a site. It is therefore not applied where something at the
   site speaks against it:
   - the long reads of the v6 plant do not carry the v6 haplotype at the locus (point 4);
   - the reads lean to the v5 allele, or carry the v5 haplotype and not the v6 haplotype;
   - v6 itself carries the v5 haplotype elsewhere, at least as often as v5 does (a possible difference between
     copies, as under the second point of 1);
   - the site lies closer to a difference of 50 bp or more than that difference is long (the copies of a repeat may
     not correspond one to one there);
   - the sequence has more than 20 copies. There a rule is applied only to 1-bp insertions in homopolymers of 4 bp
     or more, where the differences are as one-sided as in unique sequence (574 sites where v6 is longer
     against 6 where it is shorter). In runs of 1–3 bp they are not (326 against
     95; `evidence/direction_by_probe_copy_number.tsv`).
4. **The long reads of the v6 plant, and the long-read rule.** The PacBio HiFi reads from which v6 was assembled
   (GSA CRA027262, run CRR1954560: 2,074,971 reads, 39.9 Gb, 93-fold coverage) were read once, without
   storing or aligning them (`pipeline/v5c/hifi/`).
   - **What is measured.** For each cluster, the sequence between two 31-bp anchors, one on each side of the variable
     stretch, is taken from every read that holds both anchors, and is compared with the v5 and with the v6 haplotype.
     A read counts only when it is placed at the locus: it must also hold the unique 31-mers of v6 that lie next to
     the site (one per 100 bp was tested; 3.1 million are unique), at the right distances. Reads from other copies of
     a repeat and reads of the organelle genomes do not hold them.
   - **Which plant: A17, not R108.** The v6 project sequenced two accessions, A17 and R108, and deposited the reads of both under one accession (GSA CRA027262). The run used here is CRR1954560. That it is the A17 run was tested with an R108 assembly that is independent of the v6 project (R108 v1.0, GCA_002024945.1): R108 differs from the A17 sequence in 2,373 of the 2,963 random control windows. The reads used here hold the exact A17 sequence at every window, 70 reads on average where R108 differs and 73 where it does not, and 90.7 % of them hold 90 % or more of the unique A17 31-mers of their locus. As a control, the first 2 GB of the other HiFi run of the project (CRR1954568, 8.5-fold) were scanned in the same way: its reads hold the A17 sequence at 8 reads per window where R108 is identical and at none of 2,366 of the 2,373 windows where R108 differs, and 92.0 % of them hold under half of the A17 31-mers. That run is R108. No R108 data were used anywhere in this work (`evidence/long_read_test_genotype_check.tsv`; `pipeline/v5c/hifi/H4_genotype_check.py`).
   - **Controls.** 2,963 random windows are each crossed by 72 placed reads (median), and
     96.9 % of these reads are exact over the 82 bp. Long reads also make length errors in repeats, more
     in long ones. This was measured on 7,194 homopolymers and 14,102 dinucleotide repeats on which v5
     and v6 agree (`evidence/long_read_test_control_repeats.tsv`):

   | Homopolymer (A or T) | Controls | Reads | Exact length | One base short | One base long |
   |---|---:|---:|---:|---:|---:|
   | 8 bp | 351 | 25,039 | 91.1 % | 5.3 % | 3.2 % |
   | 12 bp | 327 | 23,561 | 79.7 % | 11.6 % | 7.8 % |
   | 16 bp | 272 | 19,724 | 69.7 % | 17.0 % | 11.8 % |
   | 20 bp | 254 | 18,695 | 60.3 % | 22.2 % | 14.1 % |
   | 24 bp | 268 | 19,453 | 51.8 % | 24.7 % | 17.2 % |
   | 28 bp | 102 | 7,583 | 43.4 % | 23.8 % | 19.0 % |
   | 32 bp | 33 | 2,347 | 40.8 % | 25.7 % | 18.8 % |
   | 36 bp | 39 | 2,795 | 36.0 % | 22.4 % | 21.4 % |

     For a length difference of a homopolymer or of a dinucleotide repeat the verdict is therefore a likelihood ratio
     built on these profiles, in which every read counts, whatever length it shows. For all other clusters the reads
     with exactly the v6 haplotype are compared with the reads with exactly the v5 haplotype. A verdict needs 8 reads
     with the haplotype and a log-likelihood ratio of 10. The haplotype must also be in more than half of the placed
     reads or, for a repeat, in at least half the share of reads that show the exact length at control repeats: where
     the reads scatter over many lengths, the ratio of two poor explanations says nothing.
   - **Loci with too many reads.** 177 clusters have more than twice as many placed reads as the control
     windows (more than 148). These are copies of a sequence that the v6 assembly holds once: the reads of
     all copies carry the same unique 31-mers, and their haplotypes are a mixture. No rule that rests on the placement
     of reads or on a comparison of copies is applied there (the class rules, the long-read rule, the Mt4.0 copies
     placed at a locus, and the presence test for a v5 probe that is not unique).
   - **Result.** At 40,736 of the 44,938 clusters the long reads carry the v6 haplotype. At 56 they
     carry the v5 haplotype: these are errors of the v6 assembly. At 106 they carry both, and at
     578 a third haplotype. 1,900 clusters are undecided and 1,562 have too few placed
     reads (`evidence/long_read_test_per_probe_cluster.tsv.gz`; every allele seen, with its number of reads, is in
     `evidence/long_read_test_alleles.tsv.gz`).
   - **Long reads against independent reads.** Where the independent reads carry the v6 haplotype, the long reads
     carry it too at 23,883 of 23,925 clusters (99.82 %), and the v5 haplotype at 0.
     Where the independent reads carry the v5 haplotype, the long reads carry the v6 haplotype at 470 of
     491 clusters and the v5 haplotype at 3. So most differences that are "specific to v6" are not
     errors of the v6 assembly: **the plant that was sequenced for v6 differs there from the other A17 plants.**
   - **Why the long reads alone do not decide.** They show what the v6 plant carries, not what the v5 plant
     carries. A v6 haplotype in the long reads is an error of v5 or a real difference between the plants. Which of the
     two is likely depends on the class of the difference, and that can be measured: among the differences that
     independent reads decide and whose v6 haplotype the long reads confirm, how many are v5 errors?
     (`evidence/long_read_rule_support.tsv`; differences that Mt4.0 does not decide; classes with 20 or more of them)

   | Class | Level | v5 errors | Differences between the plants | Share of v5 errors | Lower 95 % bound | Long-read rule |
   |---|---|---:|---:|---:|---:|---|
   | SNV in a nuclear organelle-derived copy | class | 72 | 0 | 100.0 % | 94.9 % | yes |
   | SNV outside organelle-derived copies | class | 77 | 37 | 67.5 % | 58.5 % | never (a single-base difference is corrected by this rule only inside a cluster) |
   | Cluster of several differences with an insertion or a deletion | class | 349 | 1 | 99.7 % | 98.4 % | yes |
   | Cluster of single-base differences | class | 75 | 3 | 96.2 % | 89.3 % | yes |
   | Insertion in v6: 1 bp, not in a repeat | class | 143 | 0 | 100.0 % | 97.4 % | yes |
   | Insertion in v6: 1 bp, next to one identical base | class | 173 | 1 | 99.4 % | 96.8 % | yes |
   | Insertion in v6: 1 bp, run of 2–3 | class | 419 | 1 | 99.8 % | 98.7 % | yes |
   | Insertion in v6: 1 bp, run of 4–7 | class | 1,190 | 5 | 99.6 % | 99.0 % | yes |
   | Insertion in v6: 1 bp, run of 8–11 | class | 574 | 0 | 100.0 % | 99.3 % | yes |
   | Insertion in v6: 1 bp, run of 12–19 | class | 1,039 | 13 | 98.8 % | 97.9 % | yes |
   | Insertion in v6: 1 bp, run of 20–21 | class | 98 | 1 | 99.0 % | 94.5 % | yes |
   | Insertion in v6: 1 bp, run of 22–29 | class | 55 | 2 | 96.5 % | 88.1 % | yes |
   | Insertion in v6: 2–49 bp, 2-bp unit, 20–29 copies | class | 93 | 28 | 76.9 % | 68.6 % | no |
   | Insertion in v6: 2–49 bp, 2-bp unit, 3–19 copies | class | 272 | 48 | 85.0 % | 80.7 % | no |
   | Insertion in v6: 2–49 bp, 2-bp unit, no copy present | class | 20 | 1 | 95.2 % | 77.3 % | yes |
   | Insertion in v6: 2–49 bp, 3–6-bp unit, ≥ 3 copies | class | 46 | 2 | 95.8 % | 86.0 % | yes |
   | Insertion in v6: 2–49 bp, added to a homopolymer, ≥ 3 copies | class | 26 | 13 | 66.7 % | 51.0 % | no |
   | Insertion in v6: 1 bp, run of 0–3 | family | 735 | 2 | 99.7 % | 99.0 % | yes |
   | Insertion in v6: 1 bp, homopolymer of 4–19 bp | family | 2,803 | 18 | 99.4 % | 99.0 % | yes |
   | Insertion in v6: 2–49 bp, 2-bp unit, fewer than 3 copies | family | 28 | 1 | 96.6 % | 82.8 % | yes |
   | Insertion in v6: 2–49 bp, unit of 3 bp or more, 3 copies or more | family | 46 | 2 | 95.8 % | 86.0 % | yes |
   | Insertion in v6: 2–49 bp, unit of 3 bp or more, fewer than 3 copies | family | 22 | 2 | 91.7 % | 74.2 % | yes |
   | Second alignment, SNV outside organelle-derived copies | class | 42 | 3 | 93.3 % | 82.1 % | never (a single-base difference is corrected by this rule only inside a cluster) |
   | Second alignment, cluster of several differences with an insertion or a deletion | class | 207 | 1 | 99.5 % | 97.3 % | yes |
   | Second alignment, cluster of single-base differences | class | 32 | 4 | 88.9 % | 74.7 % | no |
   | Second alignment, insertion in v6: 1 bp, not in a repeat | class | 33 | 0 | 100.0 % | 89.6 % | yes |
   | Second alignment, insertion in v6: 1 bp, next to one identical base | class | 40 | 0 | 100.0 % | 91.2 % | yes |
   | Second alignment, insertion in v6: 1 bp, run of 2–3 | class | 87 | 0 | 100.0 % | 95.8 % | yes |
   | Second alignment, insertion in v6: 1 bp, run of 4–7 | class | 47 | 2 | 95.9 % | 86.3 % | yes |
   | Second alignment, insertion in v6: 1 bp, run of 0–3 | family | 160 | 0 | 100.0 % | 97.7 % | yes |
   | Second alignment, insertion in v6: 1 bp, homopolymer of 4–19 bp | family | 67 | 2 | 97.1 % | 90.0 % | yes |

   - **The rule.** A difference that neither the independent reads nor Mt4.0 decide is corrected when
     - the long reads carry the v6 haplotype at the locus with a log-likelihood ratio of 20 or more (twice what a
       verdict needs: among the weaker verdicts Mt4.0 carries the v5 allele about twice as often), and
     - at least 90 % of the read-decided members of its class (at least 20) are v5 errors.

     A class with fewer than 20 tested members takes the result of its family ("Level" in the table): the
     neighbouring classes of the same kind of repeat, within the lengths that the reads test (1-bp insertions in runs
     of 0–3 bp, or in homopolymers of 4–19 bp; insertions of one kind of unit with fewer than three copies present).
     Classes of different kinds are never pooled. Differences of the second alignment and clusters of several differences are classes of
     their own; a cluster made only of length differences of repeats is one repeat that changed at two points, and is
     not counted as a cluster.
   - **Repeats by length.** How often a v6 length that the long reads confirm is a v5 error depends on the kind of
     repeat and on its length. Since the reads of the Hi-C library were added, this is measured in the long
     repeats too (first alignment; single differences at which v6 is longer and the long reads carry the v6 allele
     with a log-likelihood ratio of 20 or more; lengths on the shorter allele):

   | Class | Differences | Reads: v5 error | Reads: the v6 plant differs | Mt4.0: v6 allele | Mt4.0: v5 allele | Mt4.0: share v6 | Corrected by the long-read rule | Unresolved |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | Homopolymer, 1 bp more in v6: 8–11 bp | 6,237 | 5,259 | 10 | 24 | 2 | 92 % | 0 | 177 |
   | … 12–19 bp | 12,659 | 11,514 | 44 | 255 | 27 | 90 % | 0 | 241 |
   | … 20–21 bp | 629 | 526 | 2 | 59 | 7 | 89 % | 0 | 4 |
   | … 22–29 bp | 649 | 274 | 5 | 199 | 57 | 78 % | 0 | 8 |
   | … 30 bp or more | 101 | 0 | 0 | 33 | 25 | 57 % | 0 | 68 |
   | Several bases more in a homopolymer | 525 | 102 | 18 | 48 | 16 | 75 % | 0 | 354 |
   | 2-bp unit, more copies in v6: 3–9 copies | 61 | 47 | 2 | 0 | 0 | – | 0 | 9 |
   | … 10–19 copies | 1,718 | 1,271 | 122 | 112 | 7 | 94 % | 0 | 181 |
   | … 20–24 copies | 1,709 | 365 | 48 | 681 | 90 | 88 % | 0 | 513 |
   | … 25–29 copies | 526 | 11 | 8 | 178 | 36 | 83 % | 0 | 290 |
   | … 30 copies or more | 544 | 3 | 1 | 76 | 25 | 75 % | 0 | 438 |

     ("Reads" counts all read-decided differences of the class and "Mt4.0" those that the reads do not decide. The
     rules are measured among the differences that Mt4.0 does not decide, as in the table above. In homopolymers of
     8 bp and more the v5 length in Mt4.0 is not evidence, because Mt4.0 is one base short there at some sites, as v5
     is (point 2); the share is shown because it falls with the length all the same.)
     - *Homopolymers* stay v5 errors up to 29 bp: 98 of 99 read-decided runs of 20–21 bp
       and 55 of 57 runs of 22–29 bp at which Mt4.0 does not decide. Both classes pass the
       class rule (point 3), so 355 such runs are corrected by it and 811 on the
       reads at the site. From 30 bp no read crosses the run, and nothing is corrected by rule.
     - *Repeats of 2-bp units* are different: the longer the repeat, the more often the v6 plant really has
       another length than the other A17 plants. Of the read-decided differences that the long reads confirm,
       272 of 320 are v5 errors in repeats of 3–19 copies (85.0 %) and
       93 of 121 in repeats of 20–29 copies (76.9 %). Both are under
       the 90 % that a rule requires, so **no repeat of 2-bp units is corrected by a rule**: such a difference is
       corrected only where the reads at the site or Mt4.0 carry the v6 length. (The second build had corrected
       the repeats of 3–19 copies by the long-read rule, on 28 v5 errors among 31 tested; section 10 says what
       became of them.)
     - *Several bases added to a homopolymer* are v5 errors in 26 of 39 tested
       differences only, and are not corrected by rule either.
   - **Candidates.** 1,480 unresolved differences are marked as candidates of the rule (`LRC` in the VCF of the
     differences that were not applied, `long_read_candidate` in the table): the long reads carry the v6 haplotype
     as clearly as the rule asks, Mt4.0 does not carry the v5 allele, nothing at the site speaks against a
     correction, and only the class is one in which more than one difference in ten is real, or one that no read
     tests:

   | Class of the candidates | Candidates | v5 errors among the tested differences of the class | Share |
   |---|---:|---|---:|
   | Repeats of 2-bp units, 3–19 copies | 106 | 272 of 320 that the reads decide | 85 % |
   | Repeats of 2-bp units, 20–29 copies | 650 | 93 of 121 that the reads decide | 77 % |
   | Repeats of 2-bp units, 30 copies or more | 427 | 76 of 101 that Mt4.0 decides (the reads decide 3) | 75 % |
   | Several bases added to a homopolymer | 254 | 26 of 39 that the reads decide | 67 % |
   | Homopolymers of 30 bp or more | 42 | 33 of 58 that Mt4.0 decides (the reads decide 0) | 57 % |

     Weighted by these shares, about 75 % of the candidates are v5 errors and about
     375 are real differences between the plants. They do not overlap the corrections, so both
     sets can be applied to the published v5 together. That gives the more probable allele at each of these sites,
     but those 375 sites would then carry the sequence of the v6 plant where v5 was right. This
     release does not apply them. They were not put through the re-alignment check.
   - **What else the rule does not correct.** Single-base differences outside organelle-derived copies, unless they
     are part of a cluster: only 77 of 114 are v5 errors, the others are differences between the
     plants. Single deletions: no class of deletions has 20 read-decided members (section 2.3).
   - **Bars.** The rule is not applied where something at the site speaks against it: the bars of the class rules
     (point 3), and independent reads that carry the v5 haplotype while none carries the v6 haplotype.
   - **How many of these corrections are wrong?** The rule corrects 967 differences at 223
     sites: 915 differences in 171 clusters and 52 single
     differences. From the shares in the table, about 3 of these sites
     (1 %) are expected to be real differences between the plants: v5 was right there for its
     plant, and now carries the sequence of the v6 plant. These corrections are marked (`EVID=long_reads` in the
     VCF, "long reads" in the table), so they can be left out: the published v5 plus the VCF without these records
     gives the genome without them.
   - **The long reads also bar other rules.** Where they carry the v5 haplotype, both haplotypes or a third one,
     neither a presence test nor a rule is applied, and the Mt4.0 copy placed at the locus is not used. Where they
     carry the v5 haplotype and nothing else decides, v5 is kept on that evidence (50 differences).
5. **Never by rule:** single-base differences outside organelle-derived copies, unless they are part of a cluster, and
   any difference in a cluster with a difference of 50 bp or more. The class rules are not applied to differences
   from the second alignment. Differences of 50 bp or more are never applied (section 4.4).
6. **Re-alignment check.** The corrections of a first pass were applied, and v6 was aligned to the result. A correction
   that is right, at a place where the assemblies correspond one to one, lies in sequence that exactly one confident
   alignment covers, and leaves no difference there. Corrections made without a direct comparison of two unique
   haplotypes in independent reads or in Mt4.0 (the two presence tests, the Mt4.0 copies placed at a locus, the class
   rules and the long-read rule) were withdrawn when the re-alignment did not confirm them: a difference remained within 3 bp, no alignment covered the
   site, or more than one did. This withdrew 448 differences in 210 clusters, counting
   the other differences of their clusters (`evidence/corrections_withdrawn_by_realignment_check.tsv`). The rates
   show which evidence is most reliable:

   | Basis of the correction | Corrections in the first pass | Remaining difference within 3 bp | Not covered | Covered more than once | Withdrawn |
   |---|---:|---:|---:|---:|---:|
   | Reads, both probes unique | 25,173 | 45 (0.18 %) | 0 | 54 | 0 |
   | Mt4.0, exact probes | 2,446 | 2 (0.08 %) | 0 | 2 | 0 |
   | Mt4.0, copy placed at the locus | 1,566 | 13 (0.83 %) | 0 | 15 | 15 |
   | Reads: v5 haplotype absent, v6 probe not unique | 3,871 | 52 (1.34 %) | 19 | 202 | 223 |
   | Reads: v6 haplotype present, v5 probe not unique | 464 | 20 (4.31 %) | 0 | 22 | 22 |
   | Class rule | 2,207 | 8 (0.36 %) | 1 | 29 | 30 |
   | Long-read rule | 1,119 | 64 (5.72 %) | 1 | 144 | 145 |

**Result.**

| Decision | Evidence | Insertions in v6 | Deletions in v6 | Single-base | All |
|---|---|---:|---:|---:|---:|
| Corrected | Independent reads carry the v6 haplotype | 27,250 | 510 | 1,497 | 29,257 |
| Corrected | Mt4.0 carries the v6 haplotype | 3,237 | 227 | 533 | 3,997 |
| Corrected | Class rule | 2,042 | 10 | 125 | 2,177 |
| Corrected | Long-read rule: the long reads of the v6 plant carry the v6 haplotype, in a class of v5 errors | 355 | 25 | 587 | 967 |
| **Corrected** | | **32,884** | **772** | **2,742** | **36,398** |
| Kept as v5 | Independent reads carry the v5 haplotype (difference specific to v6) | 374 | 123 | 214 | 711 |
| Kept as v5 | Mt4.0 carries the v5 haplotype | 293 | 98 | 266 | 657 |
| Kept as v5 | The long reads of the v6 plant carry the v5 haplotype (error of the v6 assembly) | 34 | 6 | 10 | 50 |
| Kept as v5 | Unresolved: the evidence does not decide | 5,658 | 1,177 | 7,607 | 14,442 |
| Kept as v5 | Difference of 50 bp or more | 160 | 76 | – | 236 |

Every difference is listed with its evidence and decision in
`evidence/v5_v6_differences_with_evidence_and_decisions.tsv.gz`; the corrections are also given as a VCF
(`evidence/corrections_v5_coordinates.vcf.gz`), and the differences that were not applied as a second VCF
(`evidence/differences_not_applied_v5_coordinates.vcf.gz`).

### 2.2 Bases missing from homopolymers and short tandem repeats

**What.** At tens of thousands of sites v5 is shorter than v6 by one or a few bases. The missing base almost always
extends a homopolymer run or adds one unit to a short tandem repeat. v5 was assembled from PacBio RS II reads (SRA
PRJNA431767) with Canu, PBcR and FALCON; under-called homopolymers are the known error profile of consensus sequence
from such reads.

**Evidence 1: direction.** A real polymorphism, or a random error, would go either way. With the repeat context
measured on the shorter allele, so that both directions are counted alike (first alignment;
`evidence/insertion_deletion_direction_by_context.tsv`):

| Context | v6 longer | v6 shorter | Ratio |
|---|---:|---:|---:|
| 1 bp, no repeat | 773 | 48 | 16 : 1 |
| 1 bp, next to one identical base | 571 | 88 | 6.5 : 1 |
| 1 bp, run of 2–3 | 1,296 | 185 | 7.0 : 1 |
| 1 bp, run of 4–7 | 5,235 | 47 | 111 : 1 |
| 1 bp, run of 8–11 | 6,675 | 40 | 167 : 1 |
| 1 bp, run of 12–19 | 13,145 | 138 | 95 : 1 |
| 1 bp, run of 20–21 | 697 | 62 | 11 : 1 |
| 1 bp, run of 22–29 | 804 | 275 | 2.9 : 1 |
| 1 bp, run of 30 or more | 161 | 123 | 1.3 : 1 |
| 2–49 bp, dinucleotide repeat of ≥ 3 copies | 6,015 | 463 | 13 : 1 |
| 2–49 bp, 3–6-bp unit, ≥ 3 copies | 423 | 24 | 18 : 1 |
| 2–49 bp added to a homopolymer | 884 | 254 | 3.5 : 1 |
| 2–49 bp, no copy of the unit present | 551 | 139 | 4.0 : 1 |
| 2–49 bp, other (unit next to 1–2 copies; long units) | 178 | 126 | 1.4 : 1 |
| ≥ 50 bp | 134 | 43 | 3.1 : 1 |

The direction is overwhelming in homopolymers of 4–19 bp and weak or absent in runs of 22 bp and more. Direction
alone decided the corrections of release 1. It no longer decides anything: it is shown because it is how the problem
was found.

**Evidence 2: what the reads, Mt4.0 and the rules decide** (insertions of 1–49 bp in the first alignment; "Reads" are
the independent Illumina read sets, "Long reads: v5" the errors of the v6 assembly):

| Context | Differences | Reads: v6 | Reads: v5 | Mt4.0: v6 | Mt4.0: v5 | Class rule | Long-read rule | Long reads: v5 | Unresolved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 bp, run of 0–3 | 2,640 | 1,678 | 27 | 57 | 0 | 65 | 75 | 15 | 723 |
| 1 bp, run of 4–7 | 5,235 | 4,148 | 12 | 251 | 7 | 529 | 11 | 0 | 277 |
| 1 bp, run of 8–11 | 6,675 | 5,553 | 12 | 364 | – | 520 | 3 | 0 | 223 |
| 1 bp, run of 12–19 | 13,145 | 11,746 | 55 | 560 | – | 487 | 0 | 0 | 297 |
| 1 bp, run of 20–21 | 697 | 529 | 3 | 77 | – | 75 | 0 | 0 | 13 |
| 1 bp, run of 22–29 | 804 | 280 | 5 | 218 | – | 280 | 0 | 0 | 21 |
| 1 bp, run of 30 or more | 161 | 0 | 0 | 44 | – | 3 | 0 | 1 | 113 |
| Dinucleotide repeat of ≥ 3 copies | 6,015 | 1,773 | 190 | 1,529 | 279 | 47 | 0 | 15 | 2,182 |
| 3–6-bp unit, ≥ 3 copies | 423 | 364 | 8 | 18 | 3 | 20 | 0 | 0 | 10 |
| 2–49 bp added to a homopolymer | 884 | 130 | 32 | 64 | 0 | 7 | 4 | 0 | 647 |
| 2–49 bp, no copy of the unit present | 551 | 299 | 13 | 3 | 1 | 8 | 11 | 0 | 216 |
| 2–49 bp, other | 178 | 81 | 8 | 4 | 2 | 1 | 11 | 3 | 68 |
| **All** | **37,408** | **26,581** | **365** | **3,189** | **292** | **2,042** | **115** | **34** | **4,790** |

- **The reads carry the v6 sequence at 26,581 of the 26,946 sites they decide
  (98.6 %)**: 97.8–99.8 % in homopolymers of up to 19 bp and in repeats of
  3–6-bp units, 90 % in dinucleotide repeats, 80 % where several bases are added to a
  homopolymer.
- The EMS read set from the institute that built v5 calls the v6 sequence at 10,858 of the 10,911 clusters of
  release-1 corrections that it decides on its own. The two read sets of that laboratory together call the v6 sequence at 11,421 of the 11,654 clusters of any kind that they decide (98.0 %).
- "Mt4.0: v5" is empty for homopolymers of 8 bp and more because of the exception in section 2.1. Those sites are
  corrected by the class rule where the class passes (runs of 12–19 bp: 352 of the 368
  read-decided sites at which Mt4.0 has the v5 length are v5 errors all the same) and are otherwise counted as
  unresolved.
- **Long homopolymers.** A read must span the whole run with 20 bp on each side, and reads are themselves a base
  short or long in a fifth of the cases at 20 bp, so the whole-genome sets (7–25-fold each) decide few single runs of
  20 bp and more. Up to runs of 22 bp the audit had compared the reads with control runs in aggregate: the share of
  reads showing the v5 length equals the share of reads that are one base short at control runs (for example 14.8 %
  against 12.0 % at 20 bp; it would be 80–90 % if v5 were right). The reads of the Hi-C library (316-fold)
  now decide the sites one by one: 809 runs of 20 bp and more are corrected on the reads at the site,
  339 on Mt4.0, and 355 runs of 20–29 bp by the class rule, which the read-decided sites
  validate (98 of 99 at 20–21 bp and 55 of 57 at 22–29 bp are v5
  errors). Runs of 30 bp and more stay unresolved unless Mt4.0 decides: no read crosses them.
- **Dinucleotide repeats.** Most differences at which v6 has more units are v5 errors, but not nine in ten once
  the long reads are the only evidence, and fewer the longer the repeat: 85.0 % in repeats of 3–19
  copies and 76.9 % at 20–29 copies, among the read-decided differences that Mt4.0 does not decide
  (section 2.1, point 4). The others are real: the v6 plant has a longer repeat than the other A17 plants. No rule
  is therefore applied to these repeats. They are corrected where the reads at the site carry the v6 length
  (1,773) or Mt4.0 does (1,529), and kept where they carry the v5 length
  (469); 2,182 are unresolved.
- **The second alignment** adds 1,835 insertions of 1–49 bp: 669 corrected on reads,
  48 on Mt4.0, 240 by the long-read rule; 10 kept on evidence; 868
  unresolved.

**Evidence 3: NCBI.** NCBI's Gnomon models of v5 repair frameshifts by adding bases to the transcript and protein
records; the genome record is not changed. NCBI adds bases at 182 sites. 47
of them are corrections of this release; at 0 this release kept v5 on evidence and at
1 it left the difference unresolved; the others lie where v5 and v6 agree
(`NCBI_COMPARISON.md`). On the corrected genome, 54 of NCBI's repaired models encode NCBI's protein
without any repair.

**Evidence 4: RNA-seq** (PRJNA554677, A17 roots; `pipeline/v5c/evidence_scripts/`). Before the read test this was the
only independent evidence. Of the exonic 1-bp insertions outside organelle-like sequence, 333 sites support v6, 7
support v5 and 100 are mixed (86 of these in runs of 12 bp or more). Release 2 does not use RNA-seq to decide a site;
a site where RNA-seq favoured v5 is only barred from the class rules.

**Effect on genes.**
- 213 r1.9 coding sequences lose their reading frame once the sequence is corrected (section 3.1), and
  many split genes are split at such a site (section 3.2).
- **Examples** (both in homopolymers of 4–5 bases):

| Gene | v5 (published) | v6 / MtrunA17r5.0c2 | Reads | Effect in r1.9 |
|---|---|---|---|---|
| Expansin-A11, `MtrunA17_Chr1g0157061` | `MtrunA17Chr1:8442432-8442462` CCTTCCGCATCACTA**CCCC**ATAAAAAGTTGC | …CTA**CCCCC**ATAA… | 150 with the v6 sequence, 0 with the v5 sequence | frameshift; 241 aa model, 255 aa in v6 |
| NUP214, `MtrunA17_Chr1g0182591` | `MtrunA17Chr1:33498198-33498228` TTGAATCTCTGATTT**GGGG**ATTCCAATGTTG | …ATTT**GGGGG**ATTC… | 282 against 0 | frameshift; the model is split; 1,351 aa piece, 1,831 aa in v6 |

**What is not corrected, and why.** 4,790 first-round insertions are unresolved (section 4.3 gives the
reasons for all unresolved differences). The largest groups:
- 2,182 in dinucleotide repeats: no rule is applied to them, and at these sites too few reads span the
  repeat, or the reads carry both lengths.
- 147 in homopolymers of 20 bp and more (most of them runs of 30 bp and more, which no read crosses) and
  647 where several bases are added to a homopolymer.
- 723 in runs of 0–3 bp, most of them in high-copy sequence, close to a difference of 50 bp or more, or
  withdrawn by the re-alignment check.

### 2.3 Extra bases in v5

**What.** At 2,176 places v6 is 1–49 bp shorter than v5 (2,012 in the first alignment, 164 in the
second). Release 1 left all of them as in v5, because the direction of the comparison says nothing about them. The read
test shows that most of those it can decide are v5 errors too: v5 has bases that the plants do not have.

| | Differences | Reads: v6 | Reads: v5 | Mt4.0: v6 | Mt4.0: v5 | Class rule (in clusters) | Long-read rule | Long reads: v5 | Unresolved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| First alignment | 2,012 | 470 | 118 | 223 | 98 | 10 | 17 | 5 | 1,071 |
| Second alignment | 164 | 40 | 5 | 4 | 0 | 0 | 8 | 1 | 106 |

- One group is clear-cut: duplications of a 3–6-bp unit that only v5 has (64 of the 64 read-decided
  sites next to 1–2 copies are v5 errors).
- NCBI's models remove v5's extra bases at 7 coding sites in 5 genes. Example: lysine–tRNA ligase, where v5 has four
  extra bases (AATC at Chr4:61,269,812); 146 reads carry the v6 sequence and 0 the v5 sequence.
- **Corrected: 772** (2,119 bp): 510 on reads, 227 on Mt4.0, 10 as
  part of clusters corrected by a class rule, 25 by the long-read rule (all of them in clusters).
- **Deletions and the long reads.** The long reads carry the shorter v6 sequence at 568 of the
  unresolved deletions. A class of single deletions is corrected by the long-read rule on the same terms as a class of insertions, and none reaches them: in homopolymers of 4–19 bp, 15 of only 16 read-decided deletions are v5 errors (20 are required); in dinucleotide repeats of 3–19 copies, 3 of only 12 read-decided deletions are v5 errors (20 are required); outside repeats (1 bp), 16 of only 16 read-decided deletions are v5 errors (20 are required). Deletions are also not alike: of the deletions in dinucleotide repeats that the long reads confirm and Mt4.0 decides, Mt4.0 carries the shorter v6 sequence at 41 and the longer v5 sequence at 82. No single deletion was corrected by the rule. Where Mt4.0 carries the longer v5 sequence, the difference is usually real:
  the v6 plant has a shorter repeat than the other A17 plants.

### 2.4 Single-base differences

**Organelle-derived nuclear copies (845).** 13 % of the first-round single-base differences lie in nuclear
sequence that is organelle-derived: their ±500-bp windows align at ≥ 90 % identity over ≥ 500 bp to the v5 chloroplast
(`MtrunA17CP`) or mitochondrion (`MtrunA17MT`). At these sites:
- v5 carries the organelle base at **834 of 841** resolvable sites; v6 carries it at 6.
- About half of the v5 windows are identical to the organelle genome, while v5 and v6 differ by about 20 per kb in the
  same windows.
- The v6 alleles are rich in C→T (G:C→A:T) changes: 54 %, against 34 % for single-base differences elsewhere, the
  signature of decayed, methylated nuclear copies.
- **Reads.** The v5 probe is usually not unique here (it is the organelle sequence), so the test is whether the v6
  haplotype is present in the genomic reads at single-copy depth. The reads decide 264 sites,
  264 of them for v6.

In v5 the nuclear copies carry the organelle sequence; the real nuclear copies are the decayed ones that v6 holds.
Abundant organelle reads appear to have overwritten the nuclear copies during read correction or polishing; the
published methods do not let us tell at which step. 75 r1.9 genes contain such a site. Example: rps4-like
`MtrunA17_Chr4g0015291` (163 aa in v5, 201 aa in v6).

**Corrected: 670** (264 on reads, 225 on Mt4.0, 125 by the class rule,
56 by the long-read rule).
Kept on evidence: 31. Unresolved: 144. At 103 of the unresolved sites v6 itself
holds the organelle-like haplotype in another nuclear copy, as often as v5 or more. The v5 copy may then be a real
copy of a duplicated insertion, and the presence test is not applied (section 2.1).

**Elsewhere (9,994: 5,661 in the first alignment, 4,333 in the second).** Release 1 left these
as in v5. The reads show the same mechanism on a smaller scale: at many of these sites the v5 base is the sequence of
another copy of the same repeat or gene family, and the v6 haplotype is present in the reads.
- The reads decide 1,447 sites: **1,233 are v5 errors**, 214 are specific to v6.
- Mt4.0 decides 543 more (308 corrected).
- **Many of these differences are real.** Of the 114 read-decided single-base differences whose v6 base the
  long reads confirm (sites that Mt4.0 does not decide), 77 are v5 errors (67.5 %). At the
  others, and at all 122 at which Mt4.0 carries the v5 base, the v6 plant carries a base that the other
  A17 plants do not carry. So no rule corrects a single-base difference of this kind on its own.
- 531 were corrected as part of clusters of several differences, by the long-read rule: a cluster is
  rarely a difference between plants (349 of 350 read-decided clusters with an insertion or
  deletion, and 75 of 78 clusters of single-base differences only, are v5 errors).
- **7,463 are unresolved.** At 6,698 of them one or both probes are not unique: the sequence is
  multi-copy and exact probes cannot tell the copies apart. The long reads, which can be placed in multi-copy
  sequence, carry the v6 base at 6,348 of the unresolved single-base differences. v6 is right about its
  plant there, but whether v5 is wrong cannot be told without placed reads of the v5 lineage.

### 2.5 Unplaced contigs that duplicate chromosome sequence

**What.** `pipeline/v5c/C0_redundant_contigs.py` computes, for each of the 32 unplaced contigs (`MtrunA17Chr0c01`–`c32`),
the fraction of its v6 counterpart that is also covered by alignments of the v5 chromosomes. For 10 contigs that
fraction is 0.978–1.000.

| Contig | Length | Redundant fraction | v6 location |
|---|---:|---:|---|
| `MtrunA17Chr0c12` | 43,307 | 0.991 | chr8 |
| `MtrunA17Chr0c19` | 31,600 | 0.999 | chr7 |
| `MtrunA17Chr0c20` | 31,121 | 0.999 | chr8 |
| `MtrunA17Chr0c22` | 28,310 | 0.987 | chr8 |
| `MtrunA17Chr0c27` | 24,837 | 0.999 | chr8 |
| `MtrunA17Chr0c28` | 23,812 | 0.978 | chr8 |
| `MtrunA17Chr0c29` | 23,547 | 1.000 | chr7 |
| `MtrunA17Chr0c30` | 23,407 | 0.998 | chr8 |
| `MtrunA17Chr0c31` | 23,291 | 1.000 | chr8 |
| `MtrunA17Chr0c32` | 22,751 | 0.998 | chr7 |

**Independent check** (audit). Each of the 10 aligns end to end to one v5 chromosome locus and to a single v6 locus (v6
has no second copy). The contig and the chromosome copy differ mostly by small indels, the profile of one locus
assembled twice. The other 22 contigs are kept; five of them are 60–79 % covered by chromosome sequence.

**Effect.** Reads from these regions map equally well to the contig and to the chromosome (MAPQ 0) and are lost by the
usual MAPQ filters.

**What release 2 does.**
- The 10 contigs keep their names and lengths but are hard-masked to N (`genome/masked_redundant_contigs.bed`; 275,983
  bp), as in release 1.
- Their 53 genes are removed. 17 are linked to the r1.9 gene at the chromosome copy
  (`tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv`), and a v6 gene that was linked only to the removed gene is linked to the
  chromosomal one.
- **The chromosome copy of contig 12** (Chr4:64,639,676–64,682,834) lay mostly outside the strict blocks of the first
  alignment and was left uncorrected in release 1. It has 156 differences from v6; 154 are now
  corrected (103 on reads), 2 are not.

## 3. Annotation issues

The annotation evidence comes from this project's analysis of the v6 assembly (`docs/T2T_METHODS.md`) and from the
audit of release 1.
- **Which v6 gene models.** The v6 paper describes a BRAKER3 + GSAMan annotation of 50,237 gene models. Its deposited
  GFF3 could not be used directly: 12,367 transcripts carry only the stop codon as CDS and there are no gene lines,
  although the deposited CDS FASTA holds their coding sequences. This project used a second annotation from the same
  figshare record, made with EviAnn and added after publication; it is not described in the paper. 82 % of its coding
  transcripts are projections of known proteins without transcript support. 113 further models were rebuilt here
  from full-length RefSeq proteins.
- **Projection.** The v6 protein-coding, lncRNA and lncRNA-candidate models were projected onto the corrected v5
  sequence with Liftoff 1.6.3.2 (`-polish`). A model is used only when the projection is clean: coverage and identity
  ≥ 0.95, a valid ORF on the corrected sequence, and a protein ≥ 98 % identical to the v6 protein.
- **Independent evidence per r1.9 gene** (from the audit; `evidence/r1.9_independent_evidence_per_gene.tsv.gz`): the
  NCBI RefSeq model at the locus and whether it has the same reading frame; full-length homologs in soybean, chickpea
  and common bean; INRAE's own transcript evidence (UTRs); expression on the gene's strand in the stranded libraries
  of the MtExpress V3 atlas.
- **Record.** Every accepted and rejected decision is in `evidence/annotation_decisions.tsv.gz`.
- **Prior work.** INRAE curates r1.9 by hand: the release notes list models created by the curator in r1.8 and r1.9,
  mostly merges of split models, and three hand-fused cellulase genes were released in June 2026. NCBI's RefSeq
  annotation of v5 already repairs many of the same models. This work extends both genome-wide; it does not replace
  expert curation. The 86 curator-made models that could be identified are never reclassified here
  (`evidence/inrae_curator_models.tsv`).

### 3.1 Gene models fitted around sequence errors

After the corrections, each r1.9 model was lifted to the corrected sequence and its CDS re-translated
(`pipeline/v5c/C4_lift_r19.py`):

| Status | r1.9 CDS |
|---|---:|
| Identical | 44,295 |
| Changed, still a valid ORF | 37 |
| On a masked contig (removed) | 47 |
| **Valid on v5, broken on the corrected sequence** (the model was fitted around the error) | **213** |
| Invalid on both (hand-curated r1.9 models, e.g. with a read-through stop codon) | 2 |

- **The corrections behind them are well supported.** `evidence/r1.9_cds_changed_by_corrections.tsv` lists, for each
  gene, the corrections inside its CDS with the evidence of each. 171 of the 213 are broken
  only by corrections that the reads support directly and 29 more only by corrections supported by
  reads or Mt4.0; 13 involve a class-rule correction (8 of them nothing else).
- **Splice sites.** A corrected base at an exon–intron boundary can be written on either side of it when it extends a
  repeat. Release 2 writes it in the exon whenever the intron would otherwise lose its GT or AG (4
  introns; `evidence/r1.9_introns_at_corrections.tsv`). All 143,556 r1.9 introns that are canonical on v5
  are canonical on the corrected sequence.

What becomes of the 213 (`evidence/models_replaced.tsv`, `evidence/models_cds_refitted.tsv`):

- **59** are replaced by their v6 model, keeping the v5 ID.
- **1** by the NCBI RefSeq model of the locus, where that is valid on the corrected sequence.
- **4** keep the INRAE transcript and get a re-fitted CDS: a protein (the RefSeq protein of the locus,
  the v6 protein or the gene's own r1.9 protein) is aligned to the corrected locus with miniprot, and the alignment is
  used when it is a complete ORF without frameshift (`pipeline/v5c/C5b_refit.py`). Examples: `MtrunA17_Chr5g0421711` (Acetyl-CoA carboxylase carboxyl transferase, beta subunit); `MtrunA17_Chr3g0118751` (Linamarin synthase (UGT85K5-like)).
- **57** are pieces of split genes and are now part of a merged gene (section 3.2). Merged because
  both pieces re-fit to the same protein (1): `MtrunA17_Chr7g0237061` and `MtrunA17_Chr7g0237071` ((-)-germacrene D synthase).
- **3** merged genes replace pieces that all lose their reading frame on the corrected sequence
  and that one intact v6 model covers: `MtrunA17_Chr4g0077001` (Elongation factor 1-gamma; from MtrunA17_Chr4g0077001, MtrunA17_Chr4g0077011); `MtrunA17_Chr4g0077021` (Prolycopene isomerase-like; from MtrunA17_Chr4g0077021, MtrunA17_Chr4g0077031, MtrunA17_Chr4g0077041); `MtrunA17_Chr4g0077061` (DExH-box ATP-dependent RNA helicase, chloroplastic (DExH7-like); from MtrunA17_Chr4g0077051, MtrunA17_Chr4g0077061). These are genes of the masked contig 12, whose
  chromosome copy is the lower-quality one in v5; without the merge the corrected genome would have no intact model
  of them. (Found in the second build; the first build had left the pieces as pseudogenes.)
- **5** of the merged genes are split genes that the correction itself heals: the coding sequence of
  one r1.9 gene, read on into that of its neighbour, is one complete reading frame on the corrected sequence
  (`MtrunA17_Chr1g0165271`, `MtrunA17_Chr3g0108441`, `MtrunA17_Chr4g0015391`, `MtrunA17_Chr4g0064331`, `MtrunA17_Chr8g0369351` (MtCMT2)). Such a pair is merged when the neighbour is protein-coding by other evidence
  (`gene_source` `r1.9_merged_readthrough`). At 9 further loci the two models form one reading frame
  as well, but the merge is not made (the neighbour is not a supported coding gene, or the pair is on the exclusion
  list of section 3.2); the flag of the gene says so.
- **92** have no valid replacement and are kept as **pseudogenes**, with the CDS removed and the exons
  kept. 64 of them are not protein-coding by the v6 assessment either and have no independent evidence
  of coding. 24 have independent evidence of coding, and 16 have a protein-coding v6
  counterpart whose model could not be used (12 have both): these 28 genes probably need a
  new model rather than a new class, and their flags say so.

A pseudogene of this kind means "the published reading frame is not intact on the corrected sequence and no
replacement model was valid", not "shown to be non-functional". Its exons stay in the annotation, so reads are still
counted, and its flag names the evidence of the corrections involved.

### 3.2 Split genes

**What.** Many r1.9 genes are pieces of one gene: adjacent models on the same strand that each carry part of one
protein. Often a sequence error split the model.

**How detected.** A v6 model is a candidate when its protein covers the proteins of two or more r1.9 genes, or when a
full-length protein supports the join (`docs/T2T_METHODS.md`). One of the acceptance rules took a merge when the
joined protein was ≥ 95 % identical to any RefSeq protein, without checking that this protein spans the pieces. In
release 1 that rule fused tandem copies of the same gene.

**How each merge was tested** (audit; `evidence/audit_of_release1_merges.tsv`). Every merge of release 1 was compared
with evidence that had not been used to accept it: the RefSeq gene structure, Mt4.0, BRAKER3, a full-length homolog
covering the join, and RNA-seq reads across the join. The audit found 79 false merges (179 r1.9 genes; 72 fuse
full-length tandem copies into one model as long as a single copy, for example MtEF1, MtLOX3, MtFLOT4 with MtFLOT2,
four MtVRN1 genes and MtPR10-1/-2/-3) and 8 that replace a complete r1.9 model.

**What release 2 does.**
- **Not merged:** the 79 false merges and the 8 non-splits; 35 further
  merges that independent evidence contradicts and a manual review did not confirm; and 5 candidates
  whose pieces look like copies of one gene (one copy swallowed by the other: the merged protein is no longer than
  1.15 × the longest piece although a second piece is at least 60 % as long; or two near-identical copies joined end
  to end). Three further rules came from the independent review of release 2: 12 candidates join
  different genes or probably do (11 gene pairs, listed with the reason in
  `evidence/merges_excluded_by_the_review_of_release2.tsv`); a candidate that shares two pieces with a merge the
  audit found false is refused; and 12 would give a protein shorter than one of their pieces. For all
  these genes the r1.9 models stand.
- **Merged with the v6 model: 1,285 genes.** The projected v6 model replaces the pieces it covers when it
  projects cleanly and overlaps no other protein-coding gene's CDS on the same strand.
- **Merged with the RefSeq model: 32 genes.** These are groups of r1.9 genes that one RefSeq mRNA
  spans and that Mt4.0 also has as one gene, and that v6 did not resolve. The RefSeq model is used when it is a valid
  ORF on the corrected sequence and encodes the RefSeq protein.
- **ID and names.** The merged gene keeps the ID of the piece that holds the start codon; the other pieces are
  recorded as "merged into …" in `tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv`. A curated name stays with its own ID, and the
  names of all pieces are listed (`merged_curated_names`). INRAE's convention is different: a merged gene gets a new
  locus tag.

**How well the accepted merges are supported** (`merge_support` in the gene table; `evidence/split_genes_merged.tsv`):

| Independent evidence | Merged genes |
|---|---:|
| Two or more supports, nothing against | 712 |
| One support, nothing against | 284 |
| RefSeq and Mt4.0 both have one gene (merged with the RefSeq model) | 32 |
| The pieces re-fit to one protein on the corrected sequence | 1 |
| The pieces form one reading frame on the corrected sequence (a correction joins them) | 5 |
| Every piece loses its reading frame on the corrected sequence, and one intact v6 model covers them | 3 |
| No support, nothing against | 115 |
| One line against | 157 |
| More against, kept after manual review | 2 |
| Not a merge of release 1, so not assessed in the audit | 11 |
| **All** | **1,322** (from 2,792 r1.9 genes) |

- **Well-supported examples:** MtMYB038 and MtMYB043; MtARF11, MtRRB1 and MtRRB14; MtSPL10A, MtSPL10B and MtSPL5A;
  MtDML2 (3 pieces); MtN6; MtLOX5; MtHK4; MtJMJ10/11/24; NUP214.
- **Agreement with INRAE.** The three cellulase genes INRAE fused by hand in June 2026 are among the merges.

### 3.3 Genes absent from r1.9

**What.** The v6 annotation has genes with no r1.9 counterpart at the same place.
- **Candidates:** 1,116 v6-only protein-coding genes.
- **Excluded as artefacts or duplicates:**

| Excluded | Genes |
|---|---:|
| Transposon-derived ORFs | 205 |
| Extra copies of a gene v5 already has (collapsed tandem copies) | 54 |
| ORFs in the chr5 rDNA tandem array | 40 |
| Organelle-derived ORFs | 20 |
| Too little evidence (no transcript, no identical RefSeq model, no homology plus a protein domain) | 258 |

- **Remaining genes (539) must** project cleanly onto the corrected genome at the position the whole-genome alignment
  predicts (± 50 kb) and overlap no gene on the same strand (a UTR-level overlap of < 20 % is allowed).

**Added:**

| Genes | Class | Evidence |
|---:|---|---|
| 444 | protein-coding | transcript support, a RefSeq model at the locus, or homology plus a protein domain |
| 252 | lncRNA | EviAnn transcript assemblies |
| 21 | lncRNA candidates | transcribed, no protein evidence |

- **Not new to science.** In release 1, 314 of the 444 added protein-coding genes (71 %) were NCBI RefSeq models at
  the same locus and frame, and the v6 paper reports new genes of its own. They are absent from r1.9, not unknown.
- **Evidence is thin for many.** Most come from protein-only EviAnn models, and few are expressed in the root and
  shoot libraries used here (section 5.3).
- **IDs.** New genes are `MtrunA17c_<Chr>g<6 digits>`. A gene that was new in release 1 keeps its release-1 ID.
  `evidence/new_genes.tsv` gives each one in corrected and in original v5 coordinates.
- **ncRNA models that are protein-coding: 21.** 20 r1.9 "ncRNA" genes are overlapped by such
  a coding gene and take its model. One more was entered by hand: the locus INRAE names MtNCR211
  (`MtrunA17_Chr4g0018031`; NCR211 is the product of *DNF4*) is an ncRNA in r1.9 and in RefSeq, although its first two
  exons hold an intact 58-aa ORF with a signal peptide and four cysteines (v5 Chr4:13,134,372–13,134,634 with one
  86-nt intron; `MAEILKFVYNAILFVSLYLLVIYGDRECDTDTECQKKFPGVNAHHLWCDNGNCVSYPK`). Release 2 annotates this CDS and flags
  it: it should be confirmed against the published NCR211 peptide (Kim et al. 2015, *PNAS* 112:15238).

### 3.4 Protein-coding models without evidence of an intact protein

**What.** r1.9 calls 44,594 genes protein-coding (including organelle genes). The v6 analysis tested every model:
it aligns the closest known protein back to the locus and looks for frameshifts and premature stops, and it checks
protein coverage, transposon signals and transcript or homology support for the ORF.

**How release 2 assigns the class.** The v6 assessment is the starting point. A gene whose ORF is intact on the
corrected sequence stays protein-coding when
- the INRAE curator made the model, or the gene has a curated name;
- independent evidence says it codes: NCBI models an intact protein in the same reading frame, or a full-length
  homolog exists in at least two of soybean, chickpea and common bean (930 genes);
- a pseudogene call rested on a v6-specific base or on the gene's own protein as the reference;
- the v6 assessment was made on a different, much shorter ORF.

The audit found these rules of release 1 wrong, and they were changed:
- **Transposons.** A domain shared with host genes (the RNase H2 subunit B domain) and names such as telomerase and
  EF-Ts no longer make a gene a transposon, and a gene that RefSeq names as a host gene and that two other legumes
  have is kept (domesticated families such as HARBI1/ALP1, DAYSLEEPER and FAR1-related).
- **Organelle genes** are not assessed through their nuclear copies; they stay as in r1.9.
- **Several v6 counterparts with different classes:** a fixed order decides, not the order in which they are listed.
- **"Unsupported ORF" meant "no coding evidence", not "no transcript".** An unsupported ORF shorter than 100 aa that
  is transcribed on its own strand (INRAE's transcript evidence, the MtExpress atlas or an NCBI lncRNA model, and not
  antisense to an NCBI gene) is now a **lncRNA candidate** (2,549 genes).

For the 44,594 r1.9 protein-coding genes the outcome is:

| Class | r1.9 protein-coding genes | Meaning |
|---|---:|---|
| protein_coding | 34,959 | 32,100 with their r1.9 model, 2,792 in merged genes, 63 with the v6 model, 2 with the RefSeq model, 2 with a re-fitted CDS |
| lncRNA_candidate | 3,102 | Transcribed on its own strand, ORF under 100 aa, no evidence of coding |
| unsupported_orf | 2,488 | ORF without evidence of coding: 1,116 without any transcript evidence, 837 antisense to an NCBI gene, 535 transcribed with an ORF of 100 aa or more |
| pseudogene | 1,887 | 1,795 by the disablement test, 92 from section 3.1 |
| gene_fragment | 1,555 | Covers less than 30 % of the closest protein |
| transposable_element | 556 | Transposon domains and homologs, and not a host gene |
| removed | 47 | On the masked contigs |

- **Nothing is removed from the annotation.** The genes stay, with their exons, in the annotation and in the counting
  GTF; the class is an attribute (`gene_class`). The CDS features of pseudogenes are dropped.
- **Files.** `evidence/r1.9_coding_genes_reclassified.tsv` and
  `evidence/r1.9_coding_genes_kept_against_the_v6_assessment.tsv`; the gene table has `transcript_evidence` and
  `independent_coding_evidence` for every gene.

**How reliable the classes are.** The audit compared the release-1 classes with evidence the rules had not used
(release 2 now uses most of it, so these figures describe the starting point, not release 2):

| Class in release 1 | Genes | NCBI models an intact protein in the same frame | Coding status confirmed in a manual sample of 30 |
|---|---:|---:|---:|
| unsupported_orf | 5,273 | 191 (3.6 %) | 30 |
| pseudogene | 2,096 | 183 (8.7 %) | 27 |
| gene_fragment | 1,843 | 284 (15.4 %) | 26 |
| transposable_element | 635 | 174 (27.4 %) | 24 |
| lncRNA_candidate | 582 | 14 (2.4 %) | 29 |

NCBI's annotation of the same assembly treats about 90 % of these genes as non-coding or does not annotate them. The
class of an individual gene remains an evidence-based call, not an experimental result.

### 3.5 One transcript per gene

r1.9 has one transcript per gene by design; this is how EuGene annotations are made, not an error. Release 2 adds the
transcript-supported v6 isoforms (EviAnn `Evidence=complete` or `transcript_only`) to the matching unchanged genes
when the isoform projects cleanly, overlaps no other gene on the same strand, adds a new intron chain or extends the
3' end by ≥ 200 bp, encodes a protein ≥ 98 % identical to its v6 protein, and shares at least 30 bp of coding
sequence with the gene's own model in the same reading frame (279 candidates failed this last test).

The result is **17,753 isoforms on 8,841 r1.9 genes** (`evidence/isoforms_added.tsv`). With the
alternative transcripts of merged, replaced and new genes, 9,190 genes have more than one transcript. Some
added isoforms overlap a gene on the opposite strand, which r1.9 did not; this matters only for unstranded data.

### 3.6 Gene descriptions and transcription-factor labels

This part was done first, on the r1.9 models, and is described in `docs/METHODS.md` and the top-level `README.md`.
INRAE's published name follows a fixed priority: curated name, then a regulator class from PlantTFcat or iTAK, kinase
class or E2P2 enzyme name, then an InterPro summary. Where a regulator class and InterPro competed, the regulator
class was used.
- **Regulator classes.** 1,383 genes named after a PlantTFcat or iTAK class are not DNA-binding TFs (none of 60
  sampled in the audit). 1,094 of these names say "transcription factor <family> family": for example 494 "C2H2"
  (mostly RING and SINA E3 ligases), 295 "WD40-like" (β-propeller proteins) and 94 "Hap3/NF-YB" (78 core histones, 11
  TAFs). 214 say "transcription factor interactor and regulator" and 75 carry compound classes; those are not TF
  claims. The classes are PlantTFcat's own, and both tools are designed to classify regulators as well as TFs.
- **E2P2 enzyme names:** 726 of 8,097 are partly or not supported (e.g. "codeine 3-O-demethylase" on 31 genes).
- **Curated names:** at least 42 of 4,403 contradict the protein. 18 of the 20 "MtFIE" genes, for example, are other
  WD40 proteins. For 25 of the 42 the name comes from a published genome-wide family survey; the cause is not known.
- **Placeholder names:** 2,421 placeholder-named genes received a description. About half of these rest only on a
  PANTHER or TAIR family label and should be read as family assignments, not functions.

The corrected descriptions agree with NCBI RefSeq names for 81 % of shared loci, against 58 % for the published ones,
and the TF calls agree with PlantTFDB at 95.8 % precision and 94.5 % recall. Neither figure is an independent accuracy
measure: PlantTFDB was an input to the calls, and the reviewers saw the RefSeq names.

**Label corrections in release 2** (`evidence/label_corrections.tsv`): MtNF-YC1 to -C4 are now called TFs (a rule that
compared two domain scores had rejected them by 0–3 bits); eight TF genes with truncated models get the DAP-seq advice
"clone from the full-length model" instead of "exclude"; and 35 descriptions that the expert review of the v6 gene set
revised are carried back to the v5 genes with an identical protein.

## 4. What was not changed

MtrunA17r5.0c2 is meant to be a drop-in replacement for v5: same chromosomes, same IDs, nearly the same coordinates.
Changes that would need a new assembly were left out, and so was every base change that the evidence does not support.

### 4.1 Centromeric gaps and satellites
v5 has 22 gaps (574 kb of N). 12 of them, at 8 loci, are placeholders at the centromeres. Each locus becomes 5.4–12.9
Mb of sequence in v6, mostly the satellites that Shen et al. name CentM168 and CentM183. Filling them would move every
downstream coordinate by megabases, so the gaps are kept. Centromere work should use v6.

### 4.2 Collapsed tandem copies and the rDNA array
- **Collapsed copies:** about 1.5 Mb of v6 is near-identical extra copies of sequence that v5 holds once (NCR clusters,
  a UGT/TIR-NLR cluster at v6 chr6:47.7 Mb, DUF1645 arrays); up to 28 Mb when diverged satellite copies are counted.
- **rDNA array:** the 45S rDNA array is about 95 units in v6 (chr5:35.83–37.38 Mb) and about 1 unit in v5.
- **Genes:** genes in such extra copies were not added (section 3.3, 54 genes).

### 4.3 Unresolved differences (14,442)
These stay as in v5 because the evidence does not decide them. They are not claimed to be correct.

| Why unresolved | Insertions | Deletions | Single-base | All |
|---|---:|---:|---:|---:|
| The re-alignment check did not confirm a correction by a presence test, a class rule or the long-read rule | 268 | 14 | 166 | 448 |
| A rule would correct, but the long reads of the v6 plant do not carry the v6 haplotype at the locus (they carry the v5 haplotype, both, or a third one) | 67 | 13 | 8 | 88 |
| The independent reads speak against a change, without deciding: both haplotypes in the reads, read sets that disagree, or the v5 haplotype in the few reads there are | 297 | 12 | 50 | 359 |
| Possibly a difference between copies: v6 itself carries the v5 haplotype elsewhere, as often as v5 or more | 704 | 123 | 4,826 | 5,653 |
| In one cluster with a difference of 50 bp or more, or closer to it than it is long | 663 | 37 | 490 | 1,190 |
| High-copy sequence (more than 20 copies), where the class rules and the long-read rule are not applied | 433 | 32 | 291 | 756 |
| A rule would correct, but more than twice the expected number of long reads is placed at the locus: copies of the sequence that the assemblies hold once | 22 | 6 | 1 | 29 |
| Found only in the second alignment; independent reads and Mt4.0 do not decide and the long-read rule does not apply | 181 | 15 | 72 | 268 |
| Independent reads and Mt4.0 do not decide, and no rule applies to the class: single-base differences outside organelle-derived copies, single deletions, repeats of 2-bp units, the longest homopolymers, and differences without a clear verdict of the long reads | 2,636 | 776 | 855 | 4,267 |
| Cluster of several differences that nothing decides | 387 | 149 | 848 | 1,384 |

- **What the long reads say about them.** The long reads of the v6 plant carry the v6 haplotype at 10,602 of the
  unresolved differences (6,348 single-base differences, 3,686 insertions and 568
  deletions in v6). v6 is right about its own plant there, and each of these differences is an error of v5 or a real
  difference between the plants. They are not corrected because the class has too many real differences
  (single-base differences, repeats of 2-bp units), has too few tested members (deletions, the longest repeats), or
  because something at the site
  speaks against a change (the other rows of the table). At 3,125 unresolved differences the long reads
  give no verdict, and at 715 they do not carry the v6 haplotype.
- **Candidates of the long-read rule.** 1,480 of the unresolved differences are length differences of repeats
  that are marked `LRC`: the long reads carry the v6 length and nothing at the site speaks against it, but the
  class is one in which more than one difference in ten is real, or one that no read tests. About
  75 % are expected to be v5 errors (section 2.1, point 4).
- **Possible differences between copies.** Where v6 carries the v5 haplotype elsewhere, where a difference of 50 bp
  or more is close, and where the re-alignment check did not confirm a correction, v5 may hold one copy of a
  duplication of which v6 holds two. The v5 sequence can then be a real sequence of the genome. Deciding these needs
  accurate long reads of the v5 lineage. The PacBio RS II reads of v5 itself are the source of its errors and were
  not used.
- `evidence/differences_not_applied_v5_coordinates.vcf.gz` lists all of them, with the class of each, the share of
  v5 errors measured for that class, the verdict of the long reads (`LR`) and the candidate flag (`LRC`), and the
  per-site table gives the reason for each, so that they can be tested with other data.

### 4.4 Differences of 50 bp or more (236)
These are copy-number differences of repeat units (160 where v6 is longer, 76 where it is
shorter). Applying them would change the assembly structure.

### 4.5 The chr4/chr8 arms: v5 carries the known A17 translocation
The distal arms of chromosomes 4 and 8 are exchanged between the two assemblies (30.5 Mb, about 3,900 protein-coding
genes):
- v5 Chr4 from 46,925,617 to the end corresponds to v6 chr8 from 44,346,387;
- v5 Chr8 from 37,031,548 to the end corresponds to v6 chr4 from 52,279,218.

**v5 is right for A17.**
- A17 is known to carry a reciprocal translocation between the lower arms of chromosomes 4 and 8 relative to other
  accessions (Kamphuis et al. 2007, *New Phytol.* 174:299), and comparisons with R108 place it at these v5 coordinates
  (Kaur et al. 2021, *Int. J. Mol. Sci.* 22:4326).
- Mt4.0 has the v5 arrangement.
- The genomic reads of all six A17 read sets cross both v5 junctions and none crosses a v6 junction
  (`evidence/read_test_chr4_chr8_junctions.tsv`; exact matches of 19 probes of 41 and 61 bp tiled across each
  junction):

| Read set | v5 Chr4 junction | v5 Chr8 junction | v6 chr4 junction | v6 chr8 junction |
|---|---:|---:|---:|---:|
| HapMap HM101 (20.8×) | 7 | 229 | 0 | 0 |
| INRA Toulouse (EMS line) (24.6×) | 133 | 156 | 0 | 0 |
| INRA Toulouse (ChIP input) (13.3×) | 25 | 25 | 0 | 0 |
| Japan (6.5×) | 19 | 4 | 0 | 0 |
| JCVI (20.0×) | 193 | 183 | 0 | 0 |
| Lanzhou (Hi-C library) (315.7×) | 5,057 | 923 | 0 | 0 |

  (Probe matches; a read can match several of the tiled probes. The HM101 reads barely cover the Chr4 junction and do
  not cover the sequence 300 bp to its right at all.)

v6 has the arrangement of accessions without the translocation, and both of its chromosomes are single contigs there.
Either the plant that was sequenced for v6 lacks the A17 translocation, or v6 is mis-joined at both points.
The long reads of the v6 plant decide between the two. In the first third of the HiFi reads (31-fold coverage) every probe across the v6 chr4 junction is matched by 19–20 reads and every probe across the v6 chr8 junction by 20–28 reads (control windows of the same lengths: 27 reads, median), and no read matches a probe across a v5 junction (`results/v5c2/long_read_test/chr4_chr8_junction_probe_counts.tsv` in the repository). So v6 is not mis-joined: the plant that was sequenced for v6 has the arrangement without the translocation. In this it differs from the plant of v5, from Mt4.0 and from all the Illumina read sets, although its sequence is otherwise that of A17. R108, which the same project sequenced, has the arrangement without the translocation as well, so it was checked that these are not R108 reads: none of the 19 probes across the v6 chr4 junction occurs in an independent R108 assembly or in the R108 reads of the project (6 of the 19 across the chr8 junction do), while the reads used here match every one of them; and v5 and v6 differ no more often next to the junctions (106 differences per Mb within 500 kb) than on the two chromosomes as a whole (115 per Mb), so no foreign segment lies there (`evidence/long_read_test_genotype_check_junction_probes.tsv`). MtrunA17r5.0c2 keeps the v5 arrangement.

## 5. Validation

### 5.1 The corrected genome

- **Every correction is in the genome, and nothing else.** The corrected genome is exactly the published v5 plus
  `evidence/corrections_v5_coordinates.vcf.gz` plus the masking BED: an independent rebuild from these three files
  gives all 42 sequences identical (`evidence/validation_rebuild.tsv`).
- **Haplotypes.** The allele probes were counted in the corrected genome itself: all 32,741 clusters in
  which every difference was corrected carry the v6 haplotype, and all 11,546 clusters that were kept carry
  the v5 haplotype (`evidence/validation_corrected_haplotypes.tsv`).
- **Coordinate map and chain files.** 412,387 positions were mapped from v5 to the corrected genome and back,
  including both sides of every 20th insertion or deletion: every base is identical (or the corrected base), the
  back-mapping returns the position, the chain file gives the same position, and deleted bases have no image
  (`evidence/validation_coordinate_map.tsv`).
- **The VCF** is sorted, compressed with bgzip and indexed with tabix; it was read back with htslib
  (36,146 records; corrections whose ranges touch are merged into one record).

### 5.2 Re-alignment of v6 to the corrected genome

v6 was aligned to the final genome exactly as to v5. (The re-alignment check of section 2.1 used the same kind of
alignment against the first-pass genome; this one is the validation of the final genome.)

**All confidently aligned sequence** (primary alignments with MAPQ 60 and divergence under 2 %, over sequence that
exactly one alignment covers; `evidence/validation_realignment_all_blocks.tsv`):

| Difference | v6 vs published v5 | v6 vs MtrunA17r5.0c2 |
|---|---:|---:|
| Insertions in v6, 1 bp | 30,409 | 2,399 |
| Insertions in v6, 2–49 bp | 8,277 | 3,873 |
| Deletions in v6, 1 bp | 1,066 | 600 |
| Deletions in v6, 2–49 bp | 1,069 | 796 |
| Single-base | 9,360 | 8,311 |
| 50 bp or more | 209 | 233 |
| **Total** | **50,390** | **16,212** |
| Per Mb of aligned sequence | 118.5 | 38.1 |

**The strict blocks only** (divergence under 0.1 %; `evidence/validation_realignment.tsv`):

| Difference class | v6 vs published v5 | v6 vs MtrunA17r5.0c2 |
|---|---:|---:|
| Insertions in v6, 1–49 bp | 37,408 | 5,651 |
| Deletions in v6, 1–49 bp | 2,012 | 1,302 |
| Single-base, organelle-derived copies | 845 | 183 |
| Single-base, elsewhere | 5,661 | 4,822 |
| 50 bp or more | 177 | 187 |
| **Total** | **46,103** | **12,145** |

Of the 12,145 remaining differences, 11,737 are differences that were examined and kept (or lie
within 60 bp of one), 398 lie in sequence that passes the strict filter only now, and 10 are
changes of the alignment path. The counts differ from section 2 because the strict blocks are not the same in the two
alignments.

### 5.3 RNA-seq on v5 and on the corrected genome

The same 7 RNA-seq libraries (PRJNA554677, 3 M read pairs each) were mapped to v5 with the r1.9 counting GTF and to
the corrected genome with its counting GTF, with identical settings: minimap2 splice:sr, then featureCounts with
`-s 2 -Q 10` (`evidence/validation_rnaseq.tsv`).

| Mean over 7 libraries | v5 + r1.9 | MtrunA17r5.0c2 |
|---|---:|---:|
| Read pairs mapped | 99.23 % | 99.23 % |
| Mapped with MAPQ ≥ 10 | 96.43 % | 96.54 % |
| **Assigned to a gene** | 87.15 % | 87.64 % |
| In no gene | 9.06 % | 8.71 % |
| Ambiguous (exons of two genes) | 0.55 % | 0.52 % |
| Mitochondrial pairs with MAPQ ≥ 10 | 650 | 642 |

Per-gene counts in the 6 root libraries were compared with the r1.9 counts summed into the genes of this release
through the ID map, for expressed genes (mean CPM ≥ 1 on either genome; `evidence/validation_rnaseq_genes.tsv`):

| Gene group | Genes | Median log2(corrected / v5) | > 1.5-fold | > 2-fold |
|---|---:|---:|---:|---:|
| Model unchanged | 8,422 | -0.007 | 0.13 % | 0.07 % |
| Isoforms added | 7,209 | -0.006 | 0.22 % | 0.10 % |
| Merged split gene | 290 | +0.017 | 1.72 % | 1.03 % |
| Model replaced | 29 | -0.007 | 10.34 % | 6.90 % |
| Other change (reclassified, re-fitted and others) | 510 | -0.006 | 0.20 % | 0.20 % |

- **Per-gene counts:** Pearson r of log2(CPM + 1) over all expressed genes is 0.9966.
- **New genes:** 35 of the 717 are expressed in roots (mean CPM ≥ 1). Together they take
  0.113 % of the assigned reads.
- **Differential expression** (root 48 h vs 0 h, pydeseq2 0.5.4, padj < 0.05 and |log2FC| ≥ 1): 1,016 genes on
  v5 (r1.9 counts summed into the genes of this release) and 1,009 on the corrected genome,
  997 of them shared. The log2 fold changes of shared genes correlate at r = 0.9999.

So for gene-level RNA-seq, the corrected genome behaves like v5 with slightly more reads assigned. This comparison
sums the r1.9 counts into the merged genes, so it cannot test whether a merge is right.

### 5.4 Structural checks

`pipeline/v5c/C9b_check_bundle.py` checks the files of the bundle with parsers of its own
(`evidence/validation_structure.tsv`; 47 checks, none failed):
- **Genome:** 42 sequences as in the chromosome sizes; the 10 masked contigs are all N.
- **GFF3:** unique IDs; every gene has a transcript and every transcript an exon; children lie on the parent's sequence
  and strand and inside its span; exons do not overlap; CDS lies inside exons; nothing lies on a masked contig.
- **CDS:** every CDS of a protein-coding gene that this work changed or added has a length that is a multiple of 3 and
  no internal stop codon; the 52,898 proteins in the bundle have no internal stop codon. Models without ATG
  start / without stop codon: 6 / 3 (partial models published so in r1.9).
- **Introns:** INRAE r1.9 transcripts 135612 canonical (99.99 %); transcripts from v6 or RefSeq models 130592 canonical (99.97 %).
- **GTFs:** the five GTFs pass the structural check; the counting GTF is the complete GTF minus the listed exclusions.
- **Tables:** the gene table, the two ID maps and tx2gene are complete and consistent with the GFF3.
- **Original coordinates:** the same genes and transcripts; every transcript has exons; every CDS kept from a v6 or
  RefSeq model translates on the published genome (186 transcripts whose CDS spans a corrected
  insertion or deletion have no CDS there).
- **Mapping back through the corrections:** 345,347 of the 345,453 r1.9 exon and CDS features map back
  exactly. The other 106 end inside a homopolymer or tandem repeat in which a base was inserted or deleted;
  they keep their length and sequence (`evidence/validation_backmap.tsv`).
- **VCFs:** sorted, REF matches the published genome, the records of the corrections do not overlap, tabix queries
  work.
- **Checksums:** `md5sums.txt` verifies.

## 6. Where to find each record

Files in the bundle (`MtrunA17r5.0c2_bundle/`); all evidence tables use **original v5 coordinates** unless a column says
otherwise.

| Record | File |
|---|---|
| Every v5/v6 difference: coordinates in both genomes, context, read counts, Mt4.0 allele, decision, evidence, reason, release-1 decision | `evidence/v5_v6_differences_with_evidence_and_decisions.tsv.gz` |
| The applied corrections as a VCF (bgzip + tabix; `EVID` = evidence, `SLOTR` = rightmost equivalent position) | `evidence/corrections_v5_coordinates.vcf.gz` |
| The differences that were not applied, as a VCF (`WHY`, class, class support, `LR` = verdict of the long reads, `LRC` = candidate of the long-read rule) | `evidence/differences_not_applied_v5_coordinates.vcf.gz` |
| Insertions and deletions exactly as written into the genome (the coordinate map) | `evidence/coordinate_changing_edits.tsv.gz` |
| Counts per decision, evidence and type; changes from release 1 | `evidence/corrections_summary.tsv` |
| Support of every class rule and of the long-read rule | `evidence/class_rule_support.tsv`, `evidence/long_read_rule_support.tsv` |
| Long-read test: the read file, summary, verdict and read counts per cluster, every allele seen with its reads, control repeats, the targets (anchors and alleles in v6 coordinates) | `evidence/long_read_test_read_file.tsv`, `long_read_test_summary.txt`, `long_read_test_per_probe_cluster.tsv.gz`, `long_read_test_alleles.tsv.gz`, `long_read_test_control_repeats.tsv`, `long_read_test_targets.tsv.gz` |
| Long-read test: the reads are those of A17 and not of R108 (control windows and junction probes against an R108 assembly and the R108 reads) | `evidence/long_read_test_genotype_check.tsv`, `evidence/long_read_test_genotype_check_junction_probes.tsv` |
| The re-alignment check: rates per rule, and the corrections it withdrew | `evidence/realignment_check_by_rule.tsv`, `evidence/corrections_withdrawn_by_realignment_check.tsv` |
| Direction of insertions and deletions by repeat context | `evidence/insertion_deletion_direction_by_context.tsv` |
| Read test: read files, summary per read set, counts and calls per cluster, junction reads | `evidence/read_test_read_sets.tsv`, `read_test_summary.txt`, `read_test_per_probe_cluster.tsv.gz`, `read_test_chr4_chr8_junctions.tsv` |
| RNA-seq votes at exonic differences (two methods; release 1) | `evidence/rnaseq_votes_exact_reads.tsv`, `evidence/rnaseq_votes_unique_probes.tsv` |
| Redundancy of each unplaced contig | `evidence/unplaced_contig_redundancy.tsv`, `genome/masked_redundant_contigs.bed` |
| r1.9 CDS changed by the corrections, with the corrections inside each CDS and both proteins | `evidence/r1.9_cds_changed_by_corrections.tsv` |
| r1.9 introns at corrections | `evidence/r1.9_introns_at_corrections.tsv` |
| Merged split genes with their evidence tier; the audit of the release-1 merges | `evidence/split_genes_merged.tsv`, `evidence/audit_of_release1_merges.tsv` |
| Replaced models; re-fitted CDS and every candidate | `evidence/models_replaced.tsv`, `evidence/models_cds_refitted.tsv`, `evidence/models_cds_refit_candidates.tsv` |
| New genes (corrected and original v5 coordinates) | `evidence/new_genes.tsv` |
| ncRNA genes re-annotated as coding | `evidence/ncrna_reannotated_as_coding.tsv` |
| Reclassified r1.9 coding genes; genes kept against the v6 assessment | `evidence/r1.9_coding_genes_reclassified.tsv`, `evidence/r1.9_coding_genes_kept_against_the_v6_assessment.tsv` |
| Independent evidence per r1.9 gene; curator-made models; label corrections | `evidence/r1.9_independent_evidence_per_gene.tsv.gz`, `evidence/inrae_curator_models.tsv`, `evidence/label_corrections.tsv` |
| Removed or merged r1.9 genes | `evidence/r1.9_genes_removed_or_merged.tsv` |
| Isoforms added | `evidence/isoforms_added.tsv` |
| Every annotation decision, accepted or rejected | `evidence/annotation_decisions.tsv.gz` |
| Fate of every r1.9 gene; fate of every release-1 gene | `tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv`, `tables/id_map_release1_to_MtrunA17r5.0c2.tsv` |
| Validation | `evidence/validation_*.tsv` |
| Coordinate conversion | `genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz`, the reverse chain, and `genome/MtrunA17r5.0c_release1_to_MtrunA17r5.0c2.chain.gz` |
| Length of every sequence before and after correction | `genome/per_sequence_lengths.tsv` |

In the repository:

| Record | Location |
|---|---|
| The same evidence files, the annotation (GFF3 on the corrected and on the published coordinates), the gene table, the ID maps and the chain files | `results/v5c2/` |
| The probe sequences and the probe counts of every read file and of the three assemblies | `results/v5c2/read_test/` |
| The result of the long-read test (to rebuild without the 21-GB download) | `results/v5c2/long_read_test/` |
| The audit of release 1: verdict for each conclusion, methods, findings, and what release 2 changed | `docs/AUDIT_REPORT.md`, `results/audit/` |
| Release 1 as delivered | `results/v5c/` |
| The v5 vs v6 comparison | `results/v5_vs_v6/evidence_dossier.md`, `docs/V5_VS_V6.md` |
| The pipeline that builds release 2 | `pipeline/v5c/` (`run_v5c.sh` and its `README.md`) |
| The audit code, including the probe builder and counter of the read test | `pipeline/audit/` |
| Description and TF review, and the v6 annotation | `docs/METHODS.md`, `docs/T2T_METHODS.md`, `results/`, `results/t2t/` |

## 7. Data, methods and reproduction

**Inputs.**

| Data | Source |
|---|---|
| v5 genome | `MtrunA17r5.0-20161119-ANR.genome.fasta` (MD5 7c9ab10b153919cf5cd769f781cc6eb5), with the INRAE r1.9 annotation |
| v6 genome | A17 T2T v6.0 (figshare doi:10.6084/m9.figshare.29665022, v3, file 56630870), with the EviAnn annotation from the same record (section 3) |
| Genomic reads (Illumina) | SRR1028837, SRR8468999, SRR6687522, SRR6687532, SRR6687534, SRR6687523, DRR030129, SRR965430, SRR20307482 (ENA FASTQ; `pipeline/v5c/reads/read_files.tsv` gives the files and how much of each was read) |
| Long reads of the v6 plant | PacBio HiFi (Revio), GSA CRA027262 run CRR1954560 (the A17 run of the project), BioProject PRJCA042220 (`pipeline/v5c/hifi/hifi_files.tsv`) |
| R108, only as a control of which reads were used | Assembly R108 v1.0 (GCA_002024945.1, National Center for Genome Resources, 2017); the first 2 GB of the project's R108 HiFi run CRR1954568 |
| Mt4.0 | GCF_000219495.3 |
| RNA-seq | PRJNA554677: A17 roots 0 h and 48 h after *S. meliloti* inoculation (3 each) and one shoot library; first 3 M read pairs each |
| Protein references | NCBI RefSeq GCF_003473485.1-RS_2025_04, UniProtKB/Swiss-Prot 2026_03, Pfam 38.2, InterPro 110, PANTHER 19.0 |
| Audit | INRAE MtExpress V3 atlas; UniProt proteomes of soybean, chickpea and common bean; BUSCO embryophyta_odb10 |

**Tools.** minimap2 2.30, Liftoff 1.6.3.2, miniprot 0.18, gffread 0.12.7, subread featureCounts 2.0.8, pydeseq2 0.5.4,
htslib (pysam 0.24) for the VCF; the probe counter is `pipeline/audit/read_test/probecount.c` and the scanner of the
long reads `pipeline/v5c/hifi/hifiscan.c`.

**Pipeline.** `pipeline/v5c/run_v5c.sh` runs every step; `pipeline/v5c/README.md` describes each step and its outputs.
The probe counts of every read file are stored in `results/v5c2/read_test/` and the result of the long-read test in
`results/v5c2/long_read_test/`, so the decisions can be reproduced without downloading the reads. The numbers of the v5-versus-v6 comparison come from `pipeline/compare_v5_v6/`; the
audit numbers come from `pipeline/audit/`.

## 8. Limitations

- **What the reads can reach.** An exact-probe test with 76- to 150-bp reads decides sites in unique sequence that a
  read can span, and in a repeat only where enough reads span it. It does not reach the longest repeats (30 units
  and more) or multi-copy sequence. There the decision
  rests on Mt4.0, on the long reads of the v6 plant with the long-read rule, or is not made: 14,442
  differences are unresolved.
- **Class rules.** 2,177 corrections (6 %) have no independent evidence of their own: they
  belong to classes in which 97–100 % of the tested members are v5 errors, so a few per hundred of them may be wrong.
  The long reads of the v6 plant carry the v6 haplotype at nearly all of them.
- **The long-read rule.** 967 corrections (3 %) rest on the long reads of the v6 plant
  and on the error rate of their class. The long reads show what the v6 plant carries, so every one of these
  corrections makes v5 identical to the v6 plant at that site. About 3 of the
  223 sites (1 %) are expected to be real differences between the plants.
  The rule is applied only to classes that the independent reads test and in which at least nine in ten tested
  differences are v5 errors; the tested members are the ones a short read can span, in unique sequence, so for
  clusters too long for a short-read probe and for sites in multi-copy sequence the measured rate is assumed to
  hold. Repeats of 2-bp units and the longest homopolymers are left unresolved for that reason (1,480 candidates
  at which the long reads carry the v6 length), although most of them are probably v5 errors.
- **Mt4.0 as evidence.** 3,997 corrections rest on Mt4.0 agreeing with v6. Two assemblies made with different
  technologies agree there against v5; where the reads could test this, they confirm it in 99.8 % of cases.
  1,551 of these corrections lie where exact probes are not unique or too long, and use the Mt4.0 copy that
  unique sequence places at the locus; Mt4.0 collapses some repeats, so a placed copy can stand for several copies
  (the reads confirm 99.2 % of such alleles where they can test them).
- **Corrections in multi-copy sequence** (442 + 3,642 corrections by the two presence tests) rest on the
  presence or absence of a haplotype in the reads and on the alignment of v6 placing it. They are made only where
  v5 holds more copies of its haplotype than v6, or where the v5 haplotype is absent from the reads, and only when
  the re-alignment confirms them. A confirmed placement can still be wrong.
- **Plant lines.** The six read sets, v5 and v6 come from different seed stocks of A17. The read sets
  agree at all but 35 of 14,727 clusters called by two or more of them, so differences between
  those stocks are rare at these sites, but a site decided by one read set alone could be a difference between
  stocks. 9,653 clusters are decided by the Hi-C read set alone, which is by far the deepest: one seed
  stock and one library. The v6 plant is further away: at 470 clusters it carries a haplotype that none of the read sets
  carries (section 2.1, point 4).
- **Annotation evidence.** The gene-model changes rest on EviAnn models of v6, most of them protein projections, on
  RefSeq models, and on rules whose measured error rates are given in section 3. The class of an individual gene is
  an evidence-based call, not an experimental result. Merges and classes at tandem clusters are the least reliable
  part.
- **Reviewed once, not re-audited.** Release 1 was audited by six independent reviewers. Release 2 implements their
  findings and was then reviewed by two independent AI reviewers (sequence corrections; annotation), who reproduced
  the genome, the decisions and the tables with their own code. They found rule weaknesses and wrong outcomes, which
  were fixed (`AUDIT_REPORT.md` section 9.5). The fixes, and everything that this build adds (the long-read test, the
  long-read rule, the Mt4.0 copies placed at a locus, the fifth read set, the merge of pieces under one v6 model),
  were checked by the validation steps of section 5, not by a further review, and the documents were not reviewed
  independently.
- **Who did the work.** Analysis, review and audit were done by AI systems. Treat the rationales as checkable expert
  opinion.

## 9. From release 1 to release 2

`docs/AUDIT_REPORT.md` section 9 lists each audit finding and what release 2 does about it. In short:

**Sequence.**

| | Sites |
|---|---:|
| Corrections of release 1 | 37,790 (36,955 insertions, 835 single-base) |
| … confirmed by reads, Mt4.0, a validated class rule or the long-read rule, and kept | 32,353 |
| … withdrawn because the independent reads carry the v5 sequence | 349 |
| … withdrawn because Mt4.0 carries the v5 sequence | 321 |
| … withdrawn because the long reads of the v6 plant carry the v5 sequence (errors of v6) | 31 |
| … withdrawn because the evidence does not decide them | 4,736 |
| New corrections among the differences that release 1 kept | 2,347 (1,390 single-base, 720 deletions, 237 insertions) |
| New corrections from the second alignment | 1,698 (957 insertions, 689 single-base, 52 deletions) |
| **Corrections of release 2** | **36,398** |

**Annotation.** Of the 51,768 genes of release 1, 47,871 are the same gene with the same class and
description. 2,532 unsupported ORFs became lncRNA candidates, 1,001 genes went back to
protein-coding, and 64 lost it (their v6 counterparts disagree and the fixed order now decides, or a
new correction breaks the reading frame). 147 merges are undone and 56 release-1 gene IDs no
longer exist as genes (merged into another gene, or not projected); 171 genes of release 2 were not genes
of release 1 (the pieces of undone merges, and new merges). `tables/id_map_release1_to_MtrunA17r5.0c2.tsv` has every gene.

**Files.** The VCF is sorted, bgzip-compressed and indexed. The annotation on original v5 coordinates has exon
features for every transcript and leaves out a CDS that cannot be translated there. `r19_biotype` is right for the
re-annotated ncRNA genes. The coordinates of the two releases differ; `genome/` holds a chain file from release 1 and
`tables/` a gene map.

## 10. From the second build of release 2 to this one

The second build (12 November 2026) left many length differences of repeats to rules, or unresolved, because no
read tested the site. This build adds a sixth read set, the reads of a Hi-C library of A17 at 316-fold, to
decide such sites one by one, and the model of read slippage in tandem repeats that reads of this depth require
(section 2.1, point 1). Every difference between v5 and v6, by its decision in the second build (rows) and in this
one (columns):

| Second build | Differences | Corrected: reads | Corrected: Mt4.0 | Corrected: class rule | Corrected: long-read rule | Kept: reads | Kept: Mt4.0 | Kept: long reads | Unresolved: candidate | Unresolved: other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Corrected: reads | 22,017 | 21,931 | 28 | 26 | – | 3 | – | – | 3 | 26 |
| Corrected: Mt4.0 | 9,302 | 5,314 | 3,904 | – | – | 34 | – | – | – | 50 |
| Corrected: class rule | 2,677 | 796 | – | 1,800 | – | 27 | – | – | – | 54 |
| Corrected: long-read rule | 1,733 | 424 | – | 1 | 931 | 26 | – | – | 98 | 253 |
| Kept: reads | 388 | 1 | 1 | – | – | 367 | – | – | 1 | 18 |
| Kept: Mt4.0 | 764 | 47 | – | – | – | 63 | 643 | – | – | 11 |
| Kept: long reads | 52 | – | – | – | – | 1 | – | 50 | – | 1 |
| Unresolved: candidate | 1,950 | 263 | – | 136 | – | 38 | – | – | 1,364 | 149 |
| Unresolved: other | 13,611 | 481 | 64 | 214 | 36 | 152 | 14 | – | 14 | 12,636 |
| **This build** | 52,494 | **29,257** | **3,997** | **2,177** | **967** | **711** | **657** | **50** | **1,480** | **13,198** |

- **The long-read rule of the second build** had corrected 1,733 differences at 675 sites,
  with the statement that about 35 of the sites were expected to be real differences between the plants. The
  reads now decide 289 of these sites: 266 carry the v6 haplotype and
  stay corrected, on the reads; 23 carry the v5 haplotype (8.0 %)
  and are v5 again. 218 sites are still corrected by a rule. 168 are
  unresolved again, because their class no longer passes: with more tested members, the repeats of 2-bp units of
  3–19 copies are at 85.0 % v5 errors, under the 90 % required (of the 363 such repeats that
  the second build corrected by the rule, 213 are now corrected on the reads at the site,
  21 are kept on the reads and 129 are unresolved), and so are the clusters of
  single-base differences of the second alignment.
- **The candidates of the second build** (1,950). The reads decide 301: v6 at
  263 and v5 at 38 (12.6 %).
  136 long homopolymers are corrected by the class rule, which the reads now validate for runs of
  20–29 bp. 1,513 are still unresolved.
- **Corrections on Mt4.0 and by class rules.** The reads now decide 5,348 of the 9,302
  differences that the second build corrected on Mt4.0: they carry the v6 haplotype at 5,314 and the
  v5 haplotype at 34 (0.6 %). Of the 2,677 corrected by a class rule
  they decide 823: v6 at 796, v5 at 27 (3.3 %).
- **In total**, 574 corrections of the second build are withdrawn and 1,243 differences
  that it kept are corrected. The coordinates of the two builds differ: do not mix their files.

