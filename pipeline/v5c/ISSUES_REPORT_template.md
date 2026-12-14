# Issues in the *Medicago truncatula* A17 reference MtrunA17r5.0-ANR (v5) and its r1.9 annotation, and how {{name}} handles them

This report lists the problems found in the published A17 v5 genome (Pecrix et al. 2018, *Nat. Plants* 4:1017; INRAE
annotation r1.9). For each problem it gives the evidence, how it was detected, its scale and what the corrected release
**{{name}}** (release 2, built {{build_date}}) does about it.

- **Release 2 replaces release 1** (MtrunA17r5.0c of 2026-10-22). Release 1 corrected whole classes of differences
  between v5 and the telomere-to-telomere assembly v6.0. An audit (`docs/AUDIT_REPORT.md`) then tested its conclusions
  with data that had not been used before. It confirmed the main findings and found errors in release 1. In release 2
  every base change rests on reads or on a second assembly, and on rules whose error rate was measured with reads that
  are independent of v5 and v6 (section 2.1). The annotation rules that the audit found wrong were changed. Section 9
  lists what differs between the two releases.
- **This build replaces the first build of release 2** (made on 12 November 2026 without the long-read test). It adds
  two sources of evidence, the PacBio HiFi reads of the plant that was sequenced for v6 and a read set from the
  laboratory that built v5. With them {{n_c_hifi}} differences are corrected by a new rule, the long-read rule
  (section 2.1, point 4), and {{n_c_M2}} on the Mt4.0 copy that unique sequence places at a locus (point 2). The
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
- **Illumina reads of {{n_read_sets}} other A17 read sets**, from {{n_labs}} laboratories. {{v5_lab_text}}
  They decide, site by site, which assembly is right.
- **The Mt4.0 assembly and the NCBI RefSeq annotation of v5**, both independent of v5's errors and of v6.
- **The PacBio HiFi reads of the plant that was sequenced for v6** ({{lr_cov}}-fold coverage). They show what that
  plant carries at each difference. This separates three things that a comparison of two assemblies cannot separate:
  errors of the v6 assembly, real differences between the v6 plant and the other A17 plants, and errors of v5. They
  are used to correct v5 only in classes of differences in which, where independent reads decide, at least 90 % are
  errors of v5 (the long-read rule).

| # | Issue | Scale in v5 / r1.9 | Evidence | In {{name}} |
|---|---|---|---|---|
| 1 | Bases missing from homopolymers and short tandem repeats | {{n_ins_small}} places where v6 is 1–49 bp longer | The reads carry the longer sequence at {{ins1_reads_pct}} % of the {{ins1_reads_n}} sites they decide in the first alignment; Mt4.0 and NCBI's frameshift repairs agree | **{{n_ins}} corrected** ({{ins_bp}} bp): {{n_ins_c_reads}} on independent reads, {{n_ins_c_mt4}} on Mt4.0, {{n_ins_c_rule}} by validated class rules, {{n_ins_c_hifi}} by the long-read rule. {{n_ins_kept_ev}} kept on evidence, {{n_ins_unres}} unresolved |
| 2 | Extra bases | {{n_del_small}} places where v6 is 1–49 bp shorter | The reads carry the shorter sequence at {{del_reads_pct}} % of the sites they decide | **{{n_del}} corrected** ({{del_bp}} bp). {{n_del_kept_ev}} kept on evidence, {{n_del_unres}} unresolved |
| 3 | Nuclear organelle-derived copies carrying the organelle sequence | {{n_org}} single-base differences | v5 has the organelle base at 834 of 841 sites; the reads decide {{org_reads_n}} sites, {{org_reads_v6}} of them for v6 | **{{n_org_corr}} corrected** |
| 4 | Other single-base errors, mostly where a similar copy exists elsewhere | {{n_else}} single-base differences | The reads decide {{else_reads_n}} sites, {{else_reads_v6}} of them for v6 | **{{n_else_corr}} corrected**. {{n_else_kept_ev}} kept on evidence, {{else_unres}} unresolved (mostly multi-copy sequence) |
| 5 | Unplaced contigs that duplicate chromosome sequence | 10 of 32 `Chr0` contigs (276 kb, {{n_masked_genes}} genes) | Each is a second, lower-quality copy of one chromosome locus | **Hard-masked**; genes removed and linked to the chromosome copy |
| 6 | Gene models fitted around sequence errors | {{n_disrupted}} r1.9 coding sequences lose their reading frame on the corrected sequence | CDS re-translated; NCBI's models repair some of the same frameshifts | {{n_dis_v6}} replaced by the v6 model, {{n_dis_refseq}} by the RefSeq model, {{n_dis_refit}} re-fitted, {{n_dis_merged}} merged with a neighbour, {{n_dis_pseudo}} kept as pseudogenes with a flag |
| 7 | Split genes | {{n_merged_pieces}} r1.9 models are pieces of {{n_merged_genes}} genes | v6 models, RefSeq, Mt4.0, homologs across the join, RNA-seq across the join | **Merged**, each with its evidence tier. The merges the audit found false are not made |
| 8 | Genes absent from r1.9 | {{n_new}} added; {{n_reannot}} "ncRNA" models are protein-coding | v6-only models with transcript, RefSeq or homology + domain evidence | **Added** ({{n_new_pc}} protein-coding, {{n_new_lnc_all}} lncRNA and candidates) |
| 9 | Protein-coding models without evidence of an intact protein | {{n_r19_noncoding}} of the {{n_r19_pc}} r1.9 protein-coding models | Disablement test against the closest protein; fragment, transposon and support rules; overruled by independent coding evidence | **Reclassified, kept** in the annotation |
| 10 | One transcript per gene (a property of the annotation, not an error) | 52,689 genes, 52,689 transcripts | Transcript-supported v6 isoforms | **{{n_iso_added}} isoforms added** to {{n_iso_r19_genes}} genes |
| 11 | Gene descriptions and TF labels | e.g. 1,383 genes with a regulator label from PlantTFcat or iTAK are not DNA-binding TFs | Independent evidence per protein and expert review | **Corrected** (earlier part of this project) |

{{name}} keeps the v5 assembly structure and the v5 gene IDs.
- Chromosome and contig names are unchanged.
- Coordinates shift by at most {{chr_max_kb}} kb per chromosome. Chain files convert in both directions.
- {{n_unchanged}} r1.9 genes are unchanged (model, ID and class). Every other r1.9 gene has a recorded fate.

## 2. Sequence issues

### 2.1 How the differences were found and decided

**Finding the differences.** v6 was aligned to v5 twice (minimap2 2.30 `-cx asm5 --cs`, v6 split into 1-Mb chunks).
- **First alignment, to the published v5** (`pipeline/compare_v5_v6/run_aln.sh`). Only confident one-to-one blocks were
  used: primary alignments with MAPQ 60 and per-base divergence under 0.1 %, over v5 sequence covered by exactly one
  such block. They cover 423 Mb of v5 and hold **{{n_first}} differences**: {{n_first_ins}} insertions in v6 relative
  to v5, {{n_first_del}} deletions in v6 and {{n_first_snv}} single-base differences. That is one difference per 9.2 kb.
- **Second alignment, to the genome after the first round of corrections** (the release-1 genome, with the redundant
  contigs masked). Sequence that was ambiguous or too divergent for the strict blocks now aligns uniquely. Every
  difference in primary MAPQ-60 alignments with divergence under 2 %, over sequence covered once and at least 60 bp
  from a first-round difference, was mapped back to v5 coordinates: **{{n_ext}} further differences** ({{n_ext_ins}}
  insertions, {{n_ext_del}} deletions, {{n_ext_snv}} single-base differences; `pipeline/v5c/C1b_extended_candidates.py`).

The coordinate convention was verified for all first-round differences in both genomes.

**Deciding each difference.** Differences closer together than 20 bp form a cluster ({{n_clusters}} clusters) and are
decided together. The order of the evidence is fixed (`pipeline/v5c/C2_select.py`):

1. **Reads.** For each cluster, two exact probes were built: the v5 haplotype and the v6 haplotype over the full range
   of equivalent placements, plus 20 bp on each side. The probes were counted in the raw reads of {{n_read_sets}} A17
   read sets that were not used to assemble v5 or v6. {{v5_lab_text}} Nothing is aligned, so no aligner can favour one
   assembly.

   | Read set | Accession | Reads used | Coverage |
   |---|---|---:|---:|
{{table_read_sets}}

{{hic_text}}
   - **Both probes unique to their assembly** (the direct comparison). A read set calls a cluster when it has at
     least 4 reads and at least 80 % of them carry one haplotype. For single 1-bp differences in homopolymers of 4 to
     24 bp the call is a likelihood ratio instead: the rate at which reads are themselves one base short or long is
     measured, per read set and run length, on control homopolymers on which v5 and v6 agree.{{slip_text}} The cluster is corrected
     when at least one read set calls the v6 haplotype, none calls the v5 haplotype and the pooled reads agree
     ({{n_c_R}} differences). Where the reads carry both haplotypes in numbers that read errors do not explain, or
     the read sets call different haplotypes, nothing is changed and no weaker evidence is used. One exception:
     where most of the reads carry the v6 haplotype and both Mt4.0 and the long reads of the v6 plant carry it at
     the site, the cluster is corrected ({{n_c_M_mixed}} differences; their reason in the table says so).
   - **The v5 probe is not unique** (its sequence also occurs elsewhere). The v6 haplotype is tested for presence at
     the depth expected from control windows. If it is present, v5 is corrected, but only where v5 holds more copies
     of the v5 haplotype than v6 does. The extra copy is then this locus: v5 carries here the sequence of another
     copy, or of the organelle genome (section 2.4). Where v6 holds as many copies or more, the two assemblies differ
     in the number of copies of a duplication, and the difference may be one between copies: v5 is kept. The rule is
     also not applied in high-copy repeats (more than 20 copies), in homopolymers of 8 bp or more, or close to a
     difference of 50 bp or more ({{n_c_R2}} differences corrected).
   - **The v6 probe is not unique.** The v5 haplotype is tested for presence. If no read carries it where 8 or more
     are expected, while the v6 haplotype is seen in the reads, v5 is wrong and is corrected ({{n_c_R3}}
     differences).
   - The read sets agree with each other: of {{rs_multi}} clusters called by two or more read sets, {{rs_agree}} get
     the same call.
2. **Mt4.0**, the earlier A17 assembly (Sanger BAC, 454 and Illumina), where the reads do not decide: it is searched
   for the same probes. Its reliability was measured on the clusters that the reads decide as well:
   - where Mt4.0 carries the v6 haplotype, the reads agree at {{mt6_agree}} of {{mt6_n}} clusters ({{mt6_pct}} %);
   - where Mt4.0 carries the v5 haplotype, the reads agree at {{mt5_agree}} of {{mt5_n}} sites ({{mt5_pct}} %), with
     one exception: where v6 has one more base in a homopolymer of 8 bp or more, Mt4.0 has the short v5 length at
     {{mt5x_n}} read-decided sites, and the reads show {{mt5x_err}} of them to be v5 errors ({{mt5x_pct_8}} % in runs
     of 8–11 bp, {{mt5x_pct_12}} % in runs of 12–19 bp). Mt4.0 under-calls long homopolymers as v5 does, so there its
     agreement with v5 is not used.
   - **Where the probes cannot be used** (a probe is not unique, or the haplotypes are too long for a probe pair) the
     Mt4.0 allele is read between the two anchors of the long-read test (point 4), in the one Mt4.0 copy that unique
     sequence places at the locus (`pipeline/v5c/hifi/H3_mt4_check.py`;
     `evidence/mt4_alleles_of_the_placed_copies.tsv.gz`). Where independent reads decide the same clusters, they
     agree with a v6 allele in the placed copy at {{mx6_r6}} of {{mx6_n}} clusters ({{mx6_pct}} %), and at
     {{mx6m_r6}} of {{mx6m_n}} in sequence where a probe is not unique. **{{n_c_M2}} differences are corrected on
     this evidence**, unless the long reads of the v6 plant speak against it or the site is close to a difference of
     50 bp or more, and only when the re-alignment check confirms the correction (point 6). {{n_k_M2}} differences are
     kept because the placed copy carries the v5 allele (not in homopolymers of 8 bp or more, as above).
3. **Class rules**, for first-round differences that neither decides. A class is a repeat context ("v6 has one more
   base in a homopolymer of 8–11 bp"). A class is corrected only when at least 90 % of at least 20 members that the
   reads decide are v5 errors, and the lower 95 % confidence bound of that share is at least 80 %, so that no class
   passes on a handful of sites. The support of every class is computed from the read test in each run
   (`evidence/class_rule_support.tsv`; shown for the classes with at least 20 read-decided members among the sites
   that Mt4.0 does not decide):

   | Class | Read-decided: v5 errors | Specific to v6 | Share of v5 errors | Lower 95 % bound | Corrected by rule |
   |---|---:|---:|---:|---:|---|
{{table_class_rules}}

   Classes with fewer tested members are not corrected by a class rule: homopolymers of 20 bp and more (short reads
   can hardly test them), deletions, and the rarer repeat contexts. A cluster of several differences is corrected by rule when it
   holds a difference of a passing class; such clusters carry the complete v6 haplotype in {{multi_v6}} of the
   {{multi_n}} cases the reads decide. A cluster too long for a probe pair is corrected only when every difference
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
     or more, where the differences are as one-sided as in unique sequence ({{dcp_hp_ins}} sites where v6 is longer
     against {{dcp_hp_del}} where it is shorter). In runs of 1–3 bp they are not ({{dcp_lo_ins}} against
     {{dcp_lo_del}}; `evidence/direction_by_probe_copy_number.tsv`).
4. **The long reads of the v6 plant, and the long-read rule.** The PacBio HiFi reads from which v6 was assembled
   (GSA CRA027262, run CRR1954560: {{lr_reads}} reads, {{lr_gb}} Gb, {{lr_cov}}-fold coverage) were read once, without
   storing or aligning them (`pipeline/v5c/hifi/`).
   - **What is measured.** For each cluster, the sequence between two 31-bp anchors, one on each side of the variable
     stretch, is taken from every read that holds both anchors, and is compared with the v5 and with the v6 haplotype.
     A read counts only when it is placed at the locus: it must also hold the unique 31-mers of v6 that lie next to
     the site (one per 100 bp was tested; {{lr_tags_m}} million are unique), at the right distances. Reads from other copies of
     a repeat and reads of the organelle genomes do not hold them.
{{genotype_text}}
   - **Controls.** {{lr_ctl_n}} random windows are each crossed by {{lr_ctl_median}} placed reads (median), and
     {{lr_ctl_exact}} % of these reads are exact over the 82 bp. Long reads also make length errors in repeats, more
     in long ones. This was measured on {{lr_ctl_hp}} homopolymers and {{lr_ctl_di}} dinucleotide repeats on which v5
     and v6 agree (`evidence/long_read_test_control_repeats.tsv`):

   | Homopolymer (A or T) | Controls | Reads | Exact length | One base short | One base long |
   |---|---:|---:|---:|---:|---:|
{{table_lr_controls_hp}}

     For a length difference of a homopolymer or of a dinucleotide repeat the verdict is therefore a likelihood ratio
     built on these profiles, in which every read counts, whatever length it shows. For all other clusters the reads
     with exactly the v6 haplotype are compared with the reads with exactly the v5 haplotype. A verdict needs 8 reads
     with the haplotype and a log-likelihood ratio of 10. The haplotype must also be in more than half of the placed
     reads or, for a repeat, in at least half the share of reads that show the exact length at control repeats: where
     the reads scatter over many lengths, the ratio of two poor explanations says nothing.
   - **Loci with too many reads.** {{lr_over}} clusters have more than twice as many placed reads as the control
     windows (more than {{lr_over_min}}). These are copies of a sequence that the v6 assembly holds once: the reads of
     all copies carry the same unique 31-mers, and their haplotypes are a mixture. No rule that rests on the placement
     of reads or on a comparison of copies is applied there (the class rules, the long-read rule, the Mt4.0 copies
     placed at a locus, and the presence test for a v5 probe that is not unique).
   - **Result.** At {{lr_v6}} of the {{lr_targets}} clusters the long reads carry the v6 haplotype. At {{lr_v5}} they
     carry the v5 haplotype: these are errors of the v6 assembly. At {{lr_both}} they carry both, and at
     {{lr_neither}} a third haplotype. {{lr_undecided}} clusters are undecided and {{lr_few}} have too few placed
     reads (`evidence/long_read_test_per_probe_cluster.tsv.gz`; every allele seen, with its number of reads, is in
     `evidence/long_read_test_alleles.tsv.gz`).
   - **Long reads against independent reads.** Where the independent reads carry the v6 haplotype, the long reads
     carry it too at {{lr_r6_v6}} of {{lr_r6_n}} clusters ({{lr_r6_pct}} %), and the v5 haplotype at {{lr_r6_v5}}.
     Where the independent reads carry the v5 haplotype, the long reads carry the v6 haplotype at {{lr_r5_v6}} of
     {{lr_r5_n}} clusters and the v5 haplotype at {{lr_r5_v5}}. So most differences that are "specific to v6" are not
     errors of the v6 assembly: **the plant that was sequenced for v6 differs there from the other A17 plants.**
   - **Why the long reads alone do not decide.** They show what the v6 plant carries, not what the v5 plant
     carries. A v6 haplotype in the long reads is an error of v5 or a real difference between the plants. Which of the
     two is likely depends on the class of the difference, and that can be measured: among the differences that
     independent reads decide and whose v6 haplotype the long reads confirm, how many are v5 errors?
     (`evidence/long_read_rule_support.tsv`; differences that Mt4.0 does not decide; classes with 20 or more of them)

   | Class | Level | v5 errors | Differences between the plants | Share of v5 errors | Lower 95 % bound | Long-read rule |
   |---|---|---:|---:|---:|---:|---|
{{table_long_read_rule}}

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
{{table_lr_by_length}}

     ("Reads" counts all read-decided differences of the class and "Mt4.0" those that the reads do not decide. The
     rules are measured among the differences that Mt4.0 does not decide, as in the table above. In homopolymers of
     8 bp and more the v5 length in Mt4.0 is not evidence, because Mt4.0 is one base short there at some sites, as v5
     is (point 2); the share is shown because it falls with the length all the same.)
     - *Homopolymers* stay v5 errors up to 29 bp: {{cls_hp20_a}} of {{cls_hp20_n}} read-decided runs of 20–21 bp
       and {{cls_hp22_a}} of {{cls_hp22_n}} runs of 22–29 bp at which Mt4.0 does not decide. Both classes pass the
       class rule (point 3), so {{cls_hp2029_rule}} such runs are corrected by it and {{cls_hp2029_reads}} on the
       reads at the site. From 30 bp no read crosses the run, and nothing is corrected by rule.
     - *Repeats of 2-bp units* are different: the longer the repeat, the more often the v6 plant really has
       another length than the other A17 plants. Of the read-decided differences that the long reads confirm,
       {{lrs_dinuc_a}} of {{lrs_dinuc_n}} are v5 errors in repeats of 3–19 copies ({{lrs_dinuc_pct}} %) and
       {{lrs_dinuc20_a}} of {{lrs_dinuc20_n}} in repeats of 20–29 copies ({{lrs_dinuc20_pct}} %). Both are under
       the 90 % that a rule requires, so **no repeat of 2-bp units is corrected by a rule**: such a difference is
       corrected only where the reads at the site or Mt4.0 carry the v6 length. (The second build had corrected
       the repeats of 3–19 copies by the long-read rule, on 28 v5 errors among 31 tested; section 10 says what
       became of them.)
     - *Several bases added to a homopolymer* are v5 errors in {{lrs_hpmulti_a}} of {{lrs_hpmulti_n}} tested
       differences only, and are not corrected by rule either.
   - **Candidates.** {{n_lrc}} unresolved differences are marked as candidates of the rule (`LRC` in the VCF of the
     differences that were not applied, `long_read_candidate` in the table): the long reads carry the v6 haplotype
     as clearly as the rule asks, Mt4.0 does not carry the v5 allele, nothing at the site speaks against a
     correction, and only the class is one in which more than one difference in ten is real, or one that no read
     tests:

   | Class of the candidates | Candidates | v5 errors among the tested differences of the class | Share |
   |---|---:|---|---:|
{{table_lrc}}

     Weighted by these shares, about {{lrc_expected_pct}} % of the candidates are v5 errors and about
     {{lrc_expected_wrong}} are real differences between the plants. They do not overlap the corrections, so both
     sets can be applied to the published v5 together. That gives the more probable allele at each of these sites,
     but those {{lrc_expected_wrong}} sites would then carry the sequence of the v6 plant where v5 was right. This
     release does not apply them. They were not put through the re-alignment check.
   - **What else the rule does not correct.** Single-base differences outside organelle-derived copies, unless they
     are part of a cluster: only {{lrs_snv_a}} of {{lrs_snv_n}} are v5 errors, the others are differences between the
     plants. Single deletions: no class of deletions has 20 read-decided members (section 2.3).
   - **Bars.** The rule is not applied where something at the site speaks against it: the bars of the class rules
     (point 3), and independent reads that carry the v5 haplotype while none carries the v6 haplotype.
   - **How many of these corrections are wrong?** The rule corrects {{n_c_hifi}} differences at {{lr_corr_sites}}
     sites: {{lr_corr_cluster_diffs}} differences in {{lr_corr_clusters}} clusters and {{lr_corr_other}} single
     differences. From the shares in the table, about {{lr_expected_wrong}} of these sites
     ({{lr_expected_wrong_pct}} %) are expected to be real differences between the plants: v5 was right there for its
     plant, and now carries the sequence of the v6 plant. These corrections are marked (`EVID=long_reads` in the
     VCF, "long reads" in the table), so they can be left out: the published v5 plus the VCF without these records
     gives the genome without them.
   - **The long reads also bar other rules.** Where they carry the v5 haplotype, both haplotypes or a third one,
     neither a presence test nor a rule is applied, and the Mt4.0 copy placed at the locus is not used. Where they
     carry the v5 haplotype and nothing else decides, v5 is kept on that evidence ({{n_k_hifi}} differences).
5. **Never by rule:** single-base differences outside organelle-derived copies, unless they are part of a cluster, and
   any difference in a cluster with a difference of 50 bp or more. The class rules are not applied to differences
   from the second alignment. Differences of 50 bp or more are never applied (section 4.4).
6. **Re-alignment check.** The corrections of a first pass were applied, and v6 was aligned to the result. A correction
   that is right, at a place where the assemblies correspond one to one, lies in sequence that exactly one confident
   alignment covers, and leaves no difference there. Corrections made without a direct comparison of two unique
   haplotypes in independent reads or in Mt4.0 (the two presence tests, the Mt4.0 copies placed at a locus, the class
   rules and the long-read rule) were withdrawn when the re-alignment did not confirm them: a difference remained within 3 bp, no alignment covered the
   site, or more than one did. This withdrew {{n_veto_final}} differences in {{n_veto_clusters}} clusters, counting
   the other differences of their clusters (`evidence/corrections_withdrawn_by_realignment_check.tsv`). The rates
   show which evidence is most reliable:

   | Basis of the correction | Corrections in the first pass | Remaining difference within 3 bp | Not covered | Covered more than once | Withdrawn |
   |---|---:|---:|---:|---:|---:|
{{table_recheck}}

**Result.**

| Decision | Evidence | Insertions in v6 | Deletions in v6 | Single-base | All |
|---|---|---:|---:|---:|---:|
{{table_decisions_all}}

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
{{table_direction}}

The direction is overwhelming in homopolymers of 4–19 bp and weak or absent in runs of 22 bp and more. Direction
alone decided the corrections of release 1. It no longer decides anything: it is shown because it is how the problem
was found.

**Evidence 2: what the reads, Mt4.0 and the rules decide** (insertions of 1–49 bp in the first alignment; "Reads" are
the independent Illumina read sets, "Long reads: v5" the errors of the v6 assembly):

| Context | Differences | Reads: v6 | Reads: v5 | Mt4.0: v6 | Mt4.0: v5 | Class rule | Long-read rule | Long reads: v5 | Unresolved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{{table_ins_evidence}}

- **The reads carry the v6 sequence at {{ins1_reads_v6}} of the {{ins1_reads_n}} sites they decide
  ({{ins1_reads_pct}} %)**: {{ins_pct_hp_min}}–{{ins_pct_hp_max}} % in homopolymers of up to 19 bp and in repeats of
  3–6-bp units, {{ins_pct_dinuc}} % in dinucleotide repeats, {{ins_pct_hpmulti}} % where several bases are added to a
  homopolymer.
- The EMS read set from the institute that built v5 calls the v6 sequence at {{ems_v6}} of the {{ems_n}} clusters of
  release-1 corrections that it decides on its own. {{v5_lab_calls_text}}
- "Mt4.0: v5" is empty for homopolymers of 8 bp and more because of the exception in section 2.1. Those sites are
  corrected by the class rule where the class passes (runs of 12–19 bp: {{mt5_1219_err}} of the {{mt5_1219_n}}
  read-decided sites at which Mt4.0 has the v5 length are v5 errors all the same) and are otherwise counted as
  unresolved.
- **Long homopolymers.** A read must span the whole run with 20 bp on each side, and reads are themselves a base
  short or long in a fifth of the cases at 20 bp, so the whole-genome sets (7–25-fold each) decide few single runs of
  20 bp and more. Up to runs of 22 bp the audit had compared the reads with control runs in aggregate: the share of
  reads showing the v5 length equals the share of reads that are one base short at control runs (for example 14.8 %
  against 12.0 % at 20 bp; it would be 80–90 % if v5 were right). The reads of the Hi-C library ({{cov_LZU_r}}-fold)
  now decide the sites one by one: {{hp20_reads}} runs of 20 bp and more are corrected on the reads at the site,
  {{hp20_mt4}} on Mt4.0, and {{cls_hp2029_rule}} runs of 20–29 bp by the class rule, which the read-decided sites
  validate ({{cls_hp20_a}} of {{cls_hp20_n}} at 20–21 bp and {{cls_hp22_a}} of {{cls_hp22_n}} at 22–29 bp are v5
  errors). Runs of 30 bp and more stay unresolved unless Mt4.0 decides: no read crosses them.
- **Dinucleotide repeats.** Most differences at which v6 has more units are v5 errors, but not nine in ten once
  the long reads are the only evidence, and fewer the longer the repeat: {{lrs_dinuc_pct}} % in repeats of 3–19
  copies and {{lrs_dinuc20_pct}} % at 20–29 copies, among the read-decided differences that Mt4.0 does not decide
  (section 2.1, point 4). The others are real: the v6 plant has a longer repeat than the other A17 plants. No rule
  is therefore applied to these repeats. They are corrected where the reads at the site carry the v6 length
  ({{ins1_H_reads_v6}}) or Mt4.0 does ({{ins1_H_mt4_v6}}), and kept where they carry the v5 length
  ({{dinuc_kept_ev}}); {{ins1_H_unres}} are unresolved.
- **The second alignment** adds {{ins2_n}} insertions of 1–49 bp: {{ins2_reads_v6}} corrected on reads,
  {{ins2_mt4_v6}} on Mt4.0, {{ins2_hifi}} by the long-read rule; {{ins2_kept_ev}} kept on evidence; {{ins2_unres}}
  unresolved.

**Evidence 3: NCBI.** NCBI's Gnomon models of v5 repair frameshifts by adding bases to the transcript and protein
records; the genome record is not changed. NCBI adds bases at {{ncbi_sites_ins}} sites. {{ncbi_sites_ins_corrected}}
of them are corrections of this release; at {{ncbi_sites_ins_kept_ev}} this release kept v5 on evidence and at
{{ncbi_sites_ins_kept_unres}} it left the difference unresolved; the others lie where v5 and v6 agree
(`NCBI_COMPARISON.md`). On the corrected genome, {{m_rep_fixed}} of NCBI's repaired models encode NCBI's protein
without any repair.

**Evidence 4: RNA-seq** (PRJNA554677, A17 roots; `pipeline/v5c/evidence_scripts/`). Before the read test this was the
only independent evidence. Of the exonic 1-bp insertions outside organelle-like sequence, 333 sites support v6, 7
support v5 and 100 are mixed (86 of these in runs of 12 bp or more). Release 2 does not use RNA-seq to decide a site;
a site where RNA-seq favoured v5 is only barred from the class rules.

**Effect on genes.**
- {{n_disrupted}} r1.9 coding sequences lose their reading frame once the sequence is corrected (section 3.1), and
  many split genes are split at such a site (section 3.2).
- **Examples** (both in homopolymers of 4–5 bases):

| Gene | v5 (published) | v6 / {{name}} | Reads | Effect in r1.9 |
|---|---|---|---|---|
| Expansin-A11, `MtrunA17_Chr1g0157061` | `MtrunA17Chr1:8442432-8442462` CCTTCCGCATCACTA**CCCC**ATAAAAAGTTGC | …CTA**CCCCC**ATAA… | {{ex1_v6}} with the v6 sequence, {{ex1_v5}} with the v5 sequence | frameshift; 241 aa model, 255 aa in v6 |
| NUP214, `MtrunA17_Chr1g0182591` | `MtrunA17Chr1:33498198-33498228` TTGAATCTCTGATTT**GGGG**ATTCCAATGTTG | …ATTT**GGGGG**ATTC… | {{ex2_v6}} against {{ex2_v5}} | frameshift; the model is split; 1,351 aa piece, 1,831 aa in v6 |

**What is not corrected, and why.** {{ins1_unres}} first-round insertions are unresolved (section 4.3 gives the
reasons for all unresolved differences). The largest groups:
- {{ins1_H_unres}} in dinucleotide repeats: no rule is applied to them, and at these sites too few reads span the
  repeat, or the reads carry both lengths.
- {{unres_hp20}} in homopolymers of 20 bp and more (most of them runs of 30 bp and more, which no read crosses) and
  {{ins1_J_unres}} where several bases are added to a homopolymer.
- {{ins1_A_unres}} in runs of 0–3 bp, most of them in high-copy sequence, close to a difference of 50 bp or more, or
  withdrawn by the re-alignment check.

### 2.3 Extra bases in v5

**What.** At {{n_del_small}} places v6 is 1–49 bp shorter than v5 ({{del1_n}} in the first alignment, {{del2_n}} in the
second). Release 1 left all of them as in v5, because the direction of the comparison says nothing about them. The read
test shows that most of those it can decide are v5 errors too: v5 has bases that the plants do not have.

| | Differences | Reads: v6 | Reads: v5 | Mt4.0: v6 | Mt4.0: v5 | Class rule (in clusters) | Long-read rule | Long reads: v5 | Unresolved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{{table_del_evidence}}

- One group is clear-cut: duplications of a 3–6-bp unit that only v5 has ({{del36_v6}} of the {{del36_n}} read-decided
  sites next to 1–2 copies are v5 errors).
- NCBI's models remove v5's extra bases at 7 coding sites in 5 genes. Example: lysine–tRNA ligase, where v5 has four
  extra bases (AATC at Chr4:61,269,812); {{ex3_v6}} reads carry the v6 sequence and {{ex3_v5}} the v5 sequence.
- **Corrected: {{n_del}}** ({{del_bp}} bp): {{n_del_c_reads}} on reads, {{n_del_c_mt4}} on Mt4.0, {{n_del_c_rule}} as
  part of clusters corrected by a class rule, {{n_del_c_hifi}} by the long-read rule ({{del_hifi_note}}).
- **Deletions and the long reads.** The long reads carry the shorter v6 sequence at {{ur_del_lr_v6}} of the
  unresolved deletions. {{del_rule_text}} Where Mt4.0 carries the longer v5 sequence, the difference is usually real:
  the v6 plant has a shorter repeat than the other A17 plants.

### 2.4 Single-base differences

**Organelle-derived nuclear copies ({{n_org}}).** 13 % of the first-round single-base differences lie in nuclear
sequence that is organelle-derived: their ±500-bp windows align at ≥ 90 % identity over ≥ 500 bp to the v5 chloroplast
(`MtrunA17CP`) or mitochondrion (`MtrunA17MT`). At these sites:
- v5 carries the organelle base at **834 of 841** resolvable sites; v6 carries it at 6.
- About half of the v5 windows are identical to the organelle genome, while v5 and v6 differ by about 20 per kb in the
  same windows.
- The v6 alleles are rich in C→T (G:C→A:T) changes: 54 %, against 34 % for single-base differences elsewhere, the
  signature of decayed, methylated nuclear copies.
- **Reads.** The v5 probe is usually not unique here (it is the organelle sequence), so the test is whether the v6
  haplotype is present in the genomic reads at single-copy depth. The reads decide {{org_reads_n}} sites,
  {{org_reads_v6}} of them for v6.

In v5 the nuclear copies carry the organelle sequence; the real nuclear copies are the decayed ones that v6 holds.
Abundant organelle reads appear to have overwritten the nuclear copies during read correction or polishing; the
published methods do not let us tell at which step. 75 r1.9 genes contain such a site. Example: rps4-like
`MtrunA17_Chr4g0015291` (163 aa in v5, 201 aa in v6).

**Corrected: {{n_org_corr}}** ({{org_reads_v6}} on reads, {{org_c_mt4}} on Mt4.0, {{org_c_rule}} by the class rule,
{{org_c_hifi}} by the long-read rule).
Kept on evidence: {{n_org_kept_ev}}. Unresolved: {{org_unres}}. At {{org_unres_copies}} of the unresolved sites v6 itself
holds the organelle-like haplotype in another nuclear copy, as often as v5 or more. The v5 copy may then be a real
copy of a duplicated insertion, and the presence test is not applied (section 2.1).

**Elsewhere ({{n_else}}: {{n_else_first}} in the first alignment, {{n_else_ext}} in the second).** Release 1 left these
as in v5. The reads show the same mechanism on a smaller scale: at many of these sites the v5 base is the sequence of
another copy of the same repeat or gene family, and the v6 haplotype is present in the reads.
- The reads decide {{else_reads_n}} sites: **{{else_reads_v6}} are v5 errors**, {{else_reads_v5}} are specific to v6.
- Mt4.0 decides {{else_mt4_n}} more ({{else_c_mt4}} corrected).
- **Many of these differences are real.** Of the {{lrs_snv_n}} read-decided single-base differences whose v6 base the
  long reads confirm (sites that Mt4.0 does not decide), {{lrs_snv_a}} are v5 errors ({{lrs_snv_pct}} %). At the
  others, and at all {{lrs_snvv5_n}} at which Mt4.0 carries the v5 base, the v6 plant carries a base that the other
  A17 plants do not carry. So no rule corrects a single-base difference of this kind on its own.
- {{else_c_hifi}} were corrected as part of clusters of several differences, by the long-read rule: a cluster is
  rarely a difference between plants ({{lrs_cl_a}} of {{lrs_cl_n}} read-decided clusters with an insertion or
  deletion, and {{lrs_clsnv_a}} of {{lrs_clsnv_n}} clusters of single-base differences only, are v5 errors).
- **{{else_unres}} are unresolved.** At {{else_unres_multi}} of them one or both probes are not unique: the sequence is
  multi-copy and exact probes cannot tell the copies apart. The long reads, which can be placed in multi-copy
  sequence, carry the v6 base at {{ur_snv_lr_v6}} of the unresolved single-base differences. v6 is right about its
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
- Their {{n_masked_genes}} genes are removed. {{n_masked_twin}} are linked to the r1.9 gene at the chromosome copy
  (`tables/id_map_r1.9_to_{{name}}.tsv`), and a v6 gene that was linked only to the removed gene is linked to the
  chromosomal one.
- **The chromosome copy of contig 12** (Chr4:64,639,676–64,682,834) lay mostly outside the strict blocks of the first
  alignment and was left uncorrected in release 1. It has {{c12_n}} differences from v6; {{c12_corr}} are now
  corrected ({{c12_reads}} on reads), {{c12_kept}} are not.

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
  expert curation. The {{n_curator}} curator-made models that could be identified are never reclassified here
  (`evidence/inrae_curator_models.tsv`).

### 3.1 Gene models fitted around sequence errors

After the corrections, each r1.9 model was lifted to the corrected sequence and its CDS re-translated
(`pipeline/v5c/C4_lift_r19.py`):

| Status | r1.9 CDS |
|---|---:|
| Identical | {{chk_identical}} |
| Changed, still a valid ORF | {{chk_changed}} |
| On a masked contig (removed) | {{chk_masked}} |
| **Valid on v5, broken on the corrected sequence** (the model was fitted around the error) | **{{n_disrupted}}** |
| Invalid on both (hand-curated r1.9 models, e.g. with a read-through stop codon) | {{chk_invalid}} |

- **The corrections behind them are well supported.** `evidence/r1.9_cds_changed_by_corrections.tsv` lists, for each
  gene, the corrections inside its CDS with the evidence of each. {{dis_reads_only}} of the {{n_disrupted}} are broken
  only by corrections that the reads support directly and {{dis_reads_mt4}} more only by corrections supported by
  reads or Mt4.0; {{dis_rule_any}} involve a class-rule correction ({{dis_rule_only}} of them nothing else).
- **Splice sites.** A corrected base at an exon–intron boundary can be written on either side of it when it extends a
  repeat. Release 2 writes it in the exon whenever the intron would otherwise lose its GT or AG ({{n_splice_fixed}}
  introns; `evidence/r1.9_introns_at_corrections.tsv`). All {{n_introns_canon}} r1.9 introns that are canonical on v5
  are canonical on the corrected sequence.

What becomes of the {{n_disrupted}} (`evidence/models_replaced.tsv`, `evidence/models_cds_refitted.tsv`):

- **{{n_dis_v6}}** are replaced by their v6 model, keeping the v5 ID.
- **{{n_dis_refseq}}** by the NCBI RefSeq model of the locus, where that is valid on the corrected sequence.
- **{{n_dis_refit}}** keep the INRAE transcript and get a re-fitted CDS: a protein (the RefSeq protein of the locus,
  the v6 protein or the gene's own r1.9 protein) is aligned to the corrected locus with miniprot, and the alignment is
  used when it is a complete ORF without frameshift (`pipeline/v5c/C5b_refit.py`). Examples: {{refit_examples}}.
- **{{n_dis_merged}}** are pieces of split genes and are now part of a merged gene (section 3.2). Merged because
  both pieces re-fit to the same protein ({{n_merge_refit}}): {{refit_merge_genes}}.
- **{{n_merge_pieces_v6}}** merged genes replace pieces that all lose their reading frame on the corrected sequence
  and that one intact v6 model covers: {{merge_pieces_v6_genes}}. These are genes of the masked contig 12, whose
  chromosome copy is the lower-quality one in v5; without the merge the corrected genome would have no intact model
  of them. (Found in the second build; the first build had left the pieces as pseudogenes.)
- **{{n_merge_rt}}** of the merged genes are split genes that the correction itself heals: the coding sequence of
  one r1.9 gene, read on into that of its neighbour, is one complete reading frame on the corrected sequence
  ({{merge_rt_genes}}). Such a pair is merged when the neighbour is protein-coding by other evidence
  (`gene_source` `r1.9_merged_readthrough`). At {{n_rt_flagged}} further loci the two models form one reading frame
  as well, but the merge is not made (the neighbour is not a supported coding gene, or the pair is on the exclusion
  list of section 3.2); the flag of the gene says so.
- **{{n_dis_pseudo}}** have no valid replacement and are kept as **pseudogenes**, with the CDS removed and the exons
  kept. {{dis_ps_neither}} of them are not protein-coding by the v6 assessment either and have no independent evidence
  of coding. {{dis_ps_cev}} have independent evidence of coding, and {{dis_ps_v6pc}} have a protein-coding v6
  counterpart whose model could not be used ({{dis_ps_both}} have both): these {{dis_ps_any}} genes probably need a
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
- **Not merged:** the {{n_rej_false}} false merges and the {{n_rej_notsplit}} non-splits; {{n_rej_contra}} further
  merges that independent evidence contradicts and a manual review did not confirm; and {{n_rej_tandem}} candidates
  whose pieces look like copies of one gene (one copy swallowed by the other: the merged protein is no longer than
  1.15 × the longest piece although a second piece is at least 60 % as long; or two near-identical copies joined end
  to end). Three further rules came from the independent review of release 2: {{n_rej_review}} candidates join
  different genes or probably do (11 gene pairs, listed with the reason in
  `evidence/merges_excluded_by_the_review_of_release2.tsv`); a candidate that shares two pieces with a merge the
  audit found false is refused; and {{n_rej_shorter}} would give a protein shorter than one of their pieces. For all
  these genes the r1.9 models stand.
- **Merged with the v6 model: {{n_merge_v6}} genes.** The projected v6 model replaces the pieces it covers when it
  projects cleanly and overlaps no other protein-coding gene's CDS on the same strand.
- **Merged with the RefSeq model: {{n_merge_refseq}} genes.** These are groups of r1.9 genes that one RefSeq mRNA
  spans and that Mt4.0 also has as one gene, and that v6 did not resolve. The RefSeq model is used when it is a valid
  ORF on the corrected sequence and encodes the RefSeq protein.
- **ID and names.** The merged gene keeps the ID of the piece that holds the start codon; the other pieces are
  recorded as "merged into …" in `tables/id_map_r1.9_to_{{name}}.tsv`. A curated name stays with its own ID, and the
  names of all pieces are listed (`merged_curated_names`). INRAE's convention is different: a merged gene gets a new
  locus tag.

**How well the accepted merges are supported** (`merge_support` in the gene table; `evidence/split_genes_merged.tsv`):

| Independent evidence | Merged genes |
|---|---:|
{{table_merge_tiers}}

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
| {{n_new_pc}} | protein-coding | transcript support, a RefSeq model at the locus, or homology plus a protein domain |
| {{n_new_lnc}} | lncRNA | EviAnn transcript assemblies |
| {{n_new_lncc}} | lncRNA candidates | transcribed, no protein evidence |

- **Not new to science.** In release 1, 314 of the 444 added protein-coding genes (71 %) were NCBI RefSeq models at
  the same locus and frame, and the v6 paper reports new genes of its own. They are absent from r1.9, not unknown.
- **Evidence is thin for many.** Most come from protein-only EviAnn models, and few are expressed in the root and
  shoot libraries used here (section 5.3).
- **IDs.** New genes are `MtrunA17c_<Chr>g<6 digits>`. A gene that was new in release 1 keeps its release-1 ID.
  `evidence/new_genes.tsv` gives each one in corrected and in original v5 coordinates.
- **ncRNA models that are protein-coding: {{n_reannot}}.** {{n_reannot_v6}} r1.9 "ncRNA" genes are overlapped by such
  a coding gene and take its model. One more was entered by hand: the locus INRAE names MtNCR211
  (`MtrunA17_Chr4g0018031`; NCR211 is the product of *DNF4*) is an ncRNA in r1.9 and in RefSeq, although its first two
  exons hold an intact 58-aa ORF with a signal peptide and four cysteines (v5 Chr4:13,134,372–13,134,634 with one
  86-nt intron; `MAEILKFVYNAILFVSLYLLVIYGDRECDTDTECQKKFPGVNAHHLWCDNGNCVSYPK`). Release 2 annotates this CDS and flags
  it: it should be confirmed against the published NCR211 peptide (Kim et al. 2015, *PNAS* 112:15238).

### 3.4 Protein-coding models without evidence of an intact protein

**What.** r1.9 calls {{n_r19_pc}} genes protein-coding (including organelle genes). The v6 analysis tested every model:
it aligns the closest known protein back to the locus and looks for frameshifts and premature stops, and it checks
protein coverage, transposon signals and transcript or homology support for the ORF.

**How release 2 assigns the class.** The v6 assessment is the starting point. A gene whose ORF is intact on the
corrected sequence stays protein-coding when
- the INRAE curator made the model, or the gene has a curated name;
- independent evidence says it codes: NCBI models an intact protein in the same reading frame, or a full-length
  homolog exists in at least two of soybean, chickpea and common bean ({{n_rule_cev}} genes);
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
  antisense to an NCBI gene) is now a **lncRNA candidate** ({{n_rule_lncc}} genes).

For the {{n_r19_pc}} r1.9 protein-coding genes the outcome is:

| Class | r1.9 protein-coding genes | Meaning |
|---|---:|---|
{{table_r19_classes_detail}}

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
sequence with the gene's own model in the same reading frame ({{n_iso_frame}} candidates failed this last test).

The result is **{{n_iso_added}} isoforms on {{n_iso_r19_genes}} r1.9 genes** (`evidence/isoforms_added.tsv`). With the
alternative transcripts of merged, replaced and new genes, {{n_iso_genes}} genes have more than one transcript. Some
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

{{name}} is meant to be a drop-in replacement for v5: same chromosomes, same IDs, nearly the same coordinates.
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

### 4.3 Unresolved differences ({{n_unresolved}})
These stay as in v5 because the evidence does not decide them. They are not claimed to be correct.

| Why unresolved | Insertions | Deletions | Single-base | All |
|---|---:|---:|---:|---:|
{{table_unresolved}}

- **What the long reads say about them.** The long reads of the v6 plant carry the v6 haplotype at {{ur_lr_v6}} of the
  unresolved differences ({{ur_snv_lr_v6}} single-base differences, {{ur_ins_lr_v6}} insertions and {{ur_del_lr_v6}}
  deletions in v6). v6 is right about its own plant there, and each of these differences is an error of v5 or a real
  difference between the plants. They are not corrected because the class has too many real differences
  (single-base differences, repeats of 2-bp units), has too few tested members (deletions, the longest repeats), or
  because something at the site
  speaks against a change (the other rows of the table). At {{ur_lr_none}} unresolved differences the long reads
  give no verdict, and at {{ur_lr_against}} they do not carry the v6 haplotype.
- **Candidates of the long-read rule.** {{n_lrc}} of the unresolved differences are length differences of repeats
  that are marked `LRC`: the long reads carry the v6 length and nothing at the site speaks against it, but the
  class is one in which more than one difference in ten is real, or one that no read tests. About
  {{lrc_expected_pct}} % are expected to be v5 errors (section 2.1, point 4).
- **Possible differences between copies.** Where v6 carries the v5 haplotype elsewhere, where a difference of 50 bp
  or more is close, and where the re-alignment check did not confirm a correction, v5 may hold one copy of a
  duplication of which v6 holds two. The v5 sequence can then be a real sequence of the genome. Deciding these needs
  accurate long reads of the v5 lineage. The PacBio RS II reads of v5 itself are the source of its errors and were
  not used.
- `evidence/differences_not_applied_v5_coordinates.vcf.gz` lists all of them, with the class of each, the share of
  v5 errors measured for that class, the verdict of the long reads (`LR`) and the candidate flag (`LRC`), and the
  per-site table gives the reason for each, so that they can be tested with other data.

### 4.4 Differences of 50 bp or more ({{n_structural}})
These are copy-number differences of repeat units ({{n_struct_ins}} where v6 is longer, {{n_struct_del}} where it is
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
- The genomic reads of all {{n_read_sets}} A17 read sets cross both v5 junctions and none crosses a v6 junction
  (`evidence/read_test_chr4_chr8_junctions.tsv`; exact matches of 19 probes of 41 and 61 bp tiled across each
  junction):

| Read set | v5 Chr4 junction | v5 Chr8 junction | v6 chr4 junction | v6 chr8 junction |
|---|---:|---:|---:|---:|
{{table_junctions}}

  (Probe matches; a read can match several of the tiled probes. The HM101 reads barely cover the Chr4 junction and do
  not cover the sequence 300 bp to its right at all.)

v6 has the arrangement of accessions without the translocation, and both of its chromosomes are single contigs there.
Either the plant that was sequenced for v6 lacks the A17 translocation, or v6 is mis-joined at both points.
{{junction_lr_text}} {{name}} keeps the v5 arrangement.

## 5. Validation

### 5.1 The corrected genome

- **Every correction is in the genome, and nothing else.** The corrected genome is exactly the published v5 plus
  `evidence/corrections_v5_coordinates.vcf.gz` plus the masking BED: an independent rebuild from these three files
  gives all {{n_rebuild}} sequences identical (`evidence/validation_rebuild.tsv`).
- **Haplotypes.** The allele probes were counted in the corrected genome itself: all {{n_probe_corr}} clusters in
  which every difference was corrected carry the v6 haplotype, and all {{n_probe_kept}} clusters that were kept carry
  the v5 haplotype (`evidence/validation_corrected_haplotypes.tsv`).
- **Coordinate map and chain files.** {{n_mapcheck}} positions were mapped from v5 to the corrected genome and back,
  including both sides of every 20th insertion or deletion: every base is identical (or the corrected base), the
  back-mapping returns the position, the chain file gives the same position, and deleted bases have no image
  (`evidence/validation_coordinate_map.tsv`).
- **The VCF** is sorted, compressed with bgzip and indexed with tabix; it was read back with htslib
  ({{vcf_records}} records; corrections whose ranges touch are merged into one record).

### 5.2 Re-alignment of v6 to the corrected genome

v6 was aligned to the final genome exactly as to v5. (The re-alignment check of section 2.1 used the same kind of
alignment against the first-pass genome; this one is the validation of the final genome.)

**All confidently aligned sequence** (primary alignments with MAPQ 60 and divergence under 2 %, over sequence that
exactly one alignment covers; `evidence/validation_realignment_all_blocks.tsv`):

| Difference | v6 vs published v5 | v6 vs {{name}} |
|---|---:|---:|
{{table_realign_all}}

**The strict blocks only** (divergence under 0.1 %; `evidence/validation_realignment.tsv`):

| Difference class | v6 vs published v5 | v6 vs {{name}} |
|---|---:|---:|
{{table_realign_strict}}

Of the {{re_strict_after}} remaining differences, {{re_matched}} are differences that were examined and kept (or lie
within 60 bp of one), {{re_outside}} lie in sequence that passes the strict filter only now, and {{re_inside}} are
changes of the alignment path. The counts differ from section 2 because the strict blocks are not the same in the two
alignments.

### 5.3 RNA-seq on v5 and on the corrected genome

The same 7 RNA-seq libraries (PRJNA554677, 3 M read pairs each) were mapped to v5 with the r1.9 counting GTF and to
the corrected genome with its counting GTF, with identical settings: minimap2 splice:sr, then featureCounts with
`-s 2 -Q 10` (`evidence/validation_rnaseq.tsv`).

| Mean over 7 libraries | v5 + r1.9 | {{name}} |
|---|---:|---:|
{{table_rna_map}}

Per-gene counts in the 6 root libraries were compared with the r1.9 counts summed into the genes of this release
through the ID map, for expressed genes (mean CPM ≥ 1 on either genome; `evidence/validation_rnaseq_genes.tsv`):

| Gene group | Genes | Median log2(corrected / v5) | > 1.5-fold | > 2-fold |
|---|---:|---:|---:|---:|
{{table_rna_genes}}

- **Per-gene counts:** Pearson r of log2(CPM + 1) over all expressed genes is {{rna_pearson}}.
- **New genes:** {{rna_new_expressed}} of the {{n_new}} are expressed in roots (mean CPM ≥ 1). Together they take
  {{rna_new_share}} % of the assigned reads.
- **Differential expression** (root 48 h vs 0 h, pydeseq2 0.5.4, padj < 0.05 and |log2FC| ≥ 1): {{rna_de_v5}} genes on
  v5 (r1.9 counts summed into the genes of this release) and {{rna_de_new}} on the corrected genome,
  {{rna_de_shared}} of them shared. The log2 fold changes of shared genes correlate at r = {{rna_lfc_r}}.

So for gene-level RNA-seq, the corrected genome behaves like v5 with slightly more reads assigned. This comparison
sums the r1.9 counts into the merged genes, so it cannot test whether a merge is right.

### 5.4 Structural checks

`pipeline/v5c/C9b_check_bundle.py` checks the files of the bundle with parsers of its own
(`evidence/validation_structure.tsv`; {{n_struct_checks}} checks, none failed):
- **Genome:** 42 sequences as in the chromosome sizes; the 10 masked contigs are all N.
- **GFF3:** unique IDs; every gene has a transcript and every transcript an exon; children lie on the parent's sequence
  and strand and inside its span; exons do not overlap; CDS lies inside exons; nothing lies on a masked contig.
- **CDS:** every CDS of a protein-coding gene that this work changed or added has a length that is a multiple of 3 and
  no internal stop codon; the {{n_proteins}} proteins in the bundle have no internal stop codon. Models without ATG
  start / without stop codon: {{partial_models}} (partial models published so in r1.9).
- **Introns:** INRAE r1.9 transcripts {{intron_r19}}; transcripts from v6 or RefSeq models {{intron_other}}.
- **GTFs:** the five GTFs pass the structural check; the counting GTF is the complete GTF minus the listed exclusions.
- **Tables:** the gene table, the two ID maps and tx2gene are complete and consistent with the GFF3.
- **Original coordinates:** the same genes and transcripts; every transcript has exons; every CDS kept from a v6 or
  RefSeq model translates on the published genome ({{n_backlift_nocds}} transcripts whose CDS spans a corrected
  insertion or deletion have no CDS there).
- **Mapping back through the corrections:** {{bm_exact}} of the {{bm_total}} r1.9 exon and CDS features map back
  exactly. The other {{bm_shift}} end inside a homopolymer or tandem repeat in which a base was inserted or deleted;
  they keep their length and sequence (`evidence/validation_backmap.tsv`).
- **VCFs:** sorted, REF matches the published genome, the records of the corrections do not overlap, tabix queries
  work.
- **Checksums:** `md5sums.txt` verifies.

## 6. Where to find each record

Files in the bundle (`{{name}}_bundle/`); all evidence tables use **original v5 coordinates** unless a column says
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
| Fate of every r1.9 gene; fate of every release-1 gene | `tables/id_map_r1.9_to_{{name}}.tsv`, `tables/id_map_release1_to_{{name}}.tsv` |
| Validation | `evidence/validation_*.tsv` |
| Coordinate conversion | `genome/MtrunA17r5.0_to_{{name}}.chain.gz`, the reverse chain, and `genome/MtrunA17r5.0c_release1_to_{{name}}.chain.gz` |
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
| Genomic reads (Illumina) | {{read_accessions}} (ENA FASTQ; `pipeline/v5c/reads/read_files.tsv` gives the files and how much of each was read) |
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
  rests on Mt4.0, on the long reads of the v6 plant with the long-read rule, or is not made: {{n_unresolved}}
  differences are unresolved.
- **Class rules.** {{n_corr_rule}} corrections ({{pct_corr_rule}} %) have no independent evidence of their own: they
  belong to classes in which 97–100 % of the tested members are v5 errors, so a few per hundred of them may be wrong.
  The long reads of the v6 plant carry the v6 haplotype at nearly all of them.
- **The long-read rule.** {{n_corr_hifi}} corrections ({{pct_corr_hifi}} %) rest on the long reads of the v6 plant
  and on the error rate of their class. The long reads show what the v6 plant carries, so every one of these
  corrections makes v5 identical to the v6 plant at that site. About {{lr_expected_wrong}} of the
  {{lr_corr_sites}} sites ({{lr_expected_wrong_pct}} %) are expected to be real differences between the plants.
  The rule is applied only to classes that the independent reads test and in which at least nine in ten tested
  differences are v5 errors; the tested members are the ones a short read can span, in unique sequence, so for
  clusters too long for a short-read probe and for sites in multi-copy sequence the measured rate is assumed to
  hold. Repeats of 2-bp units and the longest homopolymers are left unresolved for that reason ({{n_lrc}} candidates
  at which the long reads carry the v6 length), although most of them are probably v5 errors.
- **Mt4.0 as evidence.** {{n_corr_mt4}} corrections rest on Mt4.0 agreeing with v6. Two assemblies made with different
  technologies agree there against v5; where the reads could test this, they confirm it in {{mt6_pct}} % of cases.
  {{n_c_M2}} of these corrections lie where exact probes are not unique or too long, and use the Mt4.0 copy that
  unique sequence places at the locus; Mt4.0 collapses some repeats, so a placed copy can stand for several copies
  (the reads confirm {{mx6m_pct}} % of such alleles where they can test them).
- **Corrections in multi-copy sequence** ({{n_c_R2}} + {{n_c_R3}} corrections by the two presence tests) rest on the
  presence or absence of a haplotype in the reads and on the alignment of v6 placing it. They are made only where
  v5 holds more copies of its haplotype than v6, or where the v5 haplotype is absent from the reads, and only when
  the re-alignment confirms them. A confirmed placement can still be wrong.
- **Plant lines.** The {{n_read_sets}} read sets, v5 and v6 come from different seed stocks of A17. The read sets
  agree at all but {{rs_disagree}} of {{rs_multi}} clusters called by two or more of them, so differences between
  those stocks are rare at these sites, but a site decided by one read set alone could be a difference between
  stocks. {{hic_alone}} clusters are decided by the Hi-C read set alone, which is by far the deepest: one seed
  stock and one library. The v6 plant is further away: at {{lr_r5_v6}} clusters it carries a haplotype that none of the read sets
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
| Corrections of release 1 | {{n_r1_corrections}} ({{n_r1_ins}} insertions, {{n_r1_snv}} single-base) |
| … confirmed by reads, Mt4.0, a validated class rule or the long-read rule, and kept | {{n_r1_confirmed}} |
| … withdrawn because the independent reads carry the v5 sequence | {{wd_reads}} |
| … withdrawn because Mt4.0 carries the v5 sequence | {{wd_mt4}} |
| … withdrawn because the long reads of the v6 plant carry the v5 sequence (errors of v6) | {{wd_hifi}} |
| … withdrawn because the evidence does not decide them | {{wd_unres}} |
| New corrections among the differences that release 1 kept | {{n_newly_first}} ({{newly_first_by_type}}) |
| New corrections from the second alignment | {{n_newly_ext}} ({{newly_ext_by_type}}) |
| **Corrections of release 2** | **{{n_corr}}** |

**Annotation.** Of the {{r1_genes}} genes of release 1, {{r1_same}} are the same gene with the same class and
description. {{r1_uo_to_lncc}} unsupported ORFs became lncRNA candidates, {{r1_to_pc}} genes went back to
protein-coding, and {{r1_pc_to_other}} lost it (their v6 counterparts disagree and the fixed order now decides, or a
new correction breaks the reading frame). {{r1_unmerged}} merges are undone and {{r1_gone}} release-1 gene IDs no
longer exist as genes (merged into another gene, or not projected); {{r1_new_in_r2}} genes of release 2 were not genes
of release 1 (the pieces of undone merges, and new merges). `tables/id_map_release1_to_{{name}}.tsv` has every gene.

**Files.** The VCF is sorted, bgzip-compressed and indexed. The annotation on original v5 coordinates has exon
features for every transcript and leaves out a CDS that cannot be translated there. `r19_biotype` is right for the
re-annotated ncRNA genes. The coordinates of the two releases differ; `genome/` holds a chain file from release 1 and
`tables/` a gene map.

## 10. From the second build of release 2 to this one

The second build (12 November 2026) left many length differences of repeats to rules, or unresolved, because no
read tested the site. This build adds a sixth read set, the reads of a Hi-C library of A17 at {{cov_LZU_r}}-fold, to
decide such sites one by one, and the model of read slippage in tandem repeats that reads of this depth require
(section 2.1, point 1). Every difference between v5 and v6, by its decision in the second build (rows) and in this
one (columns):

| Second build | Differences | Corrected: reads | Corrected: Mt4.0 | Corrected: class rule | Corrected: long-read rule | Kept: reads | Kept: Mt4.0 | Kept: long reads | Unresolved: candidate | Unresolved: other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{{table_builds}}

- **The long-read rule of the second build** had corrected {{sb_c_hifi_n}} differences at {{sb_c_hifi_sites}} sites,
  with the statement that about 35 of the sites were expected to be real differences between the plants. The
  reads now decide {{sb_c_hifi_sites_read}} of these sites: {{sb_c_hifi_sites_c_reads}} carry the v6 haplotype and
  stay corrected, on the reads; {{sb_c_hifi_sites_k_reads}} carry the v5 haplotype ({{sb_c_hifi_sites_readpct}} %)
  and are v5 again. {{sb_c_hifi_sites_rule}} sites are still corrected by a rule. {{sb_c_hifi_sites_unres}} are
  unresolved again, because their class no longer passes: with more tested members, the repeats of 2-bp units of
  3–19 copies are at {{lrs_dinuc_pct}} % v5 errors, under the 90 % required (of the {{sb_dinuc_n}} such repeats that
  the second build corrected by the rule, {{sb_dinuc_reads_v6}} are now corrected on the reads at the site,
  {{sb_dinuc_reads_v5}} are kept on the reads and {{sb_dinuc_unres}} are unresolved), and so are the clusters of
  single-base differences of the second alignment.{{sb_hifi_other_text}}
- **The candidates of the second build** ({{sb_k_cand_n}}). The reads decide {{sb_k_cand_sites_read}}: v6 at
  {{sb_k_cand_sites_c_reads}} and v5 at {{sb_k_cand_sites_k_reads}} ({{sb_k_cand_sites_readpct}} %).
  {{sb_k_cand_c_rule}} long homopolymers are corrected by the class rule, which the reads now validate for runs of
  20–29 bp. {{sb_k_cand_sites_unres}} are still unresolved.
- **Corrections on Mt4.0 and by class rules.** The reads now decide {{sb_c_mt4_site}} of the {{sb_c_mt4_n}}
  differences that the second build corrected on Mt4.0: they carry the v6 haplotype at {{sb_c_mt4_c_reads}} and the
  v5 haplotype at {{sb_c_mt4_k_reads}} ({{sb_c_mt4_readpct}} %). Of the {{sb_c_rule_n}} corrected by a class rule
  they decide {{sb_c_rule_site}}: v6 at {{sb_c_rule_c_reads}}, v5 at {{sb_c_rule_k_reads}} ({{sb_c_rule_readpct}} %).
- **In total**, {{sb_corr_kept}} corrections of the second build are withdrawn and {{sb_kept_corr}} differences
  that it kept are corrected. The coordinates of the two builds differ: do not mix their files.

