## 9. Release 2: what was done about each finding

The project owner answered decisions 1 and 2 of section 7 with "perform all fixes". {{name}} (built {{build_date}})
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
| Corrections were chosen by class, on the direction of the comparison (4.1) | Every difference is decided on site-level evidence first: reads of {{n_read_sets}} A17 read sets, then Mt4.0. A class rule is used only where neither decides and only for classes in which at least 90 % of at least 20 read-decided members are v5 errors (lower 95 % confidence bound at least 80 %); the support is recomputed in every run. The long-read rule (section 9.6) adds the long reads of the v6 plant as evidence at the site. {{n_corr}} corrections: {{n_corr_reads}} on reads, {{n_corr_mt4}} on Mt4.0, {{n_corr_rule}} by class rules, {{n_corr_hifi}} by the long-read rule |
| More read depth would decide more; a quarter of the largest read set was used (6) | {{reads_total_m}} M reads ({{cov_total}}-fold) instead of 216 M (57-fold): second mates, more of the files{{fifth_set_short}}. Presence tests were added for clusters with one non-unique probe, with the limits that the review of release 2 asked for (section 9.5). The reads now decide {{n_read_decided}} differences |
| 64 corrected insertions and 1 single-base correction carry the v5 sequence in the reads (4.1) | Withdrawn, with every other correction that the reads ({{wd_reads}}) or Mt4.0 ({{wd_mt4}}) contradict |
| Corrections in homopolymers of 22 bp and more cannot be verified; runs of 30 bp and more have no direction (4.1) | Runs of 20 bp and more are corrected where the reads at the site carry the v6 length ({{hp20_reads}} sites; the reads of the Hi-C library, at {{cov_LZU_r}}-fold, span such runs often enough to decide them) or Mt4.0 does ({{hp20_mt4}}), and runs of 20–29 bp also by the class rule ({{cls_hp2029_rule}}), which these read-decided sites now validate ({{cls_hp20_a}} of {{cls_hp20_n}} at 20–21 bp and {{cls_hp22_a}} of {{cls_hp22_n}} at 22–29 bp are v5 errors). Runs of 30 bp and more, which no read crosses, are corrected only on Mt4.0. In runs of 22 bp and more, {{wd_hp22}} corrections of release 1 are withdrawn |
| About one correction in ten in dinucleotide repeats is not supported (4.1) | The class fails the validation of the class rules ({{dinuc_cls_pct}} % among the read-decided sites that Mt4.0 does not decide) and that of the long-read rule ({{lrs_dinuc_pct}} % in repeats of 3–19 copies, {{lrs_dinuc20_pct}} % at 20–29). No rule is applied: a repeat is corrected only where the reads at the site or Mt4.0 carry the v6 length. {{ins1_H_corr}} of {{ins1_H_n}} are corrected; {{dinuc_kept_ev}} kept on evidence; {{ins1_H_unres}} unresolved |
| The differences left as in v5 are mostly v5 errors too (4.2) | {{n_newly_first}} of them are now corrected ({{newly_first_by_type}}): {{newly_first_by_evid}} |
| The chromosome copy of contig 12 was not corrected (4.6) | A second alignment found {{n_ext}} further differences in sequence outside the strict blocks; {{n_newly_ext}} are corrected ({{newly_ext_by_evid}}; the class rules are not applied to them), among them {{c12_corr}} of the {{c12_n}} differences in that copy |
| The asymmetry table was not like for like (4.1) | Replaced by a table with the context measured on the shorter allele. It no longer decides anything |
| The RNA-seq veto was confounded at multi-copy sites (4.2) | RNA-seq no longer decides a site; a site where it favoured v5 is only barred from the class rules |
| chr4/chr8: v5 is right (4.4) | The genome always had the v5 arrangement. The documents are corrected, and the junction reads were counted again with all reads: every read set crosses both v5 junctions, none a v6 junction |
| The VCF is unsorted, plain gzip, with unsafe INFO values (4.12) | Sorted, bgzip-compressed, tabix-indexed and read back with htslib. Corrections whose ranges touch are one record. A second VCF lists the differences that were not applied |
| (new in release 2) | A re-alignment check: after a first pass, v6 is aligned to the corrected genome, and corrections made without a direct comparison of two unique haplotypes are withdrawn when the alignment does not confirm them: a difference remains within 3 bp, no alignment covers the site, or more than one does ({{n_veto_final}} differences). It showed that the presence tests in multi-copy sequence are the least reliable rules (issue report, section 2.1) |

Of the {{n_r1_corrections}} corrections of release 1, {{n_r1_confirmed}} are confirmed and kept and {{n_withdrawn}}
are withdrawn ({{n_withdrawn_evid}} on evidence, {{n_withdrawn_unres}} for lack of it). {{n_newly}} corrections are
new.

### 9.2 Gene models

| Finding (section) | In release 2 |
|---|---|
| 79 false merges and 8 that are not split genes (4.8) | Not made ({{n_rej_false}} and {{n_rej_notsplit}}); the r1.9 models stand. {{n_rej_contra}} further merges that evidence contradicts and the review did not confirm are not made either. A guard rejects candidates whose pieces look like tandem copies, one copy swallowed by the other or two near-identical copies joined end to end ({{n_rej_tandem}} more) |
| Each merge should carry its evidence (6) | `merge_support` on every merged gene: {{n_merge_a}} of {{n_merged_genes}} have independent support and nothing against them, {{n_merge_a0}} rest on the v6 model alone, {{n_merge_against}} have a line of evidence against them, {{n_merge_new}} were not assessed |
| Curated names crossed to another ID in 14 merges (4.8) | The kept ID keeps its own name; the names of all pieces are listed in `merged_curated_names` |
| Splits that one RefSeq mRNA spans and v6 did not resolve (reviewer `audit-merge`) | {{n_merge_refseq}} are merged with the RefSeq model, where Mt4.0 also has one gene and the model is valid on the corrected sequence |
| Four splice sites broken by the placement of a correction (4.12) | A correction that can be written on either side of an exon boundary goes into the exon when the intron would lose its GT or AG ({{n_splice_fixed}} introns). All {{n_introns_canon}} canonical r1.9 introns stay canonical |
| 104 broken models made pseudogenes, 12 of them doubtful (4.7) | {{n_disrupted}} r1.9 CDS are broken by the release-2 corrections. Beyond the v6 model, the RefSeq model of the locus and a CDS re-fitted by protein-to-genome alignment are now tried: {{n_dis_v6}} replaced by the v6 model, {{n_dis_refseq}} by the RefSeq model, {{n_dis_refit}} re-fitted, {{n_dis_merged}} merged, {{n_dis_pseudo}} pseudogenes. Each remaining pseudogene carries the evidence of the corrections in its CDS and any independent evidence of coding |
| MtNCR211 is not modelled (4.10) | The 58-aa CDS is entered by hand and flagged for confirmation against the published peptide |
| No protein-identity test for isoforms (4.10) | Added (≥ 98 % identical to the v6 protein) |
| Masked-contig genes: the chromosome copy is named for 2; 21 v6 links were dropped (4.6) | The v6 links are moved to the chromosomal gene, and {{n_masked_twin}} removed genes are linked to their chromosomal twin |

### 9.3 Classes and labels

| Finding (section) | In release 2 |
|---|---|
| About 1,080 reclassified genes have independent evidence of coding (4.9) | A gene with an intact ORF stays protein-coding when NCBI models an intact protein in the same frame or two other legumes have a full-length homolog: {{n_rule_cev}} genes |
| "Unsupported ORF" ignored transcript evidence (4.9) | An unsupported ORF under 100 aa that is transcribed on its own strand is a lncRNA candidate ({{n_rule_lncc}} genes). `unsupported_orf` keeps {{n_r19_unsupported_orf}} genes: without transcript evidence, antisense to an NCBI gene, or with an ORF of 100 aa or more |
| Transposon rule catches host genes (4.9) | The RNase H2 subunit B domain no longer counts; telomerase, EF-Ts and RNase H2 names are excluded; a gene that RefSeq names as a host gene and that two legumes have is kept |
| Own-template pseudogene calls; fragments judged against NCBI's longer model (4.9) | A pseudogene call that rested on the gene's own protein is dropped when the ORF is intact; the coding-evidence rule covers genes with an intact RefSeq model in the same frame |
| Organelle genes classified through their nuclear copies (4.9) | Organelle-genome genes keep their r1.9 class |
| 20 of INRAE's 86 hand-made models reclassified (4.9) | None is reclassified by a class rule: {{n_curator_pc}} of the {{n_curator}} are protein-coding and flagged as curator models; the others have a reading frame that a correction breaks |
| The first v6 counterpart listed decided the class (4.9) | A fixed order of classes decides |
| NF-YC1 to -C4 missed; wrong DAP-seq advice for 8 truncated TF genes (4.11) | Corrected (`evidence/label_corrections.tsv`), with 35 descriptions revised in the expert review of the v6 gene set and carried back to v5 genes with an identical protein |
| The annotation on original coordinates had no exons for 7,036 transcripts and broken reading frames for 141 (4.12) | Every transcript has exons. A CDS that spans a corrected insertion or deletion is left out on the original coordinates ({{n_backlift_nocds}} transcripts, flagged) |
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
| The presence test "v6 haplotype present" was applied in duplications that v5 holds once: v6 itself carries the v5 haplotype in the other copy, and the reads carry both. The "correction" swaps one real copy for the other | 365 differences in 301 clusters | The test is applied only where v5 holds more copies of its haplotype than v6. The same condition bars a class rule. Corrections by this test: {{n_c_R2}} |
| "v6 haplotype absent, v5 seen: keep v5" was only applied inside one branch; elsewhere a class rule could correct such a site | 21 differences | Applied before Mt4.0 and the class rules, whatever the copy number |
| The presence test "v5 haplotype absent" counted sites at which no read carries either haplotype (low-complexity sequence) | 72 differences | The v6 haplotype must be seen in the reads. Corrections by this test: {{n_c_R3}} |
| A read set with both haplotypes was ignored when another set called; a likelihood ratio decided 1-bp differences outside homopolymers by simple majority | 32 differences; 4 clusters | The pooled reads must agree with the call; mixed reads or disagreeing read sets leave the site unresolved; the likelihood ratio is used for runs of 4 to 24 bp only |
| Class rules without any site evidence in high-copy sequence, in clusters too long for a probe, and for runs of 20–21 bp (corrected on an aggregate test) | 788, 496 and 164 differences | In sequence with more than 20 copies a rule is applied only to 1-bp insertions in homopolymers of 4 bp or more, where the direction of the differences is as one-sided as in unique sequence. A cluster without a probe needs every difference to be of a passing class. The aggregate test is dropped. A class now also needs a lower 95 % confidence bound of 80 % |
| Corrections by rule close to a difference of 50 bp or more, outside its cluster | 38 class-rule and 5 presence-test corrections within 200 bp | A class rule and the first presence test are not applied closer to such a difference than it is long |
| The re-alignment check exempted the second presence test and counted a site without alignment as confirmed | 64 corrections with a remaining difference | The check covers both presence tests and the class rules, and withdraws a correction that no alignment, or more than one, covers ({{n_veto_final}} differences withdrawn) |
| 11 of the 102 pseudogenes made by a correction form one complete reading frame with the adjacent gene: the correction heals a split gene (among them the curated MtCMT2) | 11 genes | Such pairs are merged when the neighbour is protein-coding by other evidence ({{n_merge_rt}} genes: {{merge_rt_genes}}); the others are flagged ({{n_rt_flagged}}) |
| 2 broken models were not replaced by their v6 model, because the v6 gene was linked to a copy on a masked contig | 2 genes | The chromosomal gene inherits the link in every step |
| 6 merges join two different genes, 5 more probably do | 11 genes | Not made (`evidence/merges_excluded_by_the_review_of_release2.tsv`). A merge that shares two pieces with a merge the audit found false is refused, and so is one whose protein is shorter than a piece ({{n_rej_shorter}} candidates) |
| An adopted RefSeq model kept a 3-bp "intron" left over from a frameshift repair; 6 genes recorded as merged had a single piece; 2 new lncRNA genes overlapped a coding sequence; a lost stop codon was not detected; 205 added isoforms had a coding sequence in another reading frame than their gene | 1, 6, 2, 1 and 205 | Fixed: short gaps are joined before the reading-frame test; single-piece cases are replacements; non-coding new genes are tested against coding sequence; a lost start or stop codon counts as a broken model; an added isoform must share 30 bp in the gene's reading frame ({{n_iso_frame}} candidates refused) |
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

- **A long-read test** (`pipeline/v5c/hifi/`). The PacBio HiFi reads from which v6 was assembled ({{lr_reads}} reads,
  {{lr_cov}}-fold coverage) were searched for the v5 and the v6 haplotype of every cluster of differences. A read is
  used only when unique sequence next to the site places it at the locus. The long reads carry the v6 haplotype at
  {{lr_v6}} clusters, the v5 haplotype at {{lr_v5}}, both at {{lr_both}} and a third haplotype at {{lr_neither}}.{{genotype_short}}
- **What it showed about v6.** Where independent reads carry the v6 haplotype, the long reads agree at {{lr_r6_v6}}
  of {{lr_r6_n}} clusters: the v6 assembly is almost always right about its plant. Where independent reads carry the
  v5 haplotype, the long reads carry the v6 haplotype at {{lr_r5_v6}} of {{lr_r5_n}} clusters: these are real
  differences between the v6 plant and the other A17 plants, not errors of v6. So v6 was not made from the same plant
  line as v5, Mt4.0 and the Illumina read sets. This also settles the question that section 4.4 left open, whether
  the plant of v6 lacks the chr4/chr8 translocation or v6 is mis-joined. {{junction_lr_text}}
- **The long-read rule.** A difference that independent reads and Mt4.0 do not decide is corrected when the long
  reads carry the v6 haplotype at the locus (log-likelihood ratio of 20 or more) and at least 90 % of the
  read-decided members of its class (20 or more) are v5 errors (`evidence/long_read_rule_support.tsv`). It corrects
  {{n_corr_hifi}} differences at {{lr_corr_sites}} sites: clusters of differences ({{lr_corr_cluster_diffs}}
  differences in {{lr_corr_clusters}} clusters) and {{lr_corr_other}} single differences; {{lr_corr_second}} of the
  differences are from the second alignment. Single-base differences on their own are not corrected:
  {{lrs_snv_a}} of {{lrs_snv_n}} are v5 errors. (The numbers of this section are those of the third build. The
  second build had also corrected 363 repeats of 2-bp units by this rule; section 9.7.)
- **What the rule leaves alone.** A class is corrected only on its own tested members or on those of neighbouring
  classes of the same kind of repeat. Repeats of 2-bp units fail on their tested members ({{lrs_dinuc_pct}} % v5
  errors at 3–19 copies, {{lrs_dinuc20_pct}} % at 20–29), as do several bases added to a homopolymer
  ({{lrs_hpmulti_a}} of {{lrs_hpmulti_n}}); homopolymers of 30 bp and more and repeats of 30 copies and more have
  no tested member. They stay unresolved and are listed with the verdict of the long reads, {{n_lrc}} of them
  with the flag `LRC` (nothing at the site speaks against a correction; about {{lrc_expected_pct}} % are expected
  to be v5 errors). A first version of the rule had corrected them on the numbers of all insertions in repeats
  taken together; a check of the corrections against the raw long-read counts and against Mt4.0 showed that
  pooling to be unsound before the second build was finished. The same check added a bar for loci with more than
  twice the expected number of placed long reads ({{lr_over}} clusters: copies that the assemblies hold once).
- **Expected errors of the rule.** From the measured shares, about {{lr_expected_wrong}} of the
  {{lr_corr_sites}} sites ({{lr_expected_wrong_pct}} %) are expected to be real
  differences between the plants. The corrections are
  marked (`EVID=long_reads`), so a genome without them can be built from the VCF.
- **Other uses of the long reads.** They bar the presence tests and the class rules where they do not carry the v6
  haplotype, and v5 is kept on their evidence at {{n_kept_hifi}} differences (errors of v6).{{fifth_set_text}}
- **Mt4.0 in multi-copy sequence.** The scanner of the long-read test was also run on the Mt4.0 assembly. It gives
  the Mt4.0 allele in the copy that unique sequence places at the locus, also where the exact probes of the read
  test are not unique. Where independent reads decide, they agree with a v6 allele of the placed copy at
  {{mx6_r6}} of {{mx6_n}} clusters. {{n_c_M2}} differences are corrected on this evidence and {{n_k_M2}} are kept
  (rule M2; subject to the re-alignment check).
- **An annotation gap closed.** Three genes of the masked contig 12 (elongation factor 1-gamma, a prolycopene
  isomerase and a DExH-box RNA helicase) had only broken pieces as their chromosome copy, in release 1 and in the
  first build of release 2, although one intact v6 model covers each set of pieces on the corrected sequence. Pieces
  that all lose their reading frame and share one intact v6 model are now merged ({{n_merge_pieces_v6}} genes:
  {{merge_pieces_v6_genes}}).
- **Checks.** The re-alignment check withdrew {{veto_H}} first-pass corrections of the rule (a remaining difference
  at {{recheck_pct_H}} % of them, against {{recheck_pct_C}} % for the class rules and {{recheck_pct_R}} % for the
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
  PRJNA771923): the first 905 million reads of 150 bp, {{cov_LZU_r}}-fold before duplicates are removed. A Hi-C library
  is genomic DNA that was cut, re-ligated and amplified; a read across a ligation simply matches no probe.{{hic_plant}}
- **Two precautions.** Duplicate read pairs are counted once ({{hic_dup_pct}} % of the {{hic_dup_of}} were duplicates).
  The coverage of such a library is uneven, so no haplotype is called absent on these reads: the presence tests
  keep the expected depth of the five whole-genome sets, and the Hi-C reads only add that a haplotype was seen.
- **Read slippage in tandem repeats.** Reads of this depth showed what the shallow sets had hidden: in a repeat of
  2-bp units a good part of the reads has one unit less or more than the plant ({{slip_at10}} % of the reads of an
  AT repeat of 10 copies in this library, {{slip_at20}} % at 20 copies; the whole-genome libraries slip too). With
  the threshold of the earlier builds, 80 % of the reads for one haplotype, 1,498 clusters would have counted as
  carrying both haplotypes. The call in these repeats is now a likelihood ratio with the slippage measured per read
  set on control repeats on which v5 and v6 agree, as it has been for homopolymers since the audit;
  {{rv_mixed}} clusters are left with both haplotypes. (The 1,498 are from `read_evidence.py` run without the
  control repeats.)
- **Agreement with the other read sets.** Where this set and another both call a cluster, they agree at
  {{hic_agree}} of {{hic_both}} ({{hic_agree_pct}} %).
- **What the reads now decide.** A verdict at {{rv_n}} clusters, against 17,715 in the second build: the v6
  haplotype at {{rv_v6}} and the v5 haplotype at {{rv_v5}}. {{n_corr_reads}} of the {{n_corr}} corrections now rest
  on reads at the site ({{corr_reads_pct}} %; 22,017 of 35,729 in the second build).
- **What became of the second build's rule-based decisions** (issue report, section 10, has the full table).
  Of the {{sb_c_hifi_sites}} sites of the long-read rule, the reads decide {{sb_c_hifi_sites_read}}:
  {{sb_c_hifi_sites_c_reads}} carry the v6 haplotype and {{sb_c_hifi_sites_k_reads}} the v5 haplotype
  ({{sb_c_hifi_sites_readpct}} %, where the second build had expected 5 %); the latter are v5 again. Of the
  {{sb_k_cand_n}} candidates the reads decide {{sb_k_cand_sites_read}}: v6 at {{sb_k_cand_sites_c_reads}}, v5 at
  {{sb_k_cand_sites_k_reads}} ({{sb_k_cand_sites_readpct}} %). Of the differences corrected on Mt4.0 they decide
  {{sb_c_mt4_site}}, with the v5 haplotype at {{sb_c_mt4_k_reads}} ({{sb_c_mt4_readpct}} %); of those corrected by
  class rules {{sb_c_rule_site}}, with the v5 haplotype at {{sb_c_rule_k_reads}} ({{sb_c_rule_readpct}} %). In
  total {{sb_corr_kept}} corrections of the second build are withdrawn and {{sb_kept_corr}} differences that it
  kept are corrected.
- **The rules after the test.** With more tested members, three classes changed sides. Homopolymers of 20–29 bp
  now pass the class rule on read-decided sites ({{cls_hp20_a}} of {{cls_hp20_n}} and {{cls_hp22_a}} of
  {{cls_hp22_n}} are v5 errors); the second build had left them as candidates. Repeats of 2-bp units of 3–19 copies
  no longer pass the long-read rule ({{lrs_dinuc_a}} of {{lrs_dinuc_n}}, {{lrs_dinuc_pct}} %; it was 28 of 31), and
  neither do the clusters of single-base differences of the second alignment. No repeat of 2-bp units is corrected
  by a rule any more. The classes of these repeats are also split by their number of copies (3–19, 20–29, 30 or
  more), so that short repeats cannot speak for long ones.
- **One exception added.** Where the reads carry both haplotypes, nothing weaker was used before. Now such a
  cluster is corrected when most of its reads carry the v6 haplotype, Mt4.0 carries it (exact unique probes) and
  the long reads of the v6 plant carry it at the locus: {{n_c_M_mixed}} differences, marked by their reason.
- **Two errors of the first run of this build, found by comparing it with the second build and corrected.**
  A handful of reads with the v5 haplotype among several hundred had counted as "the v5 haplotype is present" and
  taken the read evidence from about 530 corrections of rule R3, about 70 of which were left unresolved; the Hi-C
  reads now speak against an absence only from 3 reads and 10 % of their expected number. And the expected depth of a probe across a tandem repeat was that of ordinary
  sequence, so "no read where 9 are expected" barred about 250 corrections at repeats that reads rarely span; the
  expectation now comes from control repeats of the same length.
- **Limits.** The read file is one stream of 61 GB that cannot be resumed, and the stream of this build ended after
  80 % of it; the remaining fifth was not counted. {{hic_alone}} clusters are decided by this read set alone, from
  one seed stock and one library. The slippage model and this build as a whole were not reviewed independently.

