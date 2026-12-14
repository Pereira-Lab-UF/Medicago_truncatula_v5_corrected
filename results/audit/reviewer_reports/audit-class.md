# audit-class: "Protein-coding status over-called" (10,431 genes) and the missing genes

I could not write `S/audit/audit-class/REPORT.md`: the environment refuses report files from subagents, so the full report is in this message. All scripts and outputs are in `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/audit-class/` (`scripts/`, `out/`, `data/`; gunzip `data/*.gz` before re-running). Everything below was recomputed in this session with my own code.

Evidence the rules never used:
- NCBI RefSeq Gnomon on the same assembly, including its own RNA-seq evidence per model;
- soybean, chickpea and common-bean proteomes from UniProt, searched with DIAMOND under the lock;
- INRAE's own UTRs and repeat annotation in the r1.9 GFF3;
- three v5c BAMs with a size-matched intergenic null;
- the INRAE MtExpress V3 atlas (the coordinator downloaded the matrix; the analysis is mine);
- Arabidopsis proteome coverage and a BUSCO-style embryophyta_odb10 check;
- a manual review of 172 genes, plus targeted genome analysis.

## Bottom line

The count is right, but the sentence "10,431 … are not intact protein-coding genes on the evidence" is **overstated**.

**What holds.** The 10,431 are exactly what the rules output (23.4 % of 44,594 r1.9 protein-coding genes). Independent evidence agrees for about 90 %:
- NCBI models only 9.8 % of them as protein-coding in the same frame (retained genes: 85.9 %).
- Each class has far fewer full-length homologs in other legumes than retained genes of the same length.

**What fails.**
1. **Most "unsupported ORFs" are transcribed.** The rules counted only EviAnn's transcript evidence on the T2T annotation. 3,322 of the 5,273 (63 %) have their own transcript evidence, and only 1,113 (21 %) have none from any source.
2. **The project's own rules give a different answer with INRAE transcript evidence.** About 1,375 genes would stay protein-coding, and about 3,150 unsupported ORFs would become lncRNA candidates.
3. **There are demonstrable rule errors**, detailed in F4–F8.

**Manual check** (30 random genes per class, judged on raw evidence; agreement on coding status):

| Class | Agreement (95 % CI) |
|---|---:|
| Unsupported ORF | 100 % (89–100) |
| Pseudogene | 90 % (74–97) |
| Gene fragment | 87 % (70–95) |
| Transposon | 80 % (63–90) |
| lncRNA candidate | 97 % (83–99) |

The unsupported-ORF label itself ("no transcript, homology or domain support") is right for only 13 of 30.

## 1. Verdict table

| # | Claim (report) | My finding | Verdict | Test | Severity |
|---|---|---|---|---|---|
| 1a | 5,273 unsupported, 2,096 pseudogene (+104 broken by corrections), 1,843 fragment, 635 TE, 582+2 lncRNA candidate/lncRNA = 10,431; 32,444 stay protein-coding | Reproduced exactly. The 32,444 include 20 r1.9 ncRNA genes re-annotated as coding (their `r19_biotype` is mislabelled), so the true figure is 32,424 | CONFIRMED (minor label bug) | same data recomputed | minor |
| 1b | 10,431 "are not intact protein-coding genes on the evidence" | 90.2 % have no NCBI same-frame coding model (1,020 do; 9.8 %, CI 9.2–10.4 %). 1,080 (10.4 %) have independent coding evidence: an intact NCBI same-frame model, or a full-length homolog in ≥ 2 legumes. About 1,375 would stay protein-coding under the project's own rules with INRAE evidence. Rule errors in F4–F8 | OVERSTATED | independent data + code reading | **blocker** (wording) |
| 1c | unsupported_orf = "no transcript, homology or domain support" | Not coding: well supported (NCBI models only 3.6 % as coding; 2.8 % have a full-length legume homolog vs 48 % expected for same-length coding genes; manual 30/30). "No transcript": false for 3,322 (63 %); 838 (16 %) are antisense to a real gene; only 1,113 (21 %) have no evidence. 66 are conserved full-length in ≥ 2 other legumes | OVERSTATED (definition wrong for most) | independent data; manual n = 30 | **blocker** |
| 1d | pseudogene (2,096) | NCBI: pseudogene 45.2 %, nothing 31.4 %, same-frame coding 16.5 %. 163 of those 346 are NCBI "LOW QUALITY" models (genome corrected), leaving 183 (8.7 %) that contradict. Manual 27/30, 2 uncertain, 1 wrong | CONFIRMED WITH CAVEAT | independent data; manual | should fix |
| 1e | gene_fragment (1,843) | NCBI: 72.6 % pseudogene or nothing; 16 % same-frame coding (146 sit inside a ≥ 2× longer NCBI gene). 55 use NCBI's model of the same locus as the "homolog". 657 (36 %) have INRAE UTRs and would be protein-coding under the project's own rule. Manual 26/30, 4 uncertain | OVERSTATED (moderately) | same | should fix |
| 1f | transposable_element (635) | Mostly right: 60.6 % lie in INRAE repeats (retained genes 16.5 %); 40 % have a TE-named legume best hit. But ≥ 43 have a same-frame NCBI model with a non-TE name (list in F4); 42 Arabidopsis genes and 3 BUSCOs lose their only Medicago counterpart through this class. Manual 24/30, 5 uncertain, 1 wrong | CONFIRMED WITH CAVEAT (systematic false positives) | independent data, code, manual | should fix |
| 1g | lncRNA_candidate 582 + lncRNA 2 | 99.5 % have INRAE UTRs; 97.8 % are expressed in stranded atlas libraries; NCBI calls 45 % lncRNA. Manual 29/30 and 2/2 | CONFIRMED (as candidates) | same | minor |
| 1h | Exemptions: curated genes, and pseudogene calls caused by a v6-specific base | Only 2 curated genes are reclassified, both broken by corrections (MtCMT2, MtNCR327). Curator-created models without a LeGOO name are not covered: 20 of 86 reclassified. The v6-base exemption matches one reason string only, so 6 pseudogene calls on ORFs intact on v5c slipped through | CONFIRMED WITH CAVEAT | code + data | should fix |
| 2 | Reliability "95–100 % (pseudogene/fragment/TE), 76 % (unsupported)" | The `val` sample was v6 genes whose class changed during tuning, not these 10,431. Reviewers were AI using the same evidence. 9,784 of 10,522 reclassified r1.9 genes (93 %) were never reviewed. My independent rates are above | NOT VERIFIABLE / OVERSTATED (TE, fragments) | code + manual n = 150 | **blocker** |
| 3a | 720 new genes: 444 protein-coding (58 transcript / 231 RefSeq / 155 homology+domain), 255 lncRNA, 21 candidates | Counts reproduced. Only 1/444 overlaps an r1.9 CDS (same strand). 314 (71 %) are already NCBI models at the same locus and frame; 247/252 of the RefSeq-supported ones are at the locus. 386 are protein-only EviAnn models. Only 39 have ≥ 10 reads in roots/shoot. 1 lncRNA (`MtrunA17c_CPg000010`) was placed on the v5 chloroplast genome. DNF4/NCR211 is still missing (F11) | CONFIRMED WITH CAVEAT | independent data | should fix |
| 3b | 20 ncRNA genes re-annotated as protein-coding | 9/20 have an NCBI same-frame model; 11/20 have ≥ 10 reads | CONFIRMED WITH CAVEAT | same | minor |
| 4 | (coordinator) UTR features mark INRAE transcript evidence | Re-derived to the decimal (F2). Validated against the atlas: retained genes with a UTR are expressed in 98.9 % of cases, without one 43.1 %. Caveat: the evidence is strand-ambiguous | CONFIRMED WITH CAVEAT | independent data | feeds 1c |
| 5 | (coordinator) 20 curator-created models overridden | 19/20 non-coding calls defensible, 1 uncertain. The class or reason is wrong for ≥ 7 (F9) | see F9 | manual + genome analysis | should fix |

## 2. Findings

### F1. Recount (test A)

- **Source of the 44,594.** 44,465 EuGene and 129 BioFileConverter mRNAs in the raw GFF3.
- **v5c rows with r1.9 protein-coding origin:** 42,979 (41,488 kept r1.9 models, 1,417 merged, 74 adopted).
- **Origin of the 10,522 reclassified genes** (v6 "decider" gene known):
  - 1,488 come from lifted v5 models that EviAnn never modelled, so "no transcript" is true by construction;
  - 620 come from an EviAnn "modified" model with a different protein than r1.9;
  - 4,529 of the unsupported ORFs come from EviAnn `protein_only` models, which are re-projections of the r1.6 RHN proteins themselves.

### F2. "Unsupported" means only "no EviAnn transcript evidence" (tests B, C, F; coordinator's UTR point)

**INRAE UTRs from the raw GFF3** (reproduces the coordinator's table exactly):

| Class | Both UTRs | No UTR | ≥ 10 reads (7 libs), both UTRs | ≥ 10 reads, no UTR |
|---|---:|---:|---:|---:|
| protein_coding (31,007) | 74.3 % | 19.4 % | 89.0 % | 3.8 % |
| unsupported_orf | 46.4 % (72 % have any UTR) | 28.0 % | 31.7 % | 4.9 % |
| pseudogene (2,200) | 31.1 % | 59.9 % | 58.7 % | 0.5 % |
| gene_fragment | 23.4 % | 64.2 % | 36.2 % | 0.2 % |
| transposable_element | 52.3 % | 30.7 % | 54.8 % | 2.1 % |
| lncRNA_candidate | 90.7 % | 0.5 % | 80.3 % | – |

**(1) Does EuGene add UTRs only with transcript evidence?**
- *Literature.* PubMed finds Pecrix et al. 2018 (doi:10.1038/s41477-018-0286-7) and the EuGene methods chapter by Sallet, Gouzy & Schiex 2019 (doi:10.1007/978-1-4939-9173-0_6), but no full text. The abstract only says EuGene is hybrid and "strongly relies on similarity information". I cannot confirm the statement from the literature.
- *Data.* Strongly consistent:
  - Stranded atlas: retained genes with a UTR are expressed in 98.9 % of cases, without one 43.1 %.
  - UTR lengths are not a default value; the most frequent lengths are 1–2 bp, i.e. evidence boundaries.
- *Caveat (strand-ambiguous).* 735 of the 838 unsupported ORFs that lie antisense to an NCBI coding CDS carry UTRs, but 93 % of their reads are on the other strand (own-strand share median 0.072; 588 of 626 below 0.2). The library-wide antisense rate is 0.073. Their UTRs record the sense gene's transcript.

**(2) Independent transcript evidence for the 5,273 unsupported ORFs:**
- *Stranded MtExpress:* ≥ 10 reads and CPM ≥ 1 in ≥ 3 of 1,105 stranded libraries, own strand, not antisense: 2,569.
- *INRAE UTR on a non-antisense ORF*, or an *NCBI lncRNA/coding model* at the locus (604): together with the atlas, **3,322 (63 %)**, of which 2,588 are < 100 aa and 734 are ≥ 100 aa.
- *Antisense only:* 838.
- *No evidence at all:* 1,113 (21 %).
- *Fair null:* size-matched random intergenic intervals in the three v5c BAMs reach ≥ 10 reads in 0.0 % of cases (n = 15,535), against 12.9 % of unsupported ORFs and 65.1 % of retained genes.
- *Atlas caveat:* even in stranded atlas libraries, 736/838 antisense ORFs look "expressed", which is consistent with strand leakage. The repeat-region null was not available.

**(3) What the project's own T7 rules give if INRAE UTRs count as transcript evidence** (simulated with the rule logic on the r1.9 ORF):
- unsupported_orf: 646 → protein_coding (≥ 100 aa) and 3,151 → lncRNA_candidate. Excluding antisense ORFs: 520 and 2,542.
- gene_fragment: 657 → protein_coding (the fragment rule requires "no transcript"; all have homology).
- TE called on homolog names: 72 → protein_coding.
- pseudogene: about 5, through the miniprot skip rule.

Net: about 1,375 genes (13 % of the 10,431) would remain protein-coding.

### F3. NCBI RefSeq on the same assembly (test B)

Frame-aware CDS overlap on the same strand, plus my own DIAMOND run of r1.9 against NCBI proteins. Shares per class (same-frame coding ≥ 50 % / NCBI pseudogene / lncRNA / coding on the opposite strand only / nothing):

| Class | Same-frame coding | Pseudogene | lncRNA | Opposite strand only | Nothing |
|---|---:|---:|---:|---:|---:|
| protein_coding (baseline) | 85.9 % | 2.0 % | 2.4 % | 0.1 % | 8.8 % |
| unsupported_orf | 3.6 % | 0.5 % | 7.3 % | 15.9 % | 72.1 % |
| pseudogene | 16.5 % | 45.2 % | 3.6 % | 0.0 % | 31.4 % |
| gene_fragment | 16.0 % | 8.0 % | 8.8 % | 0.4 % | 64.6 % |
| transposable_element | 27.6 % | 0.8 % | 1.6 % | 0.2 % | 67.6 % |
| lncRNA_candidate | 2.4 % | 0.3 % | 45.0 % | 9.8 % | 41.4 % |

- **Circularity.** An identical named RefSeq model was a support line in the rules, so by construction no unsupported_orf has one (0 found). The 191 same-frame NCBI models of unsupported ORFs are:
  - 153 "uncharacterized" and 38 named;
  - 153 have ≥ 90 % NCBI RNA-seq coverage, and 133 have intron support.
- **Pseudogene and fragment classes.** Where NCBI has a same-frame model, its protein is typically about 2× longer than the r1.9 ORF (median in-frame fraction of the NCBI CDS 0.47 and 0.51). These are truncated models of a longer gene, not proven pseudogenes.

### F4. TE rule: systematic false positives

**Domesticated-transposase genes called TE:**
- HARBI1/ALP1: `MtrunA17_Chr6g0478531` (82 % identity, full length in 2/3 legumes; NCBI identical named model, introns in 145 samples), `Chr1g0182341`, `Chr8g0391981`;
- DAYSLEEPER `Chr2g0333261`; RICESLEEPER `Chr2g0308821`, `Chr8g0383041`, `Chr8g0383081`;
- FAR1-RELATED SEQUENCE `Chr1g0149131`, `Chr2g0308841`;
- L10-interacting MYB `Chr1g0172731`; ANTAGONIST OF LHP1 `Chr4g0045251`.

**Non-TE genes caught by the lists:**
- `RNase_H2-Ydr279` is in `TE_PFAM`: RNase H2B `Chr3g0139161` is lost (a BUSCO; the only Medicago counterpart of At4g20325).
- The regex matches "polyprotein": chloroplast EF-Ts `Chr6g0486531` (PETs; the only counterpart of At4g11120).
- The regex matches "reverse transcriptase": telomerase reverse transcriptase pieces `Chr3g0088391`, `0088401`, `0088421`.
- Homolog names catch KCR1 `Chr3g0123201`/`0123211`, GMI1 `Chr1g0147011`, mettl16 `Chr4g0052601`, a TIR-NLR `Chr7g0256881`, plus extensin and DAN4.

**Scale.** 43 TE-class genes have a non-TE NCBI name, and 78 have full-length orthologs in ≥ 2 legumes.

**Fix.** Exempt the domesticated families listed above; remove `RNase_H2-Ydr279`, "polyprotein" and "reverse transcriptase" as standalone triggers.

### F5. Pseudogene test failure modes

Template statistics: median identity 79 %; 248 templates below 60 % identity; 709 calls rest on a single disablement; 1,682 templates are RefSeq predictions.

1. **Own-template calls.** 7 calls use the gene's own v5 protein as the "homolog". 6 of them are intact on v5c, e.g. `MtrunA17_Chr4g0054661` (AT-hook AHL protein with an identical named NCBI model) and `Chr1g0206521`, plus `Chr1g0196571`, `Chr1g0204141`, `Chr4g0068681`, `Chr5g0429211`. They were not exempted because C6's regex matches only "lifted v5 CDS…". Only 1 has a strict-block v5/v6 difference in its CDS.
2. **Template = NCBI's intact model of the same locus.** `Chr5g0410461` (PGG protein; NCBI 853 aa, not low-quality, 98 % RNA-seq coverage).
3. **Diverged paralog as template.** `Chr8g0354561` (CYP72A tested against Swiss-Prot CYP72A63), although NCBI models an intact same-frame protein.

### F6. Fragment rule

- **Same-locus homolog.** 55 fragments use NCBI's model of the same locus as the homolog: they are truncated models of real genes. 26 of these have ≥ 90 % NCBI RNA-seq coverage.
- **Rule order.** The fragment rule fires before the support check, so identical named RefSeq models are overridden: `Chr7g0258711` (PP2C 43), `Chr4g0003071` (RLP 9b), `Chr5g0404671` (AAA-ATPase, 88 % RNA-seq coverage).
- **Threshold bug.** `pid >= (35 if h in hs[:2] else 60)`: membership in `hs[:2]` shifts when Swiss-Prot or Arabidopsis hits are absent, so RefSeq and v5 homologs are accepted from 50 % identity instead of the documented 60 %.

### F7. Class taken from the wrong object

- **First-listed class.** C6 takes `v6cls[0]` when no v6 counterpart is protein-coding. 88 genes have ≥ 2 different v6 classes, so their class depends on gene order. Example: 19 "unsupported_orf;readthrough" and 17 "gene_fragment;readthrough", where readthrough would have mapped to protein_coding.
- **Different ORF.** 620 classes were computed on an EviAnn "modified" ORF. Example: the 440-aa curator P450 got "gene_fragment" from a 95-aa EviAnn piece.

### F8. Organelle genes classified through nuclear copies

8 organelle genes were classified through nuclear NUPT/NUMT copies in v6:
- unsupported_orf: `MtrunA17_CPg0492751`, `CPg0492861`, `MTg0490531`, `MTg0491411`, `MTg0491441`, `MTg0491811`, `MTg0491871`;
- gene_fragment: `MtrunA17_MTg0491961`.

### F9. Nothing important lost? (test E)

**(i) Arabidopsis coverage.** Arabidopsis genes with a good hit: 22,868 among all r1.9 proteins, 22,873 in the v5c protein-coding set, so no net loss. But 51 Arabidopsis genes now have their only Medicago hit among reclassified genes: 42 through the TE class (including PETs, RNase H2B, RNH1C `Chr2g0329701` and HARBI1-like nucleases), 5 through fragments and 4 through pseudogenes.

**(ii) BUSCO-style completeness** (embryophyta_odb10, 1,614 genes; lineage score cut-offs; complete if matched length ≥ mean − 2 sd):

| Protein set | Complete | Fragmented | Missing |
|---|---:|---:|---:|
| r1.9, all proteins | 98.3 % | 18 | 10 |
| r1.9, only genes v5c keeps protein-coding | 98.0 % | 18 | 15 |
| v5c protein-coding set | **99.3 %** | 1 | 10 |

v5c gains 22 BUSCOs (merged split genes) but loses 5:
- 3 through the TE class: 157312 (RNase H2B), 161537 (`Chr3g0121521`, a conserved "reverse-transcriptase-like" gene), 180395 (`Chr4g0015181`);
- 1 through a fragment call: 216839 (`Chr5g0445481`);
- 1 through masking of contig 0c12: 58192, whose chromosomal copy `Chr4g0077041` is only fragmentary. This is for the redundant-contig auditor.

**(iii) Curated, cited, TF and highly expressed genes.** Reclassified: 2 curated, 82 cited, 40 TFs, 211 highly expressed. I inspected the top 50: about 37 hold up, about 7 are uncertain, and about 6 look wrong:
- `Chr3g0100711` and `Chr4g0068251`: short "unsupported" ORFs with full-length homologs in 3/3 and 2/3 legumes;
- `Chr1g0193111`: conserved and transcribed;
- `Chr3g0136001`: a WRKY50 piece that NCBI models as a full gene, called lncRNA_candidate;
- `Chr8g0354561` (CYP72A, F5);
- `Chr5g0412921`: an ABCC3 protein of 1,033 aa where NCBI models a longer intact protein.

**Curator-created models (coordinator's request).** 90 created; 86 in r1.9; 20 reclassified, each judged on raw evidence:

- **MtN1 copies — pseudogenes, not "unsupported".** `Chr6g0458674`, `0458734`, `0458784`, `0458804` (24 aa each) are exon 1 of MtN1 (nodulin-1 defensin) copies: `MERKTLASLCFFLIV(F)LLAA` followed by a `C|GTAAGT` donor read into the intron (`RKFIL*`).
  - The mature-domain exon is absent in two.
  - In the other two it is a diverged remnant that cannot be spliced in frame and has lost its stop.
  - Control: the same method recovers the true 73-aa MtN1d model.
- **P450 `Chr4g0046634` (440 aa) — a pseudogene, not a "fragment".**
  - Against intact CYP82D47 it lacks about 100 aa in two internal blocks, exactly where the curator placed unusual introns.
  - NCBI calls the locus a pseudogene.
- **Correct as classified:**
  - `Chr7g0235264`: NCR signal peptide followed by a stop;
  - `Chr8g0390424` and `Chr8g0390444`: pieces of a degenerate PDR locus with 8 frameshifts;
  - `Chr1g0198984` (U-box), `Chr3g0094654` (rps19 NUPT), `Chr4g0017184` (rpl2 NUPT, with a GT-AA "intron");
  - `Chr5g0443184` (TE).
- **No coding evidence; keep with a "curator-created" flag:** `Chr6g0483354`, `Chr7g0252794`, `Chr2g0308634`, `Chr2g0308637` (the last two have INRAE UTRs), `Chr1g0198154` (antisense).
- **Transcribed — lncRNA_candidate, not unsupported:** `Chr8g0368434` (82 own-strand reads; NCBI lncRNA).
- **Uncertain:** `Chr7g0252797` (NCBI models a 118-aa ORF with 100 % RNA-seq coverage).
- **DNF4 locus:** `Chr4g0018034` (F11).

### F10. Manual sample (test G)

Seed 20261111. Evidence cards are in `out/G_cards.txt`, verdicts with rationales in `out/G_verdicts.tsv`.

| Class | Agree | Uncertain | Disagree | Agree % (95 % CI) | Label right / questionable / wrong | Report's figure |
|---|---:|---:|---:|---|---|---|
| Unsupported ORF | 30 | 0 | 0 | 100 % (89–100) | 13 / 11 / 6 | 76 % |
| Pseudogene | 27 | 2 | 1 | 90 % (74–97) | 26 / 3 / 1 | 96 % |
| Gene fragment | 26 | 4 | 0 | 87 % (70–95) | 24 / 5 / 1 | 95 % |
| Transposon | 24 | 5 | 1 | 80 % (63–90) | 27 / 1 / 2 | 100 % |
| lncRNA candidate | 29 | 1 | 0 | 97 % (83–99) | 29 / 1 / 0 | – |

### F11. New genes, and a missing essential gene (test H)

- **The 444:** 1 overlaps an r1.9 CDS on the same strand; 48 overlap at UTR/ncRNA level; 24 overlap on the opposite strand. 314 (71 %) are NCBI same-frame models at the locus. The project's "CDS overlap 0 %" note compares v6 coordinates with v5 coordinates and is meaningless.
- **30 sampled at random:** 21 are NCBI-supported, 2 transcript-supported, 7 protein-only. For one of these, `MtrunA17c_Chr5g000290`, the "RefSeq" support is a paralog at another locus.
- **TE consistency:** 7 new genes carry TE-like names (RICESLEEPER-4-like, MAIN-LIKE), inconsistent with how r1.9 genes were treated.
- **DNF4/NCR211 is missing from every annotation.** DNF4 is essential for bacteroid survival (Kim et al. 2015, PNAS, doi:10.1073/pnas.1500123112). At v5 Chr4:13,134,188–13,136,665 (+), the v5 sequence carries a canonical NCR gene:
  - exon 1 starts at 13,134,372 and encodes `MAEILKFVYNAILFVSLYLLVIYGD`;
  - an 86-nt GTAAGT…TTACAG intron follows;
  - exon 2 encodes `RECDTDTECQKKFPGVNAHHLWCDNGNCVSYPK` (C-x5-C-x13-C-x4-C); total 58 aa.

  How each annotation handles the locus:
  - r1.9 has `Chr4g0018031`, an **ncRNA** model carrying the LeGOO name MtNCR211, plus the curator's 86-aa `Chr4g0018034`, a different ORF about 1.8 kb downstream.
  - NCBI annotates an lncRNA; Mt4.0's MTR_4g035705 is a wrong 31-aa read-through.
  - v5c keeps the ncRNA and calls the 86-aa ORF "unsupported".

  The v6-based missing-genes step therefore did not make v5c complete.

### F12. Expression summary (test C)

Share with ≥ 10 reads (or expressed, for the atlas):

| Dataset | protein_coding | unsupported | pseudogene | fragment | TE | lncRNA cand. |
|---|---:|---:|---:|---:|---:|---:|
| 7 libraries | 69.6 % | 22.6 % | 20.0 % | 9.5 % | 32.0 % | 78.2 % |
| 3 BAMs, own strand | 65.1 % | 12.9 % | 13.9 % | 6.0 % | 23.0 % | 60.8 % |
| Intergenic null, 3 BAMs | 0 % | 0 % | 0 % | 0 % | 0 % | 0 % |
| Stranded atlas | 88.0 % | 62.7 % | 48.2 % | 37.3 % | 66.9 % | 97.8 % |
| Lenient atlas | 90.0 % | 68.5 % | 56.2 % | 43.8 % | 74.2 % | 98.5 % |

Roots and shoots alone say nothing about nodule-, seed- or flower-specific genes; the atlas covers those tissues, with the antisense and overlap caveats above.

## 3. Wording the evidence supports (test I)

> "Under our rules, 10,431 of 44,594 r1.9 protein-coding models (23 %) lack evidence of encoding an intact protein:
> - 5,273 short ORFs (median 73 aa) without a domain or conserved homolog;
> - 2,096 probable pseudogenes and 1,843 fragments of conserved proteins;
> - 635 transposon-derived ORFs;
> - 584 transcripts with short ORFs (lncRNA candidates).
>
> NCBI's independent RefSeq annotation of the same assembly treats 90 % of them as non-coding or does not annotate them. About 1,000 (10 %) have independent evidence of coding and should be treated as uncertain. These are evidence-based calls kept as a `gene_class` attribute, not experimental results."

| Class | Supported claim | Must not claim |
|---|---|---|
| Unsupported ORF | "ORFs without coding evidence". Add: 63 % lie in transcribed, lncRNA-like loci; 16 % are antisense to a gene; 21 % show no transcription anywhere. Flag the 66 conserved in ≥ 2 legumes for review | "no transcript support" |
| Pseudogene | "Probable pseudogenes: truncated remnants of a longer homolog with frameshifts or stops. NCBI calls 45 % pseudogenes, leaves 31 % unannotated, and models 9 % as intact" | "disabled copy" for every gene |
| Gene fragment | "Pieces of conserved proteins, mostly degenerate copies; ≥ 55 are truncated models of real genes" | "no transcript evidence" (36 % have INRAE UTRs) |
| TE | "Transposon-derived ORFs; a minority are domesticated families" | Apply to the ≥ 43 genes with non-TE NCBI names; reclassify those |
| lncRNA candidate | As stated | – |
| Reliability | Use this audit's independent rates: 80–100 % depending on class | "95–100 % / 76 %" |
| Missing genes | "444 protein-coding genes absent from INRAE r1.9; 71 % are also in RefSeq" | "missing from v5"; that v5c is now complete |

**Fairness to the v5 authors.** UTR-bearing r1.9 models reflect INRAE's own transcript evidence, so the dispute is a definitional choice about short transcribed ORFs, not an error by the authors. NCBI also has about 32,000 protein-coding genes on this assembly, and 2,737 of the genes v5c retains have no NCBI model either.

## 4. What I could not check

- **T2T RNA tissues.** Which tissues the T2T authors' RNA-seq covered (Shen et al. 2025 is not in PubMed).
- **EuGene UTRs.** The UTR behaviour is not confirmed from the literature; the data support it.
- **Miniprot.** No genome-wide re-run of the pseudogene test.
- **INRAE-evidence outcome.** It is simulated with T7's rule logic rather than by re-running T4–T7 (about ±5 %).
- **Synteny / dN/dS.** Not tested for the legume-conserved ORFs.
- **Atlas null.** The repeat-region matrix was unavailable. The per-gene atlas API was too slow (about 25 s per gene), so I stopped it after 33 genes and used the coordinator's matrix instead.
- **Sequence corrections.** The v6 base accuracy behind the 104 correction-broken genes (e.g. MtNCR327) belongs to audit-seq and the coordinator.
- **DNF4 transcript.** The gene structure was not checked against nodule RNA reads.

## 5. Reproduction

All scripts are in `scripts/` and use `S/tools/venv_de/bin/python`; heavy jobs ran under `flock S/audit/heavy.lock`.

| Test | Scripts |
|---|---|
| A, recount | `A_recount.py` |
| B, NCBI | `B_ncbi.py`, `B_summary.py` (DIAMOND output in `data/r19_vs_ncbi.tsv.gz`) |
| C, expression | `C_expr_fc.py`; `C_expr_bam.py` + `C_summary.py`; `C_antisense.py`; `C_atlas.py` |
| D, legumes | `D_E_diamond.sh`, `D_legumes.py` |
| E, coverage and completeness | `E1_ath.py`; `E2_busco_run.sh`, `E2_busco_score.py`; `E3_list.py`, `E3_curator_models.py`, `E3_structure.py`, `E3_mtn1.py` |
| F, rules | `F_decider.py`, `F_utr.py`, `F_audit.py`, `F_repeats.py` |
| G, manual sample | `G_sample.py`, `G_cards.py`, `G_verdicts.py` (Pfam: `hmmsearch --cut_ga` on `data/cards_query.faa`) |
| H, new genes | `H_newgenes.py` |
| Independent-evidence union | `out/I_indep_coding.log` |

Outputs are in `out/`.
