## audit-tf — final report

**The report file was not written.** The harness refused `REPORT.md`, because subagents may not write report files. The full report is below; please save it as `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/audit-tf/REPORT.md`. Everything else is in `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/audit-tf/`:
- `scripts/` (start with `scripts/run_all_audit.sh`, which lists every command in order)
- `judgements/S1..S6_my_calls.tsv`, my blind calls, written before I read the project's rationales
- `out/`, the per-gene tables

All numbers were recomputed in this session with my own code from:
- the raw INRAE r1.9 release and its raw InterProScan 5 r87 output;
- PlantTFcat, iTAK, E2P2, LeGOO, UniProt and PlantTFDB;
- NCBI RefSeq;
- my own NCBI-BLAST searches against Swiss-Prot 2026_03 and the Arabidopsis proteome. I did not use the project's DIAMOND hits.

Where I used a project table, it was only to define a sample frame or to read the project's call.

---

### Bottom line

- **Counts:** all reproduce exactly (3,458; 1,383; 494/295/130/94/44; 726 of 8,097; 42 of 4,403; 2,421; 81 % vs 58 % of 26,210; 95.8 %/94.5 %; 2,058). Both worked examples are right in every detail.
- **The core biology holds:** none of the 1,383 is a sequence-specific DNA-binding TF.
  - Blind sample 60/60 (95 % CI 94–100 %).
  - Most are RING/SINA E3 ligases, core histones, WD40/β-propeller proteins, and retroelement or RNA-binding proteins. PlantTFcat's family rules place all of these in "transcription factor" families.
- **Blocker: "1,383 genes labelled as TFs" is not correct.**
  - 214 of the 1,383 carry PlantTFcat's class "transcription factor **interactor and regulator**", which is not a TF claim. All 130 "CCHC" genes and all 24 Aux/IAA genes are in this group.
  - 75 carry compound classes ("…& chromatin remodeling", "response regulator and transcription factor").
  - Only **1,094** published names contain the plain phrase "transcription factor <family> family".
  - At least 8 of the 1,383 are TF genes with truncated v5 models, by the project's own descriptions.
- **Blocker: "apparently ID-mapping errors" is wrong for 25 of the 42 curated contradictions.**
  - These are numbered family names that LeGOO copied faithfully from two published genome-wide family surveys.
  - For 38 of the 40 cases that have a Mt4.0 ID, the v5 protein is the same protein as the Mt4.0 gene the curators listed.
- **Blocker: one E2P2 example is wrong.** "Akuammiline synthase" is not an INRAE name. It was the project's own pre-QA pipeline name.
- **Claim 6 is overstated.** In a blind sample of 25 "function assigned" placeholder genes, 13 names rest only on PANTHER/TAIR labels with no domain or homology support. Examples: "Ephrin-A3 protein", "Son of sevenless protein", "BNACNNG33880D protein".
- **Benchmarks are computed correctly but over-interpreted.**
  - The TF benchmark is partly circular: PlantTFDB was both an input to the calls and the reference.
  - The RefSeq benchmark measures wording overlap. Even published names the project itself judged correct fail it 35 % of the time.
- **New false negatives in the TF table.**
  - 4 of the 7 curated NF-YC genes (MtNF-YC1, -C2, -C3, -C4) are called non-TF.
  - Cause: the project's "core histone outscores CBF/NF-Y" rule, applied at margins of 0–3 bits.
  - All four are missing from `transcription_factors.tsv`.

---

## 1. Verdict table

| # | Claim as stated | What I found | Verdict | How tested | Severity |
|---|---|---|---|---|---|
| 1 | Published name comes from whichever tool "wins"; a PlantTFcat/iTAK regulator call overrides the InterPro-based name | Where only the label and InterPro compete, the label wins **3,268/3,268**. Curated names beat the label (879) and *M. truncatula* Swiss-Prot names beat it (3). Where E2P2 also predicts, INRAE **concatenates** label and activity (183) or drops the label (73). PlantTFcat's call is used whenever both tools called a gene (2,478/2,478). | CONFIRMED WITH CAVEAT | Raw INRAE release recomputed | minor |
| 2a | 3,458 genes have a PlantTFcat/iTAK-derived name | 3,458 exactly (template "…<class> <family> family" in PRODUCT, no curated name) | CONFIRMED | Raw data recomputed | — |
| 2b | 1,383 of them are not DNA-binding TFs | Blind sample 60/60 not sequence-specific TFs (CI 94.0–100 %). Raw-domain screen finds ≤8 truncated TF-gene models. | CONFIRMED (biology) | Independent data (INRAE InterProScan, own BLAST); manual n=60 | — |
| 2c | "1,383 genes **labelled as TFs**" (V5_ISSUES_REPORT §1, row 9) | 214 are "TF interactor and regulator"; 75 compound; 1,094 plain "transcription factor"; ≥8 TF genes with truncated models | OVERSTATED | Raw PRODUCT strings; project code (`10_apply_review.py` l.107, `09_evaluate.py` l.42 use a bare substring test) | **blocker** |
| 2d | 494 "C2H2" (RING/SINA E3, U1-type, enzymes) | 494 exactly. 425 ubiquitin-system (409 RING-type, 11 SINA); 20 U1-type; 23 classic C2H2 fingers in non-TF proteins (PCF11, MBD, REXO, SERRATE, TFIIH Ssl1, SUVR5 pieces). PlantTFcat was mostly triggered by RING entries IPR001841/IPR018957. | CONFIRMED | Raw InterProScan + PlantTFcat `ipr_accs` | — |
| 2e | 295 "WD40 scaffolds" | 295 exactly, but only **213** have WD40 repeats. 82 are other β-propellers (21 strictosidine-synthase-like, S9 peptidases, BNR, TolB-like…). 18–20 are TOPLESS/LEUNIG-type co-repressors. | CONFIRMED WITH CAVEAT | Raw InterProScan | minor |
| 2f | 130 "CCHC zinc knuckles" counted as TF labels | **All 130 are labelled "TF interactor and regulator"**, not "TF". Biology: 59 retroelement, 34 RNA-binding, 11 RBR E3 ligases, rest other. | Count CONFIRMED; counting as TF labels WRONG | Raw data | should fix |
| 2g | 94 "Hap3/NF-YB" (histones, NC2, DNA pol ε) | **78 core histones** (25 H3, 22 H2B, 18 H2A, 13 H4); **11 TFIID TAFs**, not mentioned in the report; 1 POLE3/DPB4-like; 1 NC2/NF-Y-like; 1 CENP-S; 1 SET/NAP chaperone; **1 truncated NF-YC TF gene** (MtrunA17_Chr8g0376351) | CONFIRMED WITH CAVEAT | Raw InterProScan/PANTHER | minor |
| 2h | 44 "GRF" = GRF-type zinc fingers, not growth-regulating factors | PlantTFcat used IPR010666 (zf-GRF) for all 44. The genuine GRFs (QLQ+WRC) were labelled by PlantTFcat "C3H-WRC/GRF, TF interactor and regulator". | CONFIRMED | Raw PlantTFcat + InterProScan | — |
| 2i | (implicit) these are INRAE's errors | INRAE reproduced PlantTFcat's class strings verbatim. PlantTFcat itself classed 1,045 of the 1,383 as plain "transcription factor". iTAK called 111 of them TF (OFP 21, Tubby 16) and 90 TR. | fairness issue | Raw data | should fix |
| 3 | Chr4g0030951 is histone H2B; Chr5g0424971 is a SINA-like E3 | Both confirmed from every raw source (details in F5) | CONFIRMED | Raw rows from all sources; RefSeq GFF | — |
| 4a | E2P2: 726 of 8,097 partly or not supported | 726 = 408 partly + 318 not supported. Blind n=40: **19 wrong, 15 partly right, 6 correct (EC-named or correct but generic)**. Agreement 34/40 = 85 % (CI 71–93 %). | CONFIRMED WITH CAVEAT | Manual sample n=40 | should fix |
| 4b | Examples "codeine 3-O-demethylase", "akuammiline synthase", "methanosarcina-phenazine hydrogenase" for NdhE | Codeine 3-O-demethylase: 31 INRAE genes, real. Methanosarcina-phenazine hydrogenase: 3 genes, all NdhE/ND4L (HAMAP MF_01456), real. **"Akuammiline synthase" appears in no INRAE or GenBank name.** It is the project's own pre-QA name (`quality_control.md`, rows for MtrunA17_Chr8g0361781 and MtrunA17_Chr1g0199561; INRAE name "Putative alcohol O-acetyltransferase"). | WRONG (one example) | Grep of all raw INRAE/GenBank files | **blocker** |
| 5a | 42 of 4,403 curated names contradicted | Blind 41/42 (CI 88–99.6 %). For MtFLOT7\|MtVPY only an EST-derived co-name is wrong; MtVPY (VAPYRIN) is correct. **42 is a lower bound:** 5 more curated genes have verdict "not supported" without the counted suffix (MtSPX → WRKY, MtNodGRP25 → GARP/HHO TF, NC2 alpha-4, MtPCY28\|MtVRN1.5, MtPUB10), and MtHAG10 (eIF4B/4H-like, no GNAT domain) was missed. | CONFIRMED (lower bound) | Manual n=42; LeGOO; UniProt | minor |
| 5b | 18/20 MtFIE are other WD40s; MtCYP96J18 = VPS2; MtPDF2 = PP2A-A; MtHDMA4/5/7/8/9 = SWI3 | All confirmed. MtFIE: LEUNIG/LUH, WDR5A/B, PRL1, HIRA ×2, TAF5, coatomer α/β′, THO3, HOS15, VIP3, katanin p80, PRP4. Others: VPS2.3 78 %; PP2A Aβ 89 %; SWI3A/B/C/D. | CONFIRMED | Own BLAST + raw domains | — |
| 5c | "MtFIE" assigned to 20 genes | A **numbered series** MtFIE.1–.20, one Mt4 ID each (MtFIE.11 is also MtGbeta1), copied from one paper | CONFIRMED WITH CAVEAT | LeGOO xlsx; PubMed full text | should fix |
| 5d | "apparently ID-mapping errors" | **Wrong for 25/42**: faithful copies of published family surveys. **Plausible for about 16** (F7). | WRONG as a general explanation | LeGOO; INRAE correspondence and SSP tables; UniProt; PubMed | **blocker** |
| 6 | 2,421 placeholder genes now have an evidence-based function | 2,421 exactly. Basis: 58 % PANTHER label only; 22 % domain-only names; 96 % unreviewed. Blind n=25: 7 supported, 4 domain/fragment-level, **13 unsupported** (52 %, CI 34–70 %), 1 uncertain. | OVERSTATED | Manual n=25 | should fix |
| 7a | 81 % vs 58 % agreement with RefSeq (26,210 loci) | Reproduced exactly (21,244 / 15,297). Pipeline alone: 79.7 %. Reviewed genes rose 72.7 → 83.7 % after reviewers saw the RefSeq name on their cards. 1,323 placeholders score 0 by construction (61.5 % vs 83.4 % without them). Published names judged "Consistent" by the project pass only **65.2 %**. | Computation CONFIRMED; interpretation OVERSTATED | Recomputed with splits | should fix |
| 7b | TF calls 95.8/94.5 vs PlantTFDB; published 54.5/80.1; PlantTFcat 56.7/95.7; iTAK 92.4/94.7 | All reproduced exactly. Rules alone (pre-review) give 94.5/95.4. **1,460 of 1,851 evaluable calls were auto-confirmed because they match PlantTFDB** (100 % by construction); the 391 reviewed calls score 80.1 %. Reviewers saw the PlantTFDB family. Several rules use homology to PlantTFDB's own *M. truncatula* proteins. Strict comparators: published 57.2/79.1; PlantTFcat 60.6/93.8. | Computation CONFIRMED; OVERSTATED as an independent accuracy measure | Recomputed | should fix |
| 8 | 2,058 DNA-binding TFs; DAP-seq recommendations | 2,058 and the five recommendation counts (1,418/499/141/108/1,448) reproduced. FN: **MtNF-YC1/2/3/4** excluded. ≥8 TF-gene fragments among the 1,383 get "exclude" instead of "clone from full-length". MtFDb is a truncated bZIP called TF without a model flag. | CONFIRMED WITH CAVEAT | Recomputed + manual | should fix |
| 9 | "TF status follows PlantTFDB: sequence-specific DNA binding" | Accepts non-sequence-specific PlantTFDB families (GRAS, Whirly incl. mitochondrial WHY2, LSD, DBB, SWC4/DMAP1, CDC5). Is **stricter** than PlantTFDB for C2H2 (`NON_TF_CONTEXT`: "PlantTFDB keeps these; we do not") and for NF-Y. | CONFIRMED WITH CAVEAT | Code reading; PlantTFDB Ath list | should fix |
| 10 | "RefSeq never used to choose a name" | True for automatic naming (`07_integrate.py`: RefSeq feeds only confidence and the published-name verdict). But RefSeq names appear on review cards (`08_make_review_cards.py` l.72–73), and reviewers revised 674 descriptions. | CONFIRMED WITH CAVEAT | Code reading + benchmark split | minor |
| 11 | Skeptic upheld 98 % of 2,783; 61 overturns; judge sided with skeptic in 56 | 2,722/2,783 = 97.8 %; 61; judge: skeptic 56, reviewer 4, new call 1. All roles are AI. | CONFIRMED | `review_decisions.tsv` | — |
| 12 | Four v6 flips never applied to v5 | v5 models are truncated (F12). Full-length RefSeq TFs exist at the same loci. v5 already labels all four "TF gene with incomplete v5 model: clone from the full-length model". **No v5 change needed.** | CONFIRMED (v5 consistent) | Own sequence analysis, RefSeq, hmmsearch | — |

---

## 2. Findings

### F1. How INRAE built PRODUCT (claim 1)

Scripts: `a2_provenance.py`, `a6_precedence_final.py`.

**Where REGULATOR comes from**
- REGULATOR and REGULATOR_TYPE are PlantTFcat's family and class for all 4,172 PlantTFcat-called genes.
- iTAK supplies them only for the 241 genes PlantTFcat did not call.

**Naming template**
- PRODUCT is "Putative <class> <family> family" for 3,205 genes.
- The class is PlantTFcat's string, copied verbatim. The only change: INRAE dropped "novel" from "putative novel …" classes, which affects 19 of the 1,383.

**Precedence among the 4,413 regulator-called genes**

| Outcome | Genes |
|---|---:|
| Curated name used | 879 |
| *M. truncatula* Swiss-Prot name used | 3 |
| Label + E2P2 activity concatenated (e.g. "Putative strictosidine synthase transcription factor WD40-like family") | 183 |
| Label + kinase class concatenated | 4 |
| E2P2 activity used, label dropped | 73 |
| Label alone | 3,271 |
| Label vs InterPro only: label used | 3,268/3,268 |

**Suggested wording:** "INRAE's PRODUCT follows a fixed priority: curated name > *M. truncatula* Swiss-Prot name > PlantTFcat (or iTAK) regulator class / iTAK kinase class / E2P2 enzyme name (sometimes combined) > InterPro summary. Wherever a regulator call and InterPro competed, the regulator label was used (3,268/3,268)."

### F2. "1,383 labelled as TFs" counts 289 names that are not plain TF claims (blocker)

Script: `a4_counts.py`.

| Published wording among the 1,383 | n |
|---|---:|
| "…transcription factor <family> family" (plain) | 1,094 |
| "…transcription factor interactor and regulator…" | 214 |
| "…transcription factor & chromatin remodeling…" (and variants) | 58 |
| "…response regulator and transcription factor RR-A-type…" | 9 |
| "…transcription factor and/or regulators…" | 8 |

- The 214 are: CCHC 130, AUX-IAA 24, LIM 17, FHA-SMAD 16, LisH 13, Znf-B 9, C3H-WRC/GRF 5.
- For Aux/IAA, the INRAE label "transcription factor interactor and regulator" is accurate.
- The same substring rule also affects the totals:
  - 230 of the 3,276 "TF claims" are interactor labels;
  - the benchmark's 2,758 "published TF calls" are inflated in the same way.

### F3. Composition of the 1,383 (test B)

Scripts: `b2_classify.py`, `b5_biocat.py` → `out/the_1383_biocat.tsv`. The classification is rule-based on INRAE's own InterProScan r87, independent of the project's Pfam scan. It is validated by my blind sample: manual 8/60 = 13 % transcription-related (CI 7–24 %) vs 13.1 % by the rules.

| Category | All 1,383 | Plain "TF" names (1,094) |
|---|---:|---:|
| Ubiquitin system (RING/SINA/RBR/F-box/U-box) | 487 | 463 |
| RNA binding/processing | 107 | 66 |
| Transposon / domesticated transposase | 83 | 4 |
| Enzymes / transporters / other defined function | 74 | 65 |
| Other domain-only (β-propellers, zf-GRF, LIM, DUFs) | 313 | 266 |
| Core histones | 78 | 78 |
| Transcription-related: TF co-regulators (Aux/IAA, OFP, TIFY, TOPLESS/LEUNIG, LWD, VQ, GIF) | 81 | 54 |
| Transcription-related: chromatin (JmjC, SUVR5, MBD/CW, ARID, DDT, YEATS, EAF1, ADA2) | 68 | 28 |
| Transcription-related: general machinery/coactivators (TAFs, TFIIF, TFIIH, SPT6, MBF1, PC4) | 32 | 30 |
| TF-family proteins or fragments without a qualifying DBD | 36 | 24 |
| No InterProScan hit | 24 | 16 |

**PlantTFDB's own *M. truncatula* list contains 23 of the 1,383.** Membership was mapped via INRAE's Mt4.0v2 table.
- 19 are non-TFs that PlantTFDB's broad rules include, for example U2AF35, ZRF1, POLE3, JJJ1, PUX2, SOSEKI and SUVR5 pieces, plus an ARID-HMG protein that PlantTFDB lists as "YABBY" (a mapping artefact).
- At least 4 are truncated TF genes:
  - EIN3 fragment MtrunA17_Chr7g0260281 (126 aa)
  - Tesmin/CPP MtrunA17_Chr1g0205001
  - ARR-B receiver-only MtrunA17_Chr4g0010001 (91 aa)
  - ET/HRT-like MtrunA17_Chr6g0488421

**At least 8 of the 1,383 are TF genes with truncated models**, by the project's own descriptions:
- MtrunA17_Chr1g0205001, Chr4g0010001, Chr6g0472261, Chr6g0488421, Chr7g0260281, Chr7g0262671, Chr7g0262681, Chr8g0376351 (NF-YC4-like).
- All 8 carry "not a DNA-binding TF" and "exclude", contrary to the project's own convention ("TF homolog… incomplete gene model"; "clone from full-length model").

### F4. Sub-group corrections

- **WD40-like (295):** 213 carry WD40 repeats (PF00400/SM00320/PS50082). The other 82:
  - 21 strictosidine-synthase-like propellers;
  - 49 superfamily-level-only propellers;
  - 11 without any propeller signature;
  - 1 with no hit.
- **Hap3/NF-YB (94):** the report omits the 11 TFIID TAFs. "NC2" applies to at most 1 gene, and 1 is a truncated NF-YC.
- **CCHC (130):** these are not TF labels (F2).

### F5. Worked examples (claim 3): confirmed

**MtrunA17_Chr4g0030951**
- PRODUCT "Putative transcription factor Hap3/NF-YB family". PlantTFcat class "transcription factor", triggered only by IPR009072 (the generic histone fold).
- INRAE's own evidence:
  - IPR summary "putative histone H2B";
  - INRAE's own UniProt BLAST: H2B1_MEDTR (Q1S9I9) 98.6 %;
  - Blast2GO "probable histone H2B.1".
- InterProScan: SMART h2b3 50–146 (E=1.2e-73); PROSITE PS00357; PANTHER H2B.1.
- RefSeq LOC11416780 "probable histone H2B.1".

**MtrunA17_Chr5g0424971**
- PRODUCT "Putative transcription factor C2H2 family". PlantTFcat triggered by IPR001841 (RING).
- InterProScan: Pfam Sina 62–222; PROSITE SIAH-type ZnF 73–131; ubiquitin domain 254–324; PANTHER SINA-like 4. No C2H2 DBD signature.
- RefSeq LOC11425847 "E3 ubiquitin-protein ligase SINA-like 7".

### F6. E2P2 names (claim 4)

Blind n=40 (`judgements/S4_my_calls.tsv`):

| My call | n | Share (95 % CI) | Extrapolated to the 726 |
|---|---:|---|---|
| Wrong | 19 | 47.5 % (33–63 %) | ~345 (240–455) |
| Partly right | 15 | 37.5 % (24–53 %) | ~270 |
| Correct (EC-named or generic) | 6 | 15 % (7–29 %) | ~110 (50–210) |

**Wrong examples**
- γ-tubulin MtrunA17_Chr7g0275431 named "purine-nucleoside phosphorylase"
- monothiol glutaredoxins MtrunA17_Chr2g0286271 and Chr4g0066801 named "thioredoxin-disulfide reductase"
- six kinase-less LRR-RLP fragments named "non-specific serine/threonine protein kinase"
- NdhE MtrunA17_Chr4g0000751 named "methanosarcina-phenazine hydrogenase"
- L-cysteine desulfhydrase MtrunA17_Chr1g0193981 named "isopenicillin-N epimerase"

**Correct names the project calls "partially consistent… too vague"**
- two EF-1α pieces named "protein-synthesizing GTPase", which is the EC 3.6.5.3 name: MtrunA17_Chr2g0298371, Chr2g0318291
- CSLC5 named "glycosyltransferase": Chr3g0139081
- MIF tautomerase named "intramolecular oxidoreductase": Chr4g0005161
- DSPTP1 named "phosphoric monoester hydrolase": Chr4g0065631
- CNX1 named "transferase": Chr5g0440331

**The akuammiline example (blocker).** "Akuammiline synthase" appears in no INRAE file or GenBank feature table. A real INRAE example of the same kind is "Putative vinorine synthase" (8 genes, BAHD acyltransferases).

### F7. Curated names (claim 5)

Scripts: `d2_legoo.py`, `d3_mt4check.py` → `out/curated42_mt4check.tsv`; judgements in `judgements/S5_my_calls.tsv`.

**1. What LeGOO says**
- LeGOO matches `gene_names.tsv` for all 42 except the VAPYRIN locus. There, the current LeGOO sheet lists only MtVPY. "MtFLOT7 / Flotillin 7 (TC117648)" exists only in INRAE's r1.9 file.
- "MtFIE" is a numbered series MtFIE.1–.20, all citing PMID 34299158. No "-like" qualifier appears anywhere.

**2. Same protein in Mt4.0 and v5**
- For 38 of the 40 genes with a LeGOO Mt4 ID, the v5 protein is ≥98 % identical over ≥95 % of its length to the UniProt protein of that Mt4 gene.
- INRAE's v5↔Mt4.0 table maps that Mt4 gene back to the same v5 gene.
- So the mismatch was not created by a v4→v5 mapping step.

**3. Where the names come from**
- **Zhao et al. 2021**, *Int J Mol Sci*, according to PubMed ([doi:10.3390/ijms22147537](https://doi.org/10.3390/ijms22147537)):
  - identified Polycomb-group genes by BLASTP;
  - names a series MtFIE;1…;19+;
  - states "though the FIE component contained 12 functional domains, WD40 was the functional domain shared by each member";
  - only MtFIE2 clusters with AtFIE.
- **Lopez et al. 2022**, *Plants* ([doi:10.3390/plants11030322](https://doi.org/10.3390/plants11030322)):
  - identified HDMAs by an HMM search for the SWIRM domain;
  - states that "MtHDMA4, 5, 7, 8, 9 and 10 form a separate group" with SANT/SWIRM-associated domains and no amine oxidase, which is the SWI3 architecture;
  - reports 51 HAGs versus 3 in Arabidopsis.

**4. Origin of the 42 (my attribution)**

| Origin | n | Genes |
|---|---:|---|
| A. Faithful copy of a published family survey | 25 | MtFIE ×18, MtMSI1.5, MtHDMA4/5/7/8/9, MtHAG28 |
| B. Small-secreted-peptide name on an overlapping, larger host gene | 8 | MtNodGRP5/20/24/45, MtLP17, MtBBPI16 (6 confirmed by INRAE's SSP table, scov 214–427 %); MtLAT52/POE_23 and MtNCR674 (2 by analogy) |
| C. Gene-model split | 1 | MtCYP96J18 (below) |
| D. Wrong gene or locus ID in the curated list or its source | 7 | MtPDF2 → PP2A-A; MtLMI1b → LRR-RLK; MtZR1 → DUF617; MtF3′5′H-2 → UGT; MtWAKL8 → LysM-RLK, the same Mt4 gene LeGOO also names MtLYR4 (an r1.6-only locus); MtSTP7.2 → TM9SF (its Mt4 ID maps to MtrunA17_Chr4g0065324); MtLFL → a 52-aa ORF (RefSeq has no WOX gene at the locus, only TM9SF8 and RBOH-H) |
| E. Only a co-name wrong | 1 | MtFLOT7\|MtVPY |

**The MtCYP96J18 case (C).**
- Mt4.0 Medtr1g069715 is a 677-aa P450+VPS2 fusion.
- In v5 it is split: P450 = MtrunA17_Chr1g0183611 (99.5 % to the Mt4 N-terminus); VPS2 = MtrunA17_Chr1g0183621.
- The name followed the VPS2 piece. This case genuinely is an ID-mapping error.

**Suggested wording:** "42 curated names do not match the encoded protein (41 fully, 1 partly). 25 are numbered family names from two genome-wide family surveys (Zhao et al. 2021; Lopez et al. 2022) that assigned WD40-, SWIRM- or GNAT-domain proteins to these families; the curated list reports those papers correctly. About 16 look like gene-identifier assignment errors."

### F8. Placeholder genes (claim 6)

Script: `g1_placeholders.py`; blind sample `judgements/S6_my_calls.tsv` (n=25).

**Population (2,421 genes)**

| Evidence basis | Genes |
|---|---:|
| PANTHER label | 1,396 |
| InterPro family | 277 |
| Domain | 273 |
| Arabidopsis homolog | 206 |
| Swiss-Prot ≥50 % identity | 196 |
| Weak Swiss-Prot | 72 |

- 529 names (22 %) are domain-only names, 95 of them DUF/unknown-function.
- Confidence: Low 259, Medium 1,795, High 367.
- 96 % were never reviewed.

**Blind sample of 25**

| Outcome | n | Examples |
|---|---:|---|
| Supported function | 7 | TSPO, SCAMP, PsbR-like, NFD6, sucrose-transporter-like, NOI/RIN4-like, MLRQ-domain protein |
| Domain or fragment level | 4 | — |
| Unsupported, label only | 13 (52 %, CI 34–70 %) | "Ephrin-A3 protein"; "Son of sevenless protein"; "BNACNNG33880D protein"; "Calcium ion-binding protein"; "Zinc finger CCCH domain protein", "Ovate domain-containing protein" and "SWIM-type domain-containing protein" with no such domain in r87; "Ubiquitin-like protease"; a PIG-P/DSCR5 animal label on a DUF4378 protein |
| Uncertain | 1 | — |

This is far above the project's QA estimate of a 6 % residual error rate for PANTHER-named genes.

### F9. RefSeq benchmark (claim 7a)

Script: `e2_refseq_benchmark.py`.

| Measure | Published | Corrected |
|---|---:|---:|
| All 26,210 loci (project metric) | 58.4 % | 81.1 % |
| My simpler token-overlap metric | 51.1 % | 77.5 % |
| Excluding the 1,323 placeholder names | 61.5 % | 83.4 % |
| Corrected, automatic pipeline only (before review) | — | 79.7 % |

- **What the metric rewards:** wording close to homology-based naming. Both RefSeq and the corrected names are homology-derived.
- **It penalises correct names:** published names the project itself judged "Consistent" pass only 65.2 % of the time (LeGOO curated names 69.2 %).
- **RefSeq exposure in review:** on the 3,197 reviewed genes, agreement rose from 72.7 % to 83.7 % after review, and reviewers saw the RefSeq name on their cards.

**Suggested wording:** "Corrected descriptions share at least half of their informative terms with the NCBI RefSeq name at 81 % of 26,210 loci (58 % for the published names; 83 % vs 62 % without placeholder names). This measures concordance with another homology-based annotation, not accuracy."

### F10. TF benchmark (claim 7b): an agreement-with-PlantTFDB score

Script: `e1_tf_benchmark.py`.

**Sources of circularity**
- The rules re-implement PlantTFDB's family rules.
- NF-Y, HD-ZIP, TALE, WOX, Trihelix and G2-like/ARR-B calls use homology to PlantTFDB proteins, including PlantTFDB's own *M. truncatula* proteins (e.g. 98.9 % to Medtr8g017340.1).
- 1,460 of the 1,851 evaluable calls were never reviewed because they matched PlantTFDB (`10_apply_review.py` l.69–74). They score 100 % by construction.
- Review cards show "PlantTFDB Mt4.0 family".

| Call set | Precision | Recall |
|---|---:|---:|
| Project, final | 95.8 % | 94.5 % |
| Project rules alone (pre-review) | 94.5 % | 95.4 % |
| The 391 reviewed project calls | 80.1 % | — |
| Published names, strict plain-TF definition | 57.2 % | 79.1 % |
| PlantTFcat, class exactly "transcription factor" | 60.6 % | 93.8 % |

- Only 33,370 of 44,750 genes can be evaluated.
- 207 of the 2,058 TF calls cannot be evaluated.

### F11. False negatives in the TF table (claim 8, test F)

**NF-YC.** The rule rejects a protein when PF00125 (core histone) outscores PF00808 (CBF/NF-Y). It separates H2B well (75 vs 22) but fails on NF-YC:

| Gene | Curated name | PF00125 vs PF00808 |
|---|---|---|
| MtrunA17_Chr1g0191681 | MtNF-YC1 | 65 vs 62 |
| MtrunA17_Chr7g0272991 | MtNF-YC2 | 65 vs 63 |
| MtrunA17_Chr3g0132191 | MtNF-YC3 | 64 vs 61 |
| MtrunA17_Chr2g0310741 | MtNF-YC4 | 60 vs 60 |

- Three of the four are listed by PlantTFDB as NF-YC.
- None of the four appears in the TF table.
- PlantTFDB maps 11 NF-YC genes; the project calls 5.
- Fix: require a minimum score margin, or let NF-YC homology break ties.

**Other false negatives**
- 104 PlantTFDB-listed genes are called non-TF. 60 of them are absent from the TF table, 47 of those with no gene-model flag.
- Many are PlantTFDB over-calls, or v5 models that also lack the DBD in RefSeq.
- One internal inconsistency: HD-ZIP IV-like MtrunA17_Chr2g0292731 and Chr2g0292761 have no homeodomain and are 100 %/98 % identical to RefSeq, yet their verdict is "Consistent" with the published name "homeobox-leucine zipper".

**Split TF genes are handled well.** The DBD-bearing piece is listed as "include, but check the gene model" and its flag names the partner. Examples: SEPALLATA-like MtrunA17_Chr8g0377561 for MtSEP3b; ATHB-51-like MtrunA17_Chr1g0179581 for MtLMI1a.

**False positive by the project's own convention.** MtFDb (MtrunA17_Chr8g0371411, 139 aa) has the bZIP basic region at 108–124, then ends with no leucine zipper. It is called TF with no model flag.

**Blind TF samples**

| Sample | Agreement (95 % CI) | After re-examination | Family agreement |
|---|---|---|---|
| S2: TF-labelled genes the project confirmed | 39/40 (87–99.6 %) | 40/40 | 100 % |
| S3: project TFs not published as TF | 38/40 (84–99 %) | 39/40 | 100 % |

- S2 resolved: MtrunA17_Chr1g0187541 has a canonical C2H2 finger plus a C-terminal EAR-like motif.
- S3: my blind "no" for MtRRB8 (MtrunA17_Chr8g0350761) was my error. A TIGRFAM GARP domain (TIGR01557, E=8e-10) lay outside my compact evidence card.

### F12. The four v6 flips (test F)

- **The v5 models are truncated.**
  - MYB26-like MtrunA17_Chr8g0342461/0342471/0342531 encode R2 plus only the first helix of R3.
  - bHLH MtrunA17_Chr8g0336671 (77 aa) has the basic region and helix 1 only.
- **RefSeq has full-length TFs at the same loci.**
  - XP_013444355.2 (492 aa) and XP_013444369.1 (348 aa): complete R2 and R3 by my hmmsearch (E ≤ 6e-19).
  - XP_024628094.2 (265 aa): HLH, E=1.7e-12.
- **v5 already handles them correctly:** all four are "TF homolog but DBD not detected" with "clone from the full-length model". The v6 "yes" judges the locus, not the v5 model. No v5 change is needed.
- Minor: RefSeq calls the MtrunA17_Chr8g0342461 locus MYB102, not MYB26.

### F13. Fairness (test G)

- **The project's TF definition** is PlantTFDB family membership with project-specific exclusions. That is not a strict sequence-specific-binding criterion: GRAS, Whirly, LSD, DBB and SWC4 are accepted, while C2H2 and NF-Y are treated more strictly than PlantTFDB does.
- **INRAE never used this definition.** It used PlantTFcat's and iTAK's classes, which explicitly include co-regulators and chromatin proteins.
- **The errors originate in PlantTFcat's family rules.** INRAE propagated them verbatim.
- **About 112 of the 1,094 plain "TF" names are transcription-related**, e.g. TAFs, TFIIF/TFIIH, ADA2, SPT6, TOPLESS/LEUNIG, MBF1/PC4, OFP, TIFY. For these, "transcription factor" in the broad sense is not absurd.

---

## 3. Wording the evidence supports (test G)

**Summary row 9.** "1,094 genes named 'Putative transcription factor <family> family' after PlantTFcat/iTAK calls have no DNA-binding domain that qualifies under PlantTFDB rules (mostly E3 ubiquitin ligases, histones and WD40/β-propeller proteins)."

**§3.6 / README.** "3,458 names were generated from PlantTFcat or iTAK regulator calls ('Putative <tool class> <family> family'). For 1,383 the protein has no DNA-binding domain that qualifies under PlantTFDB rules. Of these, 1,094 are named plain 'transcription factor', 75 have compound classes, and 214 carry PlantTFcat's class 'transcription factor interactor and regulator'. PlantTFcat assigns RING-finger, histone-fold, WD40/β-propeller and GRF-zinc-finger proteins to 'transcription factor' families: 494 'C2H2' (425 E3 ligases), 295 'WD40-like' (213 WD40-repeat proteins), 130 'CCHC' (labelled 'interactor and regulator'; mostly retroelement or RNA-binding proteins), 94 'Hap3/NF-YB' (78 core histones, 11 TFIID subunits) and 44 'GRF' (GRF-type zinc fingers). About one in eight are transcription-related proteins without a DNA-binding domain."

**E2P2.** "Of 8,097 E2P2-derived names, 726 do not fully match the evidence. In a blind sample of 40 of them, 19 were wrong (e.g. γ-tubulin named 'purine-nucleoside phosphorylase'; chloroplast NdhE named 'methanosarcina-phenazine hydrogenase'), 15 named a related activity and 6 were correct but generic." Drop "akuammiline synthase".

**Curated names, placeholders, benchmarks.** Use the suggested wording in F7–F10.

**TFs.** "2,058 genes are called DNA-binding TFs under PlantTFDB family rules. Known gaps: NF-YC subunits with histone-like folds (MtNF-YC1–4) are missed; TF genes with truncated v5 models are flagged for cloning from the full-length model."

---

## 4. What I could not check

- **Experimental TF status:** e.g. DNA binding of OFP, Tubby-like, CCT-only, PLATZ and Di19 proteins.
- **The project's Pfam 38.2 scan:** I used INRAE's r87 InterProScan instead, so Pfam-38-only calls (e.g. VOZ, PF23247) are unverified.
- **Origin of the 7 "wrong ID" curated names:** whether the error lies in the cited paper or in LeGOO. I read only the PcG and histone-modification papers.
- **The other 103 v6 relabels:** only the four named genes were judged.
- **PlantTFcat's exact rule set and version:** inferred from its `ipr_accs` column.
- **Small samples:** the n=40 and n=25 samples give wide intervals.
- **Out of scope:** expression evidence and the v5c sequence corrections.

---

## 5. Reproduction

`scripts/run_all_audit.sh` reproduces everything. All Python was run with `python3 -I`. BLAST 2.12.0+ used `S/db/swissprot` and an Arabidopsis database I built in `blast/athdb`.

| Number(s) | Script → output |
|---|---|
| Precedence | `a2_provenance.py`, `a6_precedence_final.py` |
| 3,458 / 1,383 / wording split | `a4_counts.py` → `out/the_1383.tsv` |
| Sub-groups, PlantTFDB membership | `a5_ptfc_fams.py`, `b1_arch.py`, `b2_classify.py` → `out/the_1383_classified.tsv` |
| Biological categories | `b5_biocat.py` → `out/the_1383_biocat.tsv` |
| Samples, agreement, CIs | `c0_samples.py`, `c3_compact.py`, `c4_compare.py`, `judgements/` |
| Curated names | `d2_legoo.py`, `d3_mt4check.py` → `out/curated42_mt4check.tsv` |
| Benchmarks | `e1_tf_benchmark.py`, `e2_refseq_benchmark.py` → `out/refseq_agreement.tsv` |
| FN/FP, NF-YC | `f1_fn_fp.py` → `out/fn_table.tsv`, `f2_nfy.py` |
| Placeholders | `g1_placeholders.py` |
| InterProScan extract | top of `run_all_audit.sh` → `out/ipr87_compact.tsv.gz` (per-database counts equal INRAE's own stats file) |

I checked PubMed metadata and full texts for PMIDs 34299158 and 35161303 (DOIs above).
