## audit-merge: final report

**REPORT.md was not written.** The harness refuses report `.md` files from subagents, so the full report is below. You can save it as `S/audit/audit-merge/REPORT.md`. Scripts are in `A/scripts/` and every table is in `A/out/` (`A` = `S/audit/audit-merge`, 165 MB). Every number below was recomputed in this session with my own code.

**Bottom line.** The bookkeeping is exact, but "3,005 r1.9 genes are pieces of 1,417 genes" is overstated.
- **79 merges (179 r1.9 genes) are false.** 72 fuse full-length tandem paralogues into one chimera as long as a single copy; 7 fuse distinct neighbouring genes. 8 more merges replace an already complete r1.9 model with an exon-swapped duplicate.
- **Cause: rule 3.** It accepts a merge when the joined protein is ≥95% identical to any RefSeq protein. It never checks that this protein spans the pieces, so a chimera of two near-identical copies passes on the RefSeq protein of one copy.
  - 70 of the 79 false merges rest on rule 3 alone.
  - Of the 112 merges that rest on rule 3 alone, at least 78 (70%) are wrong.
- **Named examples.** MtEF1 and MtLOX3 are tandem-duplicate chimeras; MtSYP132 is an alternative-isoform swap, not a split.
- **Solid part.** 718 merges have ≥2 independent lines of evidence and nothing against them.

### 1. Verdict table

| # | Claim | Finding | Verdict | Test | Severity |
|---|---|---|---|---|---|
| 1a | 1,417 merges / 3,005 genes (1,334/2,828 EviAnn + 83/177 rebuilt) | Identical across split table, id_map, GFF3 and decision log (1,418 accepted = 1,417 + 1 single-piece replacement) | CONFIRMED (counts) | recount of 4 files | – |
| 1b | "3,005 r1.9 genes are pieces of 1,417 genes" | ≥79 false (179 genes) + 8 not splits. Tiers below. Census-calibrated false estimate 87 (6.1%, bounds 69–364) | **OVERSTATED** | independent data + 129 merges inspected + census of all 96 tandem-flagged | **blocker** |
| 1c | 19 named examples | MtEF1 and MtLOX3 false; MtSYP132 not a split; 16 supported | **WRONG for 3** | manual | **blocker** |
| 1d | "How detected" (report's description of the acceptance rule) | Rule 3 is misdescribed and flawed (see F6) | WRONG + method flaw | re-implemented T4's 3 rules; all 1,334 reproduced | **blocker** |
| 1e | "v6 models built from long-read transcripts and full-length proteins" | 997/1,334 joining transcripts are EviAnn `protein_only` projections of one Mt4.0 (607) or RefSeq (359) protein; 69/337 transcript-supported joins are false | OVERSTATED | EviAnn attributes | should fix |
| 1f | ID = the piece holding the start codon | Holds for all 1,417; 175 use the undocumented 5′-most fallback. Name/ID crossovers in F7 | CONFIRMED WITH CAVEAT | own check | should fix |
| 1g | 55 rejections (23/12/8/5/4/3) | Exact | CONFIRMED | recount | – |
| 1h | 3 partial-cover merges, 1 single-piece replacement | Exact. In 2 merges a same-strand gene is left nested in a merged intron: `MtrunA17_Chr3g0133361`, and P450 `MtrunA17_Chr5g0430061` inside a merged P450 | CONFIRMED WITH CAVEAT | coordinates | minor |
| 1i | §8: "a few" tandem-cluster errors | ≥72 | understated | – | should fix |
| 2a | 191 CDS valid on v5, broken on v5c | Same 191 genes from raw INRAE GFF3 + v5 genome + published VCF, no lifting. All have a correction inside the CDS (183 insertions, 8 SNV-only) | CONFIRMED | independent re-implementation | – |
| 2b | 3.1 table: 44,321 identical / 79 changed but valid / 3 invalid on both | 46 of the 79 are masked-contig genes whose CDS became N; real changed-but-valid = 33 | CAVEAT | same | minor |
| 2c | Fates 52 / 35 / 104 | Reproduced. The 35 merged ones are all in well-supported merges | CONFIRMED | – | – |
| 2d | "Models fitted around errors" | NCBI Gnomon independently inserts a base at the same site in 26/191 (89 have a RefSeq model). 29 of the 104 pseudogene calls rest only on 1-bp insertions in homopolymers of about 10 bp or more | CAVEAT | RefSeq cDNA_match Gap parsing | should fix |
| 2e | 104 pseudogenes; 6 problem cases listed in §4.6 | More questionable calls (F9) | INCOMPLETE | expression, homology, RefSeq | should fix |
| 2f | 52 replaced by the v6 model | Homolog coverage: better 14, same 25, worse 1 (MtKAS II `MtrunA17_Chr4g0052121`, 1.00→0.93), no homolog 12. RefSeq-identical protein 20→34 | CONFIRMED | own DIAMOND | – |
| 3 | 221 broken relative to v6 | File has 222 rows: it still contains the stop-loss gene `MtrunA17_Chr7g0238201`. My translation of the Liftoff CDS on v6 gives 269 (198 shared) | CAVEAT ("about 220, 0.5%") | independent | minor |

### 2. Findings

**F1. Tandem-paralogue chimeras: 72 merges (census of all 81 flagged; 5 uncertain, 4 not splits).**

Pieces are 72–100% identical paralogues. The merged model is one copy long, spliced across a 1–26 kb "intron", and one copy often keeps 0% of its CDS. Mt4.0, RefSeq and BRAKER3 keep the copies separate. RNA-seq (unique reads) shows 0 reads on the bridging intron while both copies are highly expressed.

| Kept ID | Pieces → merged | Key evidence |
|---|---|---|
| `MtrunA17_Chr6g0458091` **MtEF1** (+`0458111`) | 447+447 → 447 aa | 0 bridging reads vs 18,267/32,760 unique reads |
| `MtrunA17_Chr8g0343031` + **MtLOX3** `0343021` | 865+864 → 865 aa | 0 bridging reads vs 17,060/2,161 |
| `MtrunA17_Chr3g0137271` MtFLOT4 + MtFLOT2 | 475+480 → 478 aa | – |
| `MtrunA17_Chr1g0154161` MtVRN1.7–1.10 | 4 genes → 369 aa | two pieces 0% covered |

More of the same:
- MtPR10-1/-2/-3 (`Chr2g0295001`) and ABR17/MtPR10-4 (`Chr2g0295104`);
- Ran GTPase ×3 (`Chr3g0138111`);
- MtCYP93C19+C27 (`Chr4g0046331`);
- MLP ×3 (`Chr8g0355801`), RPC9 ×5 (`Chr6g0470381`);
- peroxidases MtPrx12/11, 49/81, 58/52, 70/02; MtPUB3/4; CYP76X3/X4;
- CHS2/8/9, RBCS ×3, XTH ×2, GST ×2, H2A, eL24, ARF2, BiP;
- polyubiquitin across 18+26 kb (`Chr4g0041701`).

Recommended guards:
- reject when pieces are paralogous (≥70% identity over ≥70% of the shorter) or each covers ≥50% of the same homolog;
- require the rule-3 RefSeq protein to be encoded at the locus and to overlap every piece ≥50%;
- reject a merged protein no longer than its longest piece.

The QA stratum (29 reviewed, 0 errors) was too small to detect this.

**F2. Other false merges (7).**
- `MtrunA17_Chr5g0425491`: curated MtNCR439 + MtNCR210 → 60-aa chimera. The EviAnn model is a projection of RefSeq XP_039690645.1, which then accepted it (circular).
- `MtrunA17_Chr8g0339511`: MtPDF8 + MtDefNS4/PDF7 → 154-aa chimera.
- `MtrunA17_Chr3g0125181` (rebuild): SECA2 + RING/WD neighbour → 1,810 aa. Swiss-Prot SECA2 is 1,058 aa; Arabidopsis TrEMBL F4HY36 (1,805 aa) is the same read-through.
- `MtrunA17_Chr1g0180541`: CoA-ligase read-through that destroys the downstream paralogue.
- `Chr4g0012611` (54 kb), `Chr4g0074231`, `Chr6g0457461` (RBCS), `Chr7g0223344` (MtHAG39).

**F3. Not splits (8) + MtSYP132.** These swap an exon of a complete r1.9 model for one from a nearby duplicate:
- PARP2 `Chr1g0195401`, GEM-like `Chr1g0212121`, LRR-RLKs `Chr6g0487561` and `Chr8g0347661`;
- I4′OMT `Chr4g0014661`, HRD1A `Chr4g0039631`, sterol desaturase `Chr6g0457811`.

MtSYP132 (`Chr2g0322801`): the r1.9 model is complete (307 aa); the merged model is the 306-aa alternative-3′-end isoform. Its bridging intron has 0 reads vs a median of 144 on its other introns, and the neighbouring 176-aa model is removed.

**F4. Independent support (test B).** Five lines, support / contra over all 1,417:

| Line | Support | Contra | Caveat |
|---|---|---|---|
| RefSeq gene structure | 1,162 | 88 | used for acceptance in 1,078 EviAnn merges + all rebuilds |
| Mt4.0 | 953 | 99 | fooled by paralogue near-identity |
| BRAKER3 | 882 | 96 | 439 uninformative |
| Homology end-to-end | 828 | 88 | 713 if Swiss-Prot only |
| RNA-seq, unique reads | 362 (+14 partial) | 77 | 961 uninformative |

Counting only lines not used to accept each merge:

| | ≥2 supports | 1 | 0 |
|---|---|---|---|
| EviAnn (1,334) | 754 | 409 | 171 |
| Rebuilt (83) | 38 | 16 | 29 |

Contradicting evidence: strong 122, weak 165.

Tiers over 1,417 merges, with what manual inspection found in each:

| Tier | Merges | Inspected |
|---|---|---|
| ≥2 independent supports, no contradiction | 718 | 15/17 true, 2 plausible |
| 1 support, no contradiction | 293 | 11/17 true |
| 0 supports, no contradiction | 119 | – |
| Weak contradiction | 165 | 2/30 false |
| Strong contradiction | 122 | census of the 96 tandem-flagged: 76 false, 7 not splits |

RefSeq dependence:
- 112 merges rest on RefSeq identity alone;
- 101 have RefSeq as their only supporting line;
- 28 have no supporting line at all.

**F5. False-merge rate (test C).**
- Random stratified sample of 60 (15 per stratum: 2 vs ≥3 pieces × RefSeq yes/no): 10 false, giving a weighted 19% (95% CI 61–499 merges). Imprecise.
- Census-calibrated estimate: 87 (6.1%).
- Merges of ≥4 pieces (18): 3 false.
- Named examples (19): 2 false, 1 not a split.
- False merges involving curated genes: 19 with ≥1 curated gene, 14 with ≥2.

**F6. Rule weaknesses.**
- Rules satisfied: R1+R2+R3 511, R2+R3 451, R1+R2 133, R2 113, R3 112, R1 10, R1+R3 4.
- Rule 1 counts RefSeq "paralogue" hits (98 acceptances; 59 from proteins encoded elsewhere).
- Rule 2 has no minimum hit length, and 39 merges rest on RefSeq subjects only.
- 124 merges get end-to-end homology only from unreviewed Arabidopsis TrEMBL entries, which can themselves be read-through models.
- 359 joins are projections of the very RefSeq protein used to accept them.

**F7. IDs and names (test F).**
- 92 curated genes (154 curated or literature-cited) are now "merged into" another ID; 20 of the curated ones are in false merges (+MtGlb1-3 in an uncertain one).
- 8 name/ID crossovers, where the kept ID now carries the merged-away paralogue's name:

| Kept ID | Published name → v5c name |
|---|---|
| `Chr1g0154161` | MtVRN1.7 → 1.8 |
| `Chr1g0177271` | MtPUB3 → 4 |
| `Chr3g0137271` | MtFLOT4 → MtFLOT2 |
| `Chr4g0013181` | MtPrx49 → 81 |
| `Chr4g0046331` | MtCYP93C19 → C27 |
| `Chr5g0402581` | MtPrx58 → 52 |
| `Chr5g0425491` | MtNCR439 → 210 |
| `Chr5g0432351` | MtPrx70 → 02 |

- 6 more unnamed kept IDs took a merged-away piece's name, e.g. MtLOX3 now on `Chr8g0343031`.

**F8. Missed splits (test D).**
- 1,616 groups of r1.9 genes are spanned by one RefSeq mRNA; 1,168 were merged.
- 54 were not merged although Mt4.0 also spans them (2 on masked contigs, 5 with a logged rejection), so about 50 obvious misses.
- 117 unmerged groups are split by Mt4.0, consistent with RefSeq read-through.
- Rejections not inspected one by one.

**F9. Broken models (test E).**
- 20 random sites with v5/v6 context and the RefSeq model are in `out/e4_random20_sites.tsv`. All show the extra base in v6; 5 are in homopolymer runs of 10–15 bp.
- Questionable pseudogene calls beyond the six in §4.6:
  - DExH7-like helicase pair `MtrunA17_Chr4g0077051`/`0077061`: CPM 20 and 50; RefSeq models one intact gene with the base inserted at the same site.
  - UGT85K5-like `MtrunA17_Chr3g0118751`: CPM 6.7, homolog coverage 0.99, RefSeq inserts the base.
  - PPR `MtrunA17_Chr4g0069231`: coverage 0.93, CPM 9.
  - Second terpene-synthase piece `MtrunA17_Chr7g0237061`: RefSeq inserts the base.
  - Curated MtNCR327 `MtrunA17_Chr7g0243991`.
- Overall, 14 of the 104 are expressed at CPM ≥1.

**F10. MtExpress (your request).**
- I re-did it my way: streamed matrix, Spearman on log2 CPM, only libraries where either gene has ≥5 reads.
- Merged pairs median 0.66 vs adjacent unmerged 0.22, but the confirmed tandem chimeras score 0.61.
- Among informative merges: 36/77 false merges have co-expressed pieces (≥0.6) vs 21/34 true merges. Below 0.3: 18/77 false vs 5/34 true.
- Example of a false alarm: CSN8 has r≈0 although every junction has 78–95 unique bridging reads.
- Your 55 low-r merges: 12 false, 4 not splits, 4 uncertain, 3 true; 32 not inspected (A/B tiers).
- Conclusion: co-expression cannot validate merges, because tandem copies are co-regulated and salmon splits reads between near-identical copies. Your script is otherwise sound.

**Proposed public wording.**

> "v5c merges 3,005 r1.9 models into 1,417 genes; about 720 merges are supported by ≥2 independent lines with none against, about 290 by one, about 120 by none; 79 false merges (179 models, mostly tandem-paralogue chimeras) and 8 non-splits were found and reverted."

Then:
- drop MtEF1, MtLOX3 and MtSYP132 from the examples;
- describe rule 3 accurately;
- in §3.1, say NCBI confirms 26 sites, 29 pseudogene calls rest on long homopolymers, and list the extra intact-gene cases.

### 3. Not checked
- Correctness of the sequence corrections (your WGS test).
- RNA-seq depth: 3 libraries only; no poly(A) analysis because SEQ was stripped.
- Mt4.0 via the INRAE correspondence table and UniProt only; I did not re-map the Mt4.0 GFF.
- 24 merges left UNCERTAIN; all verdicts are AI judgments, with no human curator.
- Rejection details and splicing of the rebuilt models.
- MtSYP132 isoform biology stated from memory (Pan et al. 2016).
- Literature status of merged-away genes taken from curated tables, not papers.

### 4. Key files (in `A/out/`)
- `false_merges.tsv`: the 79 false and 8 not-split merges, with evidence.
- `merge_evidence_final.tsv`: every merge, every evidence line, tier and verdict.
- `manual_*.tsv`: all manual verdicts.
- `e3_broken_models.tsv`: the 191 broken models.
- `f1_curated_merged_away.tsv`, `f2_name_crossover.tsv`: ID and name problems.
- `d1_missed.tsv`: unmerged groups spanned by RefSeq.
- `m1_mtexpress_*`: co-expression re-analysis.
- `s1_final.txt`: final tallies.

Run order: `a_recount.py`, `b0_build.py`, `run_dmnd.sh` (under the heavy lock), `b1`–`b8`, `c1`/`c2`, `s1_final.py`, `d1`, `e1`, `e2`, `run_dmnd_e_light.sh`, `e3`, `e5`, `f1`, `f2`, `m1`. Use `S/tools/venv_de/bin/python` for the pysam scripts.
