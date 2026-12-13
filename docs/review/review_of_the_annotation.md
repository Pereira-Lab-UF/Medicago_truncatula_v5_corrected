# Review "review-annot": annotation of MtrunA17r5.0c2

The annotation is structurally clean and follows its stated rules almost everywhere, but several outcomes are biologically wrong. The most serious: at least 13 of the 102 "pseudogenes created by corrections" are intact genes on the corrected sequence (including the curated MtCMT2), and at least 6 merges fuse two different genes.

All seven items of the brief were completed, with the limits listed in section (c). All checks used my own code; the pipeline's modules were read, not imported.

## Summary of findings (errors first)

| # | Class | Finding | Count | Examples |
|---|---|---|---|---|
| E1 | error (outcome) | Disrupted "pseudogene" forms one complete ORF (ATG to stop) with the adjacent r1.9 gene on the corrected genome: the correction repairs a split gene, the annotation calls a piece a pseudogene | 11 of 102 | MtCMT2 `MtrunA17_Chr8g0369351` + `…0369361` = 1,011 aa |
| E2 | error (bug) | Disrupted gene made pseudogene although its v6 model projects cleanly and gives a 100 %-identical complete model; step 3 never tries it | 2 | `MtrunA17_Chr4g0076991`, `MtrunA17_Chr4g0077061` |
| E3 | error (outcome) | Merges that fuse two different genes | 6 clear, 5 probable | `MtrunA17_Chr4g0060301`, `MtrunA17_Chr3g0140101`, `MtrunA17_Chr3g0122531` |
| E4 | error (rule not met) | Adopted RefSeq model keeps a 3-bp "intron" left over from a Gnomon frameshift repair | 1 | `MtrunA17_Chr3g0097851` |
| E5 | error (bug, small) | `summary.txt` reports 6 re-fitted CDS; the files contain 5; duplicate log line | 1 | `MtrunA17_Chr7g0237071` |
| E6 | error (small) | Original-coordinate GFF3: re-fitted genes carry the r1.9 CDS under "re-fitted" labels; one has CDS+UTR ≠ exon | 5 genes | `MtrunA17_Chr2g0298471` |
| E7 | error (small) | New lncRNA genes overlap the CDS of an existing gene on the same strand | 2 | `MtrunA17c_Chr2g000690`, `MtrunA17c_Chr3g000750` |
| E8 | error (small) | Lost stop codon and missing start codon not detected by the ORF test | 2 | `MtrunA17_Chr5g0422341`, `MtrunA17_Chr2g0288151` |
| Q1 | questionable | Merged model shorter than one of its pieces | 15 multi-piece merges | `MtrunA17_Chr4g0024651` (537 vs 957 aa) |
| Q2 | questionable | The join between the pieces is a non-canonical intron | 24 merges | list in section 2 |
| Q3 | questionable (docstring vs code) | Docstring says "contradicted" or "no independent support" merges are rejected unless confirmed; code rejects only tiers D, C, B2 | 256 accepted (113 A0, 143 B1) | – |
| Q4 | questionable | Merges with neither a homolog spanning every junction nor an identical RefSeq model; absorbed pieces whose protein is not in the merged protein | 48 merges; 57 pieces | section 2 |
| Q5 | questionable | Added isoforms whose CDS overlaps the gene's CDS only in another reading frame | 205 isoforms, 108 genes | `MtrunA17_Chr4g0034491.2` |
| Q6 | questionable | protein_coding with no coding evidence; transposable_element despite coding evidence | 254; 128 | section 4 |
| Q7 | minor | Label details | few | section 6 |

## (a) Errors, with evidence

### E1. Pseudogenes that the correction actually repairs (11)
For each of the 102 disrupted genes left as pseudogenes, I joined its lifted r1.9 CDS to the CDS of the adjacent same-strand r1.9 gene by reading through the junction on the corrected genome. Eleven give a complete ORF with no internal stop:

| Pseudogene | Neighbour (class in release) | Joined ORF | Description |
|---|---|---|---|
| `MtrunA17_Chr8g0369351` (curated MtCMT2, 180 aa) | `…0369361` (protein_coding, 826 aa) | 1,011 aa | cytosine-5 methyltransferase |
| `MtrunA17_Chr4g0064331` | `…0064321` (protein_coding, 867 aa) | 1,121 aa | Rif1 |
| `MtrunA17_Chr1g0165271` | `…0165261` (protein_coding, 596 aa) | 1,157 aa | LRR receptor-like kinase |
| `MtrunA17_Chr3g0108011` | `…0108031` (unsupported_orf) | 1,941 aa | NB-ARC |
| `MtrunA17_Chr8g0344591` | `…0344601` (pseudogene) | 552 aa | potassium transporter |
| `MtrunA17_Chr7g0257401` | `…0257411` (pseudogene) | 380 aa | coiled-coil protein |
| `MtrunA17_Chr5g0412971` | `…0412961` (gene_fragment) | 194 aa | polygalacturonase non-catalytic subunit |
| `MtrunA17_Chr5g0413011` | `…0413001` (pseudogene) | 205 aa | same family, tandem copy |
| `MtrunA17_Chr4g0000781` | `…0000791` (pseudogene) | 267 aa | ndh, plastid-derived |
| `MtrunA17_Chr4g0015391` | `…0015401` (protein_coding) | 340 aa | PsaA/PsaB, plastid-derived |
| `MtrunA17_Chr7g0221941` | `…0221951` (pseudogene) | 506 aa | ndhF-like, plastid-derived |

- **MtCMT2:** the two r1.9 models are 1 bp apart. The read-supported 1-bp insertion makes them one 3,036-bp ORF whose last 826 aa are exactly the second model's protein. The release puts the curated name on a pseudogene and leaves the N-truncated 826-aa model as a separate gene.
- **`MtrunA17_Chr5g0412971`:** the pipeline's own `refit_candidates.tsv` holds a valid RefSeq model (XP_039690581.1, 335 aa, identity 1.0, coverage 1.0). It was rejected because it "overlaps the CDS of MtrunA17_Chr5g0412951", which is another piece of the same gene.
- **Cause:** the "pieces merged (re-fitted to one protein)" branch needs a RefSeq or v6 template and needs every piece to be disrupted. A healed split with only r1.9 templates, or with one intact piece, falls through to "pseudogene".

Of the 102 pseudogenes, 24 carry independent coding evidence (RefSeq same-frame model or homologs in at least two legumes).

### E2. v6 model never tried for genes that inherited it from a masked twin (2)
- `MtrunA17_Chr4g0076991` (glucosylceramidase): v6 gene `MtA17v6_Chr8g083830` projects to this locus (Liftoff coverage 1.0, identity 1.0). My miniprot run gives 960 aa, identity 1.0, 18 introns, ATG to stop.
- `MtrunA17_Chr4g0077061` (DExH-box helicase): `MtA17v6_Chr8g083870`, isoform .4, 1,289 aa, identity 1.0, complete.
- Both v6 genes list the masked-contig gene (`MtrunA17_Chr0c12g…`) as their v5 gene. `genes.tsv` shows them in `v6_gene_ids` with class protein_coding, and the flag reads "v6 assessment: protein coding".
- **Cause:** step 2 maps pieces through `ALIAS`; step 3 builds `v6_by_v5` from the raw IDs, and `C5b_refit.py` reads only `v5_to_v6.tsv`. Neither sees the inherited counterpart.

### E3. Merges that fuse different genes
Method: each merged protein was aligned to SwissProt (Medicago entries removed) plus the Arabidopsis proteome; I asked whether any homolog spans each junction between pieces. I also compared with RefSeq models at the locus and with other Medicago genes.

Clear (6):
- **`MtrunA17_Chr4g0060301`** (436 aa, tier B1): residues 21–275 are a complete anamorsin (homolog 260 aa, 78 %); residues 271–436 are a complete U11/U12 snRNP 25K (165 aa, 61 %). Elsewhere on Chr4 they are two separate genes (`MtrunA17_Chr4g0037921`, `MtrunA17_Chr4g0037871`). No homolog spans. RefSeq has the same fused model.
- **`MtrunA17_Chr3g0140101`** (step 2b, 825 aa): a WD40 JINGUBANG-like protein (73–409) plus a complete lactoylglutathione lyase (484–825, homolog 350 aa). The join is a TA-AT intron. No homolog or Medicago paralog spans.
- **`MtrunA17_Chr3g0122531`** (step 2b, 391 aa): REF/SRPP-like (1–186) plus SCP1-like phosphatase (194–391). Its pieces `…0122521;…0122531` are a subset of the audit group `…0122521;…0122531;…0122541`, verdict FALSE. The audit lookup is by exact key, so the subset passed. This is the only FALSE or NOT_A_SPLIT group (of 87) that reappears.
- **`MtrunA17_Chr7g0221891`** (587 aa, tier A1): nuclear copies of two plastid genes, psaC (81 aa) and ndhD (497 aa, 92 %), joined into one protein.
- **`MtrunA17_Chr4g0016411`, `MtrunA17_Chr7g0229341`** (step 2b, 188 and 190 aa): nuclear copies of ndhK (227 aa) and ndhJ (158 aa) merged into a protein shorter than the ndhK piece.

Probable (5):
- `MtrunA17_Chr8g0348321`: RING/U-box protein plus a 75-aa fragment of methylenetetrahydrofolate reductase.
- `MtrunA17_Chr2g0327481`: Mediator-subunit fragment plus PBL kinase.
- `MtrunA17_Chr5g0393531`: kinase plus RPA1-like; RefSeq has two genes.
- `MtrunA17_Chr4g0065621`: new in release 2; RefSeq has two genes; no spanning homolog.
- `MtrunA17_Chr1g0150101` (LURP-one, 185 aa): residues 3–70 and 108–176 are 68 % identical; homologs align their C-terminal domain to both and their N-terminus to neither. This is a fusion of two partial tandem copies, which `tandem_copies()` cannot see because it compares whole pieces.

I found no remaining case of two near-identical full copies joined end to end like the peroxidase.

### E4. `MtrunA17_Chr3g0097851`: 3-bp intron
- CDS is 22565828–22566480 and 22566484–22566619; the skipped triplet is a serine codon.
- RefSeq XM_003599880.4 has four frameshift repairs. Three were closed by corrections; the fourth (a 2-bp gap) received a 1-bp insertion and became a 3-bp gap. `lift_segments()` joins only gaps of 2 bp or less.
- Result: 262 aa. The contiguous CDS 22565828–22566619 (263 aa, identity 0.992 to XP_003599928.2) is in `refit_candidates.tsv` and is the right model.

### E5. Stale object in step 3
After the refit-merge creates `MtrunA17_Chr7g0237071`, the loop reaches the old r1.9 object with the same ID and processes it again. The output is unaffected, but `summary.txt` says "CDS re-fitted: 6" (5 genes have `gene_source=r1.9_cds_refit`) and the log has two "refit accepted" lines.

### E6. Original-coordinate GFF3
- The 5 `r1.9_cds_refit` genes get their original r1.9 exons and CDS back, while attributes still say "CDS re-fitted in this work". This is defensible, but the labels describe another model.
- `MtrunA17_Chr2g0298471`: the r1.9 3' UTR line is dropped, so exon 16403410–16403679 has CDS 16403416–16403679 and nothing else.
- r1.9 child features have no ID there and source "EuGene"; in the corrected GFF3 they have IDs and source ".".

### E7. New lncRNAs over a CDS
- `MtrunA17c_Chr2g000690` overlaps the CDS of `MtrunA17_Chr2g0313431` by 2 bp.
- `MtrunA17c_Chr3g000750` overlaps the CDS of `MtrunA17_Chr3g0113661` by 10 bp (82 bp of exon).
- Cause: the CDS test uses the new gene's CDS, which is empty for a lncRNA.

### E8. ORF test ignores start and stop codons
- `MtrunA17_Chr5g0422341` (unsupported_orf): three SNV corrections at v5 Chr5:23924516, 23924517 and 23924519 destroy the stop codon; status is "changed_ok" and the CDS ends without a stop. For the sequence reviewer: three SNVs within 4 bp look like a mis-represented indel.
- `MtrunA17_Chr2g0288151.1` (v6 rebuilt model): CDS starts with TCG; the v6 protein itself lacks the initial Met.

## (b) Questionable rules and judgement calls

### Section 2: merged genes
- **Support overall.** Of 1,337 multi-piece merges, 1,179 have every junction spanned by at least two non-Medicago homologs. 1,012 of all 1,343 merged proteins match a RefSeq protein of the locus (≥98 % identity over ≥97 % of both). 48 have neither (tiers: 18 A1, 13 B1, 12 A2, 3 A0, 2 unaudited).
- **Q1, merge shrinks the gene.** 19 merged proteins are no longer than their longest piece (15 multi-piece). Worst:
  - `MtrunA17_Chr4g0024651`: 537 aa replaces 957 + 104 aa; 1,609 bp of r1.9 CDS is now in no gene.
  - `MtrunA17_Chr7g0223081`: 782 aa; r1.9 piece 1,149 aa, RefSeq 1,193 aa.
  - `MtrunA17_Chr6g0483171`: 304 aa; pieces 370 + 113 aa; v6 itself flags a truncated model.
  - `MtrunA17_Chr7g0224451`: 435 aa; RefSeq 647 aa.
  - `MtrunA17_Chr3g0095391`: 386 aa; piece 468 aa, RefSeq 511 aa.
  - 25 merged genes carry v6's "possible truncated model" flag; 113 replaced or merged genes drop at least 240 bp of r1.9 CDS. There is no completeness test before a merge replaces its pieces.
- **Q2, non-canonical joins.** 34 non-canonical introns sit in v6- or RefSeq-derived models; all are inherited from the source model, none created by the lift. In 24 merges that intron is the join between pieces:
  - v6-based (19): `MtrunA17_Chr0c01g0489391`, `Chr1g0146221`, `Chr1g0160661`, `Chr1g0180241`, `Chr2g0291251`, `Chr2g0332601`, `Chr3g0133351`, `Chr3g0140211`, `Chr4g0004091`, `Chr4g0041361`, `Chr4g0075431`, `Chr5g0410121`, `Chr5g0413491`, `Chr5g0414231`, `Chr7g0256251`, `Chr7g0269561`, `Chr7g0269721`, `Chr7g0275061`, `Chr8g0377911`.
  - RefSeq-based (5): `MtrunA17_Chr1g0183861`, `Chr3g0108691`, `Chr3g0140101`, `Chr7g0242671`, `Chr8g0368651`.
  - 8 of the 36 step-2b merges contain a non-canonical intron, against 9 of 143,565 r1.9 introns. Most are one gene by homology, so the join probably hides a remaining frameshift or a pseudogene.
- **Q3, docstring vs code.** In the final set, 113 A0 merges ("no independent support") and 143 B1 merges ("1 contradicting line") have no confirming manual verdict. Either the docstring or the code should change.
- **Q4, absorbed pieces.** A piece is absorbed when its CDS overlaps the v6 exons by 1 bp or more. 57 absorbed pieces (38 of 100 aa or more) have under 20 % of their protein in the merged protein, for example `MtrunA17_Chr3g0128391` (561 aa) and `MtrunA17_Chr3g0078351` (432 aa). I did not resolve whether these are wrong r1.9 models or lost genes.
- **Tandem-kinase pair.** `MtrunA17_Chr6g0483781` and `MtrunA17_Chr6g0483841` have two kinase domains each; single-domain homologs fit twice, but RefSeq has the same model and 55 homologs span. I left them as plausible.
- **`MtrunA17_Chr5g0427691`** (Ulp1 family, tier A0): 651 aa from two 94-aa pieces; residues 190–325 are 99 % identical to 326–461; homologs cover only 1–188. Probably a transposon-related repeat locus.

### Section 3: replaced and re-fitted models
- 79 of 80 v6-adopted proteins are identical to the v6 protein; the other (`MtrunA17_Chr8g0343211`) is 99.6 %.
- RefSeq-adopted: `MtrunA17_Chr3g0117104` (MtHDA3) is identical to XP_039687413.1; the other is E4.
- Re-fits: three from RefSeq templates (similarity 0.970–0.986: `MtrunA17_Chr3g0118751`, `Chr4g0069231`, `Chr5g0421711`), two from the r1.9 protein (both end up non-coding classes).
- Six of the 20 "ncRNA re-annotated as protein-coding" genes rest on a protein-only v6 model; the docstring allows this, a code comment says "transcript-supported".
- `C5b_refit.py` uses a 2-kb flank; a template that extends further is cut and fails the coverage threshold.

### Section 4: classes
- 254 protein_coding genes have no coding evidence of any kind (no RefSeq same-frame model, legume homolog, SwissProt or Arabidopsis hit, domain, or curation): 203 follow a v6 protein_coding call, 33 are organelle genes, 8 "no v6 counterpart", 8 "different shorter ORF", 2 "partial/readthrough". 239 have confidence "No evidence"; median length 113 aa.
- 128 genes stay transposable_element despite an intact RefSeq same-frame model (99) or homologs in two legumes (29). This is as the rule says.
- Non-coding classes other than pseudogene keep mRNA and CDS features, including 3,122 lncRNA_candidate genes. A tool that extracts proteins from the GFF3 will emit them.

### Section 5: isoforms
- 205 added isoforms (108 genes) have a CDS that overlaps the gene's r1.9 CDS only in another reading frame (median shared length 168 bp); in 58 genes every added isoform is out of frame. The rule requires only a CDS overlap.

### Section 6: labels (Q7)
- `MtrunA17_Chr5g0395411` and `MtrunA17_Chr5g0444181` (RefSeq merges) have an empty `merged_curated_names` although a piece has a curated name; the name itself is kept.
- Curated names "MtSTP7.1 " and "MtESL3.4 " carry a trailing space.
- A RefSeq merge takes its description from the longest piece: `MtrunA17_Chr8g0374721` is "Autophagy-related protein 16" for a 1,616-aa protein whose Arabidopsis ortholog is a 1,606-aa WD40 protein (73 % identity).

### Original-coordinate GFF3
- 179 transcripts have no CDS there, so 88 protein_coding genes have no CDS at all.
- 7 v6-derived transcripts keep a CDS that encodes a different protein on the published sequence, without a note.

### Section 7: code review, points not already given above
- `C6_assemble.py` step 3: test `final.get(gid) is not g`, not `gid not in final` (E5).
- `C6_assemble.py` `lift_segments()`: RefSeq lifts do not use the splice-boundary rule of C4. No case arose here.
- `C7_backlift.py`: a feature dropped because it lies wholly in inserted bases does not set `cds_diff`. Not triggered in this build.
- `C5b_refit.py`: the start is moved to the most distant in-frame ATG, which can over-extend the N-terminus.
- `EditMap`: I found no error. All 437,249 lifted child features without an edit are sequence-identical to their v5 originals.

## (c) Not verified
- The 98 % protein test for the 17,961 added isoforms (only their ORFs and frames were checked).
- The evidence behind the 444 new protein-coding genes and their predicted positions.
- Links between masked-contig genes and their chromosomal twins.
- `gene2go.tsv`, the GTFs, the bundle, `C8` and `C9`.
- About 40 merges without a spanning homolog where the unsupported junction is a weakly conserved end.
- Descriptions and TF fields beyond the consistency checks.

## (d) Verified and found correct
- **Corrected-genome GFF3:** 51,870 genes, 71,053 transcripts, 0 structural errors (IDs, parents, strands, nesting, CDS+UTR = exons, phases, coordinates, sort order, nothing on masked contigs).
- **CDS:** every CDS of v6- or RefSeq-derived transcripts is a complete ORF except the one missing ATG (E8). The r1.9 anomalies (5 without ATG, 2 without stop, 1 with N) are identical on the published genome.
- **Original-coordinate GFF3:** every CDS present is a valid ORF on the published genome.
- **Genome and lift:** v5 plus `edits.tsv` plus `snvs.tsv` reproduces the corrected genome exactly. All 44,594 statuses and both protein columns of `r19_cds_check.tsv` match my translation.
- **Tables:** `genes.tsv` agrees with the GFF3 on 18 fields, transcript counts, representative transcripts and protein lengths. `id_map.tsv` has 52,689 rows, one per r1.9 gene: 51,151 kept, 1,485 merged, 53 removed (all on masked contigs), every fate consistent.
- **Audit compliance:** no exact FALSE or NOT_A_SPLIT group and no unconfirmed D, C or B2 group is present (apart from the subset in E3). All 1,337 multi-piece merges keep the ID of the piece holding the start codon (1,166) or the 5'-most piece (171).
- **Disrupted models:** the fates of all 215 match the log (102 pseudogene, 59 v6 model, 2 RefSeq model, 5 re-fitted, 47 in merges).
- **Classes:** re-derived for 41,657 r1.9-source genes; 0 disagree once the transposon-domain test is applied.
- **New genes:** all 719 carry their release-1 ID; none is new in release 2. One release-1 gene, `MtrunA17c_CPg000010`, is gone.
- **Labels:** no kept ID lost its curated name. `label_fixes.tsv`: 54 of 59 rows present; the other 5 are excluded by rule.

## What I ran
Scripts and outputs are in `<data_dir>/v5c2/review/review-annot/`, in the order `s1_structure.py` to `s17_new_iso.py` (helper `rv_lib.py`).
- `s1`–`s4`: GFF3 parsing and translation on both genomes, table checks, r1.9 proteins from the published genome, genome rebuild and lift check.
- `s5`–`s10`: merge tests. blastp of pieces against merged proteins, pieces against pieces, and half against half; diamond then blastp against SwissProt without Medicago plus Arabidopsis; RefSeq overlap by frame; source of non-canonical introns; lost CDS.
- `s11`–`s14`, `s16`: disrupted models. miniprot with RefSeq, v6 and r1.9 proteins on each pseudogene locus ±5 kb; the read-through test with the neighbouring gene.
- `s15`, `s17`: classes, new genes, IDs, isoforms.
- Main result tables in that folder: `s8_merge_summary.tsv`, `s6_junctions.tsv`, `s11_pseudo.tsv`.

## Recommended changes
1. Before declaring a disrupted gene a pseudogene, test whether its CDS and the adjacent same-strand gene form one ORF on the corrected sequence, and merge them if so. Accept a valid RefSeq or re-fit model that overlaps only genes whose CDS it contains in frame (E1).
2. Apply `ALIAS` and `EXTRA_V6` in step 3 and in `C5b_refit.py` (E2).
3. Apply an audit verdict to any merge that shares two or more pieces with a FALSE or NOT_A_SPLIT group. Withdraw or hand-check the six clear and five probable fusions in E3. Add a junction test to step 2b: reject a merge joined by a non-canonical intron unless a homolog spans it.
4. In `lift_segments()`, join every short gap (for example under 10 bp) and let the ORF and protein tests decide; or prefer the contiguous re-fit when the RefSeq model keeps a micro-intron (E4).
5. Do not let a merge replace its pieces when the merged protein is shorter than a piece or than the RefSeq protein of the locus without a reason (Q1).
6. Require a start and a stop codon in the ORF tests of C4 and `lift_ok()` (E8). Test new lncRNA exons against existing CDS (E7).
7. Require frame agreement with the gene's CDS for added isoforms, or flag those without it (Q5).
8. Fix the stale-object test (E5) and make the docstring and code agree on the audit tiers (Q3).
9. On original coordinates, either mark re-fitted genes as carrying the r1.9 CDS or write the mapped re-fit, and keep the UTR line of `MtrunA17_Chr2g0298471`.
