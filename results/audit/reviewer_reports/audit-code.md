# audit-code: correctness of the v5c build code and of the delivered files

**Note:** I could not write `S/audit/audit-code/REPORT.md` (the harness refuses report files from subagents). This message is the complete report; it can be saved there as is. Everything it relies on is in `S/audit/audit-code/`: `scripts/`, `lib/agff.py` (my own GFF/GTF/translation helpers, written from scratch) and `out/` (logs, tables, the JSON of every violation).

Paths: `S` = `/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad`, `R` = `/home/user/Medicago_truncatula_v5_fix_gene_description`. Every number below was computed in this session, against the bundle unless an intermediate file is named.

## Bottom line

- **The delivered genome is correct.** v5c equals the published v5 plus the 37,790 VCF records plus the 10 masked contigs. I confirmed this in three independent ways:
  - a rebuild from the raw (un-normalised) minimap2 insertion slots: 42/42 sequences identical;
  - the pipeline's own rebuild from the **bundle** VCF and BED: 42/42;
  - my own position map built from the VCF agrees with the forward chain at 231,787 positions.
- **The delivered annotation files pass every structural check.** The v5c GFF3, the 5 GTFs, the sequence files, the tables, the xlsx, `md5sums.txt` and the zip show zero violations. My checkers were self-tested on planted errors. The counting-GTF exclusions re-derive exactly (291/291).
- **The v6-derived models match their source.** All 21,856 are identical to their Liftoff projections.
- **Most headline numbers re-derive exactly:** 191; 52/35/104; 1,417 merged genes with 3,005 pieces; 720; 17,951 isoforms on 8,899 genes; 9,340; 53; 141; final classes.
- **The problems are in places the end-to-end checks cannot see**, listed below.

## Ranked findings (impact class: 1 = sequence/coordinates users rely on, 2 = gene models/classes/IDs, 3 = tables/doc numbers, 4 = cosmetic)

**1. Gene-aware placement breaks splice sites; the CDS check is blind to it (class 1/2, should fix).**
- **Mechanism.** `Mapper.feature` puts any insertion whose equivalent slots reach a feature boundary outside the feature. At an exon–intron boundary, "outside" is the intron.
- **Synthetic proof.** Test `donor`: v5 `ATGCAG|GTAAGT` plus one G gives an unchanged exon and an intron starting `GG`.
- **Data.** I compared all 135,014 r1.9 introns on v5 and on v5c. 4 introns that are GT-AG on v5 become non-canonical on v5c (`out/c03_splice_changed.tsv`):
  - `MtrunA17_Chr1g0177771` (−): GT→**GG** donor. C4 status "identical"; kept as protein_coding, "unchanged".
  - `MtrunA17_Chr6g0457361` (−): AG→**GG** acceptor. C4 status "changed_ok"; kept as protein_coding, "unchanged".
  - `MtrunA17_Chr4g0015381` and `MtrunA17_Chr4g0015451`: disrupted; now pseudogenes whose broken introns are kept.
- **v6 disagrees with the kept model.** For `Chr1g0177771`, the v6 model `MtA17v6_Chr1g041600` (projected onto v5c) starts its exon at 29,411,341 instead of the kept model's 29,411,365, i.e. it uses a different splice site. The kept model's "identical" status is an artefact.
- **Other rule-dependent statuses.** 16 CDS statuses differ between gene-aware and naive placement. 15 sit at the start or stop codon (harmless: the base goes into the UTR) and 1 at a splice junction.
- **Fix.** At splice junctions, keep the inserted base in the exon; the disrupted count would become about 193. Add a splice-site test to the validation.

**2. The corrections VCF is unsorted and is not BGZF (class 1 usability, should fix).**
- C3 writes all SNVs, then all insertions, per sequence. 26,571 of 37,790 records are out of order.
- htslib indexing of the delivered file fails: "Unsorted positions on sequence #3: 22982 followed by 3109". The `.gz` is plain gzip.
- So the `bcftools consensus` route offered in `results/v5c/README.md` fails. C9 sorts internally, which is why its rebuild works and did not reveal this.
- **Fix.** Merge-sort the records, bgzip the file and ship a `.tbi` index.

**3. The original-coordinate GFF3 is structurally weaker than the v5c GFF3 (class 1/2, should fix).**
- **Missing exons.** 7,036 r1.9 non-coding transcripts have no exon features: 4,597 ncRNA, 1,404 pre_miRNA, 973 tRNA, 62 rRNA. All 71,413 transcripts in the v5c GFF3 have exons.
  - Cause: C7 copies the published r1.9 children, which had none; the code has an empty `pass` placeholder for this case.
  - Tools that take exons from the GFF3 lose these transcripts. The GTFs are fine.
- **Broken CDS frames for the 141 flagged transcripts.** They keep their v5c phases after bases are dropped:
  - 74 have wrong phases (398 segments);
  - 132 have a CDS length that is not a multiple of 3;
  - 116 have internal stops on v5.
  - All 141 carry `v5_cds_note`, but only in the GFF3. The original-coordinate counting and scRNA GTFs have the same broken frames and no marker.
- **Fix.** Emit one-exon children for the 7,036. On original coordinates, drop the CDS of the 141 or carry the flag into the GTF.

**4. `r19_biotype` is wrong for the 20 r1.9 ncRNA genes re-annotated as coding (class 2, should fix).**
- All 20 are `ncRNA` in the published r1.9, but the GFF3 and gene table give `protein_coding` (e.g. `MtrunA17_Chr1g0164921`). All other genes are correct.
- Cause: in C6, `final = dict(R19)` shares the Gene objects with `R19`. Step 5 overwrites `og.txs`, and the writer later reads `R19[gid].txs[0].type`.
- **Fix.** Record the r1.9 transcript type at load time.

**5. The report's "79 changed, still a valid ORF" should be 33 (class 3, should fix).**
- 46 of the 79 are CDS on the hard-masked contigs, whose v5c "protein" is all X. `orf_status` treats an all-N CDS as a valid ORF.
- 1 of the 3 "invalid on both" is also on a masked contig.
- My independent rebuild of every corrected CDS from v5 plus the VCF gives identical 44,367, changed 33, disrupted **191** (confirmed), invalid 3. The difference from C4 is exactly the 46.
- `evidence/r1.9_cds_changed_by_corrections.tsv` lists the 47 masked genes, with XXXX proteins.
- **Fix.** Report 33 changed, 2 invalid, and add a row "47 on masked contigs (removed)". Make C4 give N-containing CDS a status of their own.

**6. The class table mixes units (class 3, should fix).**
- The "r1.9 protein-coding genes → protein_coding 32,444" figure counts v5c genes. It includes the 20 ex-ncRNA genes (finding 4), and each of the 1,417 merged genes stands for several r1.9 genes.
- With the 44,594 r1.9 protein-coding genes as the unit:

| v5c class | r1.9 protein-coding genes |
|---|---:|
| protein_coding: 30,953 kept + 3,005 in merged/rebuilt genes + 54 replaced by v6 models | 34,012 |
| unsupported_orf | 5,273 |
| pseudogene | 2,200 |
| gene_fragment | 1,843 |
| transposable_element | 635 |
| lncRNA_candidate | 582 |
| lncRNA | 2 |
| removed (on masked contigs) | 47 |
| **Total** | **44,594** |

**7. Masking orphaned v6 links, and "the 53 genes duplicate chromosomal genes" is only partly supported (class 2/3).**
- **v6 links lost.** 23 v6 genes were linked only to masked-contig genes; 21 of them are now linked to no v5c gene.
  - For 12 protein-coding ones, a chromosomal r1.9 gene on the same strand sits at the Liftoff locus, but it is flagged "no v6 counterpart; r1.9 biotype kept". Example: `MtA17v6_Chr7g051690` at `MtrunA17_Chr7g0248971`.
  - 3 v6 split fixes were skipped as "pieces missing". The report calls these "all pieces on masked contigs".
- **Duplication claim.** The ID map names a chromosomal copy for only 2 of the 53 removed genes. I searched the 47 removed protein-coding genes against chromosomal r1.9 proteins with DIAMOND:

| Best chromosomal hit | Genes |
|---|---:|
| ≥ 95 % identity and ≥ 90 % coverage (8 identical) | 23 |
| weaker hit | 17 |
| < 80 % identity | 3 |
| no hit | 4 |

- **Fix.** Transfer the v6 links of masked-contig genes to the chromosomal gene at the projected locus. Reword the claim: the sequence is duplicated on the chromosomes, and a near-identical chromosomal model exists for 23 of the 47 coding genes.

**8. The v5c class of 162 r1.9 coding genes depends on the order of their v6 counterparts (class 2).**
- C6 takes `v6cls[0]` when a gene's v6 counterparts have conflicting classes.
- Example: (readthrough, unsupported_orf) → protein_coding for 31 genes, while (unsupported_orf, readthrough) → unsupported_orf for 19. Same with partial_model/pseudogene.
- Outcome for the 162: 76 became protein_coding, 86 another class.
- **Fix.** Define an explicit precedence between classes.

**9. The isoform rules are weaker than documented (class 2/3).**
- **No protein-identity test.** Step 4 does not apply the "≥ 98 % identical to v6" rule. 7 isoforms are at 97.5 % (`MtrunA17_Chr6g0453651.2`–`.8`).
- **Overlap test is same-strand only, and runs before new genes are added.**
  - 1 isoform overlaps a later new gene on the same strand: `MtrunA17_Chr1g0160941.2` / `MtrunA17c_Chr1g000150`, 40 bp.
  - 2,507 isoforms overlap a gene on the opposite strand; 75 of them (44 genes) create an antisense overlap that r1.9 did not have.
- **Opposite-strand CDS overlaps.** v5c adds 63 gene pairs with overlapping CDS on opposite strands. None overlap on the same strand (0, checked with a self-tested sweep).
- **Fix (wording).** "Overlaps no other gene on the same strand"; "no protein test for isoforms".

**10. Smaller wording issues (class 3).**
- **Merges.** The 1,417 "merges" include 3 single-piece RefSeq rebuilds. The pieces per merged gene are 1×3, 2×1,266, 3×130, 4×11, 5×6 and 6×1.
- **Complex-difference rule.** The report says an insertion near "a difference that is not corrected" is not applied. The code only looks at nearby indels: 576 applied insertions lie within 30 bp of an uncorrected SNV.
- **GO terms.** The README says "GO terms are the INRAE r1.9 terms", but 1,417 genes differ:
  - GO:0003700 was added to 1,196 genes;
  - transcription-factor GO terms were removed from 221;
  - the source is this project's relabelling of transcription factors. Of these genes, 27 carry GO:0003700 with `dna_binding_tf=no` and 7 lost it with `yes`.
- **"Nothing is deleted."**
  - The CDS of all 2,200 pseudogenes was dropped; 2,096 of these are pseudogenes only by the v6 class assessment.
  - 8,356 transcripts with a CDS in non-protein_coding classes have no CDS or protein FASTA in the bundle.
  - `gene_annotation.tsv.gz` leaves `protein_length` empty for 8,354 genes that have a length in the gene table.

**11. Cosmetic (class 4).**
- `fmt_attrs` leaves commas unescaped: 18,871 GFF3 attribute values (descriptions, products) contain a literal comma, which strict GFF3 parsers split. The project's own r1.9 GFF3 escaped them as `%2C`.
- The GFF3 `Name` and the GTF `gene_name` differ for 379 genes: the GFF3 keeps "|"-joined synonyms and a trailing space.
- GTF CDS lines include the stop codon, and there are no start_codon/stop_codon lines.

**12. Latent bugs, proven synthetically, that do not fire on this dataset (`out/b01.log`, `out/b02.log`).**
- **(a) C3 can produce a wrong sequence for nearby insertions.** It normalises each insertion against a sequence that lacks the others, and concatenates insertions that land on one slot. Example: `CCGGA` with (2,AG), (3,CG), (5,A) gives `CCGCAGGGAA` instead of `CCAGGCGGAA`. Not triggered here: no slot is shared, and the raw-slot rebuild equals the delivered genome.
- **(b) `Mapper.feature` mis-lifts a merged insertion block.** C3 gives the block `slot_right` = the maximum of its parts. Example: `CGGGG` with (1,A), (4,G), feature [0,2) gives `CA` instead of `CG`. Not triggered: no merged slots. The 4 real loci whose equivalence intervals overlap contain no feature boundary.
- **(c) The C3 chain writer produces an invalid chain when an insertion sits at the end of a sequence.** None in the data.
- **(d) The C9 rebuild mishandles an insertion at slot 0.** It writes REF+x[1:]+REF instead of x+REF, and crashes with an AssertionError when another record shares POS 1. None in the data.

**13. `run_v5c.sh` (class 4).**
- **Reproducible parts.** Re-running C0, C2, C3, C5 and C9 realign/backmap/rebuild gave byte-identical outputs.
- **Defects:**
  - Line 27 needs `pyfaidx` in the system `python3`, which is not installed. The v5 `.fai` was created during the session, so a clean data directory fails at line 27.
  - The RNA-seq loop silently reuses existing count files, the same staleness hazard as Liftoff's `.mmi`.
  - C1 and `map_count.sh` hard-code 4 threads.
  - `results/v5c` is a manual copy, though currently identical to the bundle.
  - Some steps were run by hand: `check/run.sh` and `liftoff/run_liftoff.sh -p 3`. They are equivalent to the script.
- **Timestamps.** Some intermediate steps ran out of order, but the saved checksums equal the current files and the outputs are consistent with each other. The RNA-seq v5c counts were made with a counting GTF identical in content to the delivered one: 51,477 genes, same lengths.
- **C6.** C6 iterates sets only in sorted or order-independent ways, so it is deterministic by reading. I did not re-run it (see "What I could not check").

**Minor and inherited.**
- 9 coding transcripts on v5c lack a start or stop codon; 8 are r1.9 models that lack it on v5 too, and 1 is inherited from v6.
- Of the 30 non-canonical v6-derived introns, 29 are non-canonical in v6 itself. 1 (`MtrunA17_Chr3g0108211.1`, GT-AG in v6, GT-CT on v5c) comes from projecting onto an uncorrected v5/v6 difference.
- The C4 intermediate `r19_on_v5c.gff3` has 16 transcripts where UTRs ≠ exons minus CDS (a 1-bp gap from the gene-aware rule). C6 recomputes UTRs, so the delivered GFF3 is clean.

## Verdict table

| # | Claim | Found | Verdict | Method | Severity |
|---|---|---|---|---|---|
| 1 | v5c = v5 + VCF + masking BED; C9 rebuild reproduces it | 42/42 (raw-slot rebuild, bundle VCF rebuild, C3 re-run byte-identical) | CONFIRMED | independent + re-run | – |
| 2 | Chains map v5↔v5c | Valid; 231,787 positions agree | CONFIRMED | independent | – |
| 3 | VCF usable with bcftools consensus | Unsorted (26,571 records), not BGZF; indexing fails | WRONG | htslib | should fix |
| 4 | 191 / 79 / 3 CDS statuses | 191 ✓; 79 → **33** (+46 masked, all-X); 3 → 2 (+1 masked) | 191 CONFIRMED / 79 WRONG / 3 CAVEAT | independent, all 44,594 CDS | should fix |
| 5 | 191 → 52 replaced / 35 merged / 104 pseudogene | 52 / 26+9 / 104 | CONFIRMED | traced | – |
| 6 | Gene-aware lifting keeps boundaries safe | 4 splice sites broken; 2 models kept as "unchanged" | OVERSTATED | all introns | should fix |
| 7 | 1,417 merges, 3,005 genes | ✓, but 3 are single-piece rebuilds | CAVEAT | GFF3 | minor |
| 8 | Merged gene ID = piece with the start codon | 1,242 + 175 by fallback rule; 0 violations; all pieces overlap; pieces gone | CONFIRMED | independent | – |
| 9 | 720 new genes (444/255/21); IDs well-formed and in order | ✓ | CONFIRMED | GFF3 | – |
| 10 | 17,951 isoforms on 8,899 genes; 9,340 multi-transcript genes; 3′-extension rule | ✓ (103 extensions all ≥ 200 bp) | CONFIRMED | GFF3 | – |
| 11 | Protein ≥ 98 % identical to v6 | Not applied to isoforms; 7 at 97.5 % | OVERSTATED | translation, 100 % | minor |
| 12 | Isoform overlaps no other gene | Same strand only; 1 same-strand exception; 75 new antisense | OVERSTATED | own scan | minor |
| 13 | v6-derived models = the v6 models | Exons/CDS = Liftoff for 21,856; proteins: 21,561 identical, 7 ≥ 98 %, 7 < 98 %, 23 lncRNA candidates without a v6 protein | CONFIRMED | 100 %, not a sample | – |
| 14 | 53 masked genes duplicate chromosomal genes | 53 ✓; copy named for 2; 23/47 near-identical | OVERSTATED | GFF3 + DIAMOND | minor |
| 15 | Class table 32,444 | Units mixed; 34,012 r1.9 genes | OVERSTATED | id map | should fix |
| 16 | r1.9 transcripts in original coordinates identical to published | Exons/spans 49,557/49,557; CDS 47,355 (2,202 dropped by design); 7,036 transcripts have no exons | CAVEAT | own comparison | should fix |
| 17 | 141 need v5c bases, flagged with `v5_cds_note` | Exactly those 141 differ; flag absent from GTFs | CONFIRMED / CAVEAT | translation | minor |
| 18 | Back-lift of v6-derived features | All exon/CDS/UTR = own VCF map | CONFIRMED | independent | – |
| 19 | GTFs and counting exclusions | 0 violations; 291 exclusions re-derived identically; scRNA set correct | CONFIRMED | independent | – |
| 20 | Sequence files | Transcripts, CDS, proteins and primary proteins all match | CONFIRMED | own extraction | – |
| 21 | Tables / xlsx / gene2go; unchanged genes = v5 table | 0 mismatches; 30,123 unchanged genes × 16 fields equal | CONFIRMED | own code | – |
| 22 | "GO = INRAE r1.9 terms" | 1,417 genes differ | WRONG wording | own comparison | minor |
| 23 | md5sums / zip / repository copy | 51/51 OK; zip CRCs OK; repository = bundle | CONFIRMED | own check | – |
| 24 | Deterministic; `run_v5c.sh` rebuilds everything | Re-runs identical; script defects in finding 13 | CAVEAT | re-run + reading | minor |
| 25 | C1 v6 coordinates (both strands) | All events correct on both genomes | CONFIRMED | own code | – |
| 26 | RNA veto applied | All vote keys match an event | CONFIRMED | own code | – |
| 27 | Complex-difference rule ("a difference") | Code looks at indels only; 576 insertions near uncorrected SNVs | OVERSTATED wording | own code | minor |

## Invariants that hold (delivered files)

- **v5c GFF3:**
  - unique IDs; every Parent exists; children inside parents, same sequence and strand;
  - correct phases; CDS lengths are multiples of 3; no internal stops; UTRs = exons minus CDS;
  - no zero-length or out-of-range features; gene type consistent with `gene_class`;
  - every r1.9 gene appears exactly once in the ID map, with a fate consistent with the GFF3;
  - no gene on a masked contig; merged pieces are gone.
- **GTFs:**
  - valid syntax;
  - gene and transcript records consistent with the exons;
  - gene sets equal to the GFF3 minus the 291 documented exclusions.
- **Sequences:**
  - transcripts = spliced exons; proteins = translation of the CDS on v5c;
  - `tx2gene`, `gene2go`, the gene tables and the xlsx agree with the GFF3.
- **Checksums:** `md5sums.txt` and the zip match the files.

## What I could not check

- **Whether the corrected bases are biologically right:** that is the coordinator's Illumina test.
- **DNA-level duplication of the masked contigs:** it needs a genome-scale minimap2 run; I only tested at gene-model level.
- **Liftoff, C1's organelle step, C4, C8 and the RNA-seq mapping/DESeq2 were not re-executed** (heavy). I verified their outputs directly instead.
- **The C6/C7 re-run was cancelled** while it waited in the heavy-job lock queue, because the brief says not to re-run heavy steps. Their determinism rests on code reading plus the checks of their outputs above.
- **`cellranger mkref` and STAR `genomeGenerate` were not run.** I checked the requirements they enforce instead.

## Reproduction

Run everything from `S/audit/audit-code/` with `PY=S/tools/venv_de/bin/python -B`; the xlsx check uses system `python3`.

- **Base facts.** `a01_vcf_ins_basic.py` (VCF and insertion facts).
- **GFF3 invariants.** `c01_gff_invariants.py <gff> <genome> <prefix>`, run on:
  - the v5c GFF3 with `ref/v5c.fa`;
  - the original-coordinate GFF3 with `ref/v5.fa`;
  - the C4 intermediate.
  - Logs: `out/c01_*.log` and `out/c01_*.json`.
- **Comparisons with published r1.9 and with v6:**
  - `c02_orig_vs_published.py`: r1.9 identity and the 141 flags;
  - `c03_splice_sites.py` and `c04_splice_case.py`: splice sites;
  - `d01_cds_status.py` and `d04_rule_dependent.py`: 191/33/3 and rule dependence;
  - `d02_fates.py`: fates and the class table;
  - `d03_raw_slot_rebuild.py`: raw-slot genome rebuild;
  - `c05_genes_idmap_counts.py`: counts and ID map;
  - `e01_v6_transcripts.py`, `e02_isoform_overlaps.py`, `e03_merge_rules.py`: v6-derived models.
- **Bundle files:**
  - `c06_gtf.py`: GTFs and exclusions;
  - `c07_sequences.py`: sequence files;
  - `c08_go_vs_inrae.py`: GO terms;
  - `c09_tables.py` and `c10_xlsx.py`: tables and xlsx;
  - `c11_backlift_exons.py`: back-lift;
  - `c12_chains.py`: chains;
  - `c13_v6_noncanonical.py`: non-canonical v6-derived introns;
  - `c14_start_stop.py`: start/stop codons;
  - `c15_cds_overlap_sweep.py`: CDS overlaps;
  - `a03_misc_checks.py` and `a04_v6_positions.py`: miscellaneous checks.
- **Synthetic tests.** `b01_mapper_tests.py` and `b02_diagnose.py`.
- **Re-runs.** C0, C2, C3, C5 and C9 outputs are in `out/rerun/`; their md5s equal `S/v5c`.
- **Masked-gene twins.** DIAMOND inputs and hits in `out/twins/`.
- **Checker self-tests.** `out/selftest/`.
