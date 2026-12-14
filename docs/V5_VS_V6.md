# A17 v5 versus T2T v6.0: what changed, and should v5 data be reprocessed?

Analysis date: 2026-10-22. Every number below was computed in this project and then recomputed by an independent skeptic
(see `results/v5_vs_v6/evidence_dossier.md` for each finding with its verdict, and `pipeline/compare_v5_v6/` for the
scripts).

**Revised 2026-11-11 after an audit** (`docs/AUDIT_REPORT.md`). Three statements changed:
- **chr4/chr8.** v5 carries the reciprocal translocation known in A17, and so do the genomic reads of four other A17
  stocks. v6 does not. This is no longer an open question about v5 (section 1).
- **Base differences.** Independent genomic reads confirm that v5 is wrong at 99.5 % of the corrected short insertions,
  and also at most of the other differences they can decide. The RNA-seq result at SNVs was confounded by gene copies.
- **v6 gene models.** The gene counts in section 2 compare r1.9 with this project's v6 gene set, which is built on the
  EviAnn models of the figshare record, not on the annotation published with v6.

The two genomes compared:
- **v5**: MtrunA17r5.0-ANR (Pecrix et al. 2018), INRAE annotation r1.9.
- **v6**: A17 T2T v6.0 (Shen et al. 2025, *Mol. Plant* 18:1409), with this project's v6 gene set.

## 1. The genome

| | v5 (MtrunA17r5.0-ANR) | v6 (A17 T2T v6.0) |
|---|---|---|
| Size | 430.0 Mb: chromosomes 426.0 Mb, 32 unplaced contigs 3.6 Mb, chloroplast and mitochondrion | 494.5 Mb, 8 chromosomes only (no organelles) |
| Gaps | 22 (574 kb of N); 12 of them, at 8 loci, are placeholders at the centromeres (20–86 kb of N per locus) | none (8 contigs = 8 chromosomes) |
| Contig N50 | 23.3 Mb | 63.9 Mb |
| Telomeric repeat arrays at chromosome ends | 16 of 16 (5–12 kb) | 16 of 16 (0.4–9 kb) |
| Data | PacBio CLR era | PacBio HiFi + ONT ultra-long + Hi-C |

**What is new: about 67 Mb, almost all centromeric.**
- 66.6 Mb of v6 has no one-to-one counterpart in v5; 34.8 Mb aligns to nothing in v5 at all.
- 97.6 % of the unaligned sequence sits in the eight intervals that replace v5's centromeric gaps. Each 20–86 kb placeholder
  becomes 5.4–12.9 Mb of real sequence.
- That sequence is mostly CentM168/CentM183 satellite: 48 Mb of satellite arrays in v6, against about 0.2 Mb in v5. v5 has
  none of the CentM168 cores.
- v6 also resolves the 45S rDNA array: about 95 units (1.55 Mb) at chr5:35.83–37.38 Mb, collapsed to about one unit in v5.
- Of the v5 unplaced contigs, 2.9 Mb are now confidently placed, mostly in the chr5 pericentromere and the rDNA region.
- Only about 0.9 Mb of new sequence lies in the chromosome arms (beyond 10 Mb from a centromere), and much of it is
  near-identical tandem copies that v5 collapsed.

**What is the same: the gene space.**
- 99.7 % of v5 aligns to v6, and 428 Mb aligns at less than 0.1 % divergence.
- In the 423 Mb of one-to-one sequence there are 6,506 SNVs (15 per Mb) and 39,597 indels (94 per Mb).
- 29,357 of the indels are 1-bp insertions in v6, against 1,006 deletions. 91 % of them lengthen a homopolymer run of at
  least 4 bp in v5, the signature of CLR-era consensus under-calls.
- RNA-seq supports v6 at short homopolymers (about 100:0), and genomic reads of four other A17 stocks carry the v6
  sequence at 13,339 of 13,403 decided insertion sites.
- v6 is not error-free and has alleles of its own: at SNVs outside organelle-derived copies the v6 base is present in those
  reads at 77 % of testable sites and absent at 15 %. (The earlier statement that RNA more often matches v5 at exonic SNVs
  was confounded by gene copies.)
- Protein-coding CDS are cleaner than the genome average: 99.4 % of v5 CDS are identical in sequence on v6. 221 v5 models
  (0.5 %) are broken by a v5 base error (frameshift or premature stop). Examples are NUP214, an expansin-A11 and MtARF1; the
  list is `results/v5_vs_v6/v5_genes_with_cds_errors.tsv`.
- v5 sequence missing from v6: about 0.95 Mb.

**Two changes in coordinates affect any positional data.**
- Every position downstream of a centromere moves by +5.4 to +13.6 Mb.
- The distal arms of chr4 and chr8 are swapped between the assemblies. v5 Chr4 from 46.93 Mb to the end is v6 chr8 from
  44.35 Mb, and v5 Chr8 from 37.03 Mb to the end is v6 chr4 from 52.28 Mb. That is 30.5 Mb and 3,890 protein-coding genes.
- Both assemblies are contiguous across their own junctions, so this is a real disagreement, not a naming difference.
- **v5 has the A17 arrangement.** A17 carries a reciprocal translocation between the lower arms of chromosomes 4 and 8
  relative to other accessions (Kamphuis et al. 2007; placed at these v5 coordinates by Kaur et al. 2021). Mt4.0 has the v5
  arrangement, and the genomic reads of four A17 stocks from the USA, France and Japan cross the v5 junctions (4–105 reads
  each) and never a v6 junction (`results/audit/read_test/junction_read_counts.tsv`; junctions at v5 Chr4:46,925,617 and
  Chr8:37,031,548, v6 chr4:52,279,218 and chr8:44,346,387).
- v6 has the arrangement of accessions without the translocation. Either the plants sequenced for v6 lack it, or v6 is
  mis-joined at both points. For genetic mapping in A17, the v5 arrangement is the one to use.
- Liftover therefore needs an alignment chain, not chromosome renaming.

## 2. The genes

Of the 44,436 v5 nuclear protein-coding genes:

| Fate in v6 | Genes | Note |
|---|---:|---|
| Identical protein, still protein-coding | 27,169 (61 %) | 87 % of curated (named) genes |
| Changed protein (modified) | 2,478 | only ~2 % of these trace to a base difference |
| Split v5 gene merged into one v6 gene | 2,878 → 1,360 v6 genes | |
| v5 model lifted unchanged / rebuilt from RefSeq | 832 / 233 | |
| Reclassified as pseudogene, fragment, transposon, unsupported ORF or lncRNA candidate | 10,691 (24 %) | This project's classifier, not the sequence: 99 % of these calls involve no sequence difference |
| Absent from v6 sequence | 8 | all in a chloroplast-derived nuclear insertion |

**New genes.**
- 1,116 protein-coding genes are new relative to INRAE r1.9, but 524 of them have a 100 %-identical NCBI RefSeq protein, so
  NCBI's v5 annotation already had them.
- 82 % have protein-alignment evidence only. About 52 are transcribed and have a named homolog.
- Only 11 lie mostly in sequence that v5 lacks. Of the transcribed protein-coding genes in new sequence, only about 3 are
  not copies of genes that v5 already had.
- The new sequence (34.8 Mb) holds 77 gene models, against 131 per Mb genome-wide.
- **The gain in genes comes from re-annotating sequence that v5 already had, not from the new assembly.**

**Multi-copy families resolved.** v5 had collapsed some families into fewer copies:
- NCR peptides: 685 → 743, including 19 identical extra copies, 16 in regions collapsed in v5;
- a UGT/TIR-NLR cluster copy at chr6 47.7 Mb and an NLR pair at chr7 6.65 Mb;
- DUF1645 arrays.

**Gene-model shape.**
- v5 r1.9 has one transcript per gene; 23 % of v6 genes have two or more.
- v6 UTRs are shorter: median exonic-length ratio v6/v5 of 0.92, even for identical proteins. Many v6 models come from
  protein evidence and have no 3'UTR.

## 3. The empirical test: the same reads on both genomes

Test data:
- **Samples:** 6 A17 root nodulation-zone libraries (0 h and 48 h after *S. meliloti* inoculation, 3 each) plus 1 shoot
  library, from PRJNA554677. This study was not used to build v6.
- **Reads:** first 3 M read pairs of each, poly-A, 2×150, reverse-stranded.
- **Pipeline (same for both genomes):** minimap2 splice:sr, then featureCounts (MAPQ ≥ 10) with the bundle counting GTFs
  (v6 with the organelle add-on), then DESeq2 for 48 h versus 0 h.

| Measure | v5 | v6 |
|---|---:|---:|
| Read pairs mapped | 99.23 % | 99.24 % |
| Read pairs assigned to genes | 87.15 % | 87.10 % |
| Same read pair assigned to the same gene (group) in both | 83 % of all pairs; only 0.46 % move to a different gene | |
| 1:1 genes with ≥100 reads changing >20 % / >2-fold | 3.5 % / 1.1 % (median change 0.1 %) | |
| DE genes (padj < 0.05, \|log2FC\| ≥ 1) | 994 | 968 |
| Shared DE genes | 934 (Jaccard 0.91); log2FC r = 0.999; 0 sign flips; most discordant calls are borderline on the other genome | |
| Reads on v6-only genes | – | 0.56 % (10 new DE genes, mostly unsupported ORFs, plus 6 lncRNAs) |

Where counts do change, the cause is gene-model boundaries, not new sequence. For genes that are more than 2× lower on v6:
- 41 % of the lost reads go to a neighbouring or merged model;
- 38 % fall outside the shorter v6 UTRs;
- 7 % become multi-mapped between new copies.

Summing the v5 pieces of merged genes reproduces the v6 fold changes (r = 0.997). So collapsing a v5 count matrix through
`results/t2t/v5_to_v6.tsv` recovers almost everything a re-map gives.

Organelle reads behave differently on the two genomes:
- **Fraction.** In poly-A RNA-seq, organelle reads are only 0.02–0.08 % of read pairs.
- **Mitochondrial MAPQ.** v6 holds a 99.9 %-identical copy of the mitochondrial genome on chr5 (23.51–23.60 Mb). On v6
  with the add-on, mitochondrial reads with MAPQ ≥ 10 drop from 460–1,234 per sample (v5) to 4–11.
- **Chloroplast MAPQ.** Chloroplast reads were already MAPQ 0 on v5, for the same reason (the v5 Chr4 nuclear chloroplast
  insertion).
- **Without the add-on.** On bare v6, organelle reads are counted for nuclear genes: 325 pairs landed on 54 nuclear genes in
  the shoot sample.

## 4. Decision

| Your data | Recommendation | Key evidence |
|---|---|---|
| Finished bulk RNA-seq (gene-level DE, time courses, networks) | **Do not re-map.** Translate results with `v5_to_v6.tsv`, summing split pieces into their merged gene, and keep v5 IDs alongside v6 IDs. | DE Jaccard 0.91, log2FC r 0.999; 1.1 % of genes change > 2× |
| Bulk RNA-seq where the answer depends on isoforms, split genes, NCR/NLR/tandem families, lncRNAs or a gene in the broken-CDS list | **Re-quantify that dataset**: Salmon on v6 transcripts, or re-map to v6 with the add-on and multi-mapper-aware counting | v5 has no isoforms; 2,878 split pieces; collapsed copies |
| Single-cell (10x 3'), already analysed | **Stay on v5.** If v6 IDs are needed, translate the count matrix through the map. Before any switch, run a pilot (see caveats). | shorter v6 3' ends, especially in NCRs; markers among reclassified genes; mitochondrial-read QC changes |
| TF DAP-seq, ChIP, ATAC in gene-rich regions | **Lift peaks** to v6 with an alignment chain and re-assign targets on the v6 annotation. First drop v5 peaks in collapsed satellite fragments next to the centromeric gaps, which are false pile-ups (Chr1 22.73 Mb, Chr6 24.95 Mb, Chr4 19.57 Mb). | about 99 % of arm sequence lifts 1:1 |
| Centromere/heterochromatin ChIP (CENH3, H3K9me2), small RNA, genome-wide methylation | **Re-map on v6** (with the add-on) | v5 lacks about 62 Mb of centromeric sequence |
| Variant calling in A17 background (EMS, fast neutron, resequencing), CRISPR guides, primers, proteomics databases | **New work on v6** with the add-on. For finished work, lift coordinates and re-check only loci in broken, merged, collapsed, NUPT or chr4/chr8-arm regions. | 15–20 k fewer spurious homopolymer indels per sample; the 4/8 arm question |
| New data from now on | **v6 with the organelle add-on**, counting GTF, reporting v5 IDs alongside | better sequence; no community-standard v6 annotation yet |

In short: for RNA-seq the biological return of reprocessing is about 1–2 % of genes. For 10x data there are real risks if
you switch without fixes. The cost is not compute (minutes to tens of minutes per bulk sample) but redoing downstream
analyses and translating IDs. Reprocess where the question touches the centromeres, collapsed repeats, isoforms, split or
multi-copy genes, or sequence variants.

### Caveats of this assessment

- **Scope of the RNA-seq test.** It covered one tissue contrast (root), one shoot library and poly-A data. Nodule libraries,
  where NCRs dominate, and total-RNA or green-tissue libraries were not tested. Re-map 2–4 samples of such a dataset as a
  pilot before deciding.
- **Annotation dependence.** The gene-level changes depend on this project's v6 annotation. Its reclassification calls are
  rules, and 29 curated genes with an unchanged protein (e.g. MtLb9, MtMAPK14, MtDML1) are called pseudogenes. Check your
  genes of interest in `v5_to_v6.tsv` and in `results/v5_vs_v6/v5_genes_with_cds_errors.tsv`.
- **Gene map at tandem duplicates.** At tandem duplicates, `v5_to_v6.tsv` can point to the inserted copy instead of the
  syntenic one (e.g. chr6 47.7 Mb). Hand-check genes in multi-copy clusters.
- **If you switch single-cell data to v6:**
  - extend the 3' ends;
  - keep reclassified genes that are expressed, or use the counting GTF instead of the scRNA GTF;
  - mask the rDNA-array models and the near-identical nuclear organelle copies if you use EM multi-mapping or organelle QC.
