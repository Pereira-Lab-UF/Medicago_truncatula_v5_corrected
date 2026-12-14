# pipeline/v5c: building MtrunA17r5.0c2, the corrected A17 v5 genome and annotation (release 2)

These scripts turn the published A17 v5 genome (MtrunA17r5.0-ANR) and its INRAE r1.9 annotation into
**MtrunA17r5.0c2** and package it as `MtrunA17r5.0c2_bundle`.
- **The issues** of v5 and r1.9 and the evidence for each correction: `docs/V5_ISSUES_REPORT.md`, also shipped in the
  bundle as `ISSUES_REPORT.md`.
- **The audit of release 1** and what release 2 changed in response: `docs/AUDIT_REPORT.md`.
- **Three documents are filled in from the build** by `C8b_readme.py`, so that their numbers follow the files: the
  bundle's README (template `bundle_README_v5c.md`), the issue report (`ISSUES_REPORT_template.md`) and section 9 of
  the audit report (`AUDIT_section9_template.md`). `copy_to_results.sh` copies the repository-sized part of a build
  into `results/v5c2/` and the two documents into `docs/`.
- **Release 1** (MtrunA17r5.0c of 2026-10-22) is superseded. Its genome is still built here as the first stage,
  because release 2 was derived from it (`release1/`); its complete pipeline is commit `29bd5e1`.

```bash
bash pipeline/v5c/run_v5c.sh <data_dir> [threads]
```

`<data_dir>` is the data directory of the rest of the project (layout in `docs/PROJECT_NOTES.md`). `run_v5c.sh` lists
the inputs it needs from it. In short:
- the published v5 and v6 genomes, the Mt4.0 assembly and the NCBI RefSeq annotation of v5;
- the EviAnn GFF of v6 and this project's v6 gene set (`pipeline/t2t`);
- the two whole-genome alignments (`pipeline/compare_v5_v6/run_aln.sh`);
- for the validation, the RNA-seq test set of `pipeline/compare_v5_v6/rnaseq`, including its v5 counts.

`UNTIL=<stage letter>` stops after that stage (`UNTIL=D` builds the genome only); `FROM=G` makes only the bundle from
a build whose stages A–F are complete.

Every stage is skipped when its output exists, so the script can be restarted. The read test downloads about 40 GB of
public reads; to skip it, unpack `results/v5c2/read_test/counts/*.tsv.gz` into
`<data_dir>/v5c2/reads/counts/`.
The long-read test reads a 21-GB file of PacBio HiFi reads from the GSA archive (never stored; about 90 minutes at
4 MB/s, or 30 minutes when its three parts are run at the same time by hand); to skip it, unpack
`results/v5c2/long_read_test/hifi.*` and `mt4_alleles.tsv.gz` into `<data_dir>/v5c2/hifi/`.
`reproduce/restore_stored_results.sh <data_dir>` does both (see `REPRODUCE.md`).
Do not unpack `results/v5c2/read_test/all.patterns.tsv.gz` into `<data_dir>/v5c2/reads/` before stage B: stage B
skips its whole probe-building block when `all.patterns.tsv` exists, and stage D needs the other files that block
writes (`events_all.tsv`, `probes.clusters.tsv`, `probes.patterns.tsv`). Let stage B rebuild it, then compare it
with the stored copy. (Note added in the public repository.)

## Steps

| Stage | Script | Does | Main outputs (`<data_dir>/v5c2/` unless noted) |
|---|---|---|---|
| A | `C0_redundant_contigs.py` | For each unplaced contig: the fraction of its v6 counterpart also covered by v5-chromosome alignments; ≥ 0.95 → mask | `../v5c/redundant_contigs.tsv` |
| A | `C1_events.py` | Every difference in the strict 1:1 blocks of `v6_to_v5.paf` (primary, MAPQ 60, divergence < 0.1 %), with coordinates in both genomes, repeat context and an organelle-likeness flag | `../v5c/events.tsv` (46,103) |
| A | `release1/C2_select.py`, `release1/C3_genome.py`, minimap2 | The release-1 genome (class rules on the direction of the comparison) and the alignment of v6 to it | `../v5c/differences_decisions.tsv`, `../v5c/check/v6_to_v5c.paf` |
| B | `C1b_extended_candidates.py` | Differences outside the strict blocks of the first alignment that align uniquely after the first corrections (divergence < 2 %) | `events_extended.tsv` (6,391) |
| B | `reads/union_events.py`, `../audit/read_test/build_probes.py`, `build_controls.py`, `junction_probes.py`, `probecount.c` | Allele probes of every cluster of differences, control probes, junction probes; their counts in v5, v6 and Mt4.0 | `reads/probes.clusters.tsv`, `reads/all.patterns.tsv`, `reads/genome_*.counts.tsv` |
| B | `reads/build_controls_tandem.py` | Control tandem repeats on which v5 and v6 agree, with one and two units less and more (slippage of the reads) | `reads/controls_tandem.patterns.tsv`, `reads/controls_tandem.genome_*.counts.tsv` |
| C | `hifi/fetch_range.py`, `../audit/read_test/probecount.c` | Each read file of `reads/read_files.tsv` streamed through the probe counter (a byte limit and a read limit per file; duplicate read pairs of the Hi-C library counted once), and again for the tandem-repeat controls | `reads/counts/<label>.counts.tsv`, `reads/counts/<label>.tandem.counts.tsv` |
| H | `hifi/H1_targets.py` | Targets of the long-read test: for every cluster, the variable stretch in v6 coordinates with its two 31-bp anchors and both alleles; control windows, control homopolymers and dinucleotide repeats on which v5 and v6 agree; tags (31-mers unique in v6 and absent from the organelle genomes) that place a read | `hifi/targets/` |
| H | `hifi/run_part.sh`: `hifi/fetch_range.py`, `hifi/bam2seq.py`, `hifi/hifiscan.c` | The PacBio HiFi reads of the v6 plant (`hifi/hifi_files.tsv`), read as byte ranges of the BAM file without storing it; per read and target: the allele between the anchors and the tags that place the read | `hifi/scan/<part>.obs.gz` |
| H | `hifi/H3_mt4_check.py` | The same scanner run on the Mt4.0 assembly: the Mt4.0 allele of every cluster in the copy that the tags place at the locus | `hifi/mt4_alleles.tsv` |
| H | `hifi/H2_evidence.py` | Per cluster: placed reads with the v6 allele, the v5 allele or another; the verdict (likelihood ratio with control profiles for homopolymer and dinucleotide lengths) | `hifi/hifi.clusters.tsv`, `hifi.controls.tsv`, `hifi.alleles.tsv.gz`, `hifi.summary.txt` |
| D | `reads/read_evidence.py`, `reads/junction_table.py` | Per cluster: reads per read set, calls, pooled verdict, haplotype presence, Mt4.0 allele. Reads across the chr4/chr8 junctions | `reads/evidence.clusters.tsv`, `reads/evidence.summary.txt`, `read_test_junctions.tsv` |
| D | `C2_select.py`, `C3_genome.py` (first pass) | The decision for every difference: independent reads, then Mt4.0, then class rules validated with the reads, then the long-read rule; a first-pass genome | `pass1/` |
| D | minimap2, `C3e_realignment_veto.py` | v6 aligned to the first-pass genome. Per rule: corrections with a remaining difference within 3 bp, without an alignment over the site, or under more than one. Those made without a direct comparison of two unique haplotypes (both presence tests, class rules) are listed for withdrawal | `pass1/v6_to_pass1.paf`, `realignment_veto.tsv`, `realignment_veto_by_rule.tsv` |
| D | `C2_select.py` (second pass) | **The final decision for every difference** | `corrections.tsv`, `differences_decisions.tsv`, `class_rule_support.tsv`, `corrections_summary.tsv`, `context_like_for_like.tsv`, `direction_by_probe_copy_number.tsv` |
| D | `C3_genome.py`, `C3b_vcf_index.py`, `C3c_release1_chain.py`, `C3d_not_applied_vcf.py` | Writes the corrected genome (single-base changes, insertions and deletions, left-normalised); the VCF of the corrections and the VCF of the differences that were not applied (sorted, bgzip, tabix); the edit list; chains to and from v5 and from release 1; masks the redundant contigs | `MtrunA17r5.0c2.genome.fa`, `corrections.vcf.gz`, `differences_not_applied.vcf.gz`, `edits.tsv`, `snvs.tsv`, `*.chain`, `masked_regions.bed`, `genome_summary.tsv` |
| D | `C9_validate.py rebuild`, `mapcheck`, `probes` | The genome rebuilt from v5 + VCF + BED; the coordinate map and chain tested base by base; every corrected cluster must carry the v6 haplotype | `validation_rebuild.tsv`, `validation_coordinate_map.tsv`, `validation_corrected_haplotypes.tsv` |
| E | `C4_lift_r19.py` | Lifts the r1.9 models (gene-aware; an edit at an exon–intron boundary goes into the exon when the intron would lose its splice site) and re-translates every CDS; lists the corrections inside each CDS with their evidence | `r19_on_v5c2.gff3`, `r19_cds_check.tsv`, `r19_splice_check.tsv` |
| E | `C5_v6_subset.py` + Liftoff | Projects v6 protein-coding / lncRNA / lncRNA-candidate models onto the corrected genome (`liftoff -polish`) | `liftoff/v6_on_v5c2.gff3_polished` |
| E | `C5b_refit.py` (miniprot) | For r1.9 models whose CDS a correction disrupts: the CDS re-fitted on the corrected sequence from the RefSeq, v6 or own protein | `refit/refit_models.tsv`, `refit/refit_candidates.tsv` |
| E | `C6_assemble.py` | The final annotation: masked-contig genes removed, split genes merged (with the audit's verdicts and a guard against tandem copies), disrupted models replaced or re-fitted, isoforms and new genes added, classes and labels assigned; every decision logged | `assembly/MtrunA17r5.0c2.gff3`, `genes.tsv`, `id_map.tsv`, `assembly_log.tsv`, `summary.txt` |
| E | `C7_backlift.py` | The same annotation on the published v5 coordinates | `assembly/MtrunA17r5.0c2_on_original_v5.gff3` |
| F | minimap2, `C1_events.py`, `C9_validate.py realign`, `loose`, `backmap` | v6 re-aligned to the corrected genome: remaining differences in the strict blocks and in all blocks under 2 % divergence; r1.9 boundaries mapped back to v5 | `validation_realignment.tsv`, `validation_realignment_all_blocks.tsv`, `validation_backmap.tsv` |
| G | `C8_bundle.py` (first pass) | Genome, GFF3, GTFs (via `../gff_to_gtf.py`, `../gtf_resolve_overlaps.py`), gffread sequences, tables, evidence | `bundle/MtrunA17r5.0c2_bundle/` |
| G | `C9b_check_bundle.py` | Structural checks of the bundle files with parsers of its own (genome, GFF3, CDS, introns, GTFs, sequences, tables, original-coordinate annotation, VCFs, checksums) | `validation_structure.tsv` |
| G | `C9_validate.py rnaseq` | The same RNA-seq reads counted on v5 + r1.9 and on the corrected genome | `validation_rnaseq.tsv`, `validation_rnaseq_genes.tsv` |
| G | `ncbi/N1_sequence_identity.py`, `ncbi/N2_annotation_overlap.py` | Comparison with the NCBI release of the assembly: is NCBI's sequence the published one; what do the RefSeq models repair; what does the RefSeq gene set already have of the merges, new genes, classes and isoforms | `ncbi/ncbi_*.tsv`, `ncbi/ncbi_numbers.tsv` |
| G | `C8b_readme.py`, `C8_bundle.py` (final pass), `C9b_check_bundle.py` | README, issue report, NCBI comparison and audit section filled from the build; final bundle with checksums, checked again; zip | `README_bundle.md`, `ISSUES_REPORT.md`, `AUDIT_REPORT.md`, `numbers.tsv`, `bundle/MtrunA17r5.0c2_bundle.zip` |

`v5c_lib.py` holds the shared code:
- FASTA/GFF readers, translation and ORF check;
- `EditMap`, the coordinate conversion through the edit list (insertions and deletions): `point` (v5 → corrected),
  `feature` (gene-aware v5 → corrected, with forced placement at given boundaries), `back` (corrected → v5),
  `chain_blocks`;
- `Mapper`, the insertion-only conversion of release 1 (used to read the release-1 alignment).

`data/` holds the evidence tables the run uses as inputs (`data/README.md`); `evidence_scripts/` and `pipeline/audit/`
hold the scripts that produced them. `reads/` holds the read test of release 2 (`reads/README.md`).

## Rules in brief

The rationale and the numbers are in `docs/V5_ISSUES_REPORT.md`; the exact rules are in the docstrings of
`C2_select.py` and `C6_assemble.py`.

**Sequence.** A cluster of nearby differences is decided as a whole, in this order:
1. **Independent reads** of six other A17 read sets: corrected where they carry the v6 haplotype, kept where they
   carry the v5 haplotype. Where the read sets disagree or the reads carry both haplotypes, nothing is changed (kept
   on evidence when the reads of the laboratory that built v5 carry the v5 haplotype; corrected when the reads carry
   both haplotypes, most of them v6, and both Mt4.0 and the long reads of the v6 plant carry v6). In homopolymers
   and in tandem repeats the call is a likelihood ratio with the error rates of each read set, measured on control
   repeats (`reads/README.md`). Where one probe is not unique,
   the other haplotype is tested for presence, within limits (not in high-copy repeats; only where v5 holds more
   copies of its haplotype than v6).
2. **Mt4.0** where the reads do not decide: corrected where it carries the v6 haplotype, kept where it carries the v5
   haplotype. By exact probes; where a probe is not unique or the haplotypes are too long, by the allele of the one
   Mt4.0 copy that unique sequence places at the locus (rule M2, from `hifi/H3_mt4_check.py`; re-alignment check). Exception: where v6 has one more base in a homopolymer of 8 bp or more, Mt4.0 agreeing with v5 is not
   evidence (Mt4.0 under-calls long homopolymers as v5 does).
3. **Class rules** for the first-round differences that neither decides: a class is corrected only when at least 90 %
   of at least 20 read-decided members are v5 errors and the lower 95 % confidence bound of that share is at least
   80 %. The classes and their support are computed in every run (`class_rule_support.tsv`).
4. **Long-read rule:** the long reads of the v6 plant, placed at the locus, carry the v6 haplotype with a
   log-likelihood ratio of 20 or more, and the class of the difference is one in which at least 90 % of at least 20
   read-decided members with that long-read verdict are v5 errors (`long_read_rule_support.tsv`). A class with fewer
   members takes the result of its family: the neighbouring classes of the same kind of repeat within the lengths
   that the reads test. Homopolymers of 20 bp and more and repeats of 2-bp units (classes of 3–19, 20–29 and 30 or
   more copies) have no family, and classes of different kinds are never pooled. In the third build no class of
   repeats of 2-bp units reaches 90 %, so none is corrected by a rule; homopolymers of 20–29 bp pass the class rule.
   Never for single-base differences outside organelle-derived copies on their own. Where the long reads carry the
   v5 haplotype, both or a third one, no presence test and no rule is applied; where they carry the v5 haplotype
   and nothing else decides, v5 is kept on that evidence.
5. **Bars of the rules** (3 and 4): reads that lean to the v5 allele; v6 carrying the v5 haplotype elsewhere as often
   as v5; a difference of 50 bp or more close by; high-copy sequence; more than twice the expected number of long
   reads placed at the locus (copies that the assemblies hold once; also a bar for rule M2 and for the presence test
   with a v5 probe that is not unique).
6. **Re-alignment check:** corrections made by a presence test, a class rule or the long-read rule are withdrawn when
   v6, aligned to the first-pass genome, still differs within 3 bp of them, when no confident alignment covers the
   site, or when more than one does.

Never corrected: differences of 50 bp or more; anything in a cluster with such a difference.

**Annotation.** A projected v6 model is used only when it is clean:
- Liftoff coverage and identity ≥ 0.95;
- a valid ORF on the corrected genome;
- a protein ≥ 98 % identical to v6;
- no overlap with another protein-coding gene's CDS.

Then:
- **Merges:** accepted merges keep the ID of the piece holding the start codon. Rejected: merges the audit found false
  or contradicted (or that share two pieces with one), merges that the review of release 2 found to join different
  genes (`data/merge_exclusions_release2.tsv`), merges whose pieces look like tandem copies, and merges that would
  give a protein shorter than one of the pieces. Split genes that RefSeq and Mt4.0 both have as one gene are merged
  with the RefSeq model.
- **Disrupted models:** replaced by the v6 model (or merged under it, when the model runs only into other pieces that
  lose their reading frame as well and share that v6 gene), else the RefSeq model, else a re-fitted CDS, else merged with the
  adjacent gene when the two form one reading frame on the corrected sequence (a healed split); otherwise a
  pseudogene with a flag that names what was tried.
- **Isoforms:** only EviAnn transcript-supported isoforms whose protein matches their v6 protein and whose coding
  sequence is in the reading frame of the gene.
- **New genes:** must have transcript, RefSeq or homology + domain evidence; must not be rDNA-array, organelle-derived,
  transposon-derived or an extra copy of a collapsed v5 gene; must sit where the whole-genome alignment predicts.
- **Classes:** the v6 assessment, overruled by independent coding evidence, curator models, curated names and the
  corrected transposon and own-template rules; transcribed short ORFs without coding evidence are lncRNA candidates.

## Things to know when re-running

- **Liftoff caches a minimap2 index** of the target as `<genome>.mmi` and silently reuses it on later runs, even when the
  genome has changed. The projected coordinates are then wrong. `run_v5c.sh` deletes `<genome>.mmi` and `.fai` before
  Liftoff; keep it that way. Delete `liftoff/v6_on_v5c2.gff3_polished` whenever the genome changes.
- **Whole-genome alignment** needs the v6 query split into 1-Mb chunks: whole chromosomes ran out of memory on 15 GB.
- **Read streams.** `read_files.tsv` gives the number of bytes read from each file; the first bytes of a gzip file are
  the first reads, so the counts are reproducible. Slow or broken connections are retried chunk by chunk.
- **Determinism.** The steps are deterministic. The bundle's `.gz` files differ byte-wise between rebuilds, because gzip
  stores a timestamp, but their content does not; compare with `zcat file.gz | md5sum`.
- **Runtimes on 4 CPUs:**

| Step | Time |
|---|---|
| C1 | ~10 min (organelle windows) |
| Read streams | ~3 h (network) |
| Evidence, decisions, first-pass genome and its alignment, final genome, checks | ~25 min |
| Liftoff | ~30 min |
| C6 | ~1 min |
| C8 | ~4 min per pass |
| v6 re-alignment | ~15 min |
| RNA-seq validation | ~5 min per sample |

- **Tools:** minimap2 2.30, Liftoff 1.6.3.2 (in `tools/venv`), miniprot 0.18, gffread 0.12.7, subread 2.0.8
  (featureCounts), gcc (probe counter), pandas and openpyxl, pysam and pydeseq2 0.5.4 (in `tools/venv_de`).
