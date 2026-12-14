# A corrected *Medicago truncatula* A17 v5 genome and annotation (MtrunA17r5.0c2)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25168249.svg)](https://doi.org/10.5281/zenodo.25168249)

The A17 v5 genome (MtrunA17r5.0-ANR, [Pecrix et al. 2018](https://doi.org/10.1038/s41477-018-0286-7)) and its INRAE
r1.9 annotation are the standard reference for *M. truncatula*. They contain about 36,000 small sequence errors and
several annotation problems. These errors break gene models, split genes in two and hide genes.

**MtrunA17r5.0c2** is a corrected version that you can use in place of the published files. The chromosome names,
the r1.9 gene IDs and the assembly structure stay the same.

> **Download the genome and annotation from Zenodo: [doi:10.5281/zenodo.25168249](https://doi.org/10.5281/zenodo.25168249)**
>
> This repository holds everything else: how the errors were found, the evidence for every change, ID maps,
> coordinate conversion files and the pipeline.

## At a glance

| | Published v5 + r1.9 | MtrunA17r5.0c2 |
|---|---:|---:|
| Genome size | 430,008,013 bp | 430,047,361 bp |
| Sequence corrections | – | 36,398 |
| Small differences from the T2T assembly v6.0, per Mb | 118.5 | 38.1 |
| Unplaced contigs that duplicate a chromosome | 10 of 32 | masked |
| Genes | 52,689 | 51,883 |
| Transcripts | 52,689 (one per gene) | 70,834 |
| Genes labelled protein-coding | 44,594 | 33,954 with evidence of a protein |
| Split genes | 2,792 pieces | merged into 1,322 genes |
| Genes missing from r1.9 | – | 717 added |

---

## 1. What was wrong

### Sequence errors

The newer telomere-to-telomere A17 assembly, v6.0 ([Shen et al. 2025](https://doi.org/10.1016/j.molp.2025.07.016)),
lets us compare v5 base by base. The two assemblies differ at about 52,500 small sites (1 to 49 bp).

- **Most differences are bases missing from v5.** v6 is longer at 39,243 sites, mostly in homopolymers and short
  tandem repeats. v6 is shorter at only 2,176 sites.
- **They damage genes.** 213 r1.9 coding sequences lose their reading frame once the sequence is corrected. NCBI's
  own gene models already work around some of the same frameshifts.
- **Duplicated contigs.** 10 of the 32 unplaced contigs (276 kb, 53 genes) are second copies of chromosome sequence,
  so reads that fall there map to two places.

A difference between two assemblies does not show which one is right. v6 has errors of its own, and the plant
sequenced for v6 really differs from other A17 plants at hundreds of sites. So every difference had to be decided on
its own evidence.

### Annotation problems in r1.9

| Problem | Scale |
|---|---|
| Split genes: one gene annotated as two or more models | 2,792 r1.9 models are pieces of 1,322 genes |
| Missing genes | 717 genes (444 protein-coding) |
| "Protein-coding" models without evidence of an intact protein | 9,588 of 44,594 |
| Only one transcript per gene | 52,689 genes, 52,689 transcripts |
| Wrong descriptions and transcription-factor labels | e.g. 1,383 genes labelled as regulators by automatic tools are not DNA-binding TFs |

Full details for each issue: [`docs/ISSUES_REPORT.md`](docs/ISSUES_REPORT.md).

---

## 2. How we verified it

**v6 was used only to find candidate errors, never to decide them.** Each of the 52,494 differences was decided by
evidence that is independent of both assemblies, in this order:

1. **Genomic reads of six other A17 read sets** from five laboratories, including two from the laboratory that built
   v5. Each difference was tested by searching the reads for exact probes of the v5 and v6 versions. This is the
   main evidence: 80 % of all corrections rest on reads at the site.
2. **The Mt4.0 assembly**, an earlier A17 assembly built with different technology.
3. **Class rules.** A class of differences (for example, "v6 has one more base in a homopolymer of 8 to 11 bp") is
   corrected only when at least 90 % of its members that the reads can test are v5 errors.
4. **The long reads of the v6 plant**, used only in classes where the reads show that differences are almost always
   v5 errors.
5. **A re-alignment check.** Corrections that did not rest on reads or Mt4.0 were withdrawn when a fresh alignment
   of v6 did not confirm them.

| Decision | Insertions | Deletions | Single-base | Total |
|---|---:|---:|---:|---:|
| Corrected: reads carry the v6 version | 27,250 | 510 | 1,497 | 29,257 |
| Corrected: Mt4.0 carries the v6 version | 3,237 | 227 | 533 | 3,997 |
| Corrected: validated class rule | 2,042 | 10 | 125 | 2,177 |
| Corrected: long reads of the v6 plant, in a validated class | 355 | 25 | 587 | 967 |
| **Corrected** | **32,884** | **772** | **2,742** | **36,398** |
| Kept as v5: the evidence supports v5 (error or real difference in v6) | 701 | 227 | 490 | 1,418 |
| Kept as v5: the evidence does not decide | 5,658 | 1,177 | 7,607 | 14,442 |
| Kept as v5: difference of 50 bp or more | 160 | 76 | – | 236 |

### How the final release was checked

- **Rebuild.** Applying the correction VCF and the masking BED to the published v5 rebuilds all 42 sequences
  exactly. You can repeat this check in a few minutes with `reproduce/01_check_genome_rebuild.sh`, and re-run
  the rest of the build from the stored intermediate results ([`REPRODUCE.md`](REPRODUCE.md)).
- **Re-alignment.** Aligning v6 to the corrected genome leaves 16,212 small differences, down from 50,390 for the
  published v5. The differences left are almost all ones that were examined and kept on purpose.
- **RNA-seq.** On the same 7 libraries, 99.23 % of read pairs map to both genomes. Reads assigned to genes rise
  from 87.15 % to 87.64 %. Differentially expressed genes agree (997 shared of 1,016 and 1,009; log2 fold change
  r = 0.9999), so gene-level results on v5 translate almost one-to-one.
- **Structure.** 47 automatic checks of the genome, GFF3, GTFs, proteins, tables and VCFs all pass. None of the
  52,898 proteins in `sequences/` has an internal stop codon.
- **Independent review.** Two independent AI reviewers re-derived the decisions and rebuilt the genome with their
  own code. Their findings were fixed before release ([`docs/release2_review/`](docs/release2_review/)).
- **Not already fixed elsewhere.** NCBI distributes the same v5 sequence base for base, so none of these sequence
  errors is fixed there ([`docs/NCBI_COMPARISON.md`](docs/NCBI_COMPARISON.md)).

---

## 3. How we fixed it

### Sequence

- Applied the **36,398 corrections** to the published v5. Each is recorded in
  [`evidence/corrections_v5_coordinates.vcf.gz`](evidence/), with its evidence in the `EVID` tag.
- **Hard-masked** the 10 duplicated unplaced contigs with N. Their names and lengths are kept.
- **Left unchanged** on purpose: centromeric gaps, collapsed repeats, the rDNA array, differences of 50 bp or more,
  the 14,442 differences that the evidence does not decide, and the chr4/chr8 arms (v5 carries the known A17
  translocation).
- Built **chain files** to move coordinates between the published v5 and this genome in both directions.

### Annotation

- **Lifted** every r1.9 gene model onto the corrected sequence. 31,327 r1.9 genes are unchanged in model, ID and
  class.
- **Merged** split genes (1,322 genes from 2,792 pieces), each with its level of support in `merge_support`.
- **Replaced or re-fitted** models whose reading frame breaks on the corrected sequence. 92 are kept as flagged
  pseudogenes when no valid model exists.
- **Added** 717 missing genes (444 protein-coding, 273 lncRNA and lncRNA candidates) and 18,951 transcript-supported
  isoforms on 9,190 genes.
- **Reclassified, not deleted**, models without evidence of a protein. Every gene has a `gene_class`.
- **Corrected** gene descriptions and transcription-factor labels.

**IDs:** r1.9 gene IDs are kept. A merged gene keeps the ID of the piece with the start codon. New genes are named
`MtrunA17c_<Chr>g<6 digits>`. [`tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv`](tables/) gives the fate of every r1.9
gene.

---

## 4. Where to find the files

### Genome, annotation and sequences: Zenodo ([doi:10.5281/zenodo.25168249](https://doi.org/10.5281/zenodo.25168249))

| File | What it is |
|---|---|
| `MtrunA17r5.0c2.genome.fa.gz` | Genome: 8 chromosomes, 32 unplaced contigs (10 masked), chloroplast, mitochondrion |
| `MtrunA17r5.0c2.genome.chrom.sizes` | Sequence lengths |
| `MtrunA17r5.0c2.gff3.gz` | Full annotation: genes, transcripts, exons, CDS, UTRs and gene attributes |
| `MtrunA17r5.0c2.all.gtf.gz` | Every gene and transcript |
| `MtrunA17r5.0c2.counting.gtf.gz` | For bulk RNA-seq counting (same-strand overlaps resolved) |
| `MtrunA17r5.0c2.scRNA.gtf.gz` | For single-cell (Cell Ranger, STARsolo) |
| `counting_gtf_excluded.tsv` | The 288 genes left out of the counting GTF, and why |
| `MtrunA17r5.0c2_on_MtrunA17r5.0.*` | The same annotation on the **published v5 coordinates**, to re-count existing BAM files without re-aligning |
| `MtrunA17r5.0c2.transcripts.fa.gz`, `.cds.fa.gz`, `.proteins.faa.gz`, `.proteins.primary.faa.gz` | Transcript, CDS and protein sequences (also in [`sequences/`](sequences/) here) |
| `md5sums.txt` | Checksums |

### Everything else: this repository

| Folder | Contents |
|---|---|
| [`docs/`](docs/) | [`ISSUES_REPORT.md`](docs/ISSUES_REPORT.md) (every issue: evidence, detection, scale, fix), [`USAGE.md`](docs/USAGE.md) (which file for which job, example commands), [`V5_VS_V6.md`](docs/V5_VS_V6.md) (the comparison with v6), [`METHODS.md`](docs/METHODS.md) (gene descriptions and TF calls), the audit, the NCBI comparison and the reviewer reports |
| [`genome/`](genome/) | Chain files (published v5 ↔ this genome; release 1 → this genome), the masked contigs, per-sequence lengths |
| [`tables/`](tables/) | ID maps from r1.9 and release 1, gene annotation table (TSV and Excel), GO terms, TF calls, tx2gene, v5 → v6 gene map |
| [`sequences/`](sequences/) | Transcripts, CDS and proteins (one protein per gene in `proteins.primary`) |
| [`evidence/`](evidence/) | The record behind every change, including the VCFs of applied and not-applied differences and all validation tables |
| [`pipeline/`](pipeline/) | The code that built the release and the earlier description work (MIT license; see [`pipeline/README.md`](pipeline/README.md)) |
| [`results/`](results/), [`review_data/`](review_data/) | The intermediate results of the build (release 1, the probe counts of every read file, the long-read test, the v6 gene set, comparison tables) and the archived review decisions, so that every step can be re-run without downloading the reads |
| [`reproduce/`](reproduce/), [`envs/`](envs/), [`REPRODUCE.md`](REPRODUCE.md) | How to reproduce the release, from a quick check of the genome (a few minutes) to a full rebuild: scripts, conda environments with the tool versions, and the steps |

### Which file for which job

| Job | Files |
|---|---|
| Align reads (STAR, HISAT2, minimap2) and count genes | genome FASTA + `counting.gtf` |
| Single-cell or single-nucleus | genome FASTA + `scRNA.gtf` |
| Salmon or kallisto | `sequences/MtrunA17r5.0c2.transcripts.fa.gz` + `tables/tx2gene.tsv` |
| Re-count BAM files already aligned to the published v5 | `MtrunA17r5.0c2_on_MtrunA17r5.0.counting.gtf.gz` |
| Translate an r1.9 gene list or count matrix | `tables/id_map_r1.9_to_MtrunA17r5.0c2.tsv` (sum the pieces of merged genes) |
| Move peaks, variants or BED files from published v5 | `genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz` (liftOver, CrossMap) |
| GO enrichment, TF panels, annotation | `tables/gene2go.tsv`, `tables/transcription_factors.tsv`, `tables/gene_annotation.tsv.gz` |
| Genome browser (IGV, JBrowse) | genome FASTA + `gff3` |

More detail, the three GTFs, gene classes and example commands: [`docs/USAGE.md`](docs/USAGE.md).

---

## Quick start

```bash
# after downloading the Zenodo files into one folder
md5sum -c md5sums.txt

# STAR index and alignment
gunzip -k MtrunA17r5.0c2.genome.fa.gz MtrunA17r5.0c2.counting.gtf.gz
STAR --runMode genomeGenerate --runThreadN 8 --genomeDir star_v5c2 --genomeSAindexNbases 13 \
     --genomeFastaFiles MtrunA17r5.0c2.genome.fa \
     --sjdbGTFfile MtrunA17r5.0c2.counting.gtf --sjdbOverhang 149

# gene counts (-s 2 for TruSeq/dUTP stranded libraries)
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id \
     -a MtrunA17r5.0c2.counting.gtf -o counts.txt *.bam

# BAM files aligned to the PUBLISHED v5: count the corrected gene set without re-aligning
zcat MtrunA17r5.0c2_on_MtrunA17r5.0.counting.gtf.gz > v5c2_on_v5.counting.gtf
featureCounts -T 8 -p --countReadPairs -s 2 -t exon -g gene_id \
     -a v5c2_on_v5.counting.gtf -o counts_v5c2.txt old_v5/*.bam

# coordinates from the published v5 to this genome
liftOver peaks_v5.bed genome/MtrunA17r5.0_to_MtrunA17r5.0c2.chain.gz peaks_v5c2.bed unmapped.bed
```

## Do I need to redo my analyses?

- **Gene-level RNA-seq on v5:** usually not. Results translate through the ID map. To pick up merged and new genes,
  re-count your existing BAM files with the GTF on published v5 coordinates.
- **Anything that depends on the exact sequence** (variant calling, allele-specific expression, CRISPR guides,
  primers): re-align to MtrunA17r5.0c2.
- **Never mix coordinates.** Positions differ from the published v5 by up to 7 kb. Use the chain files.

## Limitations

- **14,442 differences from v6 are unresolved** (mostly in multi-copy sequence and long repeats) and stay as in v5.
  For centromeres, satellites and repeat copy number, use the T2T v6.0 assembly.
- **6 % of corrections rest on class rules** whose tested members are 97 to 100 % v5 errors, so a few per hundred
  may be wrong.
- **3 % of corrections rest on the long reads of the v6 plant.** About 3 of the 223 sites decided this way are
  expected to be real differences between plants rather than v5 errors.
- **Gene classes are evidence-based calls, not proofs.** `lncRNA_candidate` and `unsupported_orf` mean "no evidence
  of coding was found".
- Merged genes and classes at tandem gene clusters are the least certain part of the annotation. Each merge carries
  its level of support.

The full list is in [`docs/ISSUES_REPORT.md`](docs/ISSUES_REPORT.md), section 8.

## How this release was made

No new data were generated. Everything comes from public resources: the published v5 and r1.9, the T2T v6.0
assembly and annotation, Mt4.0, NCBI RefSeq, public A17 genomic reads and the PacBio HiFi reads of the v6 plant
(sources in [`docs/ISSUES_REPORT.md`](docs/ISSUES_REPORT.md), section 7).

The analyses, the audit of the first release and the reviews were carried out with AI assistance (Claude,
Anthropic) under the direction of the project lead. The results were checked by the automatic validation above and by
two independent AI reviews, but not yet by an independent human reviewer. Every decision is recorded in
[`evidence/`](evidence/) so that anyone can check it, and [`REPRODUCE.md`](REPRODUCE.md) explains how to re-run the
build.

## Citation

If you use MtrunA17r5.0c2, please cite this release and the original v5 genome:

- Pereira W. J. (2026). MtrunA17r5.0c2: a corrected *Medicago truncatula* A17 v5 genome and annotation. Zenodo.
  [doi:10.5281/zenodo.25168249](https://doi.org/10.5281/zenodo.25168249)
- Pecrix Y. *et al.* (2018). Whole-genome landscape of *Medicago truncatula* symbiotic genes. *Nature Plants*
  4:1017–1025. [doi:10.1038/s41477-018-0286-7](https://doi.org/10.1038/s41477-018-0286-7)

The T2T v6.0 assembly used to find candidate errors: Shen L. *et al.* (2025). Two complete telomere-to-telomere genome
assemblies of *Medicago* reveal the landscape and evolution of its centromeres. *Molecular Plant* 18:1409–1412.
[doi:10.1016/j.molp.2025.07.016](https://doi.org/10.1016/j.molp.2025.07.016)

## License

Data and documentation: [CC BY 4.0](LICENSE). Code in `pipeline/`: [MIT](pipeline/LICENSE).

GitHub's "Cite this repository" button uses [`CITATION.cff`](CITATION.cff).

## Contact

Questions and corrections are welcome as [GitHub issues](https://github.com/Pereira-Lab-UF/Medicago_truncatula_v5_corrected/issues).
