# Did the NCBI release of the v5 genome already fix these issues?

The published A17 v5 genome is distributed by INRAE and, as assembly MtrunA17r5.0-ANR, by NCBI. There it is the
reference genome of *Medicago truncatula* and carries NCBI's own annotation. If NCBI's copy already had the
corrections of MtrunA17r5.0c2, they would not be new. This report tests that, issue by issue.

- Built with MtrunA17r5.0c2 on 2026-11-13. All numbers are computed from NCBI's files by `pipeline/v5c/ncbi/` and filled
  in from the build (template: `pipeline/v5c/ncbi/NCBI_COMPARISON_template.md`).
- The work was done by an AI assistant (Claude) at the direction of the project owner. No human has checked it.
- NCBI's records were read on 12 November 2026.

## 1. Short answer

**The sequence corrections are new. Most of the annotation corrections are new for the INRAE gene set only: NCBI's
own annotation of the same sequence already avoids most of those problems.**

| Issue in v5 / r1.9 | Fixed in the NCBI release? | Evidence |
|---|---|---|
| Sequence errors (36,398 corrections in this release) | **No.** NCBI's sequence is the published sequence, base for base | All 40 nuclear sequences are identical (429,612,362 bp). Every one of the 36,146 correction records applies to NCBI's sequence |
| The same errors inside coding sequence | **Worked around for a few genes, in the gene models only** | 283 corrections lie in NCBI coding sequence. NCBI's models compensate for 51 of them; the genome record is not changed |
| Unplaced contigs that duplicate chromosome sequence | **No** | All 32 contigs are in NCBI's assembly, with 29 genes annotated on the 10 duplicates |
| Split genes | **Mostly yes, in NCBI's annotation** | One NCBI model spans all pieces of 1,159 of the 1,322 genes merged here (88 %) |
| Protein-coding genes absent from r1.9 | **Mostly yes** | 314 of the 444 added here (71 %) are NCBI coding genes in the same reading frame |
| r1.9 "protein-coding" models without evidence of an intact protein | **Largely yes: NCBI does not have them** | NCBI has no coding gene in the same frame at 96 % of the 9,588 genes reclassified here |
| One transcript per gene | **Yes, independently** | NCBI annotates alternative transcripts for 6,721 coding genes. 29 % of the isoforms added here have the introns of an NCBI transcript |
| Wrong transcription-factor labels | **Never present in NCBI's names** | Of 1,168 genes that INRAE names as transcription factors and that are not DNA-binding TFs, NCBI's name says so for 37 |
| chr4/chr8 arrangement, centromere gaps, collapsed repeats | Same assembly: nothing differs | |

## 2. What "the NCBI release" is

| | |
|---|---|
| Assembly | MtrunA17r5.0-ANR, submitted by INRA/CNRS (BioProject PRJNA431767, WGS project PSQE01) |
| GenBank | GCA_003473485.2 of 12 September 2018. Version 1, of 10 September 2018, lacked 9 of the 32 unplaced contigs. No chromosome sequence changed between the two, and there is no later version |
| RefSeq | GCF_003473485.1, NCBI's reference genome for the species. Its nuclear sequences are copies of the GenBank records. NCBI adds the two organelle genomes (NC_003119.8, NC_029641.1) |
| Annotation | NCBI RefSeq annotation GCF_003473485.1-RS_2025_04 (NCBI eukaryotic genome annotation pipeline 10.3, released 4 April 2025): 39,590 genes, 31,928 of them protein-coding. It replaced Annotation Release 102 |

NCBI does not edit a submitted genome sequence. Its annotation pipeline can only annotate around an error. When
protein or transcript evidence shows a frameshift or a premature stop codon in the genome, the model is built
anyway: the transcript and protein records get the repaired sequence, and the protein is named "LOW QUALITY
PROTEIN". The genome record stays as submitted.

## 3. The sequence: not corrected

- All 40 nuclear sequences of the NCBI RefSeq FASTA (8 chromosomes and 32 unplaced contigs,
  429,612,362 bp) are identical to the FASTA published by INRAE: 40 of 40. NCBI's
  file marks repeats in lower case; the bases are the same. The two organelle genomes are identical too.
- All 36,146 records of the corrections VCF of this release find their reference allele in NCBI's sequence
  (36,146 of 36,146). Each of the 36,398 corrections is therefore an error that is still in
  NCBI's copy: 32,884 places with missing bases, 772 with extra bases and 2,742 wrong single bases.
- Other databases that take the sequence from GenBank or from INRAE should have the same bases. This was not
  checked.

File: `evidence/ncbi_sequence_identity.tsv`.

## 4. What NCBI's annotation does about sequence errors

NCBI's annotation report counts 316 protein-coding genes whose model needed a "major correction" relative to the
genome: 252 with frameshifts and 293 with premature stop codons. The sites of these repairs were read from the
annotation file and compared with the v5/v6 differences of this release (`evidence/ncbi_model_repairs.tsv`):

| NCBI's repair | Sites | At a correction of this release | At a difference that this release kept | Where v5 and v6 agree |
|---|---:|---:|---:|---:|
| Bases added to the model (the genome lacks them) | 182 | 47 | 1 | 134 |
| Bases left out of the model (the genome has too many) | 132 | 7 | 0 | 125 |
| Stop codon read through | 171 | 0 | 0 | 171 |

A repair counts as "at" a difference when a difference of the same kind lies within 6 bp. NCBI does not always
place a repair at the base that is wrong.

- **NCBI's repairs and the corrections overlap little.** 54 of NCBI's
  314 added or left-out sites (17 %) are at a correction of this
  release. At these sites two independent kinds of evidence agree that v5 is wrong: NCBI's (proteins of other
  species, RNA-seq) and the one used here (genomic reads of other A17 read sets, Mt4.0).
- **NCBI's repairs do not contradict the differences that this release kept.** Sites at which NCBI adds or leaves
  out bases and this release kept v5 on evidence: 0. Sites at which this release left the
  difference unresolved: 1; there NCBI's evidence speaks for the v6 sequence.
- **Most of NCBI's repairs are not v5 errors.** 259 of the 314 added or
  left-out sites (82 %), and 171 of the 171
  stop codons, lie where v5 and the telomere-to-telomere assembly v6 have the same sequence. There the frameshift or
  the stop codon is most probably real (a gene that is disabled in A17), or the evidence that NCBI aligned comes
  from a related gene. A corrected genome does not change these sites, and should not.
- **Most corrections in coding sequence are not repaired by NCBI.** 283 of the 36,398 corrections
  (0.8 %) lie in NCBI coding sequence: 181 insertions or deletions and
  102 single bases. NCBI's models compensate for 51 of them. At the other
  130 insertions and deletions the NCBI model was built around the error, as the
  INRAE model was.
- **NCBI's models on the corrected genome** (`evidence/ncbi_models_on_corrected_genome.tsv`):
  - 54 of the 315 repaired models encode NCBI's protein without any repair. For these the
    correction and NCBI's repair are the same change.
  - 74 models (69 genes) that NCBI did not repair lose their reading frame. They were
    fitted around an error, like the 213 INRAE models of section 3.1 of the issue report.
  - 23 models keep their reading frame with a changed protein, and 4 are unchanged in protein.
- **Outside coding sequence nothing compensates.** 36,115 corrections
  (99.2 %) lie outside NCBI coding sequence: in introns, untranslated regions, promoters
  and intergenic sequence. An annotation cannot work around an error there. These bases matter for read mapping,
  variant calling, primer and guide design, and motif searches.

## 5. The annotation issues: mostly already right in NCBI's gene set

NCBI annotated the same sequence independently of INRAE (Gnomon, with RNA-seq and protein evidence). Its gene set
does not have most of the problems that this release fixes in r1.9.

**Split genes.** 1,322 genes of this release are made by merging r1.9 pieces
(`evidence/ncbi_split_genes.tsv`):

| What NCBI has at the pieces | Merged genes |
|---|---:|
| One coding model that spans all the pieces | 1,159 |
| One coding model that spans several of the pieces | 9 |
| One pseudogene across the pieces | 60 |
| Separate coding genes, as in r1.9 | 10 |
| A coding gene at one piece only | 48 |
| No coding gene | 36 |

About 88 % of the split genes were already single genes in NCBI's annotation. The merges are new for
the INRAE gene set, not for the genome. At 60 loci NCBI also has one gene but calls it a pseudogene; at
10 it has the r1.9 structure, and those merges rest on the v6 model and the evidence in `merge_support`.

**Genes absent from r1.9** (`evidence/ncbi_new_genes.tsv`). Of the 444 protein-coding genes added here:
- 314 (71 %) are NCBI coding genes at the same place and in the same reading frame;
- 109 have no NCBI gene on their strand;
- 14 lie at an NCBI pseudogene or non-coding gene, and 7 at a coding gene in another
  frame or with little overlap.

Of the 273 lncRNA genes and candidates added here, 23 are NCBI lncRNA genes, 17
lie at another kind of NCBI gene and 233 have no NCBI gene on their strand.

**Coding status** (`evidence/ncbi_classes.tsv`). This release gives 9,588 r1.9 protein-coding genes another
class. What NCBI annotates at each r1.9 protein-coding gene:

| Class in this release | NCBI: coding, same frame | NCBI: coding, other frame or partly | NCBI: pseudogene | NCBI: lncRNA or other RNA | NCBI: no gene on the strand | All |
|---|---:|---:|---:|---:|---:|---:|
| protein_coding | 30,073 | 318 | 814 | 772 | 2,982 | 34,959 |
| lncRNA_candidate | 0 | 20 | 12 | 577 | 2,493 | 3,102 |
| unsupported_orf | 0 | 11 | 18 | 61 | 2,398 | 2,488 |
| pseudogene | 155 | 60 | 902 | 74 | 696 | 1,887 |
| gene_fragment | 10 | 38 | 146 | 168 | 1,193 | 1,555 |
| transposable_element | 100 | 14 | 5 | 10 | 427 | 556 |

- Of the 9,588 reclassified genes, NCBI has a coding gene in the same frame at 265
  (2.8 %), a pseudogene at 1,083, a non-coding RNA gene at 890 and no
  gene on the strand at 7,207.
- Of the 34,959 genes kept as protein-coding, 30,073 (86 %) are coding genes in the
  same frame in NCBI's annotation too.
- The class names are this project's. NCBI's annotation simply does not contain most of these models.

**Isoforms.** NCBI annotates more than one transcript for 6,721 coding genes. Of the 17,022
multi-exon isoforms that this release adds from the v6 annotation, 4,994 (29 %) have
exactly the introns of an NCBI transcript, and 12,028 do not.

**Names.** NCBI names proteins from its own evidence. 1,496 genes have an INRAE product name that says
"transcription factor" and are not DNA-binding transcription factors by this project's review. 1,168 of
them have an NCBI gene, and NCBI's product name mentions a transcription factor or transcriptional regulator for
37 (3 %). The mislabelling is specific to the INRAE names. (The corrected
descriptions of this project agree with NCBI's names at 81 % of shared loci, against 58 % for the published ones.
The reviewers saw NCBI's names, so this is not an independent measure.)

**Duplicate contigs.** NCBI's assembly contains all 32 unplaced contigs, including the 10 that
duplicate chromosome sequence, and annotates 29 genes on them (21
protein-coding). Nothing marks them as duplicates.

## 6. Other A17 genomes at NCBI

- **No later A17 assembly.** On 12 November 2026 the NCBI Datasets service listed these assemblies for *Medicago
  truncatula* (taxon 3880): MedtrA17_3.5 (2011), MedtrA17_4.0 (2014), four assemblies of other accessions (HM034,
  HM056 and two of HM340, also called R108; 2017) and MtrunA17r5.0-ANR (2018). The telomere-to-telomere assembly
  v6.0 (Shen et al. 2025) was not among them.
- **The older assembly was right at most of these sites.** MedtrA17_4.0 (Mt4.0) was NCBI's reference before v5. It
  carries the corrected sequence at 24,625 of the 36,398 corrected differences (68 %), which is
  85 % of the 28,924 at which its sequence could be tested. It has the v5 sequence at
  690 and neither sequence at 3,609. Most of these errors therefore came in with the v5 assembly;
  they were not inherited.

## 7. What is new, and what is not

**New**
- **The corrected sequence.** No release of v5, at INRAE or at NCBI, has these 36,398 corrections.
- **The evidence per site.** For each difference between v5 and v6: which sequence independent A17 reads, Mt4.0 and
  the long reads of the v6 plant support (29,257 corrections rest on independent reads, 3,997 on
  Mt4.0, 2,177 on class rules that the reads validate, 967 on the long reads of the v6 plant
  with a rule validated in the same way), and a list of 14,442 differences that the evidence does not
  decide.
- **A list of the errors in v5 coordinates** (two VCF files). It can be used with any annotation of v5, NCBI's
  included.
- **Two findings that neither annotation shows:** nuclear copies of organelle DNA that carry the organelle
  sequence in v5, and the unplaced contigs that duplicate chromosome sequence.
- **The INRAE gene set with these fixes and its gene IDs.** Most work on A17 uses the r1.9 identifiers.

**Not new**
- **That v6 differs from v5 at these sites.** The differences were found by comparing the two assemblies, so v6
  has the corrected sequence at every corrected site by construction. What this work adds is the test of which
  assembly is right, with reads that are independent of both for 91 % of the corrections, and with
  measured error rates for the rules behind the others.
- **That the older Mt4.0 assembly has the right base at most of them** (68 %).
- **Most of the annotation corrections, for a user of NCBI's gene set.** The split genes, the missing
  protein-coding genes and the doubtful coding models are for the most part already handled in NCBI's annotation,
  and NCBI's names never had the transcription-factor mislabelling. Such a user gains little from the annotation
  part of this release and much from the sequence part.

**For a discussion with the authors of v5.** The sequence corrections and the organelle-derived copies are the
part that is new and that their raw reads could confirm or refute. The annotation findings are better presented
as agreement between three independent gene sets (NCBI, v6 and the evidence collected here) against r1.9 than as
discoveries.

## 8. Method and files

- **Sequence** (`pipeline/v5c/ncbi/N1_sequence_identity.py`): every sequence of the NCBI RefSeq FASTA is compared
  with the INRAE FASTA after conversion to upper case (length, MD5, differing positions). The reference allele of
  every record of the corrections VCF is read from NCBI's sequence.
- **Annotation** (`pipeline/v5c/ncbi/N2_annotation_overlap.py`): NCBI's GFF3 is read on the published coordinates.
  - Repairs: the `Gap` attribute of the `cDNA_match` features gives every base that a model adds or leaves out, and
    `transl_except` every stop codon read through.
  - Models on the corrected genome: the coding segments are moved through the coordinate map of this release,
    segments less than 10 bp apart are joined, and the translation is compared with NCBI's protein (identical for
    plain models, at least 97 % similar for repaired ones).
  - Split genes: a model spans a piece when its coding sequence shares at least 30 bp with that of the piece on the
    same strand.
  - New genes: an NCBI gene on the same strand that overlaps the exons; "same reading frame" when at least half of
    the coding bases are in the frame of an NCBI coding sequence.
  - Classes: the NCBI annotation at each r1.9 gene from `evidence/r1.9_independent_evidence_per_gene.tsv.gz`.
  - Isoforms: identical intron chains.
- **Counts from NCBI itself:** the annotation report of RS_2025_04 (genes, protein-coding genes, models with
  corrections) and the assembly reports of GCA_003473485.1, GCA_003473485.2 and GCF_003473485.1.

| File (in `evidence/` of the bundle, `results/v5c2/evidence/` in the repository) | Contents |
|---|---|
| `ncbi_sequence_identity.tsv` | Each NCBI sequence against the published one |
| `ncbi_model_repairs.tsv` | Every base that an NCBI model adds, leaves out or reads through, and the v5/v6 difference there |
| `ncbi_models_on_corrected_genome.tsv` | NCBI models with a correction in their coding sequence or with a repair: what the corrected genome encodes |
| `ncbi_split_genes.tsv` | The merged genes of this release and what NCBI has at their pieces |
| `ncbi_new_genes.tsv` | The genes added in this release and the NCBI gene at each |
| `ncbi_classes.tsv` | Class in this release against NCBI's annotation, for the r1.9 protein-coding genes |
