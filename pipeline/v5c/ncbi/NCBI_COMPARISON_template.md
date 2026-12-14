# Did the NCBI release of the v5 genome already fix these issues?

The published A17 v5 genome is distributed by INRAE and, as assembly MtrunA17r5.0-ANR, by NCBI. There it is the
reference genome of *Medicago truncatula* and carries NCBI's own annotation. If NCBI's copy already had the
corrections of {{name}}, they would not be new. This report tests that, issue by issue.

- Built with {{name}} on {{build_date}}. All numbers are computed from NCBI's files by `pipeline/v5c/ncbi/` and filled
  in from the build (template: `pipeline/v5c/ncbi/NCBI_COMPARISON_template.md`).
- The work was done by an AI assistant (Claude) at the direction of the project owner. No human has checked it.
- NCBI's records were read on 12 November 2026.

## 1. Short answer

**The sequence corrections are new. Most of the annotation corrections are new for the INRAE gene set only: NCBI's
own annotation of the same sequence already avoids most of those problems.**

| Issue in v5 / r1.9 | Fixed in the NCBI release? | Evidence |
|---|---|---|
| Sequence errors ({{n_corr}} corrections in this release) | **No.** NCBI's sequence is the published sequence, base for base | All {{ncbi_seq_nuc}} nuclear sequences are identical ({{ncbi_seq_bp}} bp). Every one of the {{ncbi_vcf_n}} correction records applies to NCBI's sequence |
| The same errors inside coding sequence | **Worked around for a few genes, in the gene models only** | {{corr_ncbi_cds}} corrections lie in NCBI coding sequence. NCBI's models compensate for {{corr_ncbi_cds_repaired}} of them; the genome record is not changed |
| Unplaced contigs that duplicate chromosome sequence | **No** | All 32 contigs are in NCBI's assembly, with {{masked_ncbi_genes}} genes annotated on the {{masked_contigs}} duplicates |
| Split genes | **Mostly yes, in NCBI's annotation** | One NCBI model spans all pieces of {{s_all}} of the {{s_total}} genes merged here ({{s_all_pct}} %) |
| Protein-coding genes absent from r1.9 | **Mostly yes** | {{new_pc_same}} of the {{new_pc}} added here ({{new_pc_same_pct}} %) are NCBI coding genes in the same reading frame |
| r1.9 "protein-coding" models without evidence of an intact protein | **Largely yes: NCBI does not have them** | NCBI has no coding gene in the same frame at {{cls_recl_notcoding_pct}} % of the {{cls_recl}} genes reclassified here |
| One transcript per gene | **Yes, independently** | NCBI annotates alternative transcripts for {{ncbi_pc_multi_tx}} coding genes. {{iso_in_refseq_pct}} % of the isoforms added here have the introns of an NCBI transcript |
| Wrong transcription-factor labels | **Never present in NCBI's names** | Of {{tf_with_ncbi}} genes that INRAE names as transcription factors and that are not DNA-binding TFs, NCBI's name says so for {{tf_ncbi_says_tf}} |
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

- All {{ncbi_seq_nuc}} nuclear sequences of the NCBI RefSeq FASTA (8 chromosomes and 32 unplaced contigs,
  {{ncbi_seq_bp}} bp) are identical to the FASTA published by INRAE: {{ncbi_seq_nuc_same}} of {{ncbi_seq_nuc}}. NCBI's
  file marks repeats in lower case; the bases are the same. The two organelle genomes are identical too.
- All {{ncbi_vcf_n}} records of the corrections VCF of this release find their reference allele in NCBI's sequence
  ({{ncbi_vcf_ref_ok}} of {{ncbi_vcf_n}}). Each of the {{n_corr}} corrections is therefore an error that is still in
  NCBI's copy: {{n_ins}} places with missing bases, {{n_del}} with extra bases and {{n_snv}} wrong single bases.
- Other databases that take the sequence from GenBank or from INRAE should have the same bases. This was not
  checked.

File: `evidence/ncbi_sequence_identity.tsv`.

## 4. What NCBI's annotation does about sequence errors

NCBI's annotation report counts 316 protein-coding genes whose model needed a "major correction" relative to the
genome: 252 with frameshifts and 293 with premature stop codons. The sites of these repairs were read from the
annotation file and compared with the v5/v6 differences of this release (`evidence/ncbi_model_repairs.tsv`):

| NCBI's repair | Sites | At a correction of this release | At a difference that this release kept | Where v5 and v6 agree |
|---|---:|---:|---:|---:|
| Bases added to the model (the genome lacks them) | {{ncbi_sites_ins}} | {{ncbi_sites_ins_corrected}} | {{ncbi_sites_ins_kept}} | {{ncbi_sites_ins_nodiff}} |
| Bases left out of the model (the genome has too many) | {{ncbi_sites_del}} | {{ncbi_sites_del_corrected}} | {{ncbi_sites_del_kept}} | {{ncbi_sites_del_nodiff}} |
| Stop codon read through | {{ncbi_sites_stop}} | {{ncbi_sites_stop_corrected}} | {{ncbi_sites_stop_kept}} | {{ncbi_sites_stop_nodiff}} |

A repair counts as "at" a difference when a difference of the same kind lies within 6 bp. NCBI does not always
place a repair at the base that is wrong.

- **NCBI's repairs and the corrections overlap little.** {{ncbi_sites_indel_corrected}} of NCBI's
  {{ncbi_sites_indel}} added or left-out sites ({{ncbi_sites_indel_corrected_pct}} %) are at a correction of this
  release. At these sites two independent kinds of evidence agree that v5 is wrong: NCBI's (proteins of other
  species, RNA-seq) and the one used here (genomic reads of other A17 read sets, Mt4.0).
- **NCBI's repairs do not contradict the differences that this release kept.** Sites at which NCBI adds or leaves
  out bases and this release kept v5 on evidence: {{ncbi_sites_indel_kept_ev}}. Sites at which this release left the
  difference unresolved: {{ncbi_sites_indel_kept_unres}}; there NCBI's evidence speaks for the v6 sequence.
- **Most of NCBI's repairs are not v5 errors.** {{ncbi_sites_indel_nodiff}} of the {{ncbi_sites_indel}} added or
  left-out sites ({{ncbi_sites_indel_nodiff_pct}} %), and {{ncbi_sites_stop_nodiff}} of the {{ncbi_sites_stop}}
  stop codons, lie where v5 and the telomere-to-telomere assembly v6 have the same sequence. There the frameshift or
  the stop codon is most probably real (a gene that is disabled in A17), or the evidence that NCBI aligned comes
  from a related gene. A corrected genome does not change these sites, and should not.
- **Most corrections in coding sequence are not repaired by NCBI.** {{corr_ncbi_cds}} of the {{n_corr}} corrections
  ({{corr_ncbi_cds_pct}} %) lie in NCBI coding sequence: {{corr_ncbi_cds_indel}} insertions or deletions and
  {{corr_ncbi_cds_snv}} single bases. NCBI's models compensate for {{corr_ncbi_cds_repaired}} of them. At the other
  {{corr_ncbi_cds_indel_unrepaired}} insertions and deletions the NCBI model was built around the error, as the
  INRAE model was.
- **NCBI's models on the corrected genome** (`evidence/ncbi_models_on_corrected_genome.tsv`):
  - {{m_rep_fixed}} of the {{m_rep_all}} repaired models encode NCBI's protein without any repair. For these the
    correction and NCBI's repair are the same change.
  - {{m_broken}} models ({{m_broken_genes}} genes) that NCBI did not repair lose their reading frame. They were
    fitted around an error, like the {{n_disrupted}} INRAE models of section 3.1 of the issue report.
  - {{m_changed}} models keep their reading frame with a changed protein, and {{m_same}} are unchanged in protein.
- **Outside coding sequence nothing compensates.** {{corr_outside_ncbi_cds}} corrections
  ({{corr_outside_ncbi_cds_pct}} %) lie outside NCBI coding sequence: in introns, untranslated regions, promoters
  and intergenic sequence. An annotation cannot work around an error there. These bases matter for read mapping,
  variant calling, primer and guide design, and motif searches.

## 5. The annotation issues: mostly already right in NCBI's gene set

NCBI annotated the same sequence independently of INRAE (Gnomon, with RNA-seq and protein evidence). Its gene set
does not have most of the problems that this release fixes in r1.9.

**Split genes.** {{s_total}} genes of this release are made by merging r1.9 pieces
(`evidence/ncbi_split_genes.tsv`):

| What NCBI has at the pieces | Merged genes |
|---|---:|
| One coding model that spans all the pieces | {{s_all}} |
| One coding model that spans several of the pieces | {{s_some}} |
| One pseudogene across the pieces | {{s_pseudo}} |
| Separate coding genes, as in r1.9 | {{s_split}} |
| A coding gene at one piece only | {{s_one}} |
| No coding gene | {{s_none}} |

About {{s_all_pct}} % of the split genes were already single genes in NCBI's annotation. The merges are new for
the INRAE gene set, not for the genome. At {{s_pseudo}} loci NCBI also has one gene but calls it a pseudogene; at
{{s_split}} it has the r1.9 structure, and those merges rest on the v6 model and the evidence in `merge_support`.

**Genes absent from r1.9** (`evidence/ncbi_new_genes.tsv`). Of the {{new_pc}} protein-coding genes added here:
- {{new_pc_same}} ({{new_pc_same_pct}} %) are NCBI coding genes at the same place and in the same reading frame;
- {{new_pc_none}} have no NCBI gene on their strand;
- {{new_pc_noncoding}} lie at an NCBI pseudogene or non-coding gene, and {{new_pc_other}} at a coding gene in another
  frame or with little overlap.

Of the {{new_lnc}} lncRNA genes and candidates added here, {{new_lnc_same}} are NCBI lncRNA genes, {{new_lnc_other}}
lie at another kind of NCBI gene and {{new_lnc_none}} have no NCBI gene on their strand.

**Coding status** (`evidence/ncbi_classes.tsv`). This release gives {{cls_recl}} r1.9 protein-coding genes another
class. What NCBI annotates at each r1.9 protein-coding gene:

| Class in this release | NCBI: coding, same frame | NCBI: coding, other frame or partly | NCBI: pseudogene | NCBI: lncRNA or other RNA | NCBI: no gene on the strand | All |
|---|---:|---:|---:|---:|---:|---:|
{{table_ncbi_classes}}

- Of the {{cls_recl}} reclassified genes, NCBI has a coding gene in the same frame at {{cls_recl_coding}}
  ({{cls_recl_coding_pct}} %), a pseudogene at {{cls_recl_pseudo}}, a non-coding RNA gene at {{cls_recl_nc}} and no
  gene on the strand at {{cls_recl_none}}.
- Of the {{cls_pc}} genes kept as protein-coding, {{cls_pc_coding}} ({{cls_pc_coding_pct}} %) are coding genes in the
  same frame in NCBI's annotation too.
- The class names are this project's. NCBI's annotation simply does not contain most of these models.

**Isoforms.** NCBI annotates more than one transcript for {{ncbi_pc_multi_tx}} coding genes. Of the {{iso_multi}}
multi-exon isoforms that this release adds from the v6 annotation, {{iso_in_refseq}} ({{iso_in_refseq_pct}} %) have
exactly the introns of an NCBI transcript, and {{iso_not_in_refseq}} do not.

**Names.** NCBI names proteins from its own evidence. {{tf_inrae_not_tf}} genes have an INRAE product name that says
"transcription factor" and are not DNA-binding transcription factors by this project's review. {{tf_with_ncbi}} of
them have an NCBI gene, and NCBI's product name mentions a transcription factor or transcriptional regulator for
{{tf_ncbi_says_tf}} ({{tf_ncbi_says_tf_pct}} %). The mislabelling is specific to the INRAE names. (The corrected
descriptions of this project agree with NCBI's names at 81 % of shared loci, against 58 % for the published ones.
The reviewers saw NCBI's names, so this is not an independent measure.)

**Duplicate contigs.** NCBI's assembly contains all 32 unplaced contigs, including the {{masked_contigs}} that
duplicate chromosome sequence, and annotates {{masked_ncbi_genes}} genes on them ({{masked_ncbi_pc}}
protein-coding). Nothing marks them as duplicates.

## 6. Other A17 genomes at NCBI

- **No later A17 assembly.** On 12 November 2026 the NCBI Datasets service listed these assemblies for *Medicago
  truncatula* (taxon 3880): MedtrA17_3.5 (2011), MedtrA17_4.0 (2014), four assemblies of other accessions (HM034,
  HM056 and two of HM340, also called R108; 2017) and MtrunA17r5.0-ANR (2018). The telomere-to-telomere assembly
  v6.0 (Shen et al. 2025) was not among them.
- **The older assembly was right at most of these sites.** MedtrA17_4.0 (Mt4.0) was NCBI's reference before v5. It
  carries the corrected sequence at {{mt4_v6}} of the {{n_corr}} corrected differences ({{mt4_v6_pct}} %), which is
  {{mt4_v6_of_tested_pct}} % of the {{mt4_tested}} at which its sequence could be tested. It has the v5 sequence at
  {{mt4_v5}} and neither sequence at {{mt4_neither}}. Most of these errors therefore came in with the v5 assembly;
  they were not inherited.

## 7. What is new, and what is not

**New**
- **The corrected sequence.** No release of v5, at INRAE or at NCBI, has these {{n_corr}} corrections.
- **The evidence per site.** For each difference between v5 and v6: which sequence independent A17 reads, Mt4.0 and
  the long reads of the v6 plant support ({{n_corr_reads}} corrections rest on independent reads, {{n_corr_mt4}} on
  Mt4.0, {{n_corr_rule}} on class rules that the reads validate, {{n_corr_hifi}} on the long reads of the v6 plant
  with a rule validated in the same way), and a list of {{n_unresolved}} differences that the evidence does not
  decide.
- **A list of the errors in v5 coordinates** (two VCF files). It can be used with any annotation of v5, NCBI's
  included.
- **Two findings that neither annotation shows:** nuclear copies of organelle DNA that carry the organelle
  sequence in v5, and the unplaced contigs that duplicate chromosome sequence.
- **The INRAE gene set with these fixes and its gene IDs.** Most work on A17 uses the r1.9 identifiers.

**Not new**
- **That v6 differs from v5 at these sites.** The differences were found by comparing the two assemblies, so v6
  has the corrected sequence at every corrected site by construction. What this work adds is the test of which
  assembly is right, with reads that are independent of both for {{pct_corr_direct}} % of the corrections, and with
  measured error rates for the rules behind the others.
- **That the older Mt4.0 assembly has the right base at most of them** ({{mt4_v6_pct}} %).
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
