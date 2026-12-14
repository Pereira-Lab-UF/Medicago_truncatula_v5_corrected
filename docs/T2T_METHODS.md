# Methods: gene models and descriptions for the *M. truncatula* A17 T2T v6.0 genome

The A17 telomere-to-telomere assembly is described in Shen, Yi, Liu, Han & Feng (2025), *Mol.
Plant* 18:1409–1412. The data are on figshare (doi:10.6084/m9.figshare.29665022, version 3).
This document describes how we built a classified, labelled gene set for it. Scripts are in
`pipeline/t2t/`; `pipeline/t2t/run_t2t.sh` runs them in order.

## 1. Which published annotation

The figshare record holds two A17 annotations:

| File | Tool | Genes / transcripts | Notes |
|---|---|---|---|
| `A17_T2T.v6.0.gff3` | BRAKER3 + GSAman (the pipeline described in the paper) | 50,232 / 56,446 | IDs used by the published protein and CDS files (`MtA17chr…`). **10,737 genes (12,367 transcripts) have no usable CDS**: their only CDS feature is the 3-bp stop codon. The file has no `gene` features. |
| `A17_T2T.v6.0.fa.gff` | EviAnn | 54,237 / 85,278 (598 lncRNA genes) | Well-formed. Transcripts carry EviAnn's evidence class: `complete` (transcript + protein), `protein_only`, `transcript_only` |

We used the EviAnn models. EviAnn aligned the v5 (RHN\*), Mt4.0 (KEH\*/AES\*…) and RefSeq (XP\_\*)
proteomes as protein evidence. As a result:
- **v5 proteins re-projected.** 37,957 of the 44,238 distinct v5 proteins are reproduced exactly.
- **Protein-only genes at new loci.** 44,465 of 84,625 coding transcripts have protein evidence
  only. These include re-projections of hypothetical proteins and of pseudogene and transposon
  copies.

## 2. Linking v6 to v5

- **Liftoff.** Liftoff 1.6.3 (minimap2 2.30, `-polish`) placed 52,407 of the 52,689 v5 r1.9 genes
  on v6. The 282 unplaced genes include 59 chloroplast genes (v6 has no organelle sequences).
- **CDS overlap.** Every EviAnn transcript was compared with every lifted v5 protein-coding gene
  (bp of CDS shared, same strand) and checked for an identical protein (`T2_relate.py`).
- **Gene definition** (`T4_gene_evidence.py`). EviAnn groups transcripts by exon overlap. We
  redefined genes as clusters of transcripts with overlapping CDS.
- **Transcripts that join ≥2 v5 genes** (each ≥30 % of its CDS) are kept as a **fix of a v5 split
  model** when any of these holds:
  1. the joined protein aligns end-to-end (≥70 % of both proteins, ≥40 % identity) to a Swiss-Prot,
     Arabidopsis or RefSeq paralog protein that none of the v5 parts covers (best part <80 %,
     joined protein ≥15 points better);
  2. the v5 parts hit adjacent, non-overlapping parts of the same Swiss-Prot, Arabidopsis or
     RefSeq protein;
  3. an NCBI RefSeq protein of the same genome is identical to the joined protein (≥95 % identity,
     ≥90 % coverage both ways).

  Otherwise they become separate `readthrough` genes, and the remaining transcripts are
  re-clustered.
- **Relation to v5.** Each gene's representative transcript gets a relation:
  - `same`: identical protein;
  - `modified`: one v5 gene, different protein;
  - `merged (v5 split fixed)`;
  - `readthrough`;
  - `new`: no v5 protein-coding gene.

## 3. Evidence for proteins that differ from v5

The 36,152 distinct EviAnn proteins that are not identical to a v5 protein went through the same
steps as the v5 proteins (`02_homology.sh`, `03_pfam_scan.py`), plus DIAMOND against the v5
proteome:
- **Homology:** DIAMOND `--more-sensitive` against Swiss-Prot, the Arabidopsis proteome, NCBI
  RefSeq and PlantTFDB.
- **Domains:** Pfam 38.2 with gathering thresholds.
- **InterProScan:** we did not rerun it. The INRAE results for the closest v5 protein are copied
  only for near-identical proteins (≥95 % identity, ≥90 % coverage both ways).

## 4. Pseudogene test and rebuilt models (miniprot 0.18)

Each gene's best full-length homolog was aligned back to the gene's region (CDS span ±15 kb) with
miniprot. The homolog was taken from Swiss-Prot or Arabidopsis at ≥40 % identity, or from a v5 or
RefSeq protein of another locus at ≥60 %. A gene is a **pseudogene** when that alignment:
- overlaps the gene's CDS (≥30 % of it);
- covers ≥50 % of the homolog at ≥50 % identity;
- contains frameshifts or in-frame stop codons;
- and the gene's own ORF is shorter than 80 % of the homolog, i.e. the disablement truncates it.
  Genes whose ORF splices around the defect are not called pseudogenes.

Genes with transcript evidence whose protein already aligns end-to-end to a Swiss-Prot or
Arabidopsis protein were not tested. We also ran the test on 600 intact control genes, which have
transcript evidence and a Swiss-Prot tier A/B hit covering ≥90 % both ways:
- **Before the ORF condition:** 5 of 600 controls were flagged (0.8 %). In all 5 the gene's ORF
  still spanned ≥80 % of the homolog.
- **With the ORF condition:** 0 of 600 controls are flagged (95 % upper bound 0.6 %).
- **Candidates:** 16,655 genes had a homolog alignment on their own locus; 2,409 pass the test.
- **Lifted v5 genes.** The same test was run on the v5 genes that no EviAnn model represents
  (`T5c_v5_disable_prep.py`; 1,257 aligned). Genes whose own RefSeq model is identical were not
  tested.

**Rebuilt models.** Where v5 flagged a split or truncated model and EviAnn kept it, the full-length
RefSeq protein of the locus was aligned to v6. 641 alignments were valid: ≥90 % identity, ≥95 % of
the protein from residue 1, no frameshift or stop, ending in a stop codon. The rebuilt CDS was
translated from v6 and given the same evidence searches.

RefSeq Gnomon models can themselves be chimeric, and they also model pseudogene loci. A rebuilt
model is therefore accepted only when the homology supports it:
- either its protein's best Swiss-Prot or Arabidopsis alignment (≥35 % identity) covers ≥60 % of
  both proteins and beats the best piece it replaces by ≥15 points;
- or the pieces hit adjacent, non-overlapping parts of the same protein, and the rebuilt protein
  aligns over ≥50 % of its length.

On top of that, either a replaced piece must have transcript evidence, or the rebuilt model must
join ≥2 pieces and start with Met. This condition was added after the QA review (section 7): there,
untranscribed single-piece rebuilds were mostly pseudogenes.

116 rebuilt models were accepted and 525 rejected. Accepted ones replace the EviAnn pieces, which
are kept as `partial_model`.

The v6 sequence of this accession is essentially identical to the v5 sequence, so a rebuilt model
under 97 % identity to its RefSeq protein usually has a missed or shifted intron. The 4 such models
carry the gene-model flag "possible mis-splicing", and DAP-seq advice to check the gene model. The
review confirmed this for AIL7.

## 5. Gene set and classes (`T7_assemble.py`)

The gene set consists of:
- the EviAnn genes;
- the rebuilt models;
- v5 protein-coding genes that no EviAnn transcript represents (≥50 % of their CDS), as lifted by
  Liftoff. Where such a v5 gene partly overlaps an EviAnn model, the v5 model is kept only if it
  covers its Swiss-Prot/Arabidopsis homolog better (≥60 %, and ≥10 points more), and the EviAnn
  model becomes `partial_model`. A lifted CDS that is not a valid ORF on v6 makes the gene a
  `pseudogene`;
- all lifted v5 non-coding RNA genes (tRNA, rRNA, miRNA precursors, ncRNA).

v5 chloroplast and mitochondrial genes are not carried over. v6 has no organelle sequences, so Liftoff would place them on nuclear organelle-derived inserts (NUPT/NUMT).

Each gene gets one `gene_class`:

| gene_class | Rule (first match wins) |
|---|---|
| `readthrough` | Transcript joining v5 genes that encode different proteins (section 2) |
| `transposable_element` | Transposon/retrotransposon Pfam domains (RVT, rve, gag, MULE, hAT, CACTA, Helitron…), or a transposon name in the description, or in the names of its homologs (Swiss-Prot hits, RefSeq protein, v5 paralog, PANTHER family) when it has no transcript evidence. Exceptions: DNA-binding TFs, and genes with a non-transposon Swiss-Prot ortholog/homolog (tiers A–C) |
| `pseudogene` | miniprot test positive (section 4), or a lifted v5 CDS that is not a valid ORF on v6 |
| `gene_fragment` | Neither transcript evidence nor a curated name; <200 aa; covers <30 % of a conserved homolog: ≥35 % identity to Swiss-Prot/Arabidopsis, or ≥60 % to a RefSeq or v5 protein |
| `gene_fragment` / `unsupported_orf` (protein-only models with no v5 counterpart) | Without transcript evidence, an identical named RefSeq model or a curated name, these must align over ≥50 % of a characterized homolog: Swiss-Prot, Arabidopsis, a named RefSeq protein, or a v5 gene with High/Medium confidence. Otherwise the gene is `gene_fragment` (partial homolog) or `unsupported_orf` (no homolog) |
| `lncRNA_candidate` | Transcript evidence is the only support, the ORF is <100 aa, and there is no v5 paralog at another locus (≥50 % identity over ≥70 % of the protein) |
| `unsupported_orf` | No transcript, homology, domain, named RefSeq model, curated or v5-paralog evidence |
| `protein_coding` | Everything else |
| `partial_model` | EviAnn piece replaced by a rebuilt model, or by a lifted v5 model that covers its homolog ≥10 points better (≥60 %). Not applied to transcribed EviAnn models that an identical RefSeq model supports |
| `lncRNA` / `ncRNA` | EviAnn lncRNA / lifted v5 non-coding RNA |

**Limits of these rules found by the audit of 2026-11** (`docs/AUDIT_REPORT.md` section 4.9):
- **"Transcript evidence" means the EviAnn evidence class of the v6 model only.** INRAE's own transcript evidence for the
  v5 model (its UTRs), expression atlases and NCBI's lncRNA models were not used. By those, 63 % of the v5 genes classed
  `unsupported_orf` are transcribed; under the rules above most of them would be `lncRNA_candidate`.
- **The transposon rule has false positives.** The Pfam list contains `RNase_H2-Ydr279` (RNase H2 subunit B), and the name
  pattern matches "polyprotein" (chloroplast EF-Ts) and "reverse transcriptase" (telomerase). Domesticated transposase
  families (HARBI1/ALP1, DAYSLEEPER, FAR1-related) are classed as transposons.
- **The miniprot test can use the wrong reference protein:** the gene's own v5 protein, NCBI's model of the same locus, or
  a diverged paralogue.
- **The fragment rule** fires before the support check, so it overrides identical named RefSeq models, and its identity
  threshold for RefSeq and v5 homologs falls below the documented 60 % when Swiss-Prot and Arabidopsis hits are absent.
- **Split-gene acceptance.** The rule "joined protein ≥ 95 % identical to a RefSeq protein" does not check that the RefSeq
  protein spans the pieces; it accepted fusions of near-identical tandem copies (at least 79 false merges on v5).
- **Measured accuracy** of the coding status against evidence the rules did not use: 80–100 % per class in manual samples
  of 30.

`coding_evidence` lists the lines of support:
- `transcript`;
- `homology` (Swiss-Prot, Arabidopsis, PlantTFDB, or a PANTHER family);
- `domain` (Pfam);
- `RefSeq` (identical RefSeq protein, ≥95 % identity and ≥90 % coverage both ways). An "uncharacterized protein" RefSeq model counts only for transcribed genes;
- `curated`;
- `v5 paralog` (≥50 % identity to a v5 gene with High/Medium confidence);
- `annotation`: an evidence-based name from InterPro, PANTHER or domains (v5 InterProScan).

## 6. Descriptions

| Model | Description |
|---|---|
| Identical protein to the v5 gene at the locus | v5 label transferred unchanged, with the expert-review status, TF call and DAP-seq data |
| ≥95 % identical, ≥90 % coverage both ways to the v5 gene at the locus | v5 label transferred ("near-identical protein") |
| Identical to a v5 protein at another locus | That gene's label, without its curated gene symbol |
| Changed, merged, rebuilt or new proteins | Named by `06_tf_classify.py` + `07_integrate.py` run on the v6 evidence (same naming hierarchy as v5, without InterProScan for most) |
| v5 genes added by Liftoff | v5 label |

Non-coding classes keep the name of the protein they derive from, with a prefix: "Pseudogene: …",
"Gene fragment (possible pseudogene): …", "Read-through transcript joining: … + …".

## 7. Review and quality control

AI curators reviewed every set in three steps, as for the v5 table, without web lookup:
1. a reviewer decides each card;
2. an independent skeptic re-checks every row;
3. a judge settles each disagreement.

The guidelines are in `docs/review/T2T_GUIDELINES.md`, `T2T_SKEPTIC.md` and `T2T_JUDGE.md`. Each
card holds the model, its relation to v5 (with the v5 labels), EviAnn's evidence class, the
homology, Pfam and miniprot results. The reviewers could also query the local evidence files. All
decisions are in `results/t2t/review_decisions.tsv`.

| Review set | Content | Genes |
|---|---|---:|
| `tf` | Every protein-coding gene whose description was recomputed (changed, merged, rebuilt or new model) and that is a TF call, has a TF-like name, or overlaps a v5 TF | 521 |
| `tfx` | TF-relevant genes with a transferred label that the classification moved out of `protein_coding` (they decide DAP-seq exclusions) | 238 |
| `tfx2` | The same, for genes moved by the tuned rules and not yet reviewed | 132 |
| `qa` | Stratified random sample: 15–50 genes per class, with protein-coding genes split by relation to v5 | 429 |
| `val` | Fresh random sample of genes whose class changed with the tuned rules, by type of change | 145 |
| `tfx3` | TF-relevant genes moved out of `protein_coding` by the post-validation fixes | 5 |

**Rule tuning.** The `qa` review showed systematic errors:
- protein-only "new" models called protein-coding were mostly transposon remnants, fragments or
  unsupported ORFs;
- lifted v5 models were often pieces of disabled genes;
- read-through calls missed joins supported by RefSeq paralogs;
- rebuilt RefSeq models sometimes sat on pseudogene loci.

The rules in sections 2, 4 and 5 were adjusted accordingly:
- RefSeq paralogs added to the split-fix tests;
- the pseudogene test extended to lifted v5 models;
- transposon detection extended to homolog names;
- PANTHER family membership counted as homology;
- RefSeq "uncharacterized" models no longer counted as support;
- the fragment rule widened;
- near-full-length homology required for protein-only models without a v5 counterpart;
- rebuilt models restricted.

**Post-validation fixes.** The `val` review found two defects introduced by the tuning, and both
were fixed:
- the fragment rule had raised the Swiss-Prot/Arabidopsis identity threshold from 35 % to 40 %;
  it is back at 35 %;
- the lncRNA-candidate paralog exception counted a gene's own old v5 model as a "paralog"; it now
  requires a v5 gene at another locus.

Together they corrected 7 of the 13 validation errors. None of the confirmed calls, and no `qa`
result, changed.

`results/t2t/quality_control.md` reports the `qa` error rates before and after tuning. The
after-tuning rates are optimistic, because the rules were tuned on that sample. The report also
gives the `val` results: an unbiased estimate of how often the tuned rules' changes are right as
reviewed, plus an optimistic post-fix column,
and the outcome of the TF reviews. Reviewed genes carry their verified call in the table
(`review_status`, `review_rationale`, `review_verification`).

## 8. IDs and files

Gene IDs are new and in chromosome order, in steps of 10: `MtA17v6_Chr1g000010`. Transcripts are
`.1`, `.2`…, with `.1` the representative. Each gene keeps the EviAnn gene ID, the BRAKER3 gene IDs
it overlaps (the published protein IDs) and the v5 gene IDs.
