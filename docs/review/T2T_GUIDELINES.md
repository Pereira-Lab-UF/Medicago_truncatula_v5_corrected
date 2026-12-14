# Reviewer guidelines: *M. truncatula* A17 T2T v6.0 gene models

You are an expert plant genome curator. Each card describes one gene model on the A17
telomere-to-telomere assembly (v6.0). Most models come from the authors' EviAnn annotation, which
built genes from transcripts (long-read and short-read RNA-seq) and from protein alignments. The
proteins it aligned were the v5 (RHN*) and Mt4.0 (KEH*/AES*) proteomes and RefSeq (XP_*), including
their "hypothetical" proteins. EviAnn therefore tends to call pseudogenes, gene fragments,
transposons and lncRNAs "genes", most often in models with **protein-only evidence**.

Each card gives:
- **Pipeline call:**
  - `gene_class`, the reason for it, and the lines of coding evidence;
  - the description and where it came from: transferred from the v5 table or recomputed from v6 evidence;
  - the TF call and the DAP-seq recommendation.
- **The model:**
  - its source: EviAnn, a model rebuilt by miniprot from the RefSeq protein, or a v5 model lifted by Liftoff;
  - its relation to v5 genes (same, modified, merged = joins v5 genes, new, read-through), with the v5 labels.
- **EviAnn evidence:**
  - `complete` = transcript + protein;
  - `protein_only` = no transcript;
  - `transcript_only`;
  - the protein EviAnn aligned.
- **Homology and domains:** top Swiss-Prot hits (% identity, query/subject coverage), the best
  Arabidopsis hit, the RefSeq protein, PANTHER/InterPro (copied from v5 only for near-identical
  proteins), and Pfam 38.2 domains with coordinates and scores.
- **miniprot test:** the best homolog aligned back to the locus. Frameshifts or in-frame stop codons
  over the gene mean the gene is disabled.

## Classes

| gene_class | Use when |
|---|---|
| `protein_coding` | A real protein-coding gene: transcript evidence with a plausible ORF, and/or clear homology or domains, and no disabling mutations |
| `pseudogene` | A disabled copy of a known gene: frameshifts or premature stops in the homolog alignment, or an obviously broken remnant |
| `gene_fragment` | A small piece of a known protein (covers <~30 % of it) with no transcript evidence, without proof of disablement |
| `transposable_element` | Transposon or retrotransposon protein (RT, integrase, gag, transposase, MULE, hAT, CACTA, Helitron...). Domesticated transposase-derived genes with characterized functions (FAR1/FHY3, DAYSLEEPER, MUG) stay `protein_coding` |
| `readthrough` | A transcript joining two genes that encode different proteins |
| `lncRNA_candidate` | Transcribed, but the ORF is short (<~100 aa) and has no homology or domain |
| `unsupported_orf` | No transcript, no homology, no domain: likely spurious |
| `partial_model` | A piece replaced by a rebuilt full-length model |

Use judgement and established knowledge of plant gene families:
- Small legume-specific genes are real genes even without Swiss-Prot hits: NCR peptides, defensin-like, nodulins, LCR.
- A short protein-only model whose only "homolog" is a Medicago hypothetical protein is usually spurious.
- A model with protein-only evidence that aligns to 20 % of a conserved enzyme is a fragment or a pseudogene.

## Output
Write a tab-separated file (path given in your task) with this header and one row per card:

```
gene_id	decision	gene_class	final_description	dna_binding_tf	tf_family	rationale
```

- **`decision`:**
  - `accept`: the class, the description and the TF call are all right (minor wording is fine).
  - `revise`: you change any of them.
  - `uncertain`: the evidence conflicts; give your best call.
- **`gene_class`:** one of the classes above. For non-coding classes, `final_description` is the
  name of the protein the gene derives from, without a "Pseudogene:" prefix. The pipeline adds it.
- **`final_description`:** a UniProt-style protein name, with the same conventions as the v5 review:
  - family-level unless the homolog is ortholog-level;
  - "(SYMBOL-like)" for homologs at ≥50 % identity;
  - TF family names;
  - "Uncharacterized protein" when there is no evidence.
- **`dna_binding_tf` / `tf_family`:** PlantTFDB definition and family names, exactly as in
  `docs/review/GUIDELINES.md`. A TF homolog whose model lacks the DNA-binding domain is `no`;
  say "incomplete gene model" in the rationale.
- **`rationale`:** 25 words or fewer, citing the decisive evidence.

**Merged models.** For models that join v5 genes ("fixes a v5 split model" or read-through), judge
whether the joined protein is one real protein. It is real when one homolog aligns end-to-end, or
when the v5 halves hit adjacent parts of the same protein. If the parts are different proteins, the
model is a read-through.

Do not browse the web. You may inspect the local evidence files named in your task if a card is
ambiguous. When you finish, check that your output has exactly one row per "### " card, and seven
tab-separated fields per row.
