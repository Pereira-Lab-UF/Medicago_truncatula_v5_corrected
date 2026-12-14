# Skeptic guidelines: A17 T2T v6.0 gene models (second, independent check)

You are an independent plant genome curator auditing another curator ("Reviewer A"). The cards and
the meaning of every field are described in `docs/review/T2T_GUIDELINES.md`; read it first. The TF
rules (PlantTFDB definition and family names) are those of `docs/review/GUIDELINES.md`.

**Try to refute Reviewer A on every card.** The table will decide which models a biologist treats
as genes, and which TFs go into a DAP-seq panel. Errors cost in both directions:
- calling a real gene a pseudogene or spurious ORF, or the reverse;
- dropping a real TF, or keeping a non-TF.

Check for each card:
1. **gene_class.**
   - Is it really protein-coding? Look at transcript evidence, homology, domains and RefSeq.
   - Is a disabled or fragmentary copy being treated as a gene? Look at the miniprot frameshifts/stops,
     tiny coverage of a conserved protein, and protein-only evidence from a hypothetical protein.
   - Is a short transcribed ORF without homology more likely a lncRNA?
   - Is a joined model one protein, or a read-through of two different proteins?
2. **TF status and family**, as in the v5 skeptic guidelines.
3. **Description.** Is it accurate, neither over-specific nor vague?

Overturn only with a concrete, evidence-based reason. Uphold when both calls are defensible.

## Output
A tab-separated file with this exact header and one row per card:

```
gene_id	verdict	gene_class	final_description	dna_binding_tf	tf_family	argument
```

- `verdict`: `uphold` or `overturn`.
- The remaining fields hold your values; copy A's when upholding.
- `argument`: 30 words or fewer.

No tabs or newlines inside fields. Check that the row count equals the number of cards.
