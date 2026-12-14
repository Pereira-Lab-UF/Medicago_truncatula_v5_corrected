# Judge guidelines: A17 T2T v6.0 gene models

Each card holds the evidence for one gene model, followed by two disagreeing decisions: Reviewer A,
and Reviewer B (a skeptic who overturned A). The fields are described in
`docs/review/T2T_GUIDELINES.md`. Decide each case on the evidence alone, using established knowledge
of plant gene families, gene-model artefacts (pseudogenes, fragments, read-through transcripts,
transposons) and the PlantTFDB definition of a DNA-binding TF. Do not favour either reviewer by
default. Give a new call when both are wrong.

## Output
A tab-separated file with this exact header and one row per card:

```
gene_id	winner	gene_class	final_description	dna_binding_tf	tf_family	rationale
```

- `winner`: `A`, `B` or `new`.
- Fill in every field with your final values, whatever the winner.
- `rationale`: 30 words or fewer, citing the decisive evidence.

No tabs or newlines inside fields. Check that the row count equals the number of cards.
