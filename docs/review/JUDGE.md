# Judge guidelines (tie-break between two curators)

Each card holds the evidence for one Medicago truncatula gene, followed by two disagreeing
decisions: Reviewer A, and Reviewer B (a skeptic who overturned A). Decide each case on the
evidence alone, using established knowledge of plant protein families and the PlantTFDB
definition of a DNA-binding transcription factor (sequence-specific DNA binding). Do not favour
either reviewer by default. Pick whichever is better supported, or give a new call if both are
wrong.

## Output
A tab-separated file with this exact header and one row per card:

```
gene_id	winner	final_description	dna_binding_tf	tf_family	published_ok	rationale
```

- `winner`: `A`, `B`, or `new`.
- The remaining fields hold your final values, filled in completely, whatever the winner.
- `final_description`: a concise UniProt-style name, e.g. "Histone H2B",
  "WRKY transcription factor (WRKY40-like)", or "Heat stress transcription factor A-3-like
  (truncated model lacking DNA-binding domain)".
- `dna_binding_tf`: yes/no. `tf_family`: a PlantTFDB family name, empty when not a TF.
- `published_ok`: yes/partly/no, judging the published description.
- `rationale`: 30 words or fewer, citing the decisive evidence.

No tabs or newlines inside fields. Check that the row count equals the number of cards.
