# A17 T2T v6.0 gene set: summary

Genes: 65040; kept in the filtered GFF (protein-coding, lncRNA, ncRNA): 41598

## Gene class

| Class | Genes | of which EviAnn models |
|---|---:|---:|
| protein_coding | 33156 | 32079 |
| unsupported_orf | 10560 | 9760 |
| ncRNA | 7844 | 0 |
| gene_fragment | 6494 | 6225 |
| pseudogene | 2695 | 2231 |
| transposable_element | 2501 | 2417 |
| lncRNA_candidate | 685 | 685 |
| lncRNA | 598 | 598 |
| partial_model | 329 | 326 |
| readthrough | 178 | 176 |

## EviAnn genes by transcript evidence and class

| Class | protein-only | with transcript evidence |
|---|---:|---:|
| gene_fragment | 6224 | 1 |
| lncRNA | 0 | 598 |
| lncRNA_candidate | 0 | 685 |
| partial_model | 225 | 101 |
| protein_coding | 12266 | 19813 |
| pseudogene | 1959 | 272 |
| readthrough | 128 | 48 |
| transposable_element | 2312 | 105 |
| unsupported_orf | 9760 | 0 |

## Relation to v5 (protein-coding genes)

| Relation | Genes |
|---|---:|
| same | 27025 |
| modified | 2575 |
| merged (v5 split fixed) | 1360 |
| new | 1116 |
| v5 model (lifted) | 964 |
| rebuilt | 113 |
| readthrough | 3 |

## Label source (protein-coding genes)

| Source | Genes |
|---|---:|
| v5 label transferred | 28991 |
| recomputed from v6 evidence | 4015 |
| v5 label of an identical protein at another locus | 150 |

## Confidence (protein-coding genes)

| Confidence | Genes |
|---|---:|
| High | 18968 |
| Medium | 10032 |
| No evidence | 2543 |
| Low | 1613 |

## v5 genes on v6

| Status | v5 genes |
|---|---:|
| same; protein_coding | 27192 |
| same; unsupported_orf | 4290 |
| merged (v5 split fixed); protein_coding | 2881 |
| modified; protein_coding | 2492 |
| same; pseudogene | 1614 |
| same; gene_fragment | 1437 |
| v5 model (lifted); protein_coding | 832 |
| v5 model (lifted); unsupported_orf | 777 |
| same; lncRNA_candidate | 558 |
| same; transposable_element | 447 |
| v5 model (lifted); pseudogene | 415 |
| modified; unsupported_orf | 251 |
| rebuilt; protein_coding | 232 |
| v5 model (lifted); gene_fragment | 232 |
| modified; gene_fragment | 185 |
| no v6 model (r1.6-only, replaced in r1.9) | 156 |
| not placed on v6 (Liftoff) | 133 |
| organelle gene (v6 has no organelle sequences) | 110 |
| merged (v5 split fixed); pseudogene | 96 |
| modified; transposable_element | 85 |
| v5 model (lifted); transposable_element | 82 |
| modified; pseudogene | 68 |
| modified; lncRNA_candidate | 32 |
| readthrough; readthrough | 28 |
| merged (v5 split fixed); transposable_element | 24 |

## Transcription factors

- DNA-binding TFs (protein-coding): 2104

| DAP-seq recommendation | Genes |
|---|---:|
| include | 1483 |
| exclude: not a sequence-specific DNA-binding TF | 1459 |
| include with caveat | 540 |
| exclude: pseudogene | 153 |
| exclude: transposable element | 134 |
| exclude: gene fragment | 92 |
| include, but check the gene model | 81 |
| TF gene with incomplete model: clone from a full-length model instead | 67 |
| exclude: unsupported orf | 25 |
| exclude: partial model | 17 |
| exclude: readthrough | 7 |
| (not a TF; overlaps a v5 TF) | 2 |
