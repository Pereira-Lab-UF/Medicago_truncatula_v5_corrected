# Benchmarks

## 1. Transcription-factor calls vs PlantTFDB v5 (Mt4.0v2 list projected to v5)

Reference: 1877 v5 genes whose Mt4.0v2 counterpart is in PlantTFDB v5 (evaluated on the 33370 v5 genes with a Mt4.0v2 counterpart).

| Call set | TF calls (mapped genes) | in PlantTFDB | precision | recall |
|---|---:|---:|---:|---:|
| This re-annotation (DNA-binding TF = yes) | 1851 | 1773 | 95.8% | 94.5% |
| Published description contains 'transcription factor' | 2758 | 1503 | 54.5% | 80.1% |
| PlantTFcat call (type 'transcription factor') | 3170 | 1796 | 56.7% | 95.7% |
| iTAK call (type TF) | 1924 | 1777 | 92.4% | 94.7% |

Family agreement with PlantTFDB for shared TF calls: 1763/1773 (99.4%).

## 2. Agreement with independent NCBI RefSeq names

Genes overlapping a named NCBI RefSeq gene: 26210

| Description | agrees with NCBI name (>=50% informative-term overlap) |
|---|---:|
| Published (INRAE r1.9 / GenBank / Ensembl) | 15297 (58.4%) |
| Corrected (this table) | 21244 (81.1%) |

