# Tables

| File | What it is |
|---|---|
| `gene_annotation.tsv.gz` | One row per gene: ID, name, class, description, TF call, position, Arabidopsis best hit, cross-references |
| `MtrunA17r5.0c2_gene_table.tsv.gz`, `.xlsx` | Every column; the Excel file has sheets for all genes, changed genes and transcription factors |
| `id_map_r1.9_to_MtrunA17r5.0c2.tsv` | Every r1.9 gene → its gene here and what happened to it |
| `id_map_release1_to_MtrunA17r5.0c2.tsv` | Every gene of release 1 → its gene here and what changed |
| `tx2gene.tsv` | Transcript → gene, for tximport |
| `gene2go.tsv`, `gene2go.topgo.txt` | GO terms for clusterProfiler and topGO |
| `transcription_factors.tsv` | TF calls, families and DAP-seq advice |
| `v5_to_v6.tsv` | Every r1.9 gene → A17 T2T v6.0 gene(s) |

Columns and examples: [`docs/USAGE.md`](../docs/USAGE.md).
