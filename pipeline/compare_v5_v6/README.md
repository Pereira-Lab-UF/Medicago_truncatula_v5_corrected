# v5 versus A17 T2T v6.0: comparison scripts

These scripts produced `results/v5_vs_v6/` and the "Should I reprocess my v5 data?" section of `docs/V5_VS_V6.md`. They use the
same data directory as the rest of the pipeline (`<data_dir>` = the session scratchpad, see `docs/PROJECT_NOTES.md`), with
outputs under `<data_dir>/cmp/`. Copy this folder to `<data_dir>/cmp/` (the RNA-seq scripts locate inputs relative to
`<data_dir>/cmp/rnaseq/`).

| Step | Command | Output |
|---|---|---|
| Assembly stats | `python3 asm_stats.py v5.fa v6.fa > asm_stats.txt`; `python3 telomeres.py v5.fa v6.fa > telomeres.txt` | gaps, N, contig N50, telomeric arrays |
| Whole-genome alignment | `python3 chunk.py v6.fa v6_chunks.fa 1000000` (same for v5), then `bash run_aln.sh` (minimap2 -cx asm5 --cs, both directions; about 10 min each on 4 threads, 5.5 GB RAM; whole-chromosome queries ran out of memory, hence the 1-Mb chunks) | `v6_to_v5.paf`, `v5_to_v6.paf` |
| Alignment summary | `python3 paf_stats.py v6_to_v5.paf v6.fai v5.fai v6_to_v5 [min_mapq]` | aligned / unaligned bp, collapsed regions, SNV and indel spectrum, synteny |
| RNA-seq test | `rnaseq/download.sh` (first 3 M pairs of 7 PRJNA554677 runs from ENA), `rnaseq/prepare_refs.sh`, `rnaseq/queue.sh` (runs `map_count.sh <sample> <v5|v6org> 2` for each sample and genome: minimap2 splice:sr, featureCounts -s 2 -Q 10), `rnaseq/org_test.sh shoot_48h_r1`, then `tools/venv_de/bin/python rnaseq/analyze.py` (needs pandas, scipy, pydeseq2 0.5.4) | `rnaseq/out/`: mapping, counts, v5↔v6 gene groups, DE on both genomes, read flow |

The deeper per-dimension analyses (novel sequence and centromeres, v5 base errors checked against RNA-seq, gene-content changes,
gene-model footprint changes), each followed by an independent skeptic's recomputation, were run as a Workflow. Their scripts
and small outputs are archived in `review_data/v5_v6_comparison_workflow.tar.gz` (directories `wf/<dimension>/` and
`wf/<dimension>_verify/`); the combined findings with the skeptics' verdicts are `results/v5_vs_v6/evidence_dossier.md`.
