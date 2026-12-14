# Expert-review data

The descriptions in `results/` and `results/t2t/` include the decisions of a three-step AI
expert review: reviewer → independent skeptic → judge. These decisions cannot be regenerated
deterministically, so the review inputs and outputs are archived here. They were written by
`pipeline/archive_review.sh`.

| Archive | Restores to | Contents |
|---|---|---|
| `v5_review.tar.gz` | `<data_dir>/review/` | Evidence cards (`*cards/batch_*.md`), reviewer A (`*decisions/`), skeptic (`*skeptic/`, with the `.subset.md` files it worked from), judge (`*judge/`, with `.contested.md`), merged decisions (`*final/`) for the four v5 review sets: flagged genes (no prefix), QA sample (`qa_`), curated-name conflicts (`cur_`), leftovers (`left_`). Also the QA sample and sampling frame (`qa_sample.tsv`, `qa_frame.tsv`) and the gene lists. |
| `t2t_review.tar.gz` | `<data_dir>/t2t/review/` | Cards, reviewer A, skeptic and judge files of the A17 T2T v6.0 review sets `tf`, `qa`, `tfx`, `tfx2` and `val` (see `docs/T2T_METHODS.md` §7). Also the samples (`qa_sample.tsv`, `qa_frame.tsv`, `val_sample.tsv`, `val_frame.tsv`, `tfx2_ids.txt`). The gene-table snapshots the cards were written from are `cards_genes.tsv` for `tf`/`qa`/`tfx` and `val_cards_genes.tsv` = `tfx2_cards_genes.tsv` for `val`/`tfx2`. `T10_apply_review.py` needs them to map card gene IDs to the final gene IDs. The snapshots are trimmed to the columns the post-review steps read: stable keys, class, description, TF call. `tfx3` uses `tfx3_cards_genes.tsv`. |

Restore, then run only the post-review steps:

```bash
D=/path/to/data_dir          # the <data_dir> given to pipeline/run_all.sh
tar -xzf review_data/v5_review.tar.gz -C "$D"              # -> $D/review/...
tar -xzf review_data/t2t_review.tar.gz -C "$D/t2t"         # -> $D/t2t/review/...
```

`pipeline/run_all.sh` and `pipeline/t2t/run_t2t.sh` then merge the decisions (`review_tools.py
finalize`, `10_apply_review.py`, `t2t/T10_apply_review.py`) and rebuild every table, GFF and report.

The review guidelines are in `docs/review/`. The Workflow scripts that ran the review agents are in
`pipeline/review_workflows/`. Their paths point to the original session's scratch directory; change
`R`/`S` at the top to reuse them. The merged audit tables are `results/review_decisions.tsv` (v5) and
`results/t2t/review_decisions.tsv` (T2T).
