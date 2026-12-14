#!/bin/bash
# Archive the expert-review inputs and decisions (evidence cards, reviewer / skeptic / judge files,
# sampling tables, card-time gene-table snapshots) into review_data/, so that the published tables can
# be rebuilt without re-running the review. Agents' scratch files (helper scripts, ID lists) are left out.
# Usage: archive_review.sh <data_dir> <repo_dir>
#   <data_dir>/review       v5 review (run_all.sh)
#   <data_dir>/t2t/review   A17 T2T v6.0 review (t2t/run_t2t.sh)
# Restore with: tar -xzf review_data/<archive> -C <data_dir>/<review dir parent>   (see review_data/README.md)
set -euo pipefail
D=$1; OUT=$2/review_data
mkdir -p "$OUT"

# v5: batch files of every review set, the subset files the skeptic worked from, sampling tables
( cd "$D"
  find review/cards review/decisions review/skeptic review/judge review/final \
       review/qa_cards review/qa_decisions review/qa_skeptic review/qa_judge review/qa_final \
       review/cur_cards review/cur_decisions review/cur_skeptic review/cur_judge review/cur_final \
       review/left_cards review/left_decisions review/left_skeptic review/left_judge review/left_final \
       -type f -name 'batch_*' 2>/dev/null
  ls review/qa_sample.tsv review/qa_frame.tsv review/qa_genes.txt review/curated_conflict_genes.txt review/leftover_genes.txt 2>/dev/null
) | sort > "$OUT/.v5_files"
tar -czf "$OUT/v5_review.tar.gz" -C "$D" -T "$OUT/.v5_files"

# T2T v6.0: batch files of every review set, samples, and the gene-table snapshots the cards were written from.
# Snapshots are trimmed to the columns the post-review steps read (T10 stable keys; T8/T12 classes, descriptions, TF calls).
SNAP=$(mktemp -d)
for f in "$D"/t2t/review/*cards_genes.tsv; do
  python3 -I - "$f" "$SNAP/$(basename "$f")" <<'PY'
import csv, sys
keep = ["gene_id", "corrected_description", "gene_class", "dna_binding_tf", "tf_family", "model_source", "eviann_gene_id",
        "v5_gene_ids", "chr", "start", "end", "strand", "relation_to_v5", "dapseq_recommendation"]
csv.field_size_limit(10 ** 9)
with open(sys.argv[1]) as fi, open(sys.argv[2], "w", newline="") as fo:
    r = csv.DictReader(fi, delimiter="\t")
    w = csv.DictWriter(fo, fieldnames=keep, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    w.writerows(r)
PY
done
( cd "$D/t2t"
  find review -maxdepth 2 -type f -name 'batch_*' -path 'review/*_*/*' \
       \( -path '*_cards/*' -o -path '*_decisions/*' -o -path '*_skeptic/*' -o -path '*_judge/*' \)
  ls review/qa_sample.tsv review/qa_frame.tsv review/val_sample.tsv review/val_frame.tsv \
     review/tfx2_ids.txt review/tfx3_ids.txt 2>/dev/null
) | sort > "$OUT/.t2t_files"
tar -cf "$OUT/t2t_review.tar" -C "$D/t2t" -T "$OUT/.t2t_files"
tar -rf "$OUT/t2t_review.tar" -C "$SNAP" --transform 's|^|review/|' $(cd "$SNAP" && ls)
gzip -9f "$OUT/t2t_review.tar"
rm -r "$SNAP"
ls "$D"/t2t/review/*cards_genes.tsv | sed "s|$D/t2t/||" >> "$OUT/.t2t_files"

for a in v5 t2t; do
  echo "$a: $(wc -l < "$OUT/.${a}_files") files -> $(du -h "$OUT/${a}_review.tar.gz" | cut -f1)"
  rm "$OUT/.${a}_files"
done
