#!/usr/bin/env bash
# Put the stored read-test and long-read-test results of the release build into a data directory, so that
# pipeline/v5c/run_v5c.sh skips its two download stages: C (about 40 GB of Illumina reads) and H (21 GB of PacBio HiFi
# reads). This is the reverse of what pipeline/v5c/copy_to_results.sh stored in results/v5c2/.
#
# Usage:  bash reproduce/restore_stored_results.sh <data_dir>
#
# It does not restore results/v5c2/read_test/all.patterns.tsv.gz: run_v5c.sh skips the whole probe-building block of
# stage B when <data_dir>/v5c2/reads/all.patterns.tsv exists, and the later stages need the other files that block
# writes. Let stage B rebuild the patterns, then check that they are the ones the stored counts belong to:
#   cmp <(gzip -dc results/v5c2/read_test/all.patterns.tsv.gz) <data_dir>/v5c2/reads/all.patterns.tsv
set -euo pipefail
[ $# -eq 1 ] || { echo "usage: bash reproduce/restore_stored_results.sh <data_dir>" >&2; exit 1; }
R=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$1"
D=$(cd "$1" && pwd)
T=$R/results/v5c2
RD=$D/v5c2/reads
HF=$D/v5c2/hifi
mkdir -p "$RD/counts" "$HF/targets" "$HF/genotype" "$HF/junctions"

# stage C: probe counts of every read file (and of the Hi-C library with duplicates kept)
n=0
for f in "$T"/read_test/counts/*.tsv.gz; do
  out=$RD/counts/$(basename "$f" .gz)
  [ -s "$out" ] || gzip -dc "$f" > "$out"
  n=$((n + 1))
done
echo "read test: $n count files in $RD/counts"

# stage H: the per-cluster result of the long-read test and the Mt4.0 alleles (run_v5c.sh skips H when
# hifi.clusters.tsv and mt4_alleles.tsv exist), plus the files that the bundle stage (G) reads from hifi/
L=$T/long_read_test
gzip -dc "$L/hifi.clusters.tsv.gz" > "$HF/hifi.clusters.tsv"
cp "$L/hifi.controls.tsv" "$L/hifi.summary.txt" "$L/hifi.alleles.tsv.gz" "$HF/"
gzip -dc "$L/mt4_alleles.tsv.gz" > "$HF/mt4_alleles.tsv"
gzip -dc "$L/targets.tsv.gz" > "$HF/targets/targets.tsv"
cp "$L/targets.log" "$HF/targets/"
G=$L/genotype_check
cp "$G"/genotype_check.*.tsv "$G"/*.obs.gz "$HF/genotype/"
for f in "$G"/*.junction_probes.counts.tsv; do
  case $(basename "$f") in
    CRR1954560_first_7GB.junction_probes.counts.tsv) cp "$f" "$HF/junctions/part1.counts.tsv" ;;
    *) cp "$f" "$HF/genotype/" ;;
  esac
done
cp "$G/junction_and_control.patterns.tsv" "$HF/junctions/"
echo "long-read test: restored into $HF"
echo "Next: UNTIL=D bash pipeline/v5c/run_v5c.sh $D <threads>   (see REPRODUCE.md)"
