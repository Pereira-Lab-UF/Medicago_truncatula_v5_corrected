#!/bin/bash
# HiFi test, step 2: scan one part of the HiFi BAM file without storing it (fetch -> BAM records -> hifiscan).
# Usage: run_part.sh <url> <start> <end or 0> <targets_dir> <out_dir> <label> [workers=12]
# Output: <out_dir>/<label>.obs.gz (one line per observation) and the three logs. The part is complete only when
# <label>.obs.gz exists; a failed part can simply be run again.
set -euo pipefail
URL=$1; START=$2; END=$3; TG=$4; OUT=$5; LABEL=$6; WORKERS=${7:-12}
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PY:-python3}
mkdir -p "$OUT"
FEND=0; [ "$END" != 0 ] && FEND=$((END + 131072))          # the last block of the part may end after <end>
rm -rf "$OUT/tmp_$LABEL"
python3 "$HERE/fetch_range.py" "$URL" "$START" "$FEND" "$WORKERS" 4 "$OUT/tmp_$LABEL" 2> "$OUT/$LABEL.fetch.log" \
  | "$PY" "$HERE/bam2seq.py" "$START" "$END" 2> "$OUT/$LABEL.bam.log" \
  | "$OUT/hifiscan" "$TG/targets.scan" "$TG/tags.scan" 2> "$OUT/$LABEL.scan.log" \
  | gzip -1 > "$OUT/$LABEL.obs.gz.part"
grep -q FETCH_DONE "$OUT/$LABEL.fetch.log" && grep -q BAM2SEQ "$OUT/$LABEL.bam.log" && grep -q HIFISCAN "$OUT/$LABEL.scan.log"
mv "$OUT/$LABEL.obs.gz.part" "$OUT/$LABEL.obs.gz"
rm -rf "$OUT/tmp_$LABEL"
echo "PART_DONE $LABEL"
