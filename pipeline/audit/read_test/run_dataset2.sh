#!/bin/bash
# as run_dataset.sh, with 2 parallel connections. Usage: run_dataset2.sh <label> <url> <max_bytes>
cd /tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/illumina
label=$1; url=$2; maxb=$3
python3 code/fetch_ordered.py "$url" $maxb 2 16 /tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/reads/tmp_$label 2> logs/$label.fetch.log | gzip -dc 2> logs/$label.gzip.log | ./code/probecount -c counts/$label.partial.tsv all.patterns.tsv > counts/$label.counts.tsv 2> logs/$label.count.log
echo "$label done: $(tail -2 counts/$label.counts.tsv | tr '\n' ' ')"
