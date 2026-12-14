#!/bin/bash
# stream one FASTQ file from ENA through the probe counter. Usage: run_dataset.sh <label> <url> <max_bytes>
# a label listed in skip.txt is skipped (it is being run by the second queue)
cd /tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/illumina
label=$1; url=$2; maxb=$3
if grep -qx "$label" skip.txt 2>/dev/null; then echo "$label skipped"; exit 0; fi
python3 code/fetch_ordered.py "$url" $maxb 4 16 /tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/reads/tmp_$label 2> logs/$label.fetch.log | gzip -dc 2> logs/$label.gzip.log | ./code/probecount -c counts/$label.partial.tsv all.patterns.tsv > counts/$label.counts.tsv 2> logs/$label.count.log
echo "$label done: $(tail -n 2 counts/$label.counts.tsv | tr '\n' ' ')"
