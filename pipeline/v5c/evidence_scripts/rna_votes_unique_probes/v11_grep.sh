#!/bin/bash
# exact allele-probe matching in raw RNA-seq reads (6 A17 root samples, R1+R2), single-threaded per step
D=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/cmp/wf/v5_base_errors_verify
FQ=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/cmp/rnaseq/fq
: > $D/v_grep_hits.txt
for f in $FQ/root_*_R?.fq.gz; do
  zcat $f | sed -n '2~4p' | LC_ALL=C grep -F -o -f $D/v_patterns.txt >> $D/v_grep_hits.txt
  echo "$(basename $f) $(wc -l < $D/v_grep_hits.txt)"
done
echo done > $D/v_grep.done
