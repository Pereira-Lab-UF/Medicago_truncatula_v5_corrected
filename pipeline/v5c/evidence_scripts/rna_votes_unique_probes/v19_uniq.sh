#!/bin/bash
# count genome occurrences of every allele probe (both orientations) in v5 and v6, one chromosome per line
D=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/cmp/wf/v5_base_errors_verify
S=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad
for g in v5:$S/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta v6:$S/src/t2t/A17_T2T.v6.0.fa; do
  tag=${g%%:*}; fa=${g#*:}
  awk '/^>/{if(s!="")print s; s=""; next}{s=s toupper($0)}END{print s}' $fa | LC_ALL=C grep -F -o -f $D/v_patterns.txt > $D/v_uniq_$tag.txt
done
echo done > $D/v_uniq.done
