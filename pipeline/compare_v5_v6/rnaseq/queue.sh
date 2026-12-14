#!/bin/bash
R=$(cd "$(dirname "$0")" && pwd)
for smp in root_0h_r1 root_0h_r2 root_0h_r3 root_48h_r1 root_48h_r2 root_48h_r3 shoot_48h_r1; do
  until [ -s $R/fq/${smp}_R2.fq.gz ]; do sleep 20; done
  for g in v5 v6org; do
    [ -s $R/counts/${smp}_$g.txt.summary ] && continue
    bash $R/map_count.sh $smp $g 2 || echo "FAILED $smp $g"
  done
done
echo QUEUE_DONE
