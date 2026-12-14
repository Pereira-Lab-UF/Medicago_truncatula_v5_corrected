#!/bin/bash
# Shared audit resource: RNA-seq (PRJNA554677, first 3 M pairs) aligned to the corrected genome v5c, as sorted+indexed BAM
# (SEQ/QUAL stripped). minimap2 splice:sr, primary alignments only (no secondary, no supplementary).
set -euo pipefail
S=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad; A=/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit; PY=$S/tools/venv_de/bin/python
for lib in root_0h_r1 shoot_48h_r1 root_48h_r1; do
  out=$A/shared/rnaseq_v5c.$lib.bam
  [ -s $out.bai ] && continue
  $S/tools/bin/minimap2 -ax splice:sr -t 3 --secondary=no $S/cmp/rnaseq/ref/v5c.fa $S/cmp/rnaseq/fq/${lib}_R1.fq.gz $S/cmp/rnaseq/fq/${lib}_R2.fq.gz 2> $A/shared/mm2.$lib.log \
    | perl -ne 'if(/^@/){print;next} @f=split /\t/,$_,12; next if $f[1] & 2048; $f[9]="*"; $f[10]="*"; print join("\t",@f)' \
    | $PY -c "
import pysam,sys
i=pysam.AlignmentFile('-','r'); o=pysam.AlignmentFile('$A/shared/tmp.$lib.bam','wb',template=i)
for r in i: o.write(r)
o.close()"
  $PY -c "
import pysam
pysam.sort('-m','600M','-o','$out','$A/shared/tmp.$lib.bam'); pysam.index('$out')"
  rm -f $A/shared/tmp.$lib.bam
  echo "$lib done"
done
echo ALL_DONE
