#!/bin/bash
# Build the two references used by map_count.sh: v5 genome + r1.9 counting GTF, and v6 + organelle add-on + counting GTF.
# Run from <data_dir>/cmp/rnaseq/ after make_bundle.py has written <data_dir>/bundles/.
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd); S=$R/../..
B5=$S/bundles/MtrunA17r5.0-ANR_v5_bundle; B6=$S/bundles/MtA17_T2T_v6.0_bundle
mkdir -p $R/ref $R/counts $R/stats $R/fq
cat $S/src/t2t/A17_T2T.v6.0.fa <(zcat $B6/genome/organelles_A17_v5_CP_MT.fa.gz) > $R/ref/v6org.fa
zcat $B6/annotation/MtA17_T2T_v6.0.counting.gtf.gz $B6/annotation/organelles_A17_v5_CP_MT.gtf.gz | grep -v '^#' > $R/ref/v6org.counting.gtf
zcat $B5/annotation/MtrunA17r5.0-ANR-EGN-r1.9.counting.gtf.gz > $R/ref/v5.counting.gtf
ln -sf $S/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta $R/ref/v5.fa
ln -sf $S/src/t2t/A17_T2T.v6.0.fa $R/ref/v6nuc.fa
