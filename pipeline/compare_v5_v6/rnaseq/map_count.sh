#!/bin/bash
# map one sample to one genome (minimap2 splice:sr, primary only, no supplementary), count with featureCounts (MAPQ>=10),
# record per-contig primary-alignment stats; keep the read->gene assignments (gzip) for read-flow analysis.
# Usage: map_count.sh <sample> <v5|v6org> <strand 0|1|2>
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd); S=$R/../..
smp=$1; g=$2; st=$3
MM2=$S/tools/bin/minimap2; FC=$S/tools/subread_dl/bin/featureCounts
fa=$R/ref/$g.fa; gtf=$R/ref/$g.counting.gtf
tmp=$R/tmp_${smp}_$g; mkdir -p $tmp
$MM2 -ax splice:sr -t 4 --secondary=no $fa $R/fq/${smp}_R1.fq.gz $R/fq/${smp}_R2.fq.gz 2> $tmp/mm2.log \
  | perl -ne 'if(/^@/){print;next} @f=split /\t/,$_,12; next if $f[1] & 2048; $f[9]="*"; $f[10]="*"; print join("\t",@f)' > $tmp/aln.sam
python3 - $tmp/aln.sam > $R/stats/${smp}_$g.contigs.tsv <<'PY'
import sys, collections
c = collections.Counter(); q = collections.Counter(); tot = 0
for line in open(sys.argv[1]):
    if line[0] == "@": continue
    f = line.split("\t", 6)
    flag = int(f[1])
    if flag & 0x40 == 0: continue        # first mate only: one record per pair
    tot += 1
    if flag & 4: c["*unmapped"] += 1; continue
    c[f[2]] += 1
    if int(f[4]) >= 10: q[f[2]] += 1
print("contig\tpairs_primary_R1\tmapq10\ttotal_pairs")
for k in sorted(c): print(f"{k}\t{c[k]}\t{q.get(k,0)}\t{tot}")
PY
$FC -T 4 -p --countReadPairs -s $st --primary -Q 10 -t exon -g gene_id -a $gtf -o $R/counts/${smp}_$g.txt -R CORE --Rpath $tmp $tmp/aln.sam > $tmp/fc.log 2>&1
gzip -c $tmp/aln.sam.featureCounts > $R/counts/${smp}_$g.assign.gz
if [ "$g" = "v6org" ]; then  # read names of pairs whose R1 lies on an organelle contig
  awk -F'\t' '!/^@/ && ($3=="MtrunA17CP" || $3=="MtrunA17MT") {print $1}' $tmp/aln.sam | sort -u > $R/stats/${smp}_org_reads.txt
fi
rm -rf $tmp
echo "$smp $g done"
