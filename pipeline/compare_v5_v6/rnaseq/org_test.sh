#!/bin/bash
# What happens to organelle reads if the v6 nuclear genome is used without the organelle add-on:
# take the read pairs whose R1 mapped to MtrunA17CP/MT on v6+org, map them to v6 nuclear only, count with the v6 counting GTF.
# Usage: org_test.sh <sample>
set -euo pipefail
R=$(cd "$(dirname "$0")" && pwd); S=$R/../..
smp=$1; T=$R/orgtest_$smp; mkdir -p $T
python3 - $R/stats/${smp}_org_reads.txt $R/fq/${smp}_R1.fq.gz $R/fq/${smp}_R2.fq.gz $T <<'PY'
import gzip, sys
names = set(l.strip() for l in open(sys.argv[1]))
for i, fq in enumerate(sys.argv[2:4], 1):
    with gzip.open(fq, "rt") as fi, open(f"{sys.argv[4]}/r{i}.fq", "w") as fo:
        while True:
            h = fi.readline()
            if not h: break
            s, p, q = fi.readline(), fi.readline(), fi.readline()
            if h[1:].split()[0] in names: fo.write(h + s + p + q)
print(len(names), "organelle pairs extracted")
PY
grep -v '^MtrunA17' $R/ref/v6org.counting.gtf > $T/nuc.gtf
$S/tools/bin/minimap2 -ax splice:sr -t 4 --secondary=no $R/ref/v6nuc.fa $T/r1.fq $T/r2.fq 2> $T/mm2.log \
  | perl -ne 'if(/^@/){print;next} @f=split /\t/,$_,12; next if $f[1] & 2048; $f[9]="*"; $f[10]="*"; print join("\t",@f)' > $T/a.sam
python3 - $T/a.sam <<'PY'
import sys, collections
c = collections.Counter(); tot = 0
for line in open(sys.argv[1]):
    if line[0] == "@": continue
    f = line.split("\t", 6); fl = int(f[1])
    if not fl & 64: continue
    tot += 1
    c["unmapped" if fl & 4 else ("mapq>=10" if int(f[4]) >= 10 else "mapq<10")] += 1
print("pairs", tot, dict(c))
PY
$S/tools/subread_dl/bin/featureCounts -T 4 -p --countReadPairs -s 2 --primary -Q 10 -t exon -g gene_id -a $T/nuc.gtf -o $T/fc.txt $T/a.sam > $T/fc.log 2>&1
cat $T/fc.txt.summary | awk '$2>0'
awk -F'\t' 'NR>2 && $7>0 {print $7"\t"$1}' $T/fc.txt | sort -k1,1nr | head -15 > $T/top_genes.txt
echo "genes receiving organelle reads: $(awk -F'\t' 'NR>2 && $7>0' $T/fc.txt | wc -l)"
rm -f $T/r1.fq $T/r2.fq $T/a.sam
