#!/usr/bin/env python3
"""v5c step 0: v5 unplaced contigs (MtrunA17Chr0c*) that duplicate v5 chromosome sequence.

A contig is redundant when the v6 bases its alignment covers are also covered by alignments of v5 chromosome sequence
(both v5 copies align to the same single v6 copy). Contigs with >= 95 % of their length redundant are hard-masked in v5c
(coordinates are kept), because their reads would otherwise multi-map with the chromosomal copy.

Input: v5_to_v6.paf (minimap2 -cx asm5 --cs --secondary=no; query = v5 in 1-Mb chunks '<seq>:<offset0>', target = v6).
Usage: C0_redundant_contigs.py <v5_to_v6.paf> <v5.fa.fai> <out.tsv> [min_fraction=0.95]
"""
import bisect
import collections
import re
import sys

PAF, FAI, OUT = sys.argv[1:4]
MINF = float(sys.argv[4]) if len(sys.argv) > 4 else 0.95
tok = re.compile(r"(\d+)([MIDNSHP=X])")
chrom_iv, contig_blocks = collections.defaultdict(list), collections.defaultdict(list)
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    tags = {x[:2]: x[5:] for x in f[12:]}
    if tags.get("tp") != "P":
        continue
    qn = f[0].rsplit(":", 1)[0]
    t, blocks = int(f[7]), []
    for n, op in tok.findall(tags["cg"]):
        n = int(n)
        if op == "M":
            blocks.append((t, t + n))
            t += n
        elif op == "D":
            t += n
    if qn.startswith("MtrunA17Chr0"):
        contig_blocks[qn] += [(f[5], s, e, float(tags["de"])) for s, e in blocks]
    elif qn.startswith("MtrunA17Chr"):
        chrom_iv[f[5]] += blocks


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


cm = {k: merge(v) for k, v in chrom_iv.items()}
starts = {k: [x[0] for x in v] for k, v in cm.items()}


def covered(tn, s, e):
    iv, st = cm.get(tn, []), starts.get(tn, [])
    i, o = bisect.bisect_right(st, e) - 1, 0
    while i >= 0 and iv[i][1] > s:
        o += max(0, min(e, iv[i][1]) - max(s, iv[i][0]))
        i -= 1
    return o


length = {l.split()[0]: int(l.split()[1]) for l in open(FAI)}
with open(OUT, "w") as fo:
    fo.write("contig\tlength\taligned_bp\tredundant_bp\tredundant_fraction\tv6_targets\tmask\n")
    for c in sorted(k for k in length if k.startswith("MtrunA17Chr0")):
        bl = contig_blocks.get(c, [])
        al = sum(e - s for _, s, e, _ in bl)
        red = sum(covered(t, s, e) for t, s, e, _ in bl)
        tg = ",".join(sorted({t for t, _, _, _ in bl}))
        frac = red / length[c]
        fo.write(f"{c}\t{length[c]}\t{al}\t{red}\t{frac:.3f}\t{tg}\t{frac >= MINF}\n")
        if frac >= MINF:
            print(c, length[c], f"{frac:.3f}")
