#!/usr/bin/env python3
"""Test D1: how much of each unplaced contig is covered by alignments of (a) the v5 chromosomes, (b) v6, at a given
identity (contigs = minimap2 target; chromosome/v6 1-Mb chunks = queries; asm10, primary + secondary reported).
Identity per alignment = 1 - NM / alignment block length. Reports coverage at >= 99.0 % and >= 99.9 % identity
(primary alignments only, and any), the chromosome regions involved, and v6 multiplicity (how many distinct v6 loci
cover a contig base at >= 99 % identity).
Usage: d1_contigs.py <contigs.fa> <v5chr_to_contigs.paf> [<v6_to_contigs.paf>]
"""
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter  # noqa: E402

CT, P5 = sys.argv[1:3]
P6 = sys.argv[3] if len(sys.argv) > 3 else None
ctg = dict(fasta_iter(CT))
MASKED = {"MtrunA17Chr0c%02d" % i for i in (12, 19, 20, 22, 27, 28, 29, 30, 31, 32)}


def load(path):
    out = collections.defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        tags = {x[:5]: x[5:] for x in f[12:]}
        nm = int(tags["NM:i:"])
        ident = 1 - nm / int(f[10])
        out[f[5]].append((int(f[7]), int(f[8]), ident, tags.get("tp:A:", "?"), f[0].rsplit(":", 1)[0],
                          int(f[0].rsplit(":", 1)[1]) + int(f[2]), int(f[0].rsplit(":", 1)[1]) + int(f[3]), int(f[11])))
    return out


def cover(iv, L):
    m = [0] * (L + 1)
    for s, e in iv:
        m[s] += 1
        m[e] -= 1
    c, d = 0, 0
    for i in range(L):
        d += m[i]
        c += d > 0
    return c


def depth_profile(iv, L):
    m = [0] * (L + 1)
    for s, e in iv:
        m[s] += 1
        m[e] -= 1
    out, d = [], 0
    for i in range(L):
        d += m[i]
        out.append(d)
    return out


a5 = load(P5)
a6 = load(P6) if P6 else {}
print(f"{'contig':16s} {'len':>8s} {'N':>6s} {'masked':>6s} | v5chr cov>=99%(P) >=99.9%(P) >=99%(any) | best v5 chromosome region (identity) | v6 cov>=99% ; v6 loci depth>=2 at >=99%")
for c in sorted(ctg):
    s = ctg[c]
    L = len(s)
    nN = s.count("N")
    al = a5.get(c, [])
    p99 = cover([(x[0], x[1]) for x in al if x[2] >= 0.99 and x[3] == "P"], L)
    p999 = cover([(x[0], x[1]) for x in al if x[2] >= 0.999 and x[3] == "P"], L)
    a99 = cover([(x[0], x[1]) for x in al if x[2] >= 0.99], L)
    regs = collections.Counter()
    for x in al:
        if x[3] == "P" and x[2] >= 0.99:
            regs[(x[4], x[5] // 100000 * 100000)] += x[1] - x[0]
    top = ", ".join(f"{k[0].replace('MtrunA17', '')}:{k[1] / 1e6:.1f}Mb" for k, _ in regs.most_common(2))
    idt = max((x[2] for x in al if x[3] == "P"), default=0)
    v6s = ""
    if a6:
        b6 = a6.get(c, [])
        v6c = cover([(x[0], x[1]) for x in b6 if x[2] >= 0.99], L)
        dp = depth_profile([(x[0], x[1]) for x in b6 if x[2] >= 0.99], L)
        d2 = sum(1 for d in dp if d >= 2)
        loci = collections.Counter()
        for x in b6:
            if x[2] >= 0.99:
                loci[(x[4], x[5] // 1000000)] += x[1] - x[0]
        v6s = f"{v6c / L:6.3f} ; {d2 / L:6.3f}  loci: " + ", ".join(f"{k[0]}:{k[1]}Mb({v})" for k, v in loci.most_common(3))
    print(f"{c:16s} {L:8d} {nN:6d} {str(c in MASKED):>6s} | {p99 / L:6.3f} {p999 / L:9.3f} {a99 / L:9.3f} | {top:30s} ({idt:.4f}) | {v6s}")
