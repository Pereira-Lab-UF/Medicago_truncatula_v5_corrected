#!/usr/bin/env python3
"""Test D3: for each masked contig, compare three sequences with v6 at the v6 locus the contig aligns to:
the masked contig itself, its v5 chromosome copy, and the same chromosome copy in v5c. Counts SNVs and indels
(minimap2 asm5 --cs on small extracted regions). Also: how much of the chromosome copy lies in strict 1:1 blocks of the
v6->v5 alignment (where v5c could correct anything).
Usage: d3_masked_vs_v6.py <v5chr_to_contigs.paf> <v5_to_v6.paf> <v6_to_v5.paf> <v5.fa> <v5c.fa.gz> <v6.fa> <minimap2> <work>
"""
import bisect
import collections
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter  # noqa: E402

PC, P56, P65, V5, V5C, V6, MM2, W = sys.argv[1:9]
os.makedirs(W, exist_ok=True)
MASKED = ["MtrunA17Chr0c%02d" % i for i in (12, 19, 20, 22, 27, 28, 29, 30, 31, 32)]
tok = re.compile(r"(:\d+|\*[a-z]{2}|\+[a-z]+|-[a-z]+)")
# chromosome copy of each contig: the longest primary alignment
copy = {}
for line in open(PC):
    f = line.rstrip("\n").split("\t")
    if f[5] in MASKED and "tp:A:P" in line:
        q, off = f[0].rsplit(":", 1)
        span = int(f[8]) - int(f[7])
        if f[5] not in copy or span > copy[f[5]][3]:
            copy[f[5]] = (q, int(off) + int(f[2]), int(off) + int(f[3]), span)
# v6 locus of each contig (v5_to_v6.paf, query = v5 chunks)
v6loc = {}
for line in open(P56):
    f = line.rstrip("\n").split("\t")
    q = f[0].rsplit(":", 1)[0]
    if q in MASKED and "tp:A:P" in line:
        span = int(f[8]) - int(f[7])
        if q not in v6loc or span > v6loc[q][3]:
            v6loc[q] = (f[5], int(f[7]), int(f[8]), span)
# strict 1:1 depth-1 coverage of v5 by v6 (as the pipeline)
iv = collections.defaultdict(list)
for line in open(P65):
    f = line.rstrip("\n").split("\t")
    tags = {x[:2]: x[5:] for x in f[12:]}
    if tags.get("tp") == "P" and int(f[11]) == 60 and float(tags["de"]) < 0.001:
        iv[f[5]].append((int(f[7]), int(f[8])))


def depth1_bp(t, a, b):
    ev = sorted([(max(a, s), 1) for s, e in iv.get(t, []) if e > a and s < b] + [(min(b, e), -1) for s, e in iv.get(t, []) if e > a and s < b])
    d, last, c = 0, None, 0
    for p, x in ev:
        if last is not None and d == 1:
            c += p - last
        d += x
        last = p
    return c


need5 = {c for c in MASKED} | {v[0] for v in copy.values()}
v5 = dict(fasta_iter(V5, keep=need5))
v5c = dict(fasta_iter(V5C, keep={v[0] for v in copy.values()}))
v6 = dict(fasta_iter(V6, keep={v[0] for v in v6loc.values()}))


def diffs(target_seq, query_seq, tag):
    tf, qf = os.path.join(W, f"{tag}_t.fa"), os.path.join(W, f"{tag}_q.fa")
    open(tf, "w").write(f">t\n{target_seq}\n")
    open(qf, "w").write(f">q\n{query_seq}\n")
    out = subprocess.run([MM2, "-cx", "asm5", "--cs", "-t", "1", "--secondary=no", tf, qf], capture_output=True, text=True).stdout
    s = i = d = aln = 0
    for line in out.splitlines():
        f = line.split("\t")
        if "tp:A:P" not in line:
            continue
        aln += int(f[3]) - int(f[2])
        cs = next(x[5:] for x in f[12:] if x.startswith("cs:Z:"))
        for m in tok.findall(cs):
            s += m[0] == "*"
            i += m[0] == "+"
            d += m[0] == "-"
    return s, i, d, aln


print(f"{'contig':16s} {'chromosome copy (v5)':32s} {'v6 locus':26s} | contig vs v6 (SNV/ins/del, aligned) | v5 copy vs v6 | v5c copy vs v6 | copy bp in strict 1:1 blocks")
tot = collections.Counter()
for c in MASKED:
    q, a, b, _ = copy[c]
    t6, s6, e6, _ = v6loc[c]
    pad = 20000
    tseq = v6[t6][max(0, s6 - pad):e6 + pad]
    r1 = diffs(tseq, v5[c], c + "_ctg")
    r2 = diffs(tseq, v5[q][a:b], c + "_v5")
    # same region in v5c, located by its left flank
    fl = v5[q][a - 300:a]
    k = v5c[q].find(fl)
    r3 = diffs(tseq, v5c[q][k + 300:k + 300 + (b - a) + 200], c + "_v5c") if k >= 0 else ("?",) * 4
    strict = depth1_bp(q, a, b)
    print(f"{c:16s} {q}:{a}-{b:<12d} {t6}:{s6}-{e6:<12d} | {r1[0]:3d}/{r1[1]:3d}/{r1[2]:3d} ({r1[3]:6d}) | {r2[0]:3d}/{r2[1]:3d}/{r2[2]:3d} ({r2[3]:6d}) | "
          f"{r3[0]:3d}/{r3[1]:3d}/{r3[2]:3d} ({r3[3]:6d}) | {strict:6d} of {b - a}")
    tot["contig"] += sum(r1[:3]); tot["v5copy"] += sum(r2[:3]); tot["v5ccopy"] += sum(r3[:3]); tot["strict"] += strict; tot["len"] += b - a
print("totals: differences with v6 -- masked contigs", tot["contig"], "| v5 chromosome copies", tot["v5copy"], "| v5c chromosome copies",
      tot["v5ccopy"], f"| chromosome-copy bases in strict blocks {tot['strict']} of {tot['len']}")
