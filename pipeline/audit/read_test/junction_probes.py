#!/usr/bin/env python3
"""Probes across the chr4/chr8 arm-exchange junctions of v5 and v6 (coordinates from the whole-genome alignment).
For each junction: 41-mers and 61-mers tiled across the breakpoint. Usage: junction_probes.py <v5.fa> <v6.fa> <out.tsv>"""
import sys
V5, V6, OUT = sys.argv[1:4]
def fetch(fa, name, s, e):        # 0-based half-open, via .fai
    idx = {l.split("\t")[0]: list(map(int, l.split("\t")[1:5])) for l in open(fa + ".fai")}
    ln, off, lb, lB = idx[name]; out = []
    with open(fa) as f:
        p = s
        while p < e:
            f.seek(off + (p // lb) * lB + p % lb); n = min(e - p, lb - p % lb); out.append(f.read(n)); p += n
    return "".join(out).upper()
J = {"v5_Chr4": (V5, "MtrunA17Chr4", 46925617), "v5_Chr8": (V5, "MtrunA17Chr8", 37031548),
     "v6_chr4": (V6, "chr4", 52279218), "v6_chr8": (V6, "chr8", 44346387)}
with open(OUT, "w") as fo:
    for name, (fa, seq, bp) in J.items():
        ctx = fetch(fa, seq, bp - 100, bp + 100)
        print(name, seq, bp, ctx[60:100].lower() + "|" + ctx[100:140].lower())
        for L in (41, 61):
            for off in range(-L + 9, -7, 4):       # junction at least 8 bp from either probe end
                s = bp + off
                p = fetch(fa, seq, s, s + L)
                if "N" not in p: fo.write(f"junc.{name}.{L}.{off}\t{p}\n")
        # flank controls 300 bp left and right of the junction (should exist in every stock)
        for side, c in (("L", bp - 300), ("R", bp + 300)):
            for L in (41, 61):
                p = fetch(fa, seq, c, c + L)
                if "N" not in p: fo.write(f"juncflank.{name}.{side}.{L}\t{p}\n")
