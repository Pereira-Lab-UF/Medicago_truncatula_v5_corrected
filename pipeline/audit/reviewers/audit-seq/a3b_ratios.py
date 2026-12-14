#!/usr/bin/env python3
"""Test A3b: insertion/deletion asymmetry by context, (1) with the pipeline's definition (context measured on the v5
allele, which is the SHORT allele for an insertion in v6 and the LONG allele for a deletion in v6) and (2) like-for-like:
both measured on the shorter allele, so an insertion and a deletion in the same bin are the same pair of allele lengths.
Usage: a3b_ratios.py <out/indel_context.tsv>
"""
import collections
import csv
import sys

rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))


def pipe_class(r):
    n, hp, cp = int(r["len"]), int(r["hp"]), int(r["str_copies"])
    if n >= 50:
        return "indel >= 50 bp"
    if n == 1:
        return "1 bp, homopolymer >= 4" if hp >= 4 else "1 bp, homopolymer 2-3" if hp >= 2 else "1 bp, non-repetitive"
    return "2-49 bp, tandem repeat >= 3 copies" if cp >= 3 else "2-49 bp, non-repetitive" if cp == 0 else "2-49 bp, 1-2 tandem copies"


def short_class(r):
    n = int(r["len"])
    if n >= 50:
        return "indel >= 50 bp"
    if n == 1:
        s = int(r["run_short"])
        return ("1 bp, short run 0 (singleton <-> absent)" if s == 0 else "1 bp, short run 1 (1 <-> 2)" if s == 1 else
                "1 bp, short run 2-3" if s <= 3 else "1 bp, short run >= 4")
    c = int(r["copies_short"])
    return ("2-49 bp, short allele 0 copies (unit present once in the long allele)" if c == 0 else
            "2-49 bp, short allele 1-2 copies" if c <= 2 else "2-49 bp, short allele >= 3 copies")


def table(fn, title):
    c = collections.Counter((fn(r), r["type"]) for r in rows)
    print(f"\n{title}\n{'context':70s} {'INS':>7s} {'DEL':>6s} {'ratio':>7s}")
    for k in sorted({k for k, _ in c}):
        i, d = c[(k, "INS")], c[(k, "DEL")]
        print(f"{k:70s} {i:7d} {d:6d} {(i / d if d else float('inf')):7.1f}")


table(pipe_class, "(1) pipeline definition (context on the v5 allele)")
table(short_class, "(2) like-for-like (context on the shorter allele)")
# finer bins for 1 bp
c = collections.Counter()
for r in rows:
    if int(r["len"]) == 1:
        s = int(r["run_short"])
        b = "0" if s == 0 else "1" if s == 1 else "2-3" if s <= 3 else "4-7" if s <= 7 else "8-11" if s <= 11 else "12-19" if s <= 19 else ">=20"
        c[(b, r["type"])] += 1
print("\n1-bp indels by short-allele run length (INS: v5 run; DEL: v6 run = v5 run - 1)")
for b in ("0", "1", "2-3", "4-7", "8-11", "12-19", ">=20"):
    i, d = c[(b, "INS")], c[(b, "DEL")]
    print(f"  run {b:6s} INS {i:6d} DEL {d:5d} ratio {i / d if d else float('inf'):.1f}")
# 2-49 bp, by unit length and short-allele copies
c = collections.Counter()
for r in rows:
    n = int(r["len"])
    if 2 <= n < 50:
        ul = int(r["unit_len"])
        ub = "unit 1 (homopolymer, >=2 bp)" if ul == 1 else "unit 2" if ul == 2 else "unit 3-6" if ul <= 6 else "unit >=7"
        cs = int(r["copies_short"])
        cb = "0" if cs == 0 else "1-2" if cs <= 2 else ">=3"
        c[(ub, cb, r["type"])] += 1
print("\n2-49-bp indels by unit length and short-allele copies")
for ub in ("unit 1 (homopolymer, >=2 bp)", "unit 2", "unit 3-6", "unit >=7"):
    for cb in ("0", "1-2", ">=3"):
        i, d = c[(ub, cb, "INS")], c[(ub, cb, "DEL")]
        print(f"  {ub:30s} short copies {cb:4s} INS {i:6d} DEL {d:5d} ratio {i / d if d else float('inf'):.1f}")
# the pipeline's '2-49 bp non-repetitive' class: can a deletion ever have str_copies == 0?
print("\nDEL with str_copies == 0 (2-49 bp):", sum(1 for r in rows if r["type"] == "DEL" and 2 <= int(r["len"]) < 50 and int(r["str_copies"]) == 0))
print("DEL 1 bp with hp == 0:", sum(1 for r in rows if r["type"] == "DEL" and int(r["len"]) == 1 and int(r["hp"]) == 0))
print("INS 1 bp with hp == 0 / hp == 1:", sum(1 for r in rows if r["type"] == "INS" and int(r["len"]) == 1 and int(r["hp"]) == 0),
      sum(1 for r in rows if r["type"] == "INS" and int(r["len"]) == 1 and int(r["hp"]) == 1))
# pipeline 'non-repetitive' 2-49 insertions: how many are copies_short == 0 vs not
c = collections.Counter((r["type"], pipe_class(r), short_class(r)) for r in rows if 2 <= int(r["len"]) < 50)
print("\ncross-tab pipeline class x like-for-like class (2-49 bp)")
for k in sorted(c):
    print(f"  {c[k]:6d} {k}")
