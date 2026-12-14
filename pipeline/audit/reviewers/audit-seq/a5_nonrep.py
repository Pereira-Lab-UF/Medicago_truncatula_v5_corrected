#!/usr/bin/env python3
"""Test A5: what are the 563 '2-49-bp non-repetitive' insertions (str_copies == 0)?  Sub-classify each:
 junction  = the inserted bases are 2 homopolymer stretches that extend the runs on either side of the slot
 fraction  = the inserted sequence is periodic with a short period p (<= 6, non-integer number of units) and the v5
             sequence next to the slot continues that period for >= 2p bases (e.g. GAGAGAG in a GA microsatellite)
 neardup   = the inserted sequence occurs within 50 bp of the slot in v5 with <= 20 % edits (imperfect tandem duplication)
 unique    = none of the above
and report Mt4.0 agreement per sub-class.
Usage (own venv, edlib): a5_nonrep.py <decisions.tsv.gz> <v5.fa> <out/c1_probes.tsv>
"""
import collections
import csv
import gzip
import os
import sys

import edlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter, ins_range  # noqa: E402

DEC, V5, PR = sys.argv[1:4]
rows = [r for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t")
        if r["type"] == "INS" and 2 <= int(r["len"]) < 50 and r["tandem_copies"] == "0"]
pr = {(r["v5_seq"], r["v5_pos_1based"]): r for r in csv.DictReader(open(PR), delimiter="\t")}
by = collections.defaultdict(list)
for r in rows:
    by[r["v5_seq"]].append(r)


def runs(x):
    out = []
    for ch in x:
        if out and out[-1][0] == ch:
            out[-1][1] += 1
        else:
            out.append([ch, 1])
    return out


def str_period(x):
    for p in range(1, len(x)):
        if all(x[i] == x[i + p] for i in range(len(x) - p)):
            return p
    return len(x)


res = collections.Counter()
mt = collections.defaultdict(collections.Counter)
for name, s in fasta_iter(V5, keep=set(by)):
    for r in by[name]:
        p = int(r["v5_pos_1based"]) - 1
        pl, x, pr_ = ins_range(s, p, r["v6_bases_v5_strand"])
        rr = runs(x)
        left, right = s[max(0, pl - 60):pl], s[pl:pl + 60]
        k = "unique"
        if len(rr) == 2 and left.endswith(rr[0][0]) and right.startswith(rr[1][0]):
            k = "junction of two homopolymer runs"
        else:
            per = str_period(x)
            if per <= 6 and per < len(x):
                unit = x[:per]
                # does the flank continue the periodic pattern?
                ext_r = 0
                while ext_r < len(right) and right[ext_r] == x[(len(x) + ext_r) % per] if False else ext_r < len(right) and right[ext_r] == (x + right)[len(x) + ext_r - per]:
                    ext_r += 1
                ext_l = 0
                while ext_l < len(left) and left[len(left) - 1 - ext_l] == (left + x)[len(left) - 1 - ext_l + per]:
                    ext_l += 1
                if ext_l + ext_r >= 2 * per:
                    k = "fractional units of an adjacent short tandem repeat"
            if k == "unique" and len(x) >= 4:
                ctx = s[max(0, pl - 50):pl + 50]
                a = edlib.align(x, ctx, mode="HW", task="distance")
                if a["editDistance"] <= 0.2 * len(x):
                    k = "imperfect tandem duplication (<=20% edits within 50 bp)"
        res[(k, r["decision"])] += 1
        q = pr.get((r["v5_seq"], r["v5_pos_1based"]))
        mt[k][q["mt4_allele"] if q and q["valid"] == "1" else "no valid probe"] += 1
for k in sorted(res):
    print(f"{res[k]:5d}  {k}")
print("\nMt4.0 by sub-class:")
for k in sorted(mt):
    print(f"  {k:60s} {dict(mt[k])}")
