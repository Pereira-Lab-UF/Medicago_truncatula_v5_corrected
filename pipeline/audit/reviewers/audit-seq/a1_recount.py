#!/usr/bin/env python3
"""Test A1: recount every class and decision from events.tsv and the decisions table (own code, no pipeline imports).
Usage: a1_recount.py <events.tsv> <decisions.tsv(.gz)> <corrections.tsv>
"""
import collections
import csv
import gzip
import sys

EV, DEC, CORR = sys.argv[1:4]
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
ev = list(csv.DictReader(op(EV), delimiter="\t"))
dec = list(csv.DictReader(op(DEC), delimiter="\t"))
corr = list(csv.DictReader(op(CORR), delimiter="\t"))
print("events", len(ev), "decisions", len(dec), "corrections", len(corr))
# 1) do events and decisions agree row by row?
mism = 0
for a, b in zip(ev, dec):
    if (a["tname"], int(a["tpos"]) + 1, a["type"], a["len"], a["ref"], a["alt"]) != (
            b["v5_seq"], int(b["v5_pos_1based"]), b["type"], b["len"], b["v5_bases"], b["v6_bases_v5_strand"]):
        mism += 1
print("row mismatches events vs decisions:", mism)
# 2) type counts, nuclear vs organelle sequences
c = collections.Counter((r["type"]) for r in ev)
print("types:", dict(c))
print("events on CP/MT:", sum(r["tname"] in ("MtrunA17CP", "MtrunA17MT") for r in ev))
# 3) size classes
def sz(r):
    n = int(r["len"])
    return "1" if n == 1 else "2-49" if n < 50 else ">=50"
c = collections.Counter((r["type"], sz(r)) for r in ev)
for k in sorted(c):
    print("  ", k, c[k])
# 4) decision x reason
c = collections.Counter((r["decision"], r["reason"]) for r in dec)
for k in sorted(c):
    print(f"{c[k]:7d}  {k[0]} | {k[1]}")
# 5) corrected classes and bases
cc = collections.Counter()
bp = collections.Counter()
for r in dec:
    if r["decision"] == "corrected":
        cc[(r["type"], r["reason"])] += 1
        bp[(r["type"], r["reason"])] += int(r["len"])
for k in sorted(cc):
    print(f"corrected {cc[k]:6d} sites {bp[k]:6d} bp  {k}")
print("corrected total sites", sum(cc.values()), "INS sites", sum(v for k, v in cc.items() if k[0] == "INS"),
      "INS bp", sum(v for k, v in bp.items() if k[0] == "INS"), "SNV", sum(v for k, v in cc.items() if k[0] == "SNV"))
# 6) organelle-like SNVs
org = [r for r in dec if r["type"] == "SNV" and r["organelle_like"] == "True"]
print("organelle-like SNVs", len(org), collections.Counter((r["decision"], r["reason"]) for r in org))
print("non-organelle SNVs", sum(1 for r in dec if r["type"] == "SNV" and r["organelle_like"] != "True"))
# 7) corrections on masked contigs?
masked = {"MtrunA17Chr0c%02d" % i for i in (12, 19, 20, 22, 27, 28, 29, 30, 31, 32)}
cm = [r for r in dec if r["decision"] == "corrected" and r["v5_seq"] in masked]
print("corrected events on masked contigs:", len(cm), "bp", sum(int(r["len"]) for r in cm if r["type"] == "INS"))
em = [r for r in dec if r["v5_seq"] in masked]
print("all events on masked contigs:", len(em), collections.Counter(r["decision"] for r in em))
# 8) corrections.tsv consistent with decisions?
ck = {(r["tname"], int(r["tpos"]) + 1, r["type"], r["len"]) for r in corr}
dk = {(r["v5_seq"], int(r["v5_pos_1based"]), r["type"], r["len"]) for r in dec if r["decision"] == "corrected"}
print("corrections.tsv == decisions corrected:", ck == dk, len(ck), len(dk))
# 9) duplicate keys?
keys = collections.Counter((r["v5_seq"], r["v5_pos_1based"], r["type"], r["len"]) for r in dec)
print("duplicate event keys:", sum(1 for v in keys.values() if v > 1))
