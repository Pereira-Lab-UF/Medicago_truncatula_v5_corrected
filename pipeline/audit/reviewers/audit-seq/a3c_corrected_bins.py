#!/usr/bin/env python3
"""Test A3c: corrected insertions by fine like-for-like context, with the INS:DEL ratio of that bin.
Usage: a3c_corrected_bins.py <out/indel_context.tsv> <decisions.tsv.gz>"""
import collections, csv, gzip, sys
ctx = {(r["tname"], int(r["tpos"]), r["type"], int(r["len"])): r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
dec = {(r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"])): r for r in csv.DictReader(gzip.open(sys.argv[2], "rt"), delimiter="\t")}
def fine(r):
    n = int(r["len"])
    if n >= 50: return ">=50"
    if n == 1:
        s = int(r["run_short"])
        return "1bp run " + ("0" if s == 0 else "1" if s == 1 else "2-3" if s <= 3 else "4-7" if s <= 7 else "8-11" if s <= 11 else "12-19" if s <= 19 else "20-29" if s <= 29 else ">=30")
    ul, cs = int(r["unit_len"]), int(r["copies_short"])
    ub = "u1" if ul == 1 else "u2" if ul == 2 else "u3-6" if ul <= 6 else "u>=7"
    return f"2-49 {ub} copies " + ("0" if cs == 0 else "1-2" if cs <= 2 else ">=3")
tot = collections.Counter(); corr = collections.Counter(); corr_bp = collections.Counter()
for k, r in ctx.items():
    b = fine(r)
    tot[(b, r["type"])] += 1
    if dec[k]["decision"] == "corrected":
        corr[b] += 1; corr_bp[b] += int(r["len"])
print(f"{'bin':28s} {'INS':>6s} {'DEL':>5s} {'ratio':>6s} {'corrected':>9s} {'corr_bp':>7s}")
below = [0, 0]
for b in sorted({b for b, _ in tot}):
    i, d = tot[(b, "INS")], tot[(b, "DEL")]
    ratio = i / d if d else float("inf")
    print(f"{b:28s} {i:6d} {d:5d} {ratio:6.1f} {corr[b]:9d} {corr_bp[b]:7d}")
    if ratio < 7:
        below[0] += corr[b]; below[1] += corr_bp[b]
print("corrected insertions in bins with INS:DEL < 7:1 :", below[0], "sites,", below[1], "bp; of", sum(corr.values()), "sites", sum(corr_bp.values()), "bp")
