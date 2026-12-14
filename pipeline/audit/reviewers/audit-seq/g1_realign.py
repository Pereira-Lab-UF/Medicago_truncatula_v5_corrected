#!/usr/bin/env python3
"""Test G: the v6 -> v5c re-alignment (check/events.tsv, v5c coordinates).
1. recount the section 5.1 classes;
2. map every remaining difference back to v5 coordinates (own mapping from the corrections VCF) and classify it against
   the ORIGINAL v6-v5 differences and their decisions:
     same   = an original KEPT difference of the same type and length at an equivalent position (v5 coordinates)
     nearK  = within 60 bp of an original kept difference, not the same
     nearC  = within 60 bp of original differences that were ALL corrected (a residue at a corrected site)
     new    = no original difference within 60 bp
3. the reverse: corrected original differences that still show a difference within 5 bp in v6-vs-v5c.
Usage: g1_realign.py <check/events.tsv> <decisions.tsv.gz> <corrections.vcf.gz> <v5c.fa.gz>
"""
import bisect
import collections
import csv
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter, ins_range, del_range  # noqa: E402

CHK, DEC, VCF, V5C = sys.argv[1:5]
new = [r for r in csv.DictReader(open(CHK), delimiter="\t") if r["tname"] not in ("MtrunA17CP", "MtrunA17MT")]
c = collections.Counter()
for r in new:
    n = int(r["len"])
    k = ("SNV organelle-like" if r["organelle_like"] == "True" else "SNV elsewhere") if r["type"] == "SNV" else \
        f"{r['type']} {'1-49' if n < 50 else '>=50'} bp"
    c[k] += 1
print("v6 vs v5c differences:", len(new), dict(sorted(c.items())))
# mapping v5c -> v5 from the VCF
ins = collections.defaultdict(list)
for line in gzip.open(VCF, "rt"):
    if line[0] == "#":
        continue
    f = line.split("\t")
    if len(f[3]) != len(f[4]):
        ins[f[0]].append((int(f[1]), len(f[4]) - 1))     # slot = POS (0-based slot after the anchor base)
for t in ins:
    ins[t].sort()
blk, cum = {}, {}
for t, v in ins.items():
    cc = [0]
    for _, n in v:
        cc.append(cc[-1] + n)
    cum[t] = cc
    blk[t] = [v[i][0] + cc[i] for i in range(len(v))]


def back(t, y):
    if t not in ins:
        return y, False
    k = bisect.bisect_right(blk[t], y) - 1
    if k >= 0 and y < blk[t][k] + ins[t][k][1]:
        return ins[t][k][0], True
    return (y - cum[t][k + 1] if k >= 0 else y), False


orig = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"):
    orig[r["v5_seq"]].append((int(r["v5_pos_1based"]) - 1, r))
for t in orig:
    orig[t].sort(key=lambda x: x[0])
opos = {t: [x[0] for x in v] for t, v in orig.items()}
res = collections.Counter()
detail = collections.defaultdict(list)
for r in new:
    t = r["tname"]
    p5, inside = back(t, int(r["tpos"]))
    lst, pp = orig.get(t, []), opos.get(t, [])
    i, j = bisect.bisect_left(pp, p5 - 60), bisect.bisect_right(pp, p5 + 60)
    near = [lst[k][1] for k in range(i, j)]
    same = [o for o in near if o["decision"] != "corrected" and o["type"] == r["type"] and o["len"] == r["len"]
            and abs(int(o["v5_pos_1based"]) - 1 - p5) <= max(60, 0)]
    if same:
        k = "same as an original kept difference (same type/length within 60 bp)"
    elif any(o["decision"] != "corrected" for o in near):
        k = "within 60 bp of an original kept difference (not the same type/length)"
    elif near:
        k = "within 60 bp ONLY of original differences that were corrected"
    else:
        k = "no original difference within 60 bp"
    res[(r["type"], k)] += 1
    detail[k].append((t, int(r["tpos"]), p5, r["type"], r["len"], r["ref"], r["alt"], inside,
                      [(o["v5_pos_1based"], o["type"], o["len"], o["decision"]) for o in near][:4]))
print("\nclassification of the remaining differences:")
for k in sorted(res):
    print(f"  {res[k]:6d}  {k}")
for k in ("within 60 bp ONLY of original differences that were corrected", "no original difference within 60 bp"):
    print(f"\nexamples: {k} ({len(detail[k])})")
    for x in detail[k][:25]:
        print("   ", x)
# reverse: corrected differences that still show a difference within 5 bp
newpos = collections.defaultdict(list)
for r in new:
    newpos[r["tname"]].append(back(r["tname"], int(r["tpos"]))[0])
for t in newpos:
    newpos[t].sort()
cc = collections.Counter()
for t, lst in orig.items():
    for p, o in lst:
        if o["decision"] != "corrected":
            continue
        v = newpos.get(t, [])
        i = bisect.bisect_left(v, p - 5)
        hit = i < len(v) and v[i] <= p + 5
        cc[(o["type"], "still a difference within 5 bp" if hit else "resolved")] += 1
print("\ncorrected original differences in the re-alignment:", dict(sorted(cc.items())))
# originally KEPT differences that disappeared (no difference within 5 bp any more)
kk = collections.Counter()
for t, lst in orig.items():
    for p, o in lst:
        if o["decision"] == "corrected":
            continue
        v = newpos.get(t, [])
        i = bisect.bisect_left(v, p - 5)
        hit = i < len(v) and v[i] <= p + 5 + int(o["len"])
        kk[(o["type"], "present" if hit else "GONE")] += 1
print("kept original differences in the re-alignment:", dict(sorted(kk.items())))
