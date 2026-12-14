#!/usr/bin/env python3
"""Test A4: rule checks on the decisions table, re-implemented from the stated policy.
1. every decision follows the stated class rules (no correction outside the corrected classes, none missed);
2. the 30-bp complex rule, re-implemented (iterative, indels only, as the code does) -> same set?
3. what the report's wording ('within 30 bp of a DIFFERENCE that is not corrected') would give if SNVs counted;
4. kept indels whose SPAN (not start) comes within 30 bp of a corrected insertion (missed by the start-based window);
5. clusters of corrected events (adjacent corrections) and the distances involved.
Usage: a4_complex.py <decisions.tsv.gz> <veto keys from a2? no: recomputed from RNA tables> <rna1> <rna2>
"""
import bisect
import collections
import csv
import gzip
import sys

DEC, R1, R2 = sys.argv[1:4]
rows = list(csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"))
K = lambda r: (r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"]))
veto = set()
for path, col in ((R1, "organelle_like"), (R2, "organelle_gene")):
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["verdict"] == "v5" and r[col] != "True":
            veto.add((r["tname"], int(r["tpos"]), r["type"], int(r["len"])))
# 1. class rules
cand = {}
for r in rows:
    n, t, cp = int(r["len"]), r["type"], int(r["tandem_copies"])
    if t == "INS" and n < 50 and (n == 1 or cp >= 3 or cp == 0):
        cand[K(r)] = r
    elif t == "SNV" and r["organelle_like"] == "True":
        cand[K(r)] = r
cand2 = {k: r for k, r in cand.items() if k not in veto}
print("candidates", len(cand), "after veto", len(cand2))
# 2. complex rule (indels only), iterative
applied = {k for k in cand2}
indels = collections.defaultdict(list)
for r in rows:
    if r["type"] != "SNV":
        indels[r["v5_seq"]].append((int(r["v5_pos_1based"]) - 1, K(r)))
for t in indels:
    indels[t].sort()
it = 0
changed = True
while changed:
    changed = False
    it += 1
    for k in sorted(applied):
        if k[2] != "INS" or k not in applied:
            continue
        lst = indels[k[0]]
        i = bisect.bisect_left(lst, (k[1] - 30 - k[3],))
        while i < len(lst) and lst[i][0] <= k[1] + 30 + k[3]:
            kk = lst[i][1]
            if kk != k and kk not in applied:
                applied.discard(k)
                changed = True
                break
            i += 1
print("iterations", it, "applied after complex rule", len(applied))
dec_corr = {K(r) for r in rows if r["decision"] == "corrected"}
print("own re-implementation == decisions 'corrected':", applied == dec_corr, len(applied ^ dec_corr))
# misclassification check: any corrected event outside the candidate classes?
print("corrected but not a candidate:", len(dec_corr - set(cand)), "; candidate, not vetoed, not complex, not corrected:",
      len((set(cand2) & applied) - dec_corr))
# 3. report wording: also SNVs that are not corrected
allpos = collections.defaultdict(list)
for r in rows:
    allpos[r["v5_seq"]].append((int(r["v5_pos_1based"]) - 1, K(r), r["decision"]))
for t in allpos:
    allpos[t].sort()
near_kept_snv = []
for k in dec_corr:
    if k[2] != "INS":
        continue
    lst = allpos[k[0]]
    i = bisect.bisect_left(lst, (k[1] - 30 - k[3],))
    while i < len(lst) and lst[i][0] <= k[1] + 30 + k[3]:
        p, kk, d = lst[i]
        if kk[2] == "SNV" and d != "corrected":
            near_kept_snv.append((k, kk, p - k[1]))
            break
        i += 1
print("corrected insertions within 30 bp of an uncorrected SNV (left half-applied by the report's own rule):",
      len(near_kept_snv))
for x in near_kept_snv[:8]:
    print("   ", x)
# 4. kept indels whose span reaches within 30 bp of a corrected insertion although their start is outside
kept_spans = collections.defaultdict(list)
for r in rows:
    if r["type"] == "DEL" and r["decision"] != "corrected":
        s = int(r["v5_pos_1based"]) - 1
        kept_spans[r["v5_seq"]].append((s, s + int(r["len"]), K(r)))
missed = []
for k in dec_corr:
    if k[2] != "INS":
        continue
    for s, e, kk in kept_spans.get(k[0], ()):
        if s < k[1] - 30 - k[3] and e >= k[1] - 30:
            missed.append((k, kk, e - k[1]))
print("corrected insertions next to a kept deletion whose span (not start) is within 30 bp:", len(missed))
for x in missed[:8]:
    print("   ", x)
# 5. clusters of corrected events: nearest corrected neighbour distance
corr_by = collections.defaultdict(list)
for k in dec_corr:
    corr_by[k[0]].append(k[1])
d = collections.Counter()
for t, v in corr_by.items():
    v.sort()
    for a, b in zip(v, v[1:]):
        g = b - a
        d["0-5" if g <= 5 else "6-30" if g <= 30 else ">30"] += 1
print("gaps between consecutive corrected events:", dict(d))
