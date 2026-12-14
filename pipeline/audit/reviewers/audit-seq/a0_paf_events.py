#!/usr/bin/env python3
"""Test A0: re-derive the v5/v6 differences from v6_to_v5.paf with own code (strict = primary, MAPQ 60, de < 0.001,
not on the v5 organelles; v5 bases covered by >= 2 strict blocks excluded; an insertion slot counts as covered by
>= 2 blocks if either flanking base is), compare with events.tsv, and report coverage and rates.
Also checks the alt bases against v5 (DEL/SNV ref) and the cs-walk end against the PAF ends.
Usage: a0_paf_events.py <v6_to_v5.paf> <events.tsv> <v5.fa>
"""
import bisect
import collections
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter  # noqa: E402

PAF, EV, V5 = sys.argv[1:4]
tok = re.compile(r"(:\d+|\*[a-z]{2}|\+[a-z]+|-[a-z]+)")
blocks = collections.defaultdict(list)
raw = []
walk_bad = 0
nstrict = 0
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    tags = {x[:5]: x[5:] for x in f[12:]}
    if tags.get("tp:A:") != "P" or int(f[11]) != 60 or float(tags["de:f:"]) >= 0.001 or f[5] in ("MtrunA17CP", "MtrunA17MT"):
        continue
    nstrict += 1
    t, ts, te = f[5], int(f[7]), int(f[8])
    blocks[t].append((ts, te))
    pos = ts
    for m in tok.findall(tags["cs:Z:"]):
        if m[0] == ":":
            pos += int(m[1:])
        elif m[0] == "*":
            raw.append((t, pos, "SNV", 1, m[1].upper(), m[2].upper()))
            pos += 1
        elif m[0] == "+":
            raw.append((t, pos, "INS", len(m) - 1, "", m[1:].upper()))
        else:
            raw.append((t, pos, "DEL", len(m) - 1, m[1:].upper(), ""))
            pos += len(m) - 1
    walk_bad += pos != te
# depth >= 2 regions
dup = {}
cov1 = 0
for t, v in blocks.items():
    ev = sorted([(s, 1) for s, e in v] + [(e, -1) for s, e in v])
    d, last, d2, c1 = 0, None, [], 0
    for p, x in ev:
        if last is not None and p > last:
            if d >= 2:
                d2.append((last, p))
            elif d == 1:
                c1 += p - last
        d += x
        last = p
    dup[t] = d2
    cov1 += c1


def in_dup(t, p):
    v = dup.get(t, [])
    i = bisect.bisect_right(v, (p, 10 ** 12)) - 1
    return i >= 0 and v[i][0] <= p < v[i][1]


kept = []
for e in raw:
    t, p, typ = e[0], e[1], e[2]
    if typ == "INS":
        bad = in_dup(t, p) or in_dup(t, p - 1)
    else:
        bad = in_dup(t, p)
    if not bad:
        kept.append(e)
print(f"strict alignments {nstrict}; cs walks not ending at the PAF end: {walk_bad}")
print(f"v5 bases covered by exactly one strict block: {cov1 / 1e6:.2f} Mb")
c = collections.Counter(e[2] for e in kept)
print("own events:", len(kept), dict(c), f"-> 1 per {cov1 / len(kept):.0f} bp")
mine = {(e[0], e[1], e[2], e[3], e[5]) for e in kept}
theirs = {(r["tname"], int(r["tpos"]), r["type"], int(r["len"]), r["alt"]) for r in csv.DictReader(open(EV), delimiter="\t")}
print("identical to events.tsv:", mine == theirs, "| only mine:", len(mine - theirs), "| only theirs:", len(theirs - mine))
for x in list(mine - theirs)[:5]:
    print("   only mine:", x)
for x in list(theirs - mine)[:5]:
    print("   only theirs:", x)
# ref bases vs v5
v5 = dict(fasta_iter(V5, keep={e[0] for e in kept}))
okr = sum(1 for e in kept if e[2] != "INS" and v5[e[0]][e[1]:e[1] + e[3]] == e[4])
print("DEL/SNV v5 bases match the genome:", okr, "of", sum(1 for e in kept if e[2] != "INS"))
