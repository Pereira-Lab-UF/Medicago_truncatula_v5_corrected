#!/usr/bin/env python3
"""v5c step 1b (release 2): candidate differences outside the strict blocks of the first alignment.

After the first round of corrections and the masking of the redundant contigs, v6 was aligned again to the corrected
genome (run_v5c.sh, validation step of release 1). Sequence that was ambiguous or too divergent in the first alignment
(for example the chromosome copy of a masked contig, which carries many errors) is now aligned uniquely.
This step lists every difference in the primary, MAPQ-60 alignments of that second alignment with divergence < MAXDE
(default 0.02) over sequence covered by exactly one such alignment, maps it back to the published v5 coordinates, and
keeps those that are not within NEAR bp (default 60) of a difference of the first round. These candidates are never
corrected by rule: only where independent reads decide for the v6 allele (C2_select.py).

Usage: C1b_extended_candidates.py <v6_to_v5c_r1.paf> <insertions_r1.tsv> <events_round1.tsv> <v5.fa> <masked.bed> <out.tsv> [MAXDE] [NEAR]
Output columns as events.tsv (C1), plus de (divergence of the alignment block).
"""
import bisect
import collections
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import Mapper, read_fasta  # noqa: E402

PAF, INS, EV1, V5, BED, OUT = sys.argv[1:7]
MAXDE = float(sys.argv[7]) if len(sys.argv) > 7 else 0.02
NEAR = int(sys.argv[8]) if len(sys.argv) > 8 else 60
ORG = ("MtrunA17CP", "MtrunA17MT")
masked = {l.split("\t")[0] for l in open(BED)}
m = Mapper(INS)
tok = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[+\-][a-z]+|~[a-z]{2}[0-9]+[a-z]{2})")
blocks, spans = [], collections.defaultdict(list)
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    tags = {x[:2]: x[5:] for x in f[12:]}
    if tags.get("tp") != "P" or int(f[11]) != 60 or float(tags["de"]) >= MAXDE or f[5] in ORG or f[5] in masked:
        continue
    qn, off = f[0].rsplit(":", 1)
    blocks.append((f[5], int(f[7]), int(f[8]), tags["cs"], qn, int(f[2]) + int(off), int(f[3]) + int(off), f[4], float(tags["de"])))
    spans[f[5]].append((int(f[7]), int(f[8])))


def depth2(iv):
    ev = sorted([(s, 1) for s, e in iv] + [(e, -1) for s, e in iv])
    d, out, start = 0, [], None
    for p, x in ev:
        d += x
        if d >= 2 and start is None:
            start = p
        elif d < 2 and start is not None:
            out.append((start, p))
            start = None
    return out


dup = {t: depth2(iv) for t, iv in spans.items()}
dstart = {t: [s for s, e in v] for t, v in dup.items()}


def in_dup(t, p):
    v = dup.get(t, [])
    i = bisect.bisect_right(dstart.get(t, []), p) - 1
    return i >= 0 and v[i][0] <= p < v[i][1]


old = collections.defaultdict(list)          # spans of the first-round differences (a deletion covers its bases)
for line in open(EV1):
    f = line.split("\t")
    if f[0] != "tname":
        old[f[0]].append((int(f[1]), int(f[1]) + (int(f[3]) if f[2] == "DEL" else 1)))
omax = {}
for t in old:
    old[t].sort()
    omax[t] = max(e - s for s, e in old[t])
ostart = {t: [s for s, e in v] for t, v in old.items()}


def near_old(t, a, b):
    """is [a, b) within NEAR bp of the span of a first-round difference?"""
    v = old.get(t, [])
    i = bisect.bisect_left(ostart.get(t, []), a - NEAR - omax.get(t, 0))
    while i < len(v) and v[i][0] < b + NEAR:
        if v[i][1] > a - NEAR:
            return True
        i += 1
    return False

G = read_fasta(V5)
up = {}
stats = collections.Counter()
rows = []
for tn, ts, te, cs, qn, qs, qe, strand, de in blocks:
    if tn not in up:
        up = {tn: G[tn].upper()}
    s5 = up[tn]
    t = ts
    q = qs if strand == "+" else qe
    for x in tok.findall(cs):
        op, v = x[0], x[1:]
        ev = None
        if op == ":":
            n = int(v)
            t += n
            q = q + n if strand == "+" else q - n
            continue
        if op == "*":
            ev = (t, "SNV", 1, v[0].upper(), v[1].upper(), q if strand == "+" else q - 1)
            t += 1
            q = q + 1 if strand == "+" else q - 1
        elif op == "+":
            n = len(v)
            ev = (t, "INS", n, "", v.upper(), q if strand == "+" else q - n)
            q = q + n if strand == "+" else q - n
        elif op == "-":
            ev = (t, "DEL", len(v), v.upper(), "", q)
            t += len(v)
        if ev is None:
            continue
        y, typ, n, ref, alt, qp = ev
        if in_dup(tn, y):
            stats["skipped: covered by two alignments"] += 1
            continue
        # back to published v5 coordinates (release-1 insertions only): a position inside an inserted block has none
        p5 = m.back(tn, y, "start")
        if m.point(tn, p5) != y:
            stats["skipped: touches a base inserted in release 1"] += 1
            continue
        if typ == "SNV" and s5[p5] != ref or typ == "DEL" and s5[p5:p5 + n] != ref:
            stats["skipped: v5 bases differ (next to a release-1 correction)"] += 1
            continue
        if near_old(tn, p5, p5 + (n if typ == "DEL" else 1)):
            stats["skipped: within %d bp of a first-round difference" % NEAR] += 1
            continue
        rows.append((tn, p5, typ, n, ref, alt, qn, qp, strand, de))
        stats[f"candidate {typ}" + (" >= 50 bp" if n >= 50 else "")] += 1
    assert t == te


def period(s):
    for k in range(1, len(s) + 1):
        if len(s) % k == 0 and s[:k] * (len(s) // k) == s:
            return s[:k]


def run_at(seq, p, b):
    l = 0
    while p - 1 - l >= 0 and seq[p - 1 - l] == b:
        l += 1
    r = 0
    while p + r < len(seq) and seq[p + r] == b:
        r += 1
    return l + r


def str_copies(seq, p, unit, maxc=200):
    k, best = len(unit), 0
    for ph in range(k):
        u = unit[ph:] + unit[:ph]
        r, i = 0, p
        while seq[i:i + k] == u and r < maxc:
            r += 1
            i += k
        l, i = 0, p
        while i - k >= 0 and seq[i - k:i] == u and l < maxc:
            l += 1
            i -= k
        best = max(best, r + l)
    return best


up = {}
with open(OUT, "w") as fo:
    fo.write("tname\ttpos\ttype\tlen\tref\talt\thp\tstr_copies\tunit\tv6_seq\tv6_pos\tv6_strand\torganelle_like\tde\n")
    for tn, p, typ, n, ref, alt, qn, qp, strand, de in sorted(set(rows)):
        if tn not in up:
            up = {tn: G[tn].upper()}
        s5 = up[tn]
        if typ == "SNV":
            hp, cp, u = 0, 0, ""
        else:
            s = alt if typ == "INS" else ref
            u = period(s)
            hp = run_at(s5, p, s[0]) if (len(u) == 1 and n < 50) else 0
            cp = str_copies(s5, p, u) if n < 50 else 0
        fo.write("\t".join(map(str, [tn, p, typ, n, ref, alt, hp, cp, u, qn, qp, strand, "False", de])) + "\n")
for k, v in sorted(stats.items()):
    print(f"{v:8d}  {k}")
