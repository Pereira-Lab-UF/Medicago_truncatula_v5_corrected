#!/usr/bin/env python3
"""v5c step 3c (release 2): chain file from release-1 coordinates (MtrunA17r5.0c of 2026-10-22) to release-2
coordinates, for results that were produced on release 1.

Both releases are the published v5 plus a list of insertions (release 1) or insertions and deletions (release 2), so the
two coordinate systems are joined through v5: every v5 block that is uninterrupted in both releases becomes one aligned
block. Inserted bases have no v5 coordinate; where both releases carry the same inserted bases the neighbouring blocks
are joined, so the block also covers them. Every block is checked against the two genomes (bases may differ only at
single-base corrections, which differ between the releases).

Usage: C3c_release1_chain.py <insertions_release1.tsv> <edits_release2.tsv> <release1.fa> <release2.fa> <out.chain>
"""
import collections
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import EditMap, read_fasta  # noqa: E402

INS1, ED2, FA1, FA2, OUT = sys.argv[1:6]
g1, g2 = read_fasta(FA1), read_fasta(FA2)
ins = collections.defaultdict(list)
for r in csv.DictReader(open(INS1), delimiter="\t"):
    ins[r["tname"]].append((int(r["slot_left"]), int(r["len"])))
m2 = EditMap(ED2)


def blocks1(t, L5):
    """aligned blocks (v5 start, release-1 start, size) of sequence t"""
    out, c5, cn = [], 0, 0
    for left, n in sorted(ins.get(t, [])):
        if left > c5:
            out.append((c5, cn, left - c5))
            cn += left - c5
            c5 = left
        cn += n
    if L5 > c5:
        out.append((c5, cn, L5 - c5))
    return out


stats = collections.Counter()
with open(OUT, "w") as fo:
    cid = 0
    for t in g1:
        s1, s2 = g1[t], g2[t]
        if set(s1[:1000]) == {"N"} and set(s2[:1000]) == {"N"}:          # masked in both: identical coordinates
            cid += 1
            fo.write(f"chain {len(s1)} {t} {len(s1)} + 0 {len(s1)} {t} {len(s2)} + 0 {len(s2)} {cid}\n{len(s1)}\n\n")
            continue
        # v5 length = release-1 length minus its insertions
        L5 = len(s1) - sum(n for _, n in ins.get(t, []))
        b1, b2 = blocks1(t, L5), m2.chain_blocks(t, L5)
        i = j = 0
        raw = []
        while i < len(b1) and j < len(b2):
            a = max(b1[i][0], b2[j][0])
            b = min(b1[i][0] + b1[i][2], b2[j][0] + b2[j][2])
            if b > a:
                raw.append((b1[i][1] + a - b1[i][0], b2[j][1] + a - b2[j][0], b - a))
            if b1[i][0] + b1[i][2] <= b2[j][0] + b2[j][2]:
                i += 1
            else:
                j += 1
        merged = []
        for x1, x2, n in raw:
            if merged:
                p1, p2, pn = merged[-1]
                d1, d2 = x1 - (p1 + pn), x2 - (p2 + pn)
                if d1 == d2 and s1[p1 + pn:x1].upper() == s2[p2 + pn:x2].upper():     # the same inserted bases in both releases
                    merged[-1] = (p1, p2, pn + d1 + n)
                    stats["insertions shared by both releases (inside a block)"] += 1 if d1 else 0
                    continue
            merged.append((x1, x2, n))
        for x1, x2, n in merged:
            a, b = s1[x1:x1 + n].upper(), s2[x2:x2 + n].upper()
            assert len(a) == len(b) == n, (t, x1, x2, n)
            if a != b:
                stats["bases that differ inside blocks (single-base corrections)"] += sum(p != q for p, q in zip(a, b))
            stats["aligned bases"] += n
        stats["blocks"] += len(merged)
        cid += 1
        t0, q0 = merged[0][0], merged[0][1]
        t1, q1 = merged[-1][0] + merged[-1][2], merged[-1][1] + merged[-1][2]
        fo.write(f"chain {sum(x[2] for x in merged)} {t} {len(s1)} + {t0} {t1} {t} {len(s2)} + {q0} {q1} {cid}\n")
        for k, (x1, x2, n) in enumerate(merged):
            if k == len(merged) - 1:
                fo.write(f"{n}\n\n")
            else:
                fo.write(f"{n}\t{merged[k + 1][0] - (x1 + n)}\t{merged[k + 1][1] - (x2 + n)}\n")
for k, v in sorted(stats.items()):
    print(f"{v:12d} {k}")
