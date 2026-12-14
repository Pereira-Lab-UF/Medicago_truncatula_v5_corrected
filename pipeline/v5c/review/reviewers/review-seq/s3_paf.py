#!/usr/bin/env python3
"""review-seq step 3: differences that remain between v6 and a corrected genome, from a minimap2 PAF with cs tags.
Own cs parser and own coordinate map (edits.tsv of that genome). Writes
  <out>.diffs.tsv   seq, g_start, g_end (genome coordinates of the corrected genome; insertion: g_start == g_end),
                    v5_start, v5_end (published-v5 coordinates; inserted bases snap to the slot), kind, len, mapq, de, primary, strand
  <out>.cov.tsv     seq, g_start, g_end, v5_start, v5_end, mapq, de, primary   (every alignment)
Usage: s3_paf.py <paf> <edits.tsv> <masked.bed> <out_prefix>"""
import bisect
import re
import sys
from collections import defaultdict

PAF, EDITS, BED, OUT = sys.argv[1:5]
masked = {l.split("\t")[0] for l in open(BED)}
ed = defaultdict(list)
with open(EDITS) as fh:
    h = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        r = dict(zip(h, line.rstrip("\n").split("\t")))
        ed[r["tname"]].append((int(r["left"]), 0 if r["kind"] == "I" else 1, int(r["len"])))
blocks, bstart = {}, {}
for n, es in ed.items():
    bl, c5, cn = [], 0, 0
    for left, k, ln in sorted(es):
        if left > c5:
            bl.append((c5, cn, left - c5))
            cn += left - c5
            c5 = left
        if k == 0:
            cn += ln
        else:
            c5 += ln
    bl.append((c5, cn, 10 ** 12))
    blocks[n] = bl
    bstart[n] = [b[1] for b in bl]


def to_v5(n, y):
    """corrected-genome position -> v5 position; an inserted base maps to the v5 base after the insertion (its slot)"""
    if n not in blocks:
        return y
    i = bisect.bisect_right(bstart[n], y) - 1
    if i < 0:
        return blocks[n][0][0]
    b5, bn, size = blocks[n][i]
    if y < bn + size:
        return b5 + (y - bn)
    return blocks[n][i + 1][0]


cs_re = re.compile(r":(\d+)|\*([a-z])([a-z])|\+([a-z]+)|-([a-z]+)|~([a-z]{2})(\d+)([a-z]{2})")
fd = open(OUT + ".diffs.tsv", "w")
fc = open(OUT + ".cov.tsv", "w")
fd.write("seq\tg_start\tg_end\tv5_start\tv5_end\tkind\tlen\tmapq\tde\tprimary\tstrand\n")
fc.write("seq\tg_start\tg_end\tv5_start\tv5_end\tmapq\tde\tprimary\n")
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    t = f[5]
    tags = {}
    for x in f[12:]:
        a, b, c = x.split(":", 2)
        tags[a] = c
    mapq, de, prim = int(f[11]), float(tags["de"]), tags.get("tp", "")
    ts, te = int(f[7]), int(f[8])
    fc.write(f"{t}\t{ts}\t{te}\t{to_v5(t, ts)}\t{to_v5(t, te - 1) + 1}\t{mapq}\t{de}\t{prim}\n")
    if t in masked or t in ("MtrunA17CP", "MtrunA17MT"):
        continue
    p = ts
    consumed = 0
    cs = tags["cs"]
    for m in cs_re.finditer(cs):
        consumed += m.end() - m.start()
        if m.group(1) is not None:
            p += int(m.group(1))
        elif m.group(2) is not None:
            fd.write(f"{t}\t{p}\t{p + 1}\t{to_v5(t, p)}\t{to_v5(t, p) + 1}\tSNV\t1\t{mapq}\t{de}\t{prim}\t{f[4]}\n")
            p += 1
        elif m.group(4) is not None:
            n = len(m.group(4))
            v = to_v5(t, p)
            fd.write(f"{t}\t{p}\t{p}\t{v}\t{v}\tINS\t{n}\t{mapq}\t{de}\t{prim}\t{f[4]}\n")
        elif m.group(5) is not None:
            n = len(m.group(5))
            fd.write(f"{t}\t{p}\t{p + n}\t{to_v5(t, p)}\t{to_v5(t, p + n - 1) + 1}\tDEL\t{n}\t{mapq}\t{de}\t{prim}\t{f[4]}\n")
            p += n
        else:
            p += int(m.group(7))
    assert consumed == len(cs), (f[0], t, ts)
    assert p == te, (f[0], t, p, te)
fd.close()
fc.close()
