#!/usr/bin/env python3
"""Test F2: both chain files tested with pyliftover (independent implementation) against an expectation built from the
corrections VCF, on random positions over all 42 sequences plus edge positions (both sides of every 50th insertion,
sequence ends). Also: is the lifted base identical (v5 base == v5c base, except corrected SNV positions)?
Usage (own venv python): f2_chain.py <v5.fa> <v5c.fa.gz> <vcf.gz> <v5_to_v5c.chain.gz> <v5c_to_v5.chain.gz> <n_random>
"""
import bisect
import collections
import gzip
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter  # noqa: E402
from pyliftover import LiftOver  # noqa: E402

V5, V5C, VCF, CF, CB, NR = sys.argv[1:7]
NR = int(NR)
random.seed(12345)
ins = collections.defaultdict(list)
snv = collections.defaultdict(set)
for line in gzip.open(VCF, "rt"):
    if line[0] == "#":
        continue
    f = line.split("\t")
    c, pos, ref, alt = f[0], int(f[1]), f[3], f[4]
    if len(ref) == len(alt):
        snv[c].add(pos - 1)
    else:
        slot, n = (0, len(alt) - 1) if (pos == 1 and not alt.startswith(ref)) else (pos, len(alt) - 1)
        ins[c].append((slot, n))
for c in ins:
    ins[c].sort()
lf, lb = LiftOver(CF), LiftOver(CB)
stat = collections.Counter()
bad = []
it5c = fasta_iter(V5C)
lens = {}
seqs5 = list(fasta_iter(V5))
total = sum(len(s) for _, s in seqs5)
for name, s5 in seqs5:
    n5c, s5c = next(it5c)
    assert n5c == name
    all_n = set(s5c) == {"N"}
    sl = [x[0] for x in ins[name]]
    cum = [0]
    for _, n in ins[name]:
        cum.append(cum[-1] + n)
    # expected forward map of base x
    fwd = lambda x: x + cum[bisect.bisect_right(sl, x)]
    # inserted blocks in v5c coordinates
    blk = [sl[i] + cum[i] for i in range(len(sl))]
    def back(y):
        k = bisect.bisect_right(blk, y) - 1
        if k >= 0 and y < blk[k] + ins[name][k][1]:
            return None
        return y - cum[k + 1] if k >= 0 else y
    n_here = max(200, int(NR * len(s5) / total))
    pts = [random.randrange(len(s5)) for _ in range(n_here)] + [0, len(s5) - 1]
    for i in range(0, len(sl), 50):          # both sides of every 50th insertion slot
        for d in (-2, -1, 0, 1):
            x = sl[i] + d
            if 0 <= x < len(s5):
                pts.append(x)
    for x in pts:
        r = lf.convert_coordinate(name, x)
        stat["fwd_tested"] += 1
        if not r:
            stat["fwd_unmapped"] += 1
            bad.append(("fwd unmapped", name, x))
            continue
        c2, y = r[0][0], r[0][1]
        if c2 != name or y != fwd(x) or r[0][2] != "+":
            stat["fwd_wrong"] += 1
            bad.append(("fwd wrong", name, x, r[0], fwd(x)))
            continue
        stat["fwd_ok"] += 1
        if x in snv[name]:
            stat["fwd_base_at_corrected_snv"] += 1
        elif all_n:
            stat["fwd_masked_contig"] += 1
        else:
            stat["fwd_base_equal"] += s5[x] == s5c[y]
            stat["fwd_base_diff"] += s5[x] != s5c[y]
    n_here_c = max(200, int(NR * len(s5c) / total))
    ptsc = [random.randrange(len(s5c)) for _ in range(n_here_c)] + [0, len(s5c) - 1]
    for i in range(0, len(sl), 50):          # inside and at both ends of every 50th inserted block
        for d in (-1, 0, ins[name][i][1] - 1, ins[name][i][1]):
            y = blk[i] + d
            if 0 <= y < len(s5c):
                ptsc.append(y)
    for y in ptsc:
        r = lb.convert_coordinate(name, y)
        e = back(y)
        stat["bwd_tested"] += 1
        if e is None:
            stat["bwd_inserted_base"] += 1
            if r:
                stat["bwd_inserted_base_but_mapped"] += 1
                bad.append(("bwd inserted base mapped", name, y, r[0]))
            continue
        if not r:
            stat["bwd_unmapped_wrongly"] += 1
            bad.append(("bwd unmapped", name, y, e))
            continue
        if r[0][0] != name or r[0][1] != e:
            stat["bwd_wrong"] += 1
            bad.append(("bwd wrong", name, y, r[0], e))
        else:
            stat["bwd_ok"] += 1
for k in sorted(stat):
    print(f"{k}: {stat[k]}")
print("problems:", len(bad))
for b in bad[:20]:
    print("  ", b)
