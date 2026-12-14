"""Delivered chain files: structural validity and agreement with an own v5->v5c map built from the VCF."""
import gzip, collections, bisect, random
import pysam
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
v5 = pysam.FastaFile("ref/v5.fa"); v5c = pysam.FastaFile("ref/v5c.fa")
L5 = dict(zip(v5.references, v5.lengths)); L5c = dict(zip(v5c.references, v5c.lengths))
ins = collections.defaultdict(list)
for l in gzip.open(B + "/evidence/corrections_v5_coordinates.vcf.gz", "rt"):
    if l[0] == "#": continue
    c, pos, _, ref, alt = l.split("\t")[:5]
    if len(alt) > len(ref): ins[c].append((int(pos), len(alt) - 1))
for c in ins: ins[c].sort()
def point(c, x):
    v = ins.get(c, []); i = bisect.bisect_right(v, (x, 10**9))
    return x + sum(n for _, n in v[:i])
def chains(p):
    out = {}
    for blk in gzip.open(p, "rt").read().strip().split("\n\n"):
        L = blk.strip().split("\n"); h = L[0].split()
        out[h[2]] = (h, [list(map(int, l.split())) for l in L[1:]])
    return out
res = collections.Counter()
for name, (src, dst, L_t, L_q) in {"fw": ("MtrunA17r5.0_to_MtrunA17r5.0c.chain.gz", None, L5, L5c),
                                   "bw": ("MtrunA17r5.0c_to_MtrunA17r5.0.chain.gz", None, L5c, L5)}.items():
    ch = chains(B + "/genome/" + src)
    res[(name, "chains", len(ch))] += 1
    for c, (h, rows) in ch.items():
        tsize, ts, te, qsize, qs, qe = int(h[3]), int(h[5]), int(h[6]), int(h[8]), int(h[10]), int(h[11])
        t, q = ts, qs
        for r in rows:
            t += r[0]; q += r[0]
            if len(r) == 3: t += r[1]; q += r[2]
        ok = t == te and q == qe and tsize == L_t[c] and qsize == L_q[c] and h[7] == c
        res[(name, "valid", ok)] += 1
        # sample positions: around every insertion and random
        if name == "fw":
            m = {}; t, q = ts, qs; pts = set(random.Random(1).sample(range(L5[c]), min(2000, L5[c])))
            for p, n in ins.get(c, []): pts |= {p - 2, p - 1, p, p + 1}
            pts = sorted(x for x in pts if 0 <= x < L5[c])
            # walk chain
            blocks = []; t, q = ts, qs
            for r in rows:
                blocks.append((t, q, r[0])); t += r[0]; q += r[0]
                if len(r) == 3: t += r[1]; q += r[2]
            starts = [b[0] for b in blocks]
            bad = 0
            for x in pts:
                i = bisect.bisect_right(starts, x) - 1
                bt, bq, sz = blocks[i]
                y = bq + (x - bt) if bt <= x < bt + sz else None
                if y != point(c, x): bad += 1
            res[(name, "positions checked", "mismatching")] += bad
            res[(name, "positions checked")] += len(pts)
print(dict(res))
