#!/usr/bin/env python3
"""review-seq step 4b: the three chain files, with an own chain parser, tested against the genomes and against an
own coordinate map built from snvs.tsv/edits.tsv (v5 <-> v5c2) and from release-1 insertions.tsv (release 1 <-> v5).
Usage: s4_chain.py <DATA> [n_random=300000]"""
import bisect
import random
import sys
from collections import Counter, defaultdict

DATA = sys.argv[1]
NRAND = int(sys.argv[2]) if len(sys.argv) > 2 else 300000
O = DATA + "/v5c2"
random.seed(7)


def fasta(path):
    seqs, order, name, parts = {}, [], None, []
    with open(path, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                if name is not None:
                    seqs[name] = b"".join(parts).upper()
                name, parts = line[1:].split()[0].decode(), []
                order.append(name)
            else:
                parts.append(line.rstrip())
    seqs[name] = b"".join(parts).upper()
    return seqs, order


def read_chain(path):
    """-> {tName: dict(tsize, qname, qsize, blocks=[(t, q, size)], tstart, tend, qstart, qend)} ; own parser"""
    chains, problems = {}, Counter()
    cur = None
    for line in open(path):
        line = line.strip()
        if not line:
            cur = None
            continue
        f = line.split()
        if f[0] == "chain":
            assert len(f) == 13, line
            _, score, tn, tsize, tstr, ts, te, qn, qsize, qstr, qs, qe, cid = f
            if tstr != "+" or qstr != "+":
                problems["strand not +"] += 1
            if tn in chains:
                problems["several chains for one sequence"] += 1
            cur = dict(tsize=int(tsize), qname=qn, qsize=int(qsize), blocks=[], tstart=int(ts), tend=int(te), qstart=int(qs),
                       qend=int(qe), t=int(ts), q=int(qs), closed=False, score=int(score), id=cid)
            chains[tn] = cur
            continue
        assert cur is not None and not cur["closed"], line
        nums = [int(x) for x in f]
        cur["blocks"].append((cur["t"], cur["q"], nums[0]))
        cur["t"] += nums[0]
        cur["q"] += nums[0]
        if len(nums) == 3:
            if nums[1] < 0 or nums[2] < 0:
                problems["negative gap"] += 1
            if nums[1] == 0 and nums[2] == 0:
                problems["zero gap"] += 1
            cur["t"] += nums[1]
            cur["q"] += nums[2]
        elif len(nums) == 1:
            cur["closed"] = True
        else:
            problems["bad line"] += 1
        if nums[0] <= 0:
            problems["block size <= 0"] += 1
    for tn, c in chains.items():
        if not c["closed"]:
            problems["chain not closed"] += 1
        if c["t"] != c["tend"] or c["q"] != c["qend"]:
            problems["blocks do not end at tEnd/qEnd"] += 1
        c["starts"] = [b[0] for b in c["blocks"]]
    return chains, problems


def lift(c, t):
    i = bisect.bisect_right(c["starts"], t) - 1
    if i < 0:
        return None
    bt, bq, n = c["blocks"][i]
    return bq + (t - bt) if t < bt + n else None


def tsv(path):
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(h, line.rstrip("\n").split("\t")))


v5, order = fasta(DATA + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta")
new, _ = fasta(O + "/MtrunA17r5.0c2.genome.fa")
masked = {l.split("\t")[0] for l in open(O + "/masked_regions.bed")}

# own map v5 -> v5c2 from edits.tsv (verified in s4_genome.py to rebuild the genome)
edits = defaultdict(list)
for r in tsv(O + "/edits.tsv"):
    edits[r["tname"]].append((int(r["left"]), 0 if r["kind"] == "I" else 1, int(r["len"])))
snv = defaultdict(dict)
for r in tsv(O + "/snvs.tsv"):
    snv[r["tname"]][int(r["pos0"])] = r["alt"]
myblocks = {}
for n in order:
    bl, c5, cn = [], 0, 0
    for left, k, ln in sorted(edits.get(n, [])):
        if left > c5:
            bl.append((c5, cn, left - c5))
            cn += left - c5
            c5 = left
        if k == 0:
            cn += ln
        else:
            c5 += ln
    if len(v5[n]) > c5:
        bl.append((c5, cn, len(v5[n]) - c5))
    assert bl[-1][1] + bl[-1][2] == len(new[n]), n
    myblocks[n] = bl
mystart5 = {n: [b[0] for b in bl] for n, bl in myblocks.items()}
mystartN = {n: [b[1] for b in bl] for n, bl in myblocks.items()}


def my_fw(n, t):
    i = bisect.bisect_right(mystart5[n], t) - 1
    b5, bn, size = myblocks[n][i]
    return bn + (t - b5) if t < b5 + size else None


def my_bw(n, q):
    i = bisect.bisect_right(mystartN[n], q) - 1
    b5, bn, size = myblocks[n][i]
    return b5 + (q - bn) if q < bn + size else None


def positions(n, L, near, k):
    pts = set()
    for p in near:
        for d in (-2, -1, 0, 1, 2):
            if 0 <= p + d < L:
                pts.add(p + d)
    pts.update((0, 1, L - 2, L - 1))
    for _ in range(k):
        pts.add(random.randrange(L))
    return sorted(pts)


tot5 = sum(len(v5[n]) for n in order)
for label, path, src, dst, fn, startsrc in (("v5_to_v5c2", O + "/v5_to_v5c2.chain", v5, new, my_fw, 0),
                                            ("v5c2_to_v5", O + "/v5c2_to_v5.chain", new, v5, my_bw, 1)):
    ch, prob = read_chain(path)
    st = Counter()
    st["chains"] = len(ch)
    for n in order:
        c = ch.get(n)
        if c is None:
            st["sequence without chain"] += 1
            continue
        if c["tsize"] != len(src[n]) or c["qsize"] != len(dst[n]) or c["qname"] != n:
            st["header sizes/names wrong"] += 1
        if (c["tstart"], c["tend"], c["qstart"], c["qend"]) != (0, len(src[n]), 0, len(dst[n])):
            st["chain does not span the whole sequence"] += 1
        near = []
        for b5, bn, size in myblocks[n]:
            x = (b5, bn)[startsrc]
            near += [x, x + size]
        for t in positions(n, len(src[n]), near, int(NRAND * len(src[n]) / tot5) + 1):
            st["positions tested"] += 1
            q = lift(c, t)
            want = fn(n, t)
            if n in masked:
                want = t
            if q != want:
                st["CHAIN DISAGREES with own map"] += 1
                continue
            if q is None:
                st["no image (deleted / inserted base): agrees"] += 1
                continue
            a, b = src[n][t:t + 1], dst[n][q:q + 1]
            p5 = t if startsrc == 0 else q
            if n in masked:
                st["masked sequence: identity map"] += 1
            elif a == b:
                st["base identical"] += 1
                if p5 in snv[n]:
                    st["SNV position but identical base?"] += 1
            elif p5 in snv[n] and new[n][(q if startsrc == 0 else t):(q if startsrc == 0 else t) + 1] == snv[n][p5].encode():
                st["base differs at a listed single-base correction"] += 1
            else:
                st["BASE DIFFERS unexpectedly"] += 1
    print(f"== {label}: parser problems {dict(prob)}")
    for k, v in st.items():
        print(f"   {v:9d}  {k}")
    nb = sum(len(c["blocks"]) for c in ch.values())
    print("   blocks:", nb, "| own blocks:", sum(len(b) for n, b in myblocks.items() if n not in masked) + len(masked))

# ---------------------------------------------------------------- release 1 -> release 2
r1, order1 = fasta(DATA + "/v5c/MtrunA17r5.0c.genome.fa")
print("== v5c_release1_to_v5c2: release-1 sequences", len(order1), "same names/order as v5:", order1 == order)
ins1 = defaultdict(list)
for r in tsv(DATA + "/v5c/insertions.tsv"):
    ins1[r["tname"]].append((int(r["slot_left"]), int(r["len"]), r["seq"]))
ch, prob = read_chain(O + "/v5c_release1_to_v5c2.chain")
st = Counter()
st["chains"] = len(ch)
tot1 = sum(len(r1[n]) for n in order1)
for n in order1:
    # own blocks v5 <-> release 1, verified against the release-1 sequence
    bl, c5, cn, insb = [], 0, 0, []
    for left, ln, seq in sorted(ins1.get(n, [])):
        if left > c5:
            bl.append((c5, cn, left - c5))
            cn += left - c5
            c5 = left
        insb.append((cn, ln))
        if n not in masked and r1[n][cn:cn + ln] != seq.encode():
            st["release-1 insertion not found at its place in the release-1 genome"] += 1
        cn += ln
    if len(v5[n]) > c5:
        bl.append((c5, cn, len(v5[n]) - c5))
    if bl[-1][1] + bl[-1][2] != len(r1[n]):
        st["release-1 length != v5 + insertions"] += 1
    s1 = [b[1] for b in bl]
    c = ch.get(n)
    if c is None:
        st["sequence without chain"] += 1
        continue
    if c["tsize"] != len(r1[n]) or c["qsize"] != len(new[n]) or c["qname"] != n:
        st["header sizes/names wrong"] += 1
    near = [b[1] for b in bl] + [b[1] + b[2] for b in bl]
    for b5, bn, size in myblocks[n]:           # release-2 edit boundaries, in release-1 coordinates
        for x in (b5, b5 + size - 1):
            i = bisect.bisect_right([b[0] for b in bl], x) - 1 if False else None
    v5starts = [b[0] for b in bl]
    for b5, bn, size in myblocks[n]:
        for x in (b5, b5 + size - 1):
            i = bisect.bisect_right(v5starts, x) - 1
            if i >= 0 and x < bl[i][0] + bl[i][2]:
                near.append(bl[i][1] + x - bl[i][0])
    prev_q = -1
    for t in positions(n, len(r1[n]), near, int(NRAND * len(r1[n]) / tot1) + 1):
        st["positions tested"] += 1
        q = lift(c, t)
        if n in masked:
            st["masked sequence: identity map" if q == t else "MASKED: not identity"] += 1
            continue
        i = bisect.bisect_right(s1, t) - 1
        p5 = bl[i][0] + (t - bl[i][1]) if (i >= 0 and t < bl[i][1] + bl[i][2]) else None      # v5 coordinate of the release-1 base
        want = my_fw(n, p5) if p5 is not None else None
        if q is not None and q <= prev_q:
            st["NOT MONOTONIC"] += 1
        if q is not None:
            prev_q = q
        if p5 is not None:
            if q != want:
                st["CHAIN DISAGREES with release1 -> v5 -> v5c2"] += 1
            elif q is None:
                st["v5 base deleted in release 2: no image, agrees"] += 1
            elif r1[n][t:t + 1] == new[n][q:q + 1]:
                st["v5-anchored base: same position, identical base"] += 1
            else:
                st["v5-anchored base: same position, base differs (single-base correction in one release)"] += 1
                # must be explained: release 2 SNV here, or release 1 changed the base
                if not (p5 in snv[n] or r1[n][t:t + 1] != v5[n][p5:p5 + 1]):
                    st["  ...UNEXPLAINED base difference"] += 1
        else:
            # base inserted in release 1 (no v5 coordinate)
            if q is None:
                st["release-1 inserted base without image"] += 1
            else:
                inserted_in_new = my_bw(n, q) is None
                if r1[n][t:t + 1] == new[n][q:q + 1] and inserted_in_new:
                    st["release-1 inserted base mapped to an identical inserted base of release 2"] += 1
                else:
                    st["RELEASE-1 INSERTED BASE MAPPED WRONGLY"] += 1
print(f"   parser problems {dict(prob)}")
for k, v in st.items():
    print(f"   {v:9d}  {k}")
print("   blocks:", sum(len(c["blocks"]) for c in ch.values()))
