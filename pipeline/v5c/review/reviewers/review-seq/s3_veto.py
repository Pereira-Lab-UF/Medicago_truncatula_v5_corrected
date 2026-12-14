#!/usr/bin/env python3
"""review-seq step 3: corrected sites at which v6 still differs from the corrected genome, by rule.
Usage: s3_veto.py <DATA> <decisions.tsv> <diffs prefix> <out.tsv> [<veto file to compare with>]
Criteria reported per corrected difference:
  w3      a remaining difference whose v5 start position lies within 3 bp of the alignment position (the pipeline's rule)
  span3   a remaining difference whose v5 span comes within 3 bp of the span of the corrected difference
  range   a remaining difference within the equivalent-placement range of the corrected difference (+-3 bp)
  w10, w20, w50  as w3 with wider windows (span based)
  covered: number of primary MAPQ-60 de<0.02 alignments covering the site"""
import bisect
import sys
from collections import Counter, defaultdict

DATA, DEC, PRE, OUT = sys.argv[1:5]
VETO = sys.argv[5] if len(sys.argv) > 5 else ""


def tsv(path):
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(h, line.rstrip("\n").split("\t")))


def fasta(path):
    seqs, name, parts = {}, None, []
    with open(path, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                if name is not None:
                    seqs[name] = b"".join(parts).upper()
                name, parts = line[1:].split()[0].decode(), []
            else:
                parts.append(line.rstrip())
    seqs[name] = b"".join(parts).upper()
    return seqs


v5 = fasta(DATA + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta")
rem = defaultdict(list)
for r in tsv(PRE + ".diffs.tsv"):
    if r["primary"] == "P" and r["mapq"] == "60" and float(r["de"]) < 0.02:
        rem[r["seq"]].append((int(r["v5_start"]), int(r["v5_end"]), r["kind"], int(r["len"])))
for t in rem:
    rem[t].sort()
starts = {t: [x[0] for x in v] for t, v in rem.items()}
maxspan = {t: max(x[1] - x[0] for x in v) for t, v in rem.items()}
cov = defaultdict(list)
for r in tsv(PRE + ".cov.tsv"):
    if r["primary"] == "P" and r["mapq"] == "60" and float(r["de"]) < 0.02:
        cov[r["seq"]].append((int(r["v5_start"]), int(r["v5_end"])))
covany = defaultdict(list)
for r in tsv(PRE + ".cov.tsv"):
    covany[r["seq"]].append((int(r["v5_start"]), int(r["v5_end"]), int(r["mapq"]), r["primary"]))
for t in cov:
    cov[t].sort()
cstarts = {t: [x[0] for x in v] for t, v in cov.items()}
cmax = {t: max(e - s for s, e in v) for t, v in cov.items()}


def ncover(t, p):
    v = cov.get(t, [])
    i = bisect.bisect_left(cstarts.get(t, []), p - cmax.get(t, 0))
    n = 0
    while i < len(v) and v[i][0] <= p:
        if v[i][1] > p:
            n += 1
        i += 1
    return n


def near(t, a, b, w):
    """remaining differences whose span [s, e] comes within w of [a, b] (closed intervals in v5 coordinates)"""
    v = rem.get(t, [])
    i = bisect.bisect_left(starts.get(t, []), a - w - maxspan.get(t, 0))
    out = []
    while i < len(v) and v[i][0] <= b + w:
        s, e = v[i][0], max(v[i][1] - 1, v[i][0])
        if e >= a - w:
            out.append(v[i])
        i += 1
    return out


def w3_pipeline(t, p):
    lst = starts.get(t, [])
    i = bisect.bisect_left(lst, p - 3)
    return rem[t][i] if i < len(lst) and lst[i] <= p + 3 else None


def rule(r):
    if r["evidence"] == "reads":
        if r["reason"].startswith("v6 haplotype present"):
            return "R2"
        if r["reason"].startswith("v5 haplotype absent"):
            return "R3"
        return "R"
    return {"Mt4.0": "M", "class rule": "C"}[r["evidence"]]


rows = [r for r in tsv(DEC) if r["decision"] == "corrected"]
tot = Counter()
hit = defaultdict(Counter)
out = open(OUT, "w")
out.write("v5_seq\tv5_pos_1based\ttype\tlen\tcluster\trule\tcovered\tw3\tspan3\trange3\tw10\tw20\tw50\tplacement_lo\tplacement_hi\tnearest_w20\n")
mine_veto = []
for r in rows:
    t, p, typ, n = r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"])
    k = rule(r)
    tot[k] += 1
    s = v5[t]
    if typ == "SNV":
        a, b = p, p
        lo, hi = p, p
    elif typ == "DEL":
        a, b = p, p + n - 1
        lo = p
        while lo > 0 and s[lo - 1] == s[lo + n - 1]:
            lo -= 1
        hi = p
        while hi + n < len(s) and s[hi] == s[hi + n]:
            hi += 1
        hi = hi + n - 1
    else:
        a, b = p, p
        ins = r["v6_bases_v5_strand"].encode()
        lo, x = p, ins
        while lo > 0 and s[lo - 1:lo] == x[-1:]:
            x = x[-1:] + x[:-1]
            lo -= 1
        hi, x = p, ins
        while hi < len(s) and s[hi:hi + 1] == x[:1]:
            x = x[1:] + x[:1]
            hi += 1
    c = ncover(t, p)
    w3 = w3_pipeline(t, p)
    f = dict(w3=w3 is not None, span3=bool(near(t, a, b, 3)), range3=bool(near(t, lo, hi, 3)), w10=bool(near(t, a, b, 10)),
             w20=bool(near(t, a, b, 20)), w50=bool(near(t, a, b, 50)))
    for kk, v in f.items():
        hit[k][kk] += v
    hit[k]["not covered by a MAPQ-60 primary alignment (de<0.02)"] += c == 0
    hit[k]["covered by 2 or more"] += c >= 2
    nn = near(t, a, b, 20)
    out.write("\t".join(map(str, [t, p + 1, typ, n, r["probe_cluster"], k, c] + [int(f[x]) for x in ("w3", "span3", "range3", "w10", "w20", "w50")] +
                        [lo, hi, ";".join(f"{x[2]}:{x[3]}@{x[0] + 1}" for x in nn[:4])])) + "\n")
    if w3 is not None and k in ("R2", "C"):
        mine_veto.append((t, str(p + 1), typ, str(n), r["probe_cluster"], k, f"{ {'SNV': 'single-base', 'INS': 'insertion in v6', 'DEL': 'deletion in v6'}[w3[2]] } of {w3[3]} bp at {w3[0] + 1}"))
out.close()
cols = ["w3", "span3", "range3", "w10", "w20", "w50", "not covered by a MAPQ-60 primary alignment (de<0.02)", "covered by 2 or more"]
print("rule\tcorrected\t" + "\t".join(cols))
for k in sorted(tot):
    print(f"{k}\t{tot[k]}\t" + "\t".join(f"{hit[k][c]} ({100 * hit[k][c] / tot[k]:.2f}%)" for c in cols))
print("ALL\t%d\t" % sum(tot.values()) + "\t".join(str(sum(hit[k][c] for k in tot)) for c in cols))
if VETO:
    theirs = [tuple(l.rstrip("\n").split("\t")) for l in list(open(VETO))[1:]]
    a, b = set(x[:6] for x in mine_veto), set(x[:6] for x in theirs)
    print("veto list: mine", len(mine_veto), "pipeline", len(theirs), "| identical keys:", a == b, "| only mine:", len(a - b), "| only pipeline:", len(b - a))
    print("identical including the description of the remaining difference:", sorted(mine_veto) == sorted(theirs))
    for x in sorted(a ^ b)[:10]:
        print("   ", x)
