#!/usr/bin/env python3
"""Co-expression of merged pieces across the INRAE MtExpress V3 atlas (salmon counts of every r1.9 gene, 1,941 libraries).
Own implementation (the coordinator's mtexpress_merges.py was read, not reused):
 - streamed into a float32 array (~0.4 GB, single thread; no pandas);
 - libraries with >= 1 M assigned reads; log2(CPM + 1);
 - per pair, only libraries where at least one of the two genes has >= 5 reads (drops the shared-zero libraries that inflate
   r), at least 20 such libraries and both genes >= 10 reads in >= 20 libraries; Pearson and Spearman r;
 - pairs: consecutive pieces of each merge (5'->3'), and a null of adjacent same-strand r1.9 protein-coding pairs that were
   not merged (gap <= 5 kb);
 - results broken down by this audit's evidence category and by the manual verdicts.
Writes out/m1_mtexpress_pairs.tsv, out/m1_mtexpress_summary.txt"""
import collections, os, pickle, random, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *
import numpy as np

OUT = A + "/out"
MX = S + "/audit/coord/mtexpress_dl/x/mtexpress_v3.counts.matrix.gene.tsv"
with open(MX) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ncol = len(hdr) - 1
    nrow = sum(1 for _ in fh)
X = np.zeros((nrow, ncol), dtype=np.float32)
ids = []
with open(MX) as fh:
    fh.readline()
    for i, line in enumerate(fh):
        f = line.rstrip("\n").split("\t")
        ids.append(f[0])
        v = f[1:]
        X[i, :len(v)] = [float(x) if x not in ("", "NA") else 0.0 for x in v]
row = {g: i for i, g in enumerate(ids)}
lib = X.sum(axis=0)
keep = lib >= 1e6
X = X[:, keep]
lib = lib[keep]
L = np.log2(X / lib * 1e6 + 1).astype(np.float32)
informative = (X >= 10).sum(axis=1) >= 20
print("genes", len(ids), "libraries kept", int(keep.sum()), "of", ncol, flush=True)


def rank(v):
    o = np.argsort(v, kind="mergesort")
    r = np.empty(len(v))
    r[o] = np.arange(len(v))
    # average ties
    vs = v[o]
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and vs[j + 1] == vs[i]:
            j += 1
        if j > i:
            r[o[i:j + 1]] = (i + j) / 2
        i = j + 1
    return r


def corr(a, b):
    if a not in row or b not in row:
        return None, None, 0, False
    ia, ib = row[a], row[b]
    ok = bool(informative[ia] and informative[ib])
    m = (X[ia] >= 5) | (X[ib] >= 5)
    n = int(m.sum())
    if n < 20:
        return None, None, n, ok
    x, y = L[ia, m].astype(float), L[ib, m].astype(float)
    if x.std() == 0 or y.std() == 0:
        return None, None, n, ok
    p = float(np.corrcoef(x, y)[0, 1])
    s = float(np.corrcoef(rank(x), rank(y))[0, 1])
    return p, s, n, ok


E = {r["merge_id"]: r for r in tsv(OUT + "/merge_evidence.tsv")}
V = {r["merge_id"]: r["verdict"] for r in tsv(OUT + "/manual_sample_verdicts.tsv")}
rows = []
for m in tsv(OUT + "/merges.tsv"):
    if m["kind"] == "single-piece replacement":
        continue
    ps = m["pieces"].split(";")
    for a, b in zip(ps, ps[1:]):
        p, s, n, ok = corr(a, b)
        e = E[m["merge_id"]]
        rows.append(dict(set="merged", merge_id=m["merge_id"], a=a, b=b, informative=ok, n_libs=n, pearson=p, spearman=s,
                         category=e["category"][:2], homology=e["homology_class"], verdict=V.get(m["merge_id"], "")))
# null: adjacent same-strand protein-coding r1.9 pairs, neither merged
r19 = pickle.load(open(OUT + "/r19_models.pkl", "rb"))
inm = {p for m in tsv(OUT + "/merges.tsv") for p in m["pieces"].split(";")}
by = collections.defaultdict(list)
for g, x in r19.items():
    c = [y for t in x["txs"].values() for y in t["cds"]]
    if c:
        by[(x["chr"], x["strand"])].append((x["start"], x["end"], g))
for k in by:
    by[k].sort()
adj = []
for k, v in by.items():
    for (s1, e1, g1), (s2, e2, g2) in zip(v, v[1:]):
        if g1 not in inm and g2 not in inm and 0 <= s2 - e1 <= 5000:
            adj.append((g1, g2))
random.seed(5)
random.shuffle(adj)
for g1, g2 in adj[:6000]:
    p, s, n, ok = corr(g1, g2)
    rows.append(dict(set="adjacent not merged", merge_id="", a=g1, b=g2, informative=ok, n_libs=n, pearson=p, spearman=s,
                     category="", homology="", verdict=""))
write_tsv(OUT + "/m1_mtexpress_pairs.tsv", rows)

out = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.append(s)


def summ(label, rs):
    v = [r["spearman"] for r in rs if r["informative"] and r["spearman"] is not None]
    if not v:
        say(f"{label}: 0 informative of {len(rs)}")
        return
    v = np.array(v)
    say(f"{label}: pairs {len(rs)}, informative {len(v)}, median Spearman {np.median(v):.2f}, >=0.6 {100 * (v >= 0.6).mean():.0f}%, "
        f"<0.3 {100 * (v < 0.3).mean():.0f}%")


say("# Spearman r of log2 CPM across MtExpress V3 libraries where either gene has >= 5 reads (>= 20 libraries; both genes >= 10 reads in >= 20 libraries)")
summ("adjacent same-strand pairs not merged (gap <= 5 kb)", [r for r in rows if r["set"] == "adjacent not merged"])
mr = [r for r in rows if r["set"] == "merged"]
summ("all merged piece pairs", mr)
for c in ("A2", "A1", "A0", "B1", "B2", "C:", "D:"):
    summ(f"  audit category {c}", [r for r in mr if r["category"] == c])
for vv in ("TRUE", "PLAUSIBLE", "UNCERTAIN", "FALSE"):
    summ(f"  manual verdict {vv} (sample of 60)", [r for r in mr if r["verdict"] == vv])
summ("  homology e2e_complementary", [r for r in mr if r["homology"] == "e2e_complementary"])
summ("  homology tandem_dup", [r for r in mr if r["homology"] == "tandem_dup"])
# per merge: minimum Spearman over informative pairs
pm = collections.defaultdict(list)
for r in mr:
    if r["informative"] and r["spearman"] is not None:
        pm[r["merge_id"]].append(r["spearman"])
low = sorted((min(v), k) for k, v in pm.items() if min(v) < 0.3)
say(f"merges with an informative piece pair: {len(pm)}; with min Spearman < 0.3: {len(low)}")
open(OUT + "/m1_mtexpress_summary.txt", "w").write("\n".join(out) + "\n")
pickle.dump(dict(pm), open(OUT + "/m1_per_merge.pkl", "wb"))
