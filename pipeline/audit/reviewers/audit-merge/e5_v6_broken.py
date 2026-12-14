#!/usr/bin/env python3
"""Claim 3 cross-check: r1.9 CDS that are valid on v5 but not on v6 (own translation of the Liftoff projection's CDS
coordinates on the v6 genome; ORF status as the project defines it). Compared with v5_genes_with_cds_errors.tsv."""
import collections, os, pickle, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *
import pysam
OUT = A + "/out"
r19 = pickle.load(open(OUT + "/r19_models.pkl", "rb"))
f5, f6 = pysam.FastaFile(V5_FA), pysam.FastaFile(V6_FA)
def orf(s):
    if len(s) % 3: return "frame"
    p = translate(s)
    return "stop" if "*" in p[:-1] else "ok"
lift = {r["gene_id"]: r for r in tsv(S + "/t2t/work/v5_lift.tsv")}
pub = {r["v5_gene_id"]: r for r in tsv(R + "/results/v5_vs_v6/v5_genes_with_cds_errors.tsv")}
broken, cnt = {}, collections.Counter()
for g, m in r19.items():
    t = list(m["txs"].values())[0] if m["txs"] else None
    if not t or not t["cds"]:
        continue
    s5 = "".join(f5.fetch(m["chr"], a - 1, b) for a, b in t["cds"]).upper()
    s5 = rc(s5) if m["strand"] == "-" else s5
    if orf(s5) != "ok":
        continue
    L = lift.get(g)
    if not L or not L["cds"]:
        cnt["not lifted"] += 1
        continue
    segs = [tuple(map(int, x.split("-"))) for x in L["cds"].split(",")]
    s6 = "".join(f6.fetch(L["chr"], a - 1, b) for a, b in segs).upper()
    s6 = rc(s6) if L["strand"] == "-" else s6
    st = orf(s6)
    cnt[st] += 1
    if st != "ok":
        broken[g] = st
print(dict(cnt))
print("broken on v6 (own):", len(broken), "| published list:", len(pub), "| overlap:", len(set(broken) & set(pub)),
      "| published not mine:", len(set(pub) - set(broken)), "| mine not published:", len(set(broken) - set(pub)))
print("published not mine, their status:", collections.Counter(pub[g]["status"].split(";")[0] for g in set(pub) - set(broken)))
