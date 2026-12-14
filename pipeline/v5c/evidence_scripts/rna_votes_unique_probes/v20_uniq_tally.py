#!/usr/bin/env python3
"""Restrict RNA k-mer verdicts to sites whose probes are unique: v5 probe once in v5 and absent from v6, v6 probe once in v6
and absent from v5. Gene-level verdicts per class."""
import sys, collections
import pandas as pd
sys.path.insert(0, ".")
from fai import rc
P = pd.read_csv("v_rna_sites.tsv", sep="\t", keep_default_na=False)
def load(p):
    c = collections.Counter()
    for l in open(p): c[l.rstrip("\n").split("\t")[1]] += 1
    return c
c5, c6 = load("v_uniqB_v5.txt"), load("v_uniqB_v6.txt")
def occ(c, s): return c[s] + (c[rc(s)] if rc(s) != s else 0)
P["p5_in5"] = [occ(c5, s) for s in P.p5]; P["p5_in6"] = [occ(c6, s) for s in P.p5]
P["p6_in6"] = [occ(c6, s) for s in P.p6]; P["p6_in5"] = [occ(c5, s) for s in P.p6]
P["unique"] = (P.p5_in5 == 1) & (P.p5_in6 == 0) & (P.p6_in6 == 1) & (P.p6_in5 == 0)
P["organelle_gene"] = P.organelle_gene.astype(str) == "True"
N = P[~P.organelle_gene]
print("non-organelle probed sites", len(N), "unique", N.unique.sum())
print("probe sanity: v5 probe found in v5 %d/%d; v6 probe found in v6 %d/%d" % ((N.p5_in5 >= 1).sum(), len(N), (N.p6_in6 >= 1).sum(), len(N)))
U = N[N.unique]
print(pd.crosstab(U.cls, U.verdict, margins=True))
for cls in ["SNV", "1bp INS", "1bp DEL", ">=2bp INS", ">=2bp DEL"]:
    s = U[(U.cls == cls) & U.verdict.isin(["v5", "v6", "mixed"])]
    g = s.groupby("gene").verdict.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "conflict")
    print(cls, "gene-level (unique probes):", g.value_counts().to_dict())
nu = N[~N.unique & N.verdict.isin(["v5", "v6", "mixed"])]
print("non-unique informative sites by verdict:", nu.groupby("cls").verdict.value_counts().to_dict())
P.to_csv("v_rna_sites_uniq.tsv", sep="\t", index=False)
