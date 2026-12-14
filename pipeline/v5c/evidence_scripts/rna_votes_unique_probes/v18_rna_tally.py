#!/usr/bin/env python3
"""Tally exact allele-probe hits in raw RNA-seq reads; verdict with the analyst's rule (>=3 reads, >=80% one allele)."""
import sys, collections
import pandas as pd
sys.path.insert(0, "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/cmp/wf/v5_base_errors_verify")
from fai import rc
D = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/cmp/wf/v5_base_errors_verify/"
P = pd.read_csv(D + "v_probes.tsv", sep="\t", keep_default_na=False)
P = P[P.complex.astype(str) == "False"].copy()
pat = {}
for r in P.itertuples():
    for v, s in (("v5", r.p5), ("v6", r.p6)):
        pat[s] = (r.site, v); pat[rc(s)] = (r.site, v)
cnt = collections.Counter()
for l in open(D + "v_grep_hits.txt"):
    k = pat.get(l.strip())
    if k: cnt[k] += 1
P["n5"] = [cnt[(s, "v5")] for s in P.site]; P["n6"] = [cnt[(s, "v6")] for s in P.site]
def verdict(a, b):
    n = a + b
    if n < 3: return "uninformative"
    if b / n >= 0.8: return "v6"
    if a / n >= 0.8: return "v5"
    return "mixed"
P["verdict"] = [verdict(a, b) for a, b in zip(P.n5, P.n6)]
P["organelle_gene"] = P.organelle_gene.astype(str) == "True"
P["broken_gene"] = P.broken_gene.astype(str) == "True"
N = P[~P.organelle_gene]
print("non-organelle non-complex exonic sites:", len(N))
print(pd.crosstab(N.cls, N.verdict, margins=True))
inf = N[N.verdict != "uninformative"]
print("informative %d: v6 %.3f, v5 %.3f, mixed %.3f" % (len(inf), (inf.verdict == "v6").mean(), (inf.verdict == "v5").mean(), (inf.verdict == "mixed").mean()))
ind = N[N.type != "SNV"].copy()
ind["hpbin"] = pd.cut(ind.hp, [-1, 3, 7, 11, 10**6], labels=["<4", "4-7", "8-11", ">=12"])
print(pd.crosstab(ind.hpbin, ind.verdict, margins=True))
O = P[P.organelle_gene]
print("organelle-gene sites:"); print(pd.crosstab(O.cls, O.verdict, margins=True))
# per broken gene: combine CDS sites
B = N[N.broken_gene & (N.cds_gene != "")]
gv = {}
for g, sub in B.groupby("cds_gene"):
    v = set(sub.verdict) - {"uninformative"}
    gv[g] = "not informative" if not v else ("conflict/mixed" if len(v) > 1 or v == {"mixed"} else v.pop())
print("broken non-organelle genes with a probed CDS site:", len(gv), collections.Counter(gv.values()))
P.to_csv(D + "v_rna_sites.tsv", sep="\t", index=False)
