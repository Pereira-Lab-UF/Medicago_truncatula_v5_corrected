#!/usr/bin/env python3
"""Test C summary: each class vs its own length-matched intergenic null (3 v5c BAMs), split by NCBI context."""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, wilson
d = pd.read_csv(A + "/out/C_bam_counts.tsv", sep="\t", keep_default_na=False)
d["gene"] = d.id.str.replace("null_for_", "", regex=False)
d["rpk"] = d.reads_q10 / (d.len / 1000)
d["mm_frac"] = d.reads_q0 / (d.reads_q0 + d.reads_q10).replace(0, np.nan)
order = ["protein_coding", "unsupported_orf", "pseudogene", "gene_fragment", "transposable_element", "lncRNA_candidate"]
def fr(m):
    n = len(m); k = int(m.sum()); lo, hi = wilson(k, n)
    return f"{k/n:.1%} ({lo:.1%}-{hi:.1%})"
rows = []
for c in order:
    for kind in ("gene", "null"):
        y = d[(d.cls == c) & (d.kind == kind)]
        rows.append(dict(cls=c, kind=kind, n=len(y), ge1=fr(y.reads_q10 >= 1), ge5=fr(y.reads_q10 >= 5), ge10=fr(y.reads_q10 >= 10),
                         rpk_ge5=fr(y.rpk >= 5), median_rpk=round(y.rpk.median(), 2), p90_rpk=round(y.rpk.quantile(.9), 1),
                         mm_reads_share=f"{y.reads_q0.sum()/(y.reads_q0.sum()+y.reads_q10.sum()):.1%}"))
pd.set_option("display.width", 250)
t = pd.DataFrame(rows); print(t.to_string(index=False))
# excess over null: (fraction >=10 reads in genes) - (fraction in null)
print("\nExcess of genes with >=10 reads over the matched null (estimated number of genes with real signal):")
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
g = d[d.kind == "gene"].set_index("gene"); nl = d[d.kind == "null"].set_index("gene")
for c in order:
    gg = g[g.cls == c]; nn = nl[nl.cls == c]
    e10 = (gg.reads_q10 >= 10).mean() - (nn.reads_q10 >= 10).mean()
    print(f"  {c:22s} genes>=10: {(gg.reads_q10>=10).mean():.1%}  null>=10: {(nn.reads_q10>=10).mean():.1%}  excess {e10:.1%} (~{e10*len(gg):.0f} genes of {len(gg)})")
# unsupported_orf split by NCBI context
print("\nunsupported_orf by NCBI context (genes vs their nulls, >=10 reads):")
u = g[g.cls == "unsupported_orf"].join(B[["ncbi_cat"]], how="left")
un = nl[nl.cls == "unsupported_orf"].join(B[["ncbi_cat"]], how="left")
for k, y in u.groupby("ncbi_cat"):
    yn = un[un.ncbi_cat == k]
    print(f"  {k:45s} n={len(y):5d} genes>=10: {(y.reads_q10>=10).mean():.1%}  null>=10: {(yn.reads_q10>=10).mean():.1%}  median rpk {y.rpk.median():.2f}")
for c in ["pseudogene", "gene_fragment", "transposable_element"]:
    print(f"\n{c} by NCBI context:")
    u = g[g.cls == c].join(B[["ncbi_cat"]], how="left"); un = nl[nl.cls == c].join(B[["ncbi_cat"]], how="left")
    for k, y in u.groupby("ncbi_cat"):
        yn = un[un.ncbi_cat == k]
        print(f"  {k:45s} n={len(y):5d} genes>=10: {(y.reads_q10>=10).mean():.1%}  null>=10: {(yn.reads_q10>=10).mean():.1%}")
