#!/usr/bin/env python3
"""Test C (part 1): expression of r1.9 genes by v5c class from the 7 featureCounts tables (v5 + r1.9 counting GTF)."""
import glob, sys
import numpy as np, pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S, wilson
libs = sorted(glob.glob(S + "/cmp/rnaseq/counts/*_v5.txt"))
cnt, length = {}, None
for f in libs:
    t = pd.read_csv(f, sep="\t", comment="#", index_col=0)
    name = f.rsplit("/", 1)[1].replace("_v5.txt", "")
    cnt[name] = t.iloc[:, -1]
    length = t["Length"]
C = pd.DataFrame(cnt)
print("genes in count tables:", len(C), "libraries:", list(C.columns))
tot = {}
for f in libs:
    name = f.rsplit("/", 1)[1].replace("_v5.txt", "")
    s = pd.read_csv(f + ".summary", sep="\t", index_col=0).iloc[:, 0]
    tot[name] = s["Assigned"]
tot = pd.Series(tot)
cpm = C.div(tot, axis=1) * 1e6
fpkm = cpm.div(length / 1000, axis=0)
b = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
fate = b.fate
d = pd.DataFrame(dict(fate=fate, aa=b.aa, cds_len=b.cds_len))
d["in_counts"] = d.index.isin(C.index)
d = d.join(C.sum(axis=1).rename("reads_total")).join(length.rename("exon_len"))
d = d.join(fpkm.max(axis=1).rename("fpkm_max")).join(cpm.mean(axis=1).rename("cpm_mean"))
roots = [c for c in C.columns if c.startswith("root")]
d = d.join(fpkm[roots].mean(axis=1).rename("fpkm_root")).join(fpkm["shoot_48h_r1"].rename("fpkm_shoot"))
d = d.join((C >= 1).sum(axis=1).rename("n_libs_ge1"))
print("r1.9 coding genes absent from the count tables (removed by overlap resolution in the counting GTF):")
print(d[~d.in_counts].fate.value_counts().to_string())
order = ["protein_coding", "unsupported_orf", "pseudogene", "pseudogene_disrupted", "gene_fragment", "transposable_element", "lncRNA_candidate"]
x = d[d.in_counts]
rows = []
for f in order:
    y = x[x.fate == f]
    n = len(y)
    def frac(m):
        k = int(m.sum()); lo, hi = wilson(k, n); return f"{k} ({k/n:.1%}; {lo:.1%}-{hi:.1%})"
    rows.append(dict(cls=f, n=n, reads_ge1_any=frac(y.reads_total >= 1), reads_ge10_total=frac(y.reads_total >= 10),
                     fpkm_ge1_any=frac(y.fpkm_max >= 1), cpm_mean_ge1=frac(y.cpm_mean >= 1),
                     med_fpkm_max=round(y.fpkm_max.median(), 2), med_fpkm_if_expr=round(y[y.fpkm_max >= 1].fpkm_max.median(), 2),
                     med_exon_len=int(y.exon_len.median())))
pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 40)
print(pd.DataFrame(rows).to_string(index=False))
d.to_csv(A + "/out/C_expr_per_gene.tsv", sep="\t")
