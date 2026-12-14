#!/usr/bin/env python3
"""Test B summary tables from out/B_ncbi_per_gene.tsv."""
import sys
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, wilson
d = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False)
for c in ("pid", "qcov", "scov"):
    d[c] = pd.to_numeric(d[c], errors="coerce")
def cat3(c):
    if c.startswith("NCBI coding (identical") or c.startswith("NCBI coding (same-frame"):
        return "1 NCBI coding same frame>=50%"
    if c in ("NCBI coding (partial same-frame <50%)", "NCBI coding (other frame)"):
        return "2 NCBI coding partial/other frame"
    if c == "NCBI pseudogene": return "3 NCBI pseudogene"
    if c == "NCBI lncRNA/ncRNA": return "4 NCBI lncRNA/ncRNA"
    if c == "NCBI coding opposite strand only": return "5 NCBI coding opposite strand only"
    return "6 nothing"
d["cat"] = d.ncbi_cat.map(cat3)
order = ["protein_coding", "protein_coding(r1.9_merged_v6model)", "protein_coding(r1.9_v6model)", "merged_into_other", "removed_masked",
         "unsupported_orf", "pseudogene", "pseudogene_disrupted", "gene_fragment", "transposable_element", "lncRNA_candidate", "lncRNA"]
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
ct = pd.crosstab(d.fate, d.cat).reindex(order).fillna(0).astype(int)
ct["n"] = ct.sum(axis=1)
print(ct.to_string())
pc = ct.drop(columns="n").div(ct.n, axis=0).mul(100).round(1)
print(pc.to_string())
d["lowq"] = d.ncbi_lowq.astype(str) == "True"
d["uninf"] = d.ncbi_product.str.lower().str.contains("uncharacterized|hypothetical")
same = d[d.cat.str.startswith("1")]
print("\nSame-frame NCBI coding: fraction of NCBI CDS covered in frame by r1.9 CDS (median), LOW QUALITY, uncharacterized, RNA-seq")
g = same.groupby("fate")
print(pd.DataFrame(dict(n=g.size(), med_inframe_of_ncbi=g.ncbi_inframe_of_ncbi.median().round(2),
      ncbi_longer_2x=g.apply(lambda x: int((x.ncbi_inframe_of_ncbi < 0.5).sum())), lowq=g.lowq.sum(), uninf=g.uninf.sum(),
      rnaseq100=g.apply(lambda x: int((x.rnaseq_cov >= 100).sum())), intron_ge1=g.apply(lambda x: int((x.intron_samples >= 1).sum())),
      proteins_ge1=g.apply(lambda x: int((x.proteins >= 1).sum())))).reindex(order).dropna().to_string())
# overall 10,431
rc = d[d.fate.isin(["unsupported_orf", "pseudogene", "gene_fragment", "transposable_element", "lncRNA_candidate", "lncRNA"])]
print("\nAll 10,431 reclassified (excl. 104 disrupted):", len(rc))
print(rc.cat.value_counts().sort_index().to_string())
k = int((rc.cat.str.startswith("1")).sum()); print(f"NCBI same-frame coding: {k} ({k/len(rc):.1%}; 95% CI {wilson(k,len(rc))[0]:.1%}-{wilson(k,len(rc))[1]:.1%})")
# NCBI pseudogene descriptions sample
print("\nNCBI evidence (model_evidence) for unsupported_orf with NCBI same-frame coding:")
u = d[(d.fate == "unsupported_orf") & d.cat.str.startswith("1")]
print(u[["rnaseq_cov", "intron_samples", "proteins", "ests"]].describe().round(1).to_string())
print("rnaseq_cov>=90:", int((u.rnaseq_cov >= 90).sum()), " intron samples>=1:", int((u.intron_samples >= 1).sum()), " proteins>=1:", int((u.proteins >= 1).sum()))
print("\nRetained protein_coding baseline evidence of NCBI same-frame models:")
p = d[(d.fate == "protein_coding") & d.cat.str.startswith("1")]
print("n", len(p), "rnaseq_cov>=90:", int((p.rnaseq_cov >= 90).sum()), " intron>=1:", int((p.intron_samples >= 1).sum()), " proteins>=1:", int((p.proteins >= 1).sum()))
d.to_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", index=False)
