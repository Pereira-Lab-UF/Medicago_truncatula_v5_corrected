#!/usr/bin/env python3
"""E(iii): reclassified r1.9 genes that are curated, cited (Europe PMC, Mt4.0 IDs), TFs, or highly expressed; rank for inspection."""
import sys
import pandas as pd, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, V5TABLE, GENE_TABLE
v5 = pd.read_csv(V5TABLE, sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
gt = pd.read_csv(GENE_TABLE, sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
E = pd.read_csv(A + "/out/C_expr_per_gene.tsv", sep="\t", keep_default_na=False, index_col=0)
rc = B[B.fate.isin(["unsupported_orf", "pseudogene", "pseudogene_disrupted", "gene_fragment", "transposable_element", "lncRNA_candidate", "lncRNA"])].index
d = pd.DataFrame(index=rc)
d["cls"] = B.fate.reindex(rc)
d["curated"] = v5.curated_name.reindex(rc).fillna("")
d["n_lit"] = v5.literature_epmc_mt4.reindex(rc).fillna("").map(lambda s: len([x for x in s.replace(";", ",").replace("|", ",").split(",") if x.strip()]))
d["tf"] = v5.dna_binding_tf.reindex(rc).fillna("")
d["tf_family"] = v5.tf_family.reindex(rc).fillna("")
d["desc"] = v5.corrected_description.reindex(rc).fillna("")
d["inrae"] = v5.original_description.reindex(rc).fillna("")
d["fpkm_max"] = pd.to_numeric(E.fpkm_max.reindex(rc), errors="coerce")
d["reads"] = pd.to_numeric(E.reads_total.reindex(rc), errors="coerce")
d["ncbi_cat"] = B.ncbi_cat.reindex(rc); d["ncbi_product"] = B.ncbi_product.reindex(rc)
hi = d.fpkm_max >= d.fpkm_max.quantile(0.98)
d["flag_cur"] = d.curated != ""; d["flag_lit"] = d.n_lit > 0; d["flag_tf"] = d.tf == "yes"; d["flag_hi"] = hi
print("reclassified genes:", len(d))
print("curated:", int(d.flag_cur.sum()), d[d.flag_cur].cls.value_counts().to_dict())
print("literature (Europe PMC Mt4.0 mentions):", int(d.flag_lit.sum()), d[d.flag_lit].cls.value_counts().to_dict())
print("TF (project's DNA-binding TF call in the v5 table):", int(d.flag_tf.sum()), d[d.flag_tf].cls.value_counts().to_dict())
print("high expression (top 2% FPKM among reclassified, >=", round(d.fpkm_max.quantile(0.98), 1), "):", int(hi.sum()))
any_ = d.flag_cur | d.flag_lit | d.flag_tf | d.flag_hi
print("any flag:", int(any_.sum()))
d["score"] = 4 * d.flag_cur + 2 * d.flag_lit + np.minimum(d.n_lit, 5) * 0.5 + 1.5 * d.flag_tf + 1.0 * d.flag_hi + np.log10(d.fpkm_max.fillna(0) + 1) * 0.3
top = d[any_].sort_values("score", ascending=False)
top.to_csv(A + "/out/E3_flagged.tsv", sep="\t")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 45)
print(top.head(50)[["cls", "curated", "n_lit", "tf", "fpkm_max", "desc", "ncbi_cat", "ncbi_product"]].to_string())
