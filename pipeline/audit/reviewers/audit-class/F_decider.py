#!/usr/bin/env python3
"""Rule audit helper: for each r1.9 coding gene, the v6 gene whose class it inherited (C6: first listed v6 class when no
v6 counterpart is protein_coding), with that gene's relation to v5, model source, evidence and protein length."""
import sys, collections
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S, R, GENE_TABLE, V5TABLE, read_fasta, R19_PROT
gt = pd.read_csv(GENE_TABLE, sep="\t", dtype=str, keep_default_na=False)
v6 = pd.read_csv(S + "/t2t/out/v6_genes_reviewed.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
v5 = pd.read_csv(V5TABLE, sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
m = pd.read_csv(R + "/results/t2t/v5_to_v6.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("v5_gene_id")
prot = read_fasta(R19_PROT)
rows = []
for r in gt[(gt.gene_source == "r1.9") & (gt.r19_biotype == "protein_coding")].itertuples():
    g = r.gene_id
    ids = [x for x in m.loc[g, "v6_gene_ids"].split(";") if x] if g in m.index else []
    cl = [x for x in m.loc[g, "v6_classes"].split(";") if x] if g in m.index else []
    dec = ids[0] if ids else ""
    o = dict(gene_id=g, v5c_class=r.gene_class, n_v6=len(ids), v6_classes=";".join(cl), decider=dec,
             r19_aa=len(prot.get(g, "").rstrip("*")), curated=r.curated_name, flag=r.gene_model_flag)
    if dec:
        x = v6.loc[dec]
        o.update(relation=x.relation_to_v5, model_source=x.model_source, v6_class=x.gene_class, pipeline_class=x.pipeline_gene_class,
                 class_reason=x.class_reason, coding_evidence=x.coding_evidence, tx_evidence=x.transcript_evidence,
                 v6_aa=x.protein_length, review=x.review_status, review_verif=x.review_verification, v6_v5ids=x.v5_gene_ids)
    rows.append(o)
d = pd.DataFrame(rows)
d.to_csv(A + "/out/F_decider.tsv", sep="\t", index=False)
nc = d[d.v5c_class != "protein_coding"]
pd.set_option("display.width", 250)
print(pd.crosstab(nc.v5c_class, nc.relation, margins=True).to_string())
print()
print(pd.crosstab(nc.v5c_class, nc.tx_evidence.replace("", "(none: lifted v5 model)"), margins=True).to_string())
print()
# reviewed by AI?
print(pd.crosstab(nc.v5c_class, nc.review.str.slice(0, 40), margins=True).to_string())
print()
print("class changed by review (pipeline_class != v6_class) among deciders:")
print(pd.crosstab(nc.v5c_class, nc.pipeline_class, margins=True).to_string())
# v6 protein length vs r1.9 protein length for EviAnn 'modified'
mod = nc[nc.relation == "modified"].copy()
mod["ratio"] = pd.to_numeric(mod.v6_aa, errors="coerce") / mod.r19_aa
print("\n'modified' deciders: v6 protein length / r1.9 protein length, quantiles by class")
print(mod.groupby("v5c_class").ratio.describe(percentiles=[.1, .25, .5, .75, .9]).round(2).to_string())
