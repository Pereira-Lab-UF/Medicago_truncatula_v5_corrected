#!/usr/bin/env python3
"""Test G: fixed-seed random sample of 30 genes per reclassified class (+ both lncRNA genes); write card set and query FASTA
(also includes the 20 curator-created reclassified models for E(iii))."""
import random, sys
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, GENE_TABLE, read_fasta, R19_PROT
SEED = 20261111
gt = pd.read_csv(GENE_TABLE, sep="\t", dtype=str, keep_default_na=False)
b = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
rows = []
for cls in ["unsupported_orf", "pseudogene", "gene_fragment", "transposable_element", "lncRNA_candidate"]:
    ids = sorted(g for g in gt[(gt.gene_source == "r1.9") & (gt.gene_class == cls)].gene_id if b.fate.get(g) == cls)  # excludes the 104 disrupted
    for g in random.Random(SEED).sample(ids, 30):
        rows.append(dict(gene_id=g, set="G", cls=cls))
for g in gt[(gt.gene_source == "r1.9") & (gt.gene_class == "lncRNA")].gene_id:
    rows.append(dict(gene_id=g, set="G", cls="lncRNA"))
c = pd.read_csv(A + "/out/E3_curator_created.tsv", sep="\t", keep_default_na=False)
for r in c[c.in_r19 & ~c.v5c_class.isin(["protein_coding", ""])].itertuples():
    rows.append(dict(gene_id=r.gene_id, set="E3cur", cls=r.v5c_class))
d = pd.DataFrame(rows)
d.to_csv(A + "/out/G_sample.tsv", sep="\t", index=False)
print(d.groupby(["set", "cls"]).size().to_string())
prot = read_fasta(R19_PROT)
with open(A + "/data/cards_query.faa", "w") as fo:
    for g in sorted(set(d.gene_id)):
        fo.write(f">{g}\n{prot[g].rstrip('*')}\n")
print("query proteins:", d.gene_id.nunique())
