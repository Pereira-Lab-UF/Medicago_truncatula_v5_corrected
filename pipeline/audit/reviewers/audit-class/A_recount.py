#!/usr/bin/env python3
"""Test A: recount v5c classes of r1.9 protein-coding genes from the gene table, id map, reclassified file."""
import pandas as pd, gzip, sys, collections
R = "/home/user/Medicago_truncatula_v5_fix_gene_description"
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
gt = pd.read_csv(f"{R}/results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
idm = pd.read_csv(f"{R}/results/v5c/tables/id_map_r1.9_to_v5c.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
rc = pd.read_csv(f"{R}/results/v5c/evidence/r1.9_coding_genes_reclassified.tsv", sep="\t", dtype=str, keep_default_na=False)
v5 = pd.read_csv(f"{R}/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
print("gene table rows", len(gt)); print(gt.gene_class.value_counts().to_string())
print("\nby r19_biotype x gene_source"); print(pd.crosstab(gt.r19_biotype, gt.gene_source).to_string())
pc = gt[(gt.r19_biotype == "protein_coding")]
print("\nr1.9 protein-coding rows in gene table:", len(pc))
print(pd.crosstab(pc.gene_class, pc.gene_source, margins=True).to_string())
print("\nreclassified file rows", len(rc)); print(rc.gene_class.value_counts().to_string())
print("\nchr of reclassified (organelle?)"); print(rc.chr.str.extract(r"(CP|MT|Chr0c|Chr\d)")[0].value_counts().to_string())
# r1.9 biotype count in v5 table
print("\nv5 table biotype"); print(v5.biotype.value_counts().to_string())
print("v5 table release"); print(v5.release.value_counts().to_string() if 'release' in v5 else '')
# id map fates
print("\nid map rows", len(idm))
fate = idm.fate.str.split(";").str[0].str.replace(r"MtrunA17\S+", "X", regex=True)
print(fate.value_counts().head(30).to_string())
# reclassified genes that are also changed otherwise
x = gt[gt.gene_class.isin(["unsupported_orf","pseudogene","gene_fragment","transposable_element","lncRNA_candidate","lncRNA"]) & (gt.gene_source != "new_from_v6")]
print("\nnon-coding classes among non-new genes:", len(x)); print(x.gene_class.value_counts().to_string())
print(pd.crosstab(x.gene_class, x.r19_biotype).to_string())
