#!/usr/bin/env python3
"""F2: merged genes whose v5c curated name is not the keeper's own r1.9 curated name (name taken from a piece merged away)."""
import csv, gzip, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *
OUT = A + "/out"
v5t = {r["gene_id"]: r for r in tsv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz")}
gt = {r["gene_id"]: r for r in tsv(R + "/results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz")}
E = {r["merge_id"]: r for r in tsv(OUT + "/merge_evidence.tsv")}
rows = []
for gid, g in gt.items():
    if g["gene_source"] != "r1.9_merged_v6model":
        continue
    own = v5t.get(gid, {}).get("curated_name", "")
    new = g["curated_name"]
    if new and new != own:
        donors = [p for p in g["merged_from"].split(";") if p != gid and v5t.get(p, {}).get("curated_name", "") == new]
        rows.append(dict(gene_id=gid, r19_own_curated_name=own, v5c_curated_name=new, name_from_piece=";".join(donors),
                         v5c_description=g["description"][:80], audit_category=E.get(gid, {}).get("category", "")))
write_tsv(OUT + "/f2_name_crossover.tsv", rows)
print("merged genes whose v5c curated name differs from the keeper's own r1.9 name:", len(rows))
print("  keeper had its own, different curated name:", sum(1 for r in rows if r["r19_own_curated_name"]))
print("  name comes from a piece merged away:", sum(1 for r in rows if r["name_from_piece"]))
for r in rows:
    if r["r19_own_curated_name"]:
        print("  ", r["gene_id"], r["r19_own_curated_name"], "->", r["v5c_curated_name"], "| from", r["name_from_piece"], "|", r["audit_category"][:2])
