#!/usr/bin/env python3
"""E(iii) addition: INRAE curator-created models (release notes r1.8 + r1.9, status 'Created') and their v5c fate."""
import sys
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S, R, GENE_TABLE, IDMAP, read_fasta, R19_PROT
F = S + "/src/inrae/MtrunA17r5.0-ANR-EGN-r1.9.release_notes.tsv"
rows, sec = [], None
for line in open(F):
    if line.startswith("#RELEASE NOTE v5.1.9"): sec = "r1.9"; continue
    if line.startswith("#RELEASE NOTE v5.1.8"): sec = "r1.8"; continue
    if line.startswith("#") or not line.strip(): continue
    f = line.rstrip("\n").split("\t")
    if sec == "r1.9" and len(f) > 6 and f[4] == "Created":
        rows.append(dict(release="r1.9", gene_id=f[6], seq=f[0], start=int(f[1]), end=int(f[2]), strand=f[3], replaced=f[5],
                         old_name=f[7], new_name=f[8], product=f[9], note=f[10] if len(f) > 10 else ""))
    elif sec == "r1.8" and len(f) > 6 and f[2] == "Created":
        rows.append(dict(release="r1.8", gene_id=f[1], seq=f[3], start=int(f[4]), end=int(f[5]), strand=f[6], replaced="", old_name="",
                         new_name="", product="", note=""))
d = pd.DataFrame(rows).drop_duplicates("gene_id")
print("Created entries:", len(d), d.release.value_counts().to_dict())
prot = read_fasta(R19_PROT)
gt = pd.read_csv(GENE_TABLE, sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
idm = pd.read_csv(IDMAP, sep="\t", dtype=str, keep_default_na=False).set_index("r19_gene_id")
d["in_r19"] = d.gene_id.isin(idm.index)
d["r19_aa"] = d.gene_id.map(lambda g: len(prot.get(g, "").rstrip("*")) if g in prot else 0)
d["fate"] = d.gene_id.map(lambda g: idm.fate.get(g, "not in r1.9"))
d["v5c_class"] = d.gene_id.map(lambda g: gt.gene_class.get(g, ""))
d["curated_name"] = d.gene_id.map(lambda g: gt.curated_name.get(g, ""))
d["r19_desc"] = d.gene_id.map(lambda g: gt.r19_description.get(g, ""))
print("in r1.9:", int(d.in_r19.sum()))
print(d[d.in_r19].v5c_class.value_counts().to_string())
nc = d[d.in_r19 & ~d.v5c_class.isin(["protein_coding", ""])]
print("\nreclassified curator-created models:", len(nc), nc.v5c_class.value_counts().to_dict())
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(nc[["gene_id", "release", "r19_aa", "v5c_class", "curated_name", "new_name", "product", "r19_desc", "note"]].to_string(index=False))
d.to_csv(A + "/out/E3_curator_created.tsv", sep="\t", index=False)
print("\nnot in r1.9:", d[~d.in_r19].gene_id.tolist())
print("\nfates of merged/other:", d[d.in_r19 & (d.v5c_class == "")].fate.tolist())
