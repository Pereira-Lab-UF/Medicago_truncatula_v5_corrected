#!/usr/bin/env python3
"""Test C (part 3): is the RNA signal on unsupported ORFs that lie antisense to a coding gene just strand leakage?
For each gene: fragments on its own strand (sense) and on the opposite strand (anti) over its exons, MAPQ>=10, 3 v5c BAMs.
Leakage baseline: for retained protein-coding genes, anti / (sense + anti)."""
import sys, gzip, random
import pandas as pd, numpy as np, pysam
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S, R, attrs, merge_iv
LIBS = ["root_0h_r1", "root_48h_r1", "shoot_48h_r1"]
BAMS = [pysam.AlignmentFile(f"{S}/audit/shared/rnaseq_v5c.{l}.bam") for l in LIBS]
C = pd.read_csv(A + "/out/C_bam_counts.tsv", sep="\t", keep_default_na=False)
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
genes = {}
ex = {}
T2G = {}
for line in gzip.open(R + "/results/v5c/annotation/MtrunA17r5.0c.gff3.gz", "rt"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 9: continue
    if f[2] in ("gene", "pseudogene", "transposable_element_gene"):
        a = attrs(f[8]); genes[a["ID"]] = (f[0], f[6])
    elif f[2] in ("mRNA", "pseudogenic_transcript", "lnc_RNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "transcript"):
        a = attrs(f[8]); T2G[a["ID"]] = a.get("Parent", "")
    elif f[2] == "exon":
        a = attrs(f[8]); g = T2G.get(a["Parent"], a["Parent"]); ex.setdefault(g, []).append((int(f[3]), int(f[4])))
def both(seq, blocks):
    s, e = blocks[0][0], blocks[-1][1]; fw = rv = 0
    for b in BAMS:
        seen = set()
        for r in b.fetch(seq, s - 1, e):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or not r.is_read1 or r.mapping_quality < 10 or r.query_name in seen: continue
            if any(bs < bb and be > aa - 1 for bs, be in r.get_blocks() for aa, bb in blocks):
                seen.add(r.query_name)
                if r.is_reverse: rv += 1
                else: fw += 1
    return fw, rv
rows = []
g = C[C.kind == "gene"]
ids = list(g[(g.cls == "protein_coding")].id) + list(g[g.cls.isin(["unsupported_orf"])].id)
for gid in ids:
    seq, st = genes[gid]; bl = merge_iv(ex[gid])
    fw, rv = both(seq, bl)
    sense, anti = (rv, fw) if st == "+" else (fw, rv)
    rows.append(dict(gene_id=gid, sense=sense, anti=anti))
d = pd.DataFrame(rows).set_index("gene_id").join(C[C.kind == "gene"].set_index("id")[["cls"]]).join(B[["ncbi_cat"]])
d["anti_frac"] = d.anti / (d.sense + d.anti).replace(0, np.nan)
pc = d[(d.cls == "protein_coding") & (d.sense + d.anti >= 20)]
print("retained protein-coding (>=20 fragments): antisense fraction quantiles", pc.anti_frac.quantile([.1, .25, .5, .75, .9]).round(3).to_dict())
for k in ["NCBI coding opposite strand only", "nothing", "NCBI lncRNA/ncRNA"]:
    u = d[(d.cls == "unsupported_orf") & (d.ncbi_cat == k)]
    e = u[u.sense >= 10]
    print(f"unsupported_orf / {k}: n={len(u)}, own-strand>=10: {len(e)}; among these, own-strand share of reads (sense/(sense+anti)) quantiles:",
          (e.sense / (e.sense + e.anti)).quantile([.1, .25, .5, .75, .9]).round(3).to_dict(),
          "; own-strand share < 0.2 (looks like leakage from the opposite strand):", int(((e.sense / (e.sense + e.anti)) < 0.2).sum()))
d.to_csv(A + "/out/C_antisense.tsv", sep="\t")
