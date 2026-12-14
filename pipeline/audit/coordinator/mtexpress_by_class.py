#!/usr/bin/env python3
"""INRAE MtExpress V3 (1,942 public RNA-seq libraries, salmon counts on annotation r1.9) by v5c class of each r1.9 gene.
Usage: mtexpress_by_class.py <counts.matrix.gene.tsv> <libraries.tsv> <id_map.tsv.gz> <gene_table.tsv.gz> <r1.9 gff3> <out_prefix>"""
import collections, csv, gzip, sys
import numpy as np, pandas as pd
M, LIB, IDM, GT, GFF, OUT = sys.argv[1:7]
csv.field_size_limit(10**9)
df = pd.read_csv(M, sep="\t", index_col=0, dtype={0: str}, na_values=[""], low_memory=False)
df = df.loc[:, [c for c in df.columns if not c.startswith("Unnamed")]].astype("float32").fillna(0)
print("matrix", df.shape, file=sys.stderr)
lib = df.sum(axis=0)
keep = lib[lib >= 1e6].index                      # libraries with >= 1 M assigned reads
df = df[keep]; lib = lib[keep]
cpm = df / lib * 1e6
n10 = (df >= 10).sum(axis=1)                      # libraries with >= 10 reads
ncpm1 = (cpm >= 1).sum(axis=1)                    # libraries with CPM >= 1
res = pd.DataFrame({"libs_ge10reads": n10, "libs_cpm_ge1": ncpm1, "max_cpm": cpm.max(axis=1), "total_reads": df.sum(axis=1)})
# transcript length and UTRs from the r1.9 GFF3
lt, exlen, utr = {}, collections.Counter(), collections.defaultdict(lambda: [0, 0])
for l in open(GFF):
    if l.startswith("#"): continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    if f[2] in ("mRNA", "ncRNA"): lt[a["ID"]] = a.get("locus_tag", "")
    elif f[2] in ("exon", "five_prime_UTR", "three_prime_UTR"):
        for p in a.get("Parent", "").split(","):
            L = int(f[4]) - int(f[3]) + 1
            if f[2] == "exon": exlen[p] += L
            elif f[2] == "five_prime_UTR": utr[p][0] += L
            else: utr[p][1] += L
g2m = {v: k for k, v in lt.items()}
idm = {r["r19_gene_id"]: r for r in csv.DictReader(gzip.open(IDM, "rt"), delimiter="\t")}
gt = {r["gene_id"]: r for r in csv.DictReader(gzip.open(GT, "rt"), delimiter="\t")}
cls, utrs, aa, biot = {}, {}, {}, {}
for g in res.index:
    r = idm.get(g)
    if r is None: cls[g] = "(not in r1.9 id map)"; continue
    fate = r["fate"]; t = gt.get(r["v5c_gene_id"], {})
    biot[g] = t.get("r19_biotype", "")
    if fate.startswith("merged") or "rebuilt" in fate: cls[g] = "(piece of merged split gene)"
    elif fate.startswith("removed"): cls[g] = "(removed: masked contig)"
    else: cls[g] = t.get("gene_class", "?")
    m = g2m.get(g)
    utrs[g] = "both UTRs" if m and utr[m][0] and utr[m][1] else "one UTR" if m and (utr[m][0] or utr[m][1]) else "no UTR"
    aa[g] = t.get("protein_length", "")
res["v5c_class"] = pd.Series(cls); res["r19_biotype"] = pd.Series(biot); res["r19_utrs"] = pd.Series(utrs)
res.to_csv(OUT + ".genes.tsv.gz", sep="\t")
pc = res[res.r19_biotype == "protein_coding"]
nl = len(keep)
with open(OUT + ".summary.txt", "w") as fo:
    def P(*a):
        s = " ".join(str(x) for x in a); print(s); fo.write(s + "\n")
    P(f"# MtExpress V3: {nl} libraries with >= 1 M assigned reads (of {len(lib)} kept; matrix had {df.shape[1]}), r1.9 genes {len(res)}")
    P("# r1.9 protein-coding genes by v5c class: share transcribed in the atlas")
    P("class\tgenes\t>=10 reads in >=3 libs\tCPM>=1 in >=3 libs\tCPM>=1 in >=20 libs\tCPM>=1 in >=10% of libs\tnever >=10 reads\tmedian max CPM")
    for c, g in sorted(pc.groupby("v5c_class"), key=lambda x: -len(x[1])):
        n = len(g)
        P(f"{c}\t{n}\t{100*(g.libs_ge10reads>=3).mean():.1f}%\t{100*(g.libs_cpm_ge1>=3).mean():.1f}%\t{100*(g.libs_cpm_ge1>=20).mean():.1f}%\t{100*(g.libs_cpm_ge1>=0.1*nl).mean():.1f}%\t{100*(g.libs_ge10reads==0).mean():.1f}%\t{g.max_cpm.median():.2f}")
    P("\n# the same, split by UTRs in the r1.9 model")
    P("class\tUTRs\tgenes\tCPM>=1 in >=3 libs\tCPM>=1 in >=20 libs\tnever >=10 reads")
    for (c, u), g in sorted(pc.groupby(["v5c_class", "r19_utrs"]), key=lambda x: (x[0][0], x[0][1])):
        if len(g) >= 20:
            P(f"{c}\t{u}\t{len(g)}\t{100*(g.libs_cpm_ge1>=3).mean():.1f}%\t{100*(g.libs_cpm_ge1>=20).mean():.1f}%\t{100*(g.libs_ge10reads==0).mean():.1f}%")
