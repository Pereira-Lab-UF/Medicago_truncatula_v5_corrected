#!/usr/bin/env python3
"""Co-expression of the pieces of each merged split gene across the INRAE MtExpress V3 atlas (1,941 libraries),
against two nulls: adjacent same-strand r1.9 gene pairs that were NOT merged, and random gene pairs.
Usage: mtexpress_merges.py <counts.matrix.gene.tsv> <split_genes_merged.tsv> <r1.9 gff3> <id_map.tsv.gz> <out_prefix>"""
import collections, csv, gzip, random, sys
import numpy as np, pandas as pd
M, MERGED, GFF, IDM, OUT = sys.argv[1:6]
random.seed(11)
df = pd.read_csv(M, sep="\t", index_col=0, low_memory=False)
df = df.loc[:, [c for c in df.columns if not c.startswith("Unnamed")]].astype("float32").fillna(0)
lib = df.sum(axis=0); df = df.loc[:, lib >= 1e6]; lib = lib[lib >= 1e6]
lc = np.log2(df / lib * 1e6 + 1)
expr_ok = (df >= 10).sum(axis=1) >= 20            # informative genes: >= 10 reads in >= 20 libraries
def corr(a, b):
    x, y = lc.loc[a].values, lc.loc[b].values
    if x.std() == 0 or y.std() == 0: return float("nan")
    return float(np.corrcoef(x, y)[0, 1])
# gene order per (seq, strand) from the r1.9 GFF3 (protein-coding only)
pos = {}
pc = set()
for l in open(GFF):
    if l.startswith("#"): continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    if f[2] == "mRNA":
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        pos[a["locus_tag"]] = (f[0], f[6], int(f[3]), int(f[4])); pc.add(a["locus_tag"])
merged = list(csv.DictReader(open(MERGED), delimiter="\t"))
in_merge = set()
rows = []
for r in merged:
    ps = [p for p in r["merged_from"].split(";") if p]
    in_merge.update(ps)
    ps = sorted([p for p in ps if p in pos], key=lambda p: pos[p][2])
    for a, b in zip(ps, ps[1:]):
        ok = bool(expr_ok.get(a, False) and expr_ok.get(b, False))
        rows.append(("merged", r["gene_id"], a, b, pos[b][2] - pos[a][3], ok, corr(a, b) if a in lc.index and b in lc.index else float("nan")))
# null 1: adjacent same-strand protein-coding pairs, neither in a merge, same distance range
bychr = collections.defaultdict(list)
for g, (c, s, a, b) in pos.items(): bychr[(c, s)].append((a, b, g))
adj = []
for k, v in bychr.items():
    v.sort()
    for (a1, b1, g1), (a2, b2, g2) in zip(v, v[1:]):
        if g1 in in_merge or g2 in in_merge: continue
        adj.append((g1, g2, a2 - b1))
random.shuffle(adj)
dist = sorted(r[4] for r in rows)
dmax = dist[int(0.95 * len(dist))]
n = 0
for g1, g2, d in adj:
    if d <= dmax and g1 in lc.index and g2 in lc.index:
        ok = bool(expr_ok.get(g1, False) and expr_ok.get(g2, False))
        rows.append(("adjacent, not merged (gap <= %d bp)" % dmax, "", g1, g2, d, ok, corr(g1, g2))); n += 1
        if n >= 6000: break
genes = [g for g in pc if g in lc.index and expr_ok.get(g, False)]
for _ in range(4000):
    g1, g2 = random.sample(genes, 2)
    rows.append(("random pair", "", g1, g2, -1, True, corr(g1, g2)))
t = pd.DataFrame(rows, columns=["set", "merged_gene", "gene_a", "gene_b", "gap_bp", "both_informative", "pearson_r_log2cpm"])
t.to_csv(OUT + ".pairs.tsv", sep="\t", index=False)
with open(OUT + ".summary.txt", "w") as fo:
    def P(*a):
        s = " ".join(str(x) for x in a); print(s); fo.write(s + "\n")
    P("# co-expression across MtExpress V3 (log2 CPM, Pearson r); pairs where both genes have >= 10 reads in >= 20 libraries")
    P("set\tpairs\tinformative\tmedian r\tr>=0.8\tr>=0.6\tr<0.3\tr<0")
    for s, g in t.groupby("set"):
        i = g[g.both_informative & g.pearson_r_log2cpm.notna()]
        P(f"{s}\t{len(g)}\t{len(i)}\t{i.pearson_r_log2cpm.median():.3f}\t{100*(i.pearson_r_log2cpm>=0.8).mean():.1f}%\t{100*(i.pearson_r_log2cpm>=0.6).mean():.1f}%\t{100*(i.pearson_r_log2cpm<0.3).mean():.1f}%\t{100*(i.pearson_r_log2cpm<0).mean():.1f}%")
    m = t[(t.set == "merged") & t.both_informative].sort_values("pearson_r_log2cpm")
    P("\n# merged pairs with the lowest co-expression (candidates for false merges)")
    for _, r in m.head(40).iterrows():
        P(f"{r.merged_gene}\t{r.gene_a}\t{r.gene_b}\tgap {r.gap_bp}\tr={r.pearson_r_log2cpm:.2f}")
