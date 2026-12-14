#!/usr/bin/env python3
"""Test D: conservation of r1.9 proteins in three other legume reference proteomes (UniProt: Glycine max UP000008827,
Cicer arietinum UP000087171, Phaseolus vulgaris UP000000226); DIAMOND --more-sensitive, e <= 1e-5, k = 5 per species.
Per gene: best hit over the three species; 'full-length' = query and subject both covered >= 70 % (alignment span);
'partial-of-longer' = query covered >= 70 % but subject < 50 % (the ORF is a piece of a longer legume protein);
any hit. Classes are compared with retained protein-coding genes re-weighted to each class's protein-length distribution.
Hit names are scanned for transposon words."""
import collections, gzip, re, sys
import numpy as np, pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, wilson
SP = ["gmax", "carietinum", "pvulgaris"]
title = {}
for sp in SP:
    for line in gzip.open(f"{A}/dl/{sp}/{sp}.fasta.gz", "rt"):
        if line[0] == ">":
            k = line[1:].split()[0]
            m = re.search(r" (.*?) OS=", line)
            title[k] = m.group(1) if m else ""
best = {}
nsp = collections.defaultdict(set)
for sp in SP:
    for line in open(f"{A}/data/r19_vs_{sp}.tsv"):
        f = line.rstrip("\n").split("\t")
        q = (int(f[7]) - int(f[6]) + 1) / int(f[12]); s = (int(f[9]) - int(f[8]) + 1) / int(f[13])
        pid = float(f[2]); bits = float(f[11])
        h = dict(sp=sp, sid=f[1], pid=pid, qcov=q, scov=s, bits=bits, slen=int(f[13]), qlen=int(f[12]), title=title.get(f[1], ""))
        g = f[0]
        if min(q, s) >= 0.7:
            nsp[g].add(sp)
        b = best.get(g)
        # rank: full-length first, then bitscore
        key = (min(q, s) >= 0.7, bits)
        if b is None or key > b[0]:
            best[g] = (key, h)
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
d = pd.DataFrame(index=B.index)
d["fate"] = B.fate; d["aa"] = B.aa
for k in ("sp", "sid", "pid", "qcov", "scov", "slen", "title"):
    d["best_" + k] = [best[g][1][k] if g in best else ("" if k in ("sp", "sid", "title") else np.nan) for g in d.index]
d["any_hit"] = d.index.isin(list(best))
d["full"] = [len(nsp.get(g, ())) > 0 for g in d.index]
d["n_species_full"] = [len(nsp.get(g, ())) for g in d.index]
d["partial_of_longer"] = (d.best_qcov >= 0.7) & (d.best_scov < 0.5)
TE = re.compile(r"transpos|retrotrans|gag|pol\b|polyprotein|reverse transcriptase|integrase|RNase H|copia|gypsy|helitron|MULE|hAT|CACTA|Tnp", re.I)
d["te_named_hit"] = d.best_title.fillna("").map(lambda s: bool(TE.search(s)))
d.to_csv(A + "/out/D_legume_per_gene.tsv", sep="\t")
bins = [0, 50, 75, 100, 150, 200, 300, 500, 100000]
d["lbin"] = pd.cut(d.aa, bins, right=False)
pc = d[d.fate == "protein_coding"]
pc_rate = pc.groupby("lbin", observed=False)[["any_hit", "full", "partial_of_longer"]].mean()
rows = []
for c in ["protein_coding", "unsupported_orf", "pseudogene", "gene_fragment", "transposable_element", "lncRNA_candidate"]:
    y = d[d.fate == c]
    w = y.lbin.value_counts(normalize=True).reindex(pc_rate.index).fillna(0)
    exp_full = float((pc_rate.full * w).sum()); exp_any = float((pc_rate.any_hit * w).sum())
    k = int(y.full.sum()); lo, hi = wilson(k, len(y))
    rows.append(dict(cls=c, n=len(y), median_aa=int(y.aa.median()), any_hit=f"{y.any_hit.mean():.1%}",
                     full_length=f"{k/len(y):.1%} ({lo:.1%}-{hi:.1%})", full_in_all3=f"{(y.n_species_full == 3).mean():.1%}",
                     partial_of_longer=f"{y.partial_of_longer.mean():.1%}", te_named_best_hit=f"{y.te_named_hit.mean():.1%}",
                     pc_expected_any=f"{exp_any:.1%}", pc_expected_full=f"{exp_full:.1%}"))
pd.set_option("display.width", 250)
print(pd.DataFrame(rows).to_string(index=False))
print("\nretained protein-coding by length bin (any / full-length):")
print(pc_rate.round(3).to_string())
u = d[d.fate == "unsupported_orf"]
print("\nunsupported_orf with a full-length legume homolog:", int(u.full.sum()), "; of these with a TE-named best hit:",
      int((u.full & u.te_named_hit).sum()), "; best-hit identity quantiles:", u[u.full].best_pid.quantile([.1, .5, .9]).round(1).to_dict())
print("their best-hit names (top 15):")
print(u[u.full].best_title.str.slice(0, 60).value_counts().head(15).to_string())
