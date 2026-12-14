"""Exploratory: relation of INRAE summary.tsv PRODUCT/REGULATOR to iTAK and PlantTFcat raw outputs."""
import sys, collections, re
import pandas as pd
F = sys.argv[1]
summ = pd.read_csv(F + "/annotation/MtrunA17r5.0-ANR-EGN-r1.9.summary.tsv", sep="\t", dtype=str).fillna("")
print("summary rows", len(summ), "unique loci", summ.LOCUS_TAG.nunique())
itak = {}
for l in open(F + "/sources/iTAK/MtrunA17r5.0-ANR-EGN-r1.9.iTAK.tf_classification.txt"):
    f = l.rstrip("\n").split("\t"); itak[f[0]] = f[1:]
ptfc = collections.defaultdict(list)
for l in open(F + "/sources/PlantTFcat/MtrunA17r5.0-ANR-EGN-r1.9.PlantTFcat.tf.txt"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "family": continue
    ptfc[f[3]].append((f[0], f[1]))
print("iTAK genes", len(itak), collections.Counter(v[1] for v in itak.values()))
print("PlantTFcat genes", len(ptfc), "rows", sum(len(v) for v in ptfc.values()))
print("PlantTFcat family_type counts (rows):", collections.Counter(t for v in ptfc.values() for _, t in v).most_common(30))
s = summ.set_index("LOCUS_TAG")
reg = s[s.REGULATOR != ""]
print("genes with REGULATOR", len(reg))
print("REGULATOR_TYPE counts:", reg.REGULATOR_TYPE.value_counts().to_dict())
# Does REGULATOR come from iTAK or PlantTFcat?
n_it = n_pt = n_both = n_none = 0
mism = []
for g, r in reg.iterrows():
    it = itak.get(g); pt = ptfc.get(g, [])
    a = it is not None and r.REGULATOR == it[0]
    b = any(r.REGULATOR == x[0] for x in pt)
    if a and b: n_both += 1
    elif a: n_it += 1
    elif b: n_pt += 1
    else:
        n_none += 1; mism.append((g, r.REGULATOR, r.REGULATOR_TYPE, it, pt))
print("REGULATOR == iTAK family only", n_it, "== PlantTFcat family only", n_pt, "both", n_both, "neither", n_none)
for m in mism[:15]: print("  mism", m)
# REGULATOR_TYPE vs sources
c = collections.Counter()
for g, r in reg.iterrows():
    it = itak.get(g); pt = ptfc.get(g, [])
    src = "iTAK" if (it and r.REGULATOR == it[0]) else ("PTFC" if any(r.REGULATOR == x[0] for x in pt) else "?")
    c[(src, r.REGULATOR_TYPE)] += 1
for k, v in sorted(c.items(), key=lambda x: -x[1]): print("  ", k, v)
# genes in iTAK or PlantTFcat without REGULATOR
it_only = [g for g in itak if g in s.index and s.loc[g, "REGULATOR"] == ""]
pt_only = [g for g in ptfc if g in s.index and s.loc[g, "REGULATOR"] == ""]
print("iTAK genes without REGULATOR:", len(it_only), collections.Counter(itak[g][1] for g in it_only))
print("PlantTFcat genes without REGULATOR:", len(pt_only), collections.Counter(t for g in pt_only for _, t in ptfc[g]).most_common(10))
