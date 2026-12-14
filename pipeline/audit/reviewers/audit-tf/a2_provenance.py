"""Provenance of REGULATOR/REGULATOR_TYPE and the PRODUCT template for regulator genes."""
import sys, collections, re
import pandas as pd
F = sys.argv[1]
s = pd.read_csv(F + "/annotation/MtrunA17r5.0-ANR-EGN-r1.9.summary.tsv", sep="\t", dtype=str).fillna("").set_index("LOCUS_TAG")
itak = {}
for l in open(F + "/sources/iTAK/MtrunA17r5.0-ANR-EGN-r1.9.iTAK.tf_classification.txt"):
    f = l.rstrip("\n").split("\t"); itak[f[0]] = f[1:]
ptfc = collections.defaultdict(list)
for l in open(F + "/sources/PlantTFcat/MtrunA17r5.0-ANR-EGN-r1.9.PlantTFcat.tf.txt"):
    f = l.rstrip("\n").split("\t")
    if f[0] == "family": continue
    ptfc[f[3]].append((f[0], f[1]))
reg = s[s.REGULATOR != ""]
cat = collections.Counter(); ex = collections.defaultdict(list)
for g, r in reg.iterrows():
    pt = ptfc.get(g, []); it = itak.get(g)
    ptm = [x for x in pt if x[0] == r.REGULATOR and x[1] == r.REGULATOR_TYPE]
    itm = it is not None and it[0] == r.REGULATOR and it[1] == r.REGULATOR_TYPE
    if ptm: k = "PlantTFcat family+type"
    elif itm: k = "iTAK family+type(TF/TR)"
    elif it is not None and it[0] == r.REGULATOR: k = "iTAK family, other type"
    elif any(x[0] == r.REGULATOR for x in pt): k = "PlantTFcat family, other type"
    else: k = "unexplained"
    k2 = ("PTFC call" if pt else "no PTFC") + "/" + ("iTAK call" if it else "no iTAK")
    cat[(k, k2)] += 1; ex[(k, k2)].append(g)
for k, v in sorted(cat.items(), key=lambda x: -x[1]): print(k, v, ex[k][:3])
# iTAK family + type 'transcription factor' etc: which iTAK type?
print()
c = collections.Counter()
for g, r in reg.iterrows():
    it = itak.get(g); pt = ptfc.get(g, [])
    if not pt and it: c[(it[1], r.REGULATOR_TYPE)] += 1
print("genes with iTAK call only (no PlantTFcat): (iTAK type, REGULATOR_TYPE) ->", c)
# multiple PlantTFcat calls: which is chosen?
multi = [g for g in reg.index if len(ptfc.get(g, [])) > 1]
print("genes with >1 PlantTFcat row:", len(multi))
for g in multi[:8]: print("  ", g, ptfc[g], "->", s.loc[g, "REGULATOR"], "|", s.loc[g, "REGULATOR_TYPE"], "|", s.loc[g, "PRODUCT"])
# Product template for regulator genes
print()
pat = collections.Counter(); pex = {}
for g, r in reg.iterrows():
    p = r.PRODUCT
    t = re.sub(re.escape(r.REGULATOR), "<FAM>", p, flags=re.I)
    t = re.sub(re.escape(r.REGULATOR_TYPE), "<TYPE>", t, flags=re.I) if r.REGULATOR_TYPE else t
    t2 = t if "<FAM>" in t else "OTHER"
    pat[t2] += 1; pex.setdefault(t2, (g, p, r.REGULATOR, r.REGULATOR_TYPE))
for k, v in pat.most_common(25): print(v, "|", k, "|", pex[k])
