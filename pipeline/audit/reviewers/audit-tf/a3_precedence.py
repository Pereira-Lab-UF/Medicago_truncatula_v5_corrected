"""Reverse-engineer how INRAE r1.9 PRODUCT was composed from the source columns."""
import sys, collections, re
import pandas as pd
F = sys.argv[1]
s = pd.read_csv(F + "/annotation/MtrunA17r5.0-ANR-EGN-r1.9.summary.tsv", sep="\t", dtype=str).fillna("").set_index("LOCUS_TAG")
names = pd.read_csv(F + "/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gene_names.tsv", sep="\t", dtype=str).fillna("")
cur = names.groupby("locus_tag").agg(lambda x: "|".join(sorted(set(v for v in x if v)))).to_dict("index")
def low(x): return x.lower().strip()
def classify(g, r):
    p = r.PRODUCT; pl = low(p)
    has = []
    c = cur.get(g)
    if c and c["geneProduct"] and any(low(x) in pl or pl in low(x) for x in c["geneProduct"].split("|")): has.append("CUR")
    if r.BEST_HIT: has.append("UNIPROT")
    if r.REGULATOR and low(r.REGULATOR) in pl: has.append("REG")
    if r.ACTIVITY and low(r.ACTIVITY.replace("putative ", "")) in pl: has.append("ACT")
    if r.KINASE and low(r.KINASE) in pl: has.append("KIN")
    if r.IPR and pl.replace("putative ", "") and pl.replace("putative ", "") in low(r.IPR): has.append("IPR")
    if re.fullmatch(r"(putative|hypothetical) protein", pl): has.append("PLACEHOLDER")
    return has
avail = collections.Counter(); used = collections.Counter(); combo = collections.Counter(); ex = collections.defaultdict(list)
for g, r in s.iterrows():
    a = tuple(k for k, v in (("cur", g in cur), ("reg", r.REGULATOR != ""), ("act", r.ACTIVITY != ""), ("kin", r.KINASE != ""), ("ipr", r.IPR != ""), ("uni", r.BEST_HIT != "")) if v)
    u = tuple(classify(g, r))
    combo[(a, u)] += 1
    if len(ex[(a, u)]) < 2: ex[(a, u)].append((g, r.PRODUCT, r.REGULATOR, r.REGULATOR_TYPE, r.ACTIVITY, r.KINASE, r.IPR[:80], r.BEST_HIT[:60]))
for k, v in sorted(combo.items(), key=lambda x: -x[1])[:60]:
    print(v, "avail=", k[0], "used=", k[1]); [print("      ", e) for e in ex[k]]
