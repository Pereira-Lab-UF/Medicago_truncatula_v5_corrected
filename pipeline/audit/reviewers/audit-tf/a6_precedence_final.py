"""Test A: how INRAE r1.9 PRODUCT relates to each source; precedence of the PlantTFcat/iTAK regulator label.
Usage: a6_precedence_final.py <INRAE FunctionalAnnotation dir> <out dir>"""
import sys, collections, re
import pandas as pd
F, OUT = sys.argv[1:3]
s = pd.read_csv(F + "/annotation/MtrunA17r5.0-ANR-EGN-r1.9.summary.tsv", sep="\t", dtype=str).fillna("").set_index("LOCUS_TAG")
names = pd.read_csv(F + "/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gene_names.tsv", sep="\t", dtype=str).fillna("")
curp = names.groupby("locus_tag").geneProduct.agg(lambda x: [v for v in x if v]).to_dict()
low = lambda x: x.lower().strip()
def used(g, r):
    p = low(r.PRODUCT); u = set()
    if any(low(c) and (low(c) in p or p in low(c)) for c in curp.get(g, [])): u.add("CUR")
    if r.BEST_HIT: u.add("UNI?")
    if r.REGULATOR and (low(r.REGULATOR) + " family") in p: u.add("REG")
    if r.ACTIVITY and low(r.ACTIVITY.replace("putative ", "")) in p: u.add("ACT")
    if r.KINASE and low(r.KINASE) in p: u.add("KIN")
    q = p.replace("putative ", "")
    if r.IPR and q and q in low(r.IPR): u.add("IPR")
    if re.fullmatch(r"(putative|hypothetical) protein", p): u.add("PLACEHOLDER")
    return u
rows = []
for g, r in s.iterrows():
    av = {k for k, v in (("CUR", bool(curp.get(g))), ("REG", r.REGULATOR != ""), ("ACT", r.ACTIVITY != ""), ("KIN", r.KINASE != ""),
                         ("IPR", r.IPR != ""), ("UNI", r.BEST_HIT != "")) if v}
    rows.append(dict(gene=g, avail=av, used=used(g, r), reg_type=r.REGULATOR_TYPE, reg=r.REGULATOR, product=r.PRODUCT))
d = pd.DataFrame(rows)
print("r1.9 protein-coding genes in summary.tsv:", len(d))
reg = d[d.avail.map(lambda a: "REG" in a)]
print("genes with a PlantTFcat/iTAK regulator call (REGULATOR column):", len(reg))
def cat(r):
    a, u = r.avail, r.used
    if "CUR" in a and "REG" not in u: return "curated name used, label not used"
    if "CUR" in a and "REG" in u: return "curated name used (curated text contains label)"
    if "UNI" in a and "REG" not in u: return "M. truncatula Swiss-Prot best-hit name used, label not used"
    if "REG" in u and "ACT" in u: return "label concatenated with E2P2 activity"
    if "REG" in u and "KIN" in u: return "label concatenated with iTAK kinase class"
    if "REG" in u: return "label used alone (the 'TF/regulator' name)"
    if "ACT" in u: return "E2P2 activity used, label dropped"
    if "KIN" in u: return "kinase class used, label dropped"
    if "IPR" in u: return "InterPro summary used, label dropped"
    return "other"
reg = reg.assign(cat=reg.apply(cat, axis=1))
print(reg.cat.value_counts().to_string())
# regulator vs InterPro only
only_ipr = reg[reg.avail.map(lambda a: not (a & {"CUR", "UNI", "ACT", "KIN"}))]
print(f"\nREG + (IPR or nothing) only, no curated/UniProt/E2P2/kinase: n={len(only_ipr)}; label used: {only_ipr.used.map(lambda u: 'REG' in u).sum()}")
act = reg[reg.avail.map(lambda a: "ACT" in a and not (a & {"CUR", "UNI", "KIN"}))]
print(f"REG + E2P2 activity (no curated/UniProt/kinase): n={len(act)}")
print(act.cat.value_counts().to_string())
print("   ...by regulator type (activity-only vs concatenated):")
print(pd.crosstab(act.reg_type, act.cat).to_string())
# Non-regulator genes: does IPR ever win over E2P2?
nr = d[d.avail.map(lambda a: "REG" not in a and "CUR" not in a and "UNI" not in a and "KIN" not in a and "ACT" in a and "IPR" in a)]
print(f"\nNon-regulator genes with E2P2 + IPR (no curated/UniProt/kinase): n={len(nr)}; ACT used: {nr.used.map(lambda u: 'ACT' in u).sum()}; IPR only: {nr.used.map(lambda u: u == {'IPR'}).sum()}")
reg[["gene", "reg", "reg_type", "product", "cat"]].to_csv(OUT + "/precedence_regulator_genes.tsv", sep="\t", index=False)
# The project's 3,458 = label used alone + concatenations (no curated): check
n_lab = reg.cat.isin(["label used alone (the 'TF/regulator' name)", "label concatenated with E2P2 activity", "label concatenated with iTAK kinase class"]).sum()
print("\nPRODUCT carries the regulator label and no curated name:", n_lab)
