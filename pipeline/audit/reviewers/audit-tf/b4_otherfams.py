import sys, collections
import pandas as pd
OUT = sys.argv[1]
d = pd.read_csv(OUT + "/the_1383_domains.tsv", sep="\t", dtype=str).fillna("").set_index("gene_id")
big = {"C2H2", "WD40-like", "CCHC(Zn)", "Hap3/NF-YB", "GRF"}
sub = d[~d.family.isin(big)]
print("genes in other families:", len(sub))
for fam, grp in sorted(sub.groupby("family"), key=lambda x: -len(x[1])):
    c = collections.Counter(zip(grp.arch, grp.panther_fam))
    print(f"\n== {fam} (n={len(grp)})")
    for (a, p), n in c.most_common(6):
        print(f"   {n:3d}  {a[:90]}  || {p[:60]}")
