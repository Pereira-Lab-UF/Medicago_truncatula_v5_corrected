import sys, collections
import pandas as pd
F, OUT = sys.argv[1:3]
nt = pd.read_csv(OUT + "/the_1383.tsv", sep="\t", dtype=str).fillna("").set_index("gene_id")
pt = pd.read_csv(F + "/sources/PlantTFcat/MtrunA17r5.0-ANR-EGN-r1.9.PlantTFcat.tf.txt", sep="\t", dtype=str).fillna("")
print("PlantTFcat family -> family_type (all genes):")
ft = pt.groupby("family").family_type.agg(lambda x: "|".join(sorted(set(x))))
fams = ["C2H2", "WD40-like", "CCHC(Zn)", "Hap3/NF-YB", "GRF", "C3H", "AUX-IAA", "OFP", "BED-type(Zn)", "LIM", "TUBBY", "FHA-SMAD", "bZIP", "MYB/SANT", "LisH", "C2C2-CO-like", "CW-Zn", "ARID", "TIFY", "B3-Domain", "Znf-B", "RR-A-type", "DDT", "TTF-type(Zn)", "C3H-WRC/GRF", "MYB-HB-like", "JmjC", "Lambda-DB", "bHLH"]
for f in fams: print(f"  {f:15s} {ft.get(f, '?')}")
print("\nproduct examples and type for the 1,383 by family (top 12):")
for f in fams[:12]:
    sub = nt[nt.regulator == f]
    print(f"  {f}: n={len(sub)}  types={dict(collections.Counter(sub.reg_type))}  iTAK={dict(collections.Counter(sub.itak_type))}")
    print("     e.g.", sub["product"].value_counts().head(3).to_dict())
# IPR accs that triggered the PlantTFcat call for these genes
pt1 = pt.set_index("seq_realacc")
print("\nIPR accession sets triggering PlantTFcat calls for the 1,383, by family:")
for f in ["C2H2", "WD40-like", "CCHC(Zn)", "Hap3/NF-YB", "GRF"]:
    c = collections.Counter()
    for g in nt.index[nt.regulator == f]:
        if g in pt1.index:
            rr = pt1.loc[[g]]
            for _, x in rr[rr.family == f].iterrows():
                c[x.ipr_accs] += 1
    print(f"  {f}: {c.most_common(8)}")
