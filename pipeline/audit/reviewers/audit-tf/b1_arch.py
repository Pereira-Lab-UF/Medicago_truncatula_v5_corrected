"""Pfam/InterPro architecture frequencies of the 1,383, by published regulator family (raw INRAE InterProScan)."""
import sys, collections
sys.path.insert(0, sys.argv[1])
import pandas as pd, ipr_lib
OUT = sys.argv[2]
nt = pd.read_csv(OUT + "/the_1383.tsv", sep="\t", dtype=str).fillna("").set_index("gene_id")
ipr = ipr_lib.load_ipr(OUT + "/ipr87_compact.tsv.gz", set(nt.index))
rows = []
for g, r in nt.iterrows():
    hs = ipr.get(g, [])
    pf = [h for h in sorted(hs, key=lambda x: x["start"]) if h["db"] == "Pfam"]
    arch = "-".join(h["desc"] for h in pf) or "(no Pfam)"
    pan = sorted({h["desc"] for h in hs if h["db"] == "PANTHER" and ":" in h["acc"]})
    panf = sorted({h["desc"] for h in hs if h["db"] == "PANTHER" and ":" not in h["acc"]})
    iprs = sorted({(h["ipr"], h["iprdesc"]) for h in hs if h["ipr"]})
    rows.append(dict(gene_id=g, family=r.regulator, arch=arch, panther_fam="|".join(panf), panther_sub="|".join(pan),
                     iprs="; ".join(f"{a}:{b}" for a, b in iprs), n_hits=len(hs)))
d = pd.DataFrame(rows).set_index("gene_id")
d.to_csv(OUT + "/the_1383_domains.tsv", sep="\t")
for fam in ["C2H2", "WD40-like", "CCHC(Zn)", "Hap3/NF-YB", "GRF"]:
    sub = d[d.family == fam]
    print(f"\n=== {fam} n={len(sub)}; genes with no InterProScan hit at all: {(sub.n_hits == 0).sum()}")
    for a, n in collections.Counter(sub.arch).most_common(25):
        print(f"   {n:4d}  {a}")
    print("   PANTHER families (top 15):", collections.Counter(sub.panther_fam).most_common(15))
