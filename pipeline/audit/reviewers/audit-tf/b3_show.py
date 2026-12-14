"""Print raw INRAE InterProScan evidence for selected genes. Usage: b3_show.py <scripts> <out> <genes_file or comma list> [dbs]"""
import sys
sys.path.insert(0, sys.argv[1])
import ipr_lib, pandas as pd, os
OUT = sys.argv[2]
arg = sys.argv[3]
genes = [l.split("\t")[0].strip() for l in open(arg)] if os.path.exists(arg) else arg.split(",")
genes = [g for g in genes if g.startswith("MtrunA17")]
dbs = tuple(sys.argv[4].split(",")) if len(sys.argv) > 4 else ("Pfam", "SMART", "ProSiteProfiles", "PANTHER", "CDD")
ipr = ipr_lib.load_ipr(OUT + "/ipr87_compact.tsv.gz", set(genes))
cl = pd.read_csv(OUT + "/the_1383_classified.tsv", sep="\t", dtype=str).fillna("").set_index("gene_id")
for g in genes:
    hs = ipr.get(g, [])
    L = hs[0]["len"] if hs else "?"
    extra = ""
    if g in cl.index:
        r = cl.loc[g]; extra = f" | {r['product']} | type={r.reg_type} | iTAK={r.itak_type} | mt4={r.mt4} | PlantTFDB={r.planttfdb_any}"
    print(f"## {g} len={L}{extra}")
    print("   ", ipr_lib.fmt(hs, dbs))
