"""Blind evidence cards for the audit samples: published name, raw INRAE InterProScan r87 domains and my own BLAST hits.
No project description/verdict/rationale is read. Usage: c2_cards.py <scripts> <A> <set name> [extra ids comma list]"""
import sys, collections, os
sys.path.insert(0, sys.argv[1])
import ipr_lib
A, SET = sys.argv[2], sys.argv[3]
def blast(path, n):
    d = collections.defaultdict(list)
    if not os.path.exists(path): return d
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if len(d[f[0]]) < n:
            q0, q1, s0, s1, ql, sl = int(f[6]), int(f[7]), int(f[8]), int(f[9]), int(f[12]), int(f[13])
            t = f[14]
            d[f[0]].append(f"{float(f[2]):.0f}%id q{q0}-{q1}/{ql}({(q1-q0+1)/ql:.0%}) s{s0}-{s1}/{sl}({(s1-s0+1)/sl:.0%}) E={f[10]} | {t[:95]}")
    return d
sp = blast(A + "/blast/sprot.tsv", 4); at = blast(A + "/blast/ath.tsv", 2)
if SET == "extra":
    ids = [(g, "", "", "", "") for g in sys.argv[4].split(",")]
else:
    ids = [l.rstrip("\n").split("\t") for l in open(f"{A}/out/{SET}.ids.tsv")][1:]
ipr = ipr_lib.load_ipr(A + "/out/ipr87_compact.tsv.gz", {x[0] for x in ids})
q = ipr_lib.read_fasta(A + "/blast/query.faa")
for i, x in enumerate(ids, 1):
    g = x[0]; hs = ipr.get(g, [])
    L = len(q.get(g, "")) or (hs[0]["len"] if hs else "?")
    print(f"\n[{i}] {g} len={L} | PUBLISHED: {x[1]}" + (f" | CURATED: {x[2]} = {x[3]} ({x[4]})" if len(x) > 2 and x[2] else ""))
    print("   DOM:", ipr_lib.fmt(hs, ("Pfam", "SMART", "ProSiteProfiles", "CDD")) or "(none)")
    pan = sorted({(h["acc"], h["desc"]) for h in hs if h["db"] == "PANTHER"})
    print("   PANTHER:", "; ".join(f"{a} {b}" for a, b in pan) or "(none)")
    for k, h in enumerate(sp.get(g, [])): print(f"   SP{k+1}: {h}")
    if not sp.get(g): print("   SP: (no Swiss-Prot hit E<=1e-5)")
    for k, h in enumerate(at.get(g, [])): print(f"   AT{k+1}: {h}")
