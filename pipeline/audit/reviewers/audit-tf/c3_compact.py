"""Compact blind cards: Pfam/SMART/PROSITE-profile domains merged per name (coords, best E), PANTHER, top hits.
Usage: c3_compact.py <scripts> <A> <set> [sprot_file ath_file]"""
import sys, collections, os
sys.path.insert(0, sys.argv[1])
import ipr_lib
A, SET = sys.argv[2], sys.argv[3]
spf = sys.argv[4] if len(sys.argv) > 4 else A + "/blast/sprot.tsv"
atf = sys.argv[5] if len(sys.argv) > 5 else A + "/blast/ath.tsv"
def blast(path, n):
    d = collections.defaultdict(list)
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if len(d[f[0]]) < n:
            q0, q1, s0, s1, ql, sl = int(f[6]), int(f[7]), int(f[8]), int(f[9]), int(f[12]), int(f[13])
            t = f[14].replace("RecName: Full=", "").split(";")[0]
            d[f[0]].append(f"{float(f[2]):.0f}%/q{(q1-q0+1)/ql:.0%}/s{(q1-q0+1)/sl:.0%} {t[:70]}")
    return d
sp = blast(spf, 2); at = blast(atf, 1)
ids = [l.rstrip("\n").split("\t") for l in open(f"{A}/out/{SET}.ids.tsv")][1:]
ipr = ipr_lib.load_ipr(A + "/out/ipr87_compact.tsv.gz", {x[0] for x in ids})
q = {}
for fa in (A + "/blast/query.faa", A + "/blast/query2.faa"):
    if os.path.exists(fa): q.update(ipr_lib.read_fasta(fa))
for i, x in enumerate(ids, 1):
    g = x[0]; hs = ipr.get(g, [])
    L = len(q.get(g, "")) or (hs[0]["len"] if hs else "?")
    dom = collections.OrderedDict()
    for h in sorted(hs, key=lambda h: h["start"]):
        if h["db"] not in ("Pfam", "SMART", "ProSiteProfiles"): continue
        nm = (h["desc"] if h["desc"] not in ("-", "") else h["iprdesc"])[:32]
        k = (h["db"][0:2], nm)
        try: e = float(h["evalue"])
        except ValueError: e = 0.0
        if k not in dom: dom[k] = [h["start"], h["end"], e, 1]
        else:
            dom[k][0] = min(dom[k][0], h["start"]); dom[k][1] = max(dom[k][1], h["end"]); dom[k][3] += 1
            dom[k][2] = min(dom[k][2], e) if h["db"] != "ProSiteProfiles" else max(dom[k][2], e)
    ds = "; ".join(f"{k[0]}:{k[1]}{'x'+str(v[3]) if v[3] > 1 else ''}[{v[0]}-{v[1]}]{'E' if k[0] != 'Pr' else 'S'}={v[2]:.0e}" for k, v in dom.items())
    pan = sorted({h["desc"][:55] for h in hs if h["db"] == "PANTHER"})
    cur = f" | CUR: {x[2]}={x[3]}" if len(x) > 2 and x[2] else ""
    print(f"[{i}] {g} L={L} | PUB: {x[1]}{cur}")
    print(f"   D: {ds or '-'} | PTHR: {' / '.join(pan) or '-'}")
    print(f"   SP: {' || '.join(sp.get(g, [])) or '-'} | AT: {' || '.join(at.get(g, [])) or '-'}")
