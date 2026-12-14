#!/usr/bin/env python3
"""B5: BRAKER3 (the v6 authors' own annotation, a different gene finder from EviAnn) on v6.
Pieces are placed on v6 by the Liftoff projection of r1.9 (t2t/work/v5_lift.tsv, CDS on v6). Does one BRAKER3 transcript
with a real CDS overlap >=30 % (and >=50 %) of every piece's CDS, or are the pieces in different BRAKER3 genes?
Writes out/b5_braker.tsv"""
import bisect, collections, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *

OUT = A + "/out"
lift = {r["gene_id"]: r for r in tsv(S + "/t2t/work/v5_lift.tsv")}


def segs(s):
    return merge_iv([tuple(map(int, x.split("-"))) for x in s.split(",") if x])


br = []
for r in tsv(S + "/t2t/work/braker.tsv"):
    if int(r["cds_len"]) > 3:
        br.append(dict(tx=r["tx_id"], gene=r["gene_id"], chr=r["chr"], strand=r["strand"], cds=segs(r["cds"])))
idx = collections.defaultdict(list)
for b in br:
    idx[(b["chr"], b["strand"])].append((b["cds"][0][0], b["cds"][-1][1], b))
for k in idx:
    idx[k].sort(key=lambda x: x[0])
starts = {k: [x[0] for x in v] for k, v in idx.items()}
MAXL = max(x[1] - x[0] for v in idx.values() for x in v)
rows = []
for r in tsv(OUT + "/merges.tsv"):
    ps = r["pieces"].split(";")
    L = {p: lift.get(p) for p in ps}
    ok = [p for p in ps if L[p] and L[p]["cds"]]
    if len(ok) < len(ps) or len({(L[p]["chr"], L[p]["strand"]) for p in ok}) != 1:
        rows.append(dict(merge_id=r["merge_id"], kind=r["kind"], braker="pieces not all lifted to one v6 strand"))
        continue
    ch, st = L[ok[0]]["chr"], L[ok[0]]["strand"]
    pc = {p: segs(L[p]["cds"]) for p in ps}
    lo, hi = min(c[0][0] for c in pc.values()), max(c[-1][1] for c in pc.values())
    v = idx.get((ch, st), [])
    i = bisect.bisect_left(starts.get((ch, st), []), lo - MAXL)
    cand = []
    while i < len(v) and v[i][0] <= hi:
        if v[i][1] >= lo:
            cand.append(v[i][2])
        i += 1
    fr = {b["tx"]: [ovl(pc[p], b["cds"]) / ilen(pc[p]) for p in ps] for b in cand}
    best = max(cand, key=lambda b: (min(fr[b["tx"]]), sum(fr[b["tx"]])), default=None)
    bmin = min(fr[best["tx"]]) if best else 0
    gp = [sorted({b["gene"] for b in cand if fr[b["tx"]][j] >= 0.3}) for j in range(len(ps))]
    sep = all(gp) and bmin < 0.3 and len({g for x in gp for g in x}) >= 2
    call = "support50" if bmin >= 0.5 else "support30" if bmin >= 0.3 else "separate" if sep else "uninformative"
    rows.append(dict(merge_id=r["merge_id"], kind=r["kind"], braker=call, braker_best_tx=best["tx"] if best else "",
                     braker_min_piece_frac=round(bmin, 3), braker_genes_per_piece=" | ".join(",".join(x) for x in gp)))
write_tsv(OUT + "/b5_braker.tsv", rows)
for kind in ("eviann", "rebuilt"):
    print(kind, collections.Counter(r["braker"] for r in rows if r["kind"] == kind))
