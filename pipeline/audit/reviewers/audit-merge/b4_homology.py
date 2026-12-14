#!/usr/bin/env python3
"""B3: homolog geometry of every merge (own DIAMOND --more-sensitive runs of the merged and the piece proteins against
Swiss-Prot 2026_03 and the Arabidopsis proteome; all HSPs per target).
For the top-3 homologs of the merged protein (by bit score, pid >= 30, bits >= 50):
  tandem_dup        >=2 pieces each cover >=50 % of the same homolog at overlapping ranges (overlap >= 50 % of the shorter),
                    or the merged protein hits that homolog twice (two HSPs, each >=50 % of it, on the same region)
  e2e_complementary merged covers >=70 % of the homolog and >=70 % of itself, length ratio 0.75-1.33, >=2 pieces hit it in
                    adjacent, non-overlapping (<30 %) ranges in genomic order, and no piece alone covers >=80 % of it
  e2e_partial       merged end-to-end as above, the best piece covers <80 % of the homolog (and >=15 points less)
  complete_plus     one piece alone covers >=85 % of the homolog and the merged protein is >=1.25x the homolog
  merged_too_long   merged covers the homolog >=70 % but is >=1.5x its length
  weak              a homolog exists but none of the above
  none              no homolog
Merge class = first of: tandem_dup > e2e_complementary > e2e_partial > complete_plus > merged_too_long > weak > none.
Writes out/b4_homology.tsv"""
import collections, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *

OUT = A + "/out"
SPONLY = len(sys.argv) > 1 and sys.argv[1] == "sponly"   # reviewed (Swiss-Prot) homologs only
H = collections.defaultdict(lambda: collections.defaultdict(list))  # query -> subject -> HSPs
for db in ("sprot", "ath"):
    for line in open(f"{A}/dmnd/q_{db}.tsv"):
        f = line.rstrip("\n").split("\t")
        H[f[0]][f[1]].append(dict(pid=float(f[2]), qs=int(f[4]), qe=int(f[5]), ss=int(f[6]), se=int(f[7]), bits=float(f[9]),
                                  qlen=int(f[10]), slen=int(f[11])))
for q in H:
    for s in H[q]:
        H[q][s].sort(key=lambda h: -h["bits"])


def ovl1(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


def chain(hs):
    """greedy colinear chain of HSPs (by bit score): no overlap (>10 aa) on query or subject, same order on both.
    Returns (query bp covered, subject bp covered, subject span (min, max))."""
    ch = []
    for h in hs:
        ok = True
        for c in ch:
            if ovl1((h["qs"], h["qe"]), (c["qs"], c["qe"])) > 10 or ovl1((h["ss"], h["se"]), (c["ss"], c["se"])) > 10:
                ok = False
                break
            if (h["qs"] < c["qs"]) != (h["ss"] < c["ss"]):
                ok = False
                break
        if ok:
            ch.append(h)
    q = sum(h["qe"] - h["qs"] + 1 for h in ch)
    sb = sum(h["se"] - h["ss"] + 1 for h in ch)
    return q, sb, (min(h["ss"] for h in ch), max(h["se"] for h in ch))


def classify(mid, pieces):
    mh = H.get("M:" + mid, {})
    subs = sorted(((s, hs[0]) for s, hs in mh.items() if hs[0]["pid"] >= 30 and hs[0]["bits"] >= 50
                   and (not SPONLY or s.startswith("sp|"))), key=lambda x: -x[1]["bits"])[:3]
    if not subs:
        # pieces may still have homologs (merged protein without one is itself informative)
        return dict(cls="none", subj="", detail="")
    found = collections.OrderedDict()
    for s, m in subs:
        LH, LM = m["slen"], m["qlen"]
        cq, cs, _ = chain(mh[s])
        mq, ms = min(1.0, cq / LM), min(1.0, cs / LH)
        ph = []
        for i, p in enumerate(pieces):
            hs = H.get("P:" + p, {}).get(s, [])
            hs = [h for h in hs if h["pid"] >= 30]
            if hs:
                cq, cs, span = chain(hs)
                h = dict(hs[0], ss=span[0], se=span[1])
                ph.append((i, p, h, min(1.0, cs / LH)))
        # tandem signature
        tandem = False
        for a in range(len(ph)):
            for b in range(a + 1, len(ph)):
                ra, rb = (ph[a][2]["ss"], ph[a][2]["se"]), (ph[b][2]["ss"], ph[b][2]["se"])
                o = ovl1(ra, rb)
                if ph[a][3] >= 0.5 and ph[b][3] >= 0.5 and o >= 0.5 * min(ra[1] - ra[0] + 1, rb[1] - rb[0] + 1):
                    tandem = True
        mm = [h for h in mh[s] if (h["se"] - h["ss"] + 1) / LH >= 0.5]
        for a in range(len(mm)):
            for b in range(a + 1, len(mm)):
                if ovl1((mm[a]["qs"], mm[a]["qe"]), (mm[b]["qs"], mm[b]["qe"])) == 0 and \
                        ovl1((mm[a]["ss"], mm[a]["se"]), (mm[b]["ss"], mm[b]["se"])) >= 0.5 * LH:
                    tandem = True
        best_piece = max((x[3] for x in ph), default=0.0)
        e2e = mq >= 0.7 and ms >= 0.7 and 0.75 <= LM / LH <= 1.33
        comp = False
        if len(ph) >= 2:
            rngs = [(x[0], (x[2]["ss"], x[2]["se"])) for x in ph]
            ok = True
            for a in range(len(rngs)):
                for b in range(a + 1, len(rngs)):
                    ra, rb = rngs[a][1], rngs[b][1]
                    if ovl1(ra, rb) >= 0.3 * min(ra[1] - ra[0] + 1, rb[1] - rb[0] + 1):
                        ok = False
            in_order = all(rngs[k][1][0] < rngs[k + 1][1][0] for k in range(len(rngs) - 1))
            comp = ok and in_order
        gain = ms - best_piece
        if tandem:
            c = "tandem_dup"
        elif e2e and comp and gain >= 0.15:
            c = "e2e_complementary"
        elif e2e and gain >= 0.15:
            c = "e2e_partial"
        elif best_piece >= 0.85 and LM >= 1.25 * LH:
            c = "complete_plus"
        elif ms >= 0.7 and LM >= 1.5 * LH:
            c = "merged_too_long"
        elif e2e and gain >= 0.05:
            c = "e2e_small_gain"
        elif e2e:
            c = "e2e_no_gain"
        elif ms >= 0.5 and gain >= 0.15:
            c = "partial_gain"
        else:
            c = "weak"
        found[s] = (c, f"{s.split('|')[-1] if '|' in s else s}:pid{m['pid']:.0f}:mq{mq:.2f}:ms{ms:.2f}:LM/LH{LM / LH:.2f}:bestpiece{best_piece:.2f}:gain{gain:.2f}:np{len(ph)}")
    order = ["tandem_dup", "e2e_complementary", "e2e_partial", "complete_plus", "merged_too_long", "e2e_small_gain",
             "e2e_no_gain", "partial_gain", "weak"]
    for c in order:
        for s, (cc, d) in found.items():
            if cc == c:
                return dict(cls=c, subj=s, detail=d)


rows = []
for r in tsv(OUT + "/merges.tsv"):
    ps = r["pieces"].split(";")
    res = classify(r["merge_id"], ps)
    # best homolog coverage of merged vs best piece (any subject), the project's rule-1 quantity, for reference
    def bestcov(q):
        return max((min((h[0]["qe"] - h[0]["qs"] + 1) / h[0]["qlen"], (h[0]["se"] - h[0]["ss"] + 1) / h[0]["slen"])
                    for s, h in H.get(q, {}).items() if h[0]["pid"] >= 35), default=0.0)
    rows.append(dict(merge_id=r["merge_id"], kind=r["kind"], n_pieces=len(ps), homology=res["cls"], homolog=res["subj"],
                     detail=res["detail"], merged_best_mincov=round(bestcov("M:" + r["merge_id"]), 2),
                     best_piece_mincov=round(max(bestcov("P:" + p) for p in ps), 2)))
write_tsv(OUT + ("/b4_homology_sponly.tsv" if SPONLY else "/b4_homology.tsv"), rows)
for kind in ("eviann", "rebuilt", "single-piece replacement"):
    print(kind, collections.Counter(r["homology"] for r in rows if r["kind"] == kind).most_common())
