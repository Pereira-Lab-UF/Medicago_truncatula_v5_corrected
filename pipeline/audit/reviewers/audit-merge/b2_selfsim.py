#!/usr/bin/env python3
"""Pairwise similarity between the pieces of each merge (DIAMOND piece-vs-piece). Pieces of one split gene are different
parts of one protein and should not align to each other; tandem duplicates do. Writes out/b2_selfsim.tsv"""
import sys, collections
sys.path.insert(0, __import__("os").path.dirname(__file__))
from lib import *
OUT = A + "/out"
hits = {}
for line in open(A + "/dmnd/pieces_self.tsv"):
    f = line.rstrip("\n").split("\t")
    q, s = f[0], f[1]
    if q == s:
        continue
    pid, qs, qe, ss, se, qlen, slen, bits = float(f[2]), int(f[4]), int(f[5]), int(f[6]), int(f[7]), int(f[10]), int(f[11]), float(f[9])
    k = tuple(sorted((q, s)))
    shorter = min(qlen, slen)
    alen = max(qe - qs + 1, se - ss + 1)
    cov_short = min(qe - qs + 1, se - ss + 1) / shorter
    cov_q, cov_s = (qe - qs + 1) / qlen, (se - ss + 1) / slen
    v = dict(pid=pid, cov_short=cov_short, cov_min=min(cov_q, cov_s), bits=bits, len=alen)
    if k not in hits or bits > hits[k]["bits"]:
        hits[k] = v
rows = []
for r in tsv(OUT + "/merges.tsv"):
    ps = r["pieces"].split(";")
    best = None
    pairs = []
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            h = hits.get(tuple(sorted((ps[i], ps[j]))))
            if h:
                pairs.append((ps[i], ps[j], h))
                if best is None or h["bits"] > best[2]["bits"]:
                    best = (ps[i], ps[j], h)
    # adjacent pairs only
    adj = [hits.get(tuple(sorted((a, b)))) for a, b in zip(ps, ps[1:])]
    para = [h for h in adj if h and h["pid"] >= 40 and h["cov_short"] >= 0.5]
    rows.append(dict(merge_id=r["merge_id"], kind=r["kind"], n_pieces=len(ps), n_pairs_hit=len(pairs),
                     best_pair="" if not best else f"{best[0]}~{best[1]}", best_pid=round(best[2]["pid"], 1) if best else "",
                     best_cov_short=round(best[2]["cov_short"], 2) if best else "", best_len=best[2]["len"] if best else "",
                     adjacent_paralog_pairs=len(para), any_paralog_pair=any(h["pid"] >= 40 and h["cov_short"] >= 0.5 for _, _, h in pairs),
                     strong_paralog_pair=any(h["pid"] >= 70 and h["cov_short"] >= 0.7 for _, _, h in pairs)))
write_tsv(OUT + "/b2_selfsim.tsv", rows)
c = collections.Counter((r["kind"], r["any_paralog_pair"], r["strong_paralog_pair"]) for r in rows)
for k, v in sorted(c.items(), key=str):
    print(v, k)
