#!/usr/bin/env python3
"""homolog support (SwissProt non-Medicago + Arabidopsis) for every junction between the pieces of a merged gene"""
import sys, collections, csv
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from rv_lib import fasta, tsv
D = sys.argv[1]; R = D + "/v5c2/review/review-annot"
M = fasta(R + "/blast/merged.faa")
rows = {r["gene"]: r for r in csv.DictReader(open(R + "/s5_merges.tsv"), delimiter="\t")}
title = {}
for l in open(R + "/blast/merged_vs_sp.tsv"):
    f = l.rstrip("\n").split("\t"); title[f[1]] = f[13][:70]
pm = collections.defaultdict(list)
for l in open(R + "/blast/pieces_vs_merged.tsv"):
    q, s, pid, ln, ql, sl, qs, qe, ss, se, ev, bs, nid = l.split("\t")
    p, g = q.split("|")
    if s == g and float(pid) >= 80: pm[(g, p)].append((int(ss), int(se), int(qe) - int(qs) + 1))
H = collections.defaultdict(lambda: collections.defaultdict(list))
slen = {}
for l in open(R + "/blast/merged_vs_homologs.tsv"):
    q, s, pid, ln, ql, sl, qs, qe, ss, se, ev, bs, nid = l.split("\t")
    H[q][s].append((int(qs), int(qe), int(ss), int(se), float(pid), float(bs)))
    slen[s] = int(sl)
out = []
for g, seq in M.items():
    r = rows[g]; L = len(seq)
    pieces = r["pieces"].split(";")
    regs = []
    for p in pieces:
        h = pm.get((g, p))
        if h:
            # main region: the HSP set; use weighted extent
            regs.append((min(x[0] for x in h), max(x[1] for x in h), p))
    regs.sort()
    juncs = []
    for i in range(len(regs) - 1):
        a, b = regs[i][1], regs[i + 1][0]
        juncs.append((min(a, b), max(a, b), regs[i][2], regs[i + 1][2], min(regs[i][1] - regs[i][0] + 1, regs[i + 1][1] - regs[i + 1][0] + 1)))
    if not juncs:
        out.append(dict(gene=g, junction="none(pieces not mapped)", n_span=0, n_chain=0, n_twice=0, n_side=0, best_span="", best_twice="", verdict="NOJUNCTION", **{k: r[k] for k in ("source", "merged_aa", "piece_aa", "piece_cov", "pp_cov", "pp_id", "tier", "manual", "desc")}))
        continue
    for jl, jr, pa, pb, small in juncs:
        mg = max(5, min(15, small // 2))
        n_span = n_chain = n_twice = n_side = 0
        bs_, bt_ = "", ""
        subj = sorted(H.get(g, {}).items(), key=lambda kv: -max(x[5] for x in kv[1]))
        for s, hs in subj:
            span = any(x[0] <= jl - mg and x[1] >= jr + mg for x in hs)
            left = [x for x in hs if x[1] <= jr + mg and x[1] - x[0] >= 25]
            right = [x for x in hs if x[0] >= jl - mg and x[1] - x[0] >= 25]
            left = [x for x in left if (x[0] + x[1]) / 2 < (jl + jr) / 2]
            right = [x for x in right if (x[0] + x[1]) / 2 > (jl + jr) / 2]
            chain = twice = False
            for a in left:
                for b in right:
                    o = min(a[3], b[3]) - max(a[2], b[2]) + 1
                    sh = min(a[3] - a[2] + 1, b[3] - b[2] + 1)
                    if o >= 0.6 * sh and sh >= 0.3 * slen[s]: twice = True
                    elif b[2] >= a[3] - 0.2 * sh and o < 0.3 * sh: chain = True
            if span:
                n_span += 1
                if not bs_: bs_ = f"{s}({slen[s]}aa) {title.get(s, '')[:50]}"
            elif chain: n_chain += 1
            elif twice:
                n_twice += 1
                if not bt_: bt_ = f"{s}({slen[s]}aa) {title.get(s, '')[:50]}"
            elif left or right: n_side += 1
        if n_span + n_chain >= 2 and n_span + n_chain >= n_twice: v = "SUPPORTED"
        elif n_twice >= 2 and n_twice > n_span + n_chain: v = "TWICE(tandem-copy signature)"
        elif n_span + n_chain == 1 and n_twice == 0: v = "weak(1 homolog spans)"
        elif n_span + n_chain == 0 and n_twice == 0 and n_side >= 3: v = "SIDE_ONLY(no homolog spans)"
        elif n_span + n_chain + n_twice + n_side == 0: v = "no homolog"
        else: v = "mixed"
        out.append(dict(gene=g, junction=f"{pa}|{pb}@{jl}-{jr}", n_span=n_span, n_chain=n_chain, n_twice=n_twice, n_side=n_side, best_span=bs_, best_twice=bt_, verdict=v,
                        **{k: r[k] for k in ("source", "merged_aa", "piece_aa", "piece_cov", "pp_cov", "pp_id", "tier", "manual", "desc")}))
with open(R + "/s6_junctions.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(out)
c = collections.Counter(o["verdict"] for o in out)
print("junctions:", len(out)); print(c)
# gene-level worst verdict
order = ["TWICE(tandem-copy signature)", "SIDE_ONLY(no homolog spans)", "mixed", "NOJUNCTION", "no homolog", "weak(1 homolog spans)", "SUPPORTED"]
gv = {}
for o in out:
    if o["gene"] not in gv or order.index(o["verdict"]) < order.index(gv[o["gene"]]): gv[o["gene"]] = o["verdict"]
print("genes:", collections.Counter(gv.values()))
print(collections.Counter((gv[g], rows[g]["tier"], rows[g]["manual"]) for g in gv if gv[g] in order[:3]))
