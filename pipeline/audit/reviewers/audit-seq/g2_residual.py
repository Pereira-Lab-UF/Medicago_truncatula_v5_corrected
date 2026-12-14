#!/usr/bin/env python3
"""Test G2: corrected differences that still show a v6-vs-v5c difference within 5 bp: what is that difference?
Usage: g2_residual.py <check/events.tsv> <decisions.tsv.gz> <vcf.gz> <out/f1_site_windows.tsv>"""
import bisect, collections, csv, gzip, sys
CHK, DEC, VCF, WIN = sys.argv[1:5]
ins = collections.defaultdict(list)
for line in gzip.open(VCF, "rt"):
    if line[0] != "#":
        f = line.split("\t")
        if len(f[3]) != len(f[4]):
            ins[f[0]].append((int(f[1]), len(f[4]) - 1))
blk, cum = {}, {}
for t, v in ins.items():
    v.sort(); cc = [0]
    for _, n in v: cc.append(cc[-1] + n)
    cum[t] = cc; blk[t] = [v[i][0] + cc[i] for i in range(len(v))]
def back(t, y):
    k = bisect.bisect_right(blk.get(t, []), y) - 1
    if k >= 0 and y < blk[t][k] + ins[t][k][1]: return ins[t][k][0]
    return y - cum[t][k + 1] if k >= 0 else y
new = collections.defaultdict(list)
for r in csv.DictReader(open(CHK), delimiter="\t"):
    new[r["tname"]].append((back(r["tname"], int(r["tpos"])), r))
for t in new: new[t].sort(key=lambda x: x[0])
npos = {t: [x[0] for x in v] for t, v in new.items()}
orig = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"):
    orig[r["v5_seq"]].append((int(r["v5_pos_1based"]) - 1, r))
for t in orig: orig[t].sort(key=lambda x: x[0])
opos = {t: [x[0] for x in v] for t, v in orig.items()}
win = {(r["v5_seq"], r["v5_pos_1based"]): r for r in csv.DictReader(open(WIN), delimiter="\t")}
c = collections.Counter(); ex = collections.defaultdict(list)
for t, lst in orig.items():
    for p, o in lst:
        if o["decision"] != "corrected": continue
        v = npos.get(t, []); i = bisect.bisect_left(v, p - 5)
        if not (i < len(v) and v[i] <= p + 5): continue
        rem = new[t][i][1]
        # is the remaining difference an original KEPT difference (same type/len within 10 bp)?
        oo = [x[1] for x in orig[t][bisect.bisect_left(opos[t], p - 40):bisect.bisect_right(opos[t], p + 40)]]
        kept_same = any(x["decision"] != "corrected" and x["type"] == rem["type"] and x["len"] == rem["len"]
                        and abs(int(x["v5_pos_1based"]) - 1 - new[t][i][0]) <= 10 for x in oo)
        w = win.get((t, o["v5_pos_1based"]))
        k = ("residual = an original kept difference nearby" if kept_same else "residual NOT an original kept difference",
             f"window v5c==v6: {w['v5c_eq_v6'] if w else '?'}", o["type"])
        c[k] += 1
        ex[k].append((t, o["v5_pos_1based"], o["type"], o["len"], o["v6_bases_v5_strand"], "| residual:", rem["type"], rem["len"], rem["ref"], rem["alt"], "hp", o["homopolymer_run"]))
for k in sorted(c):
    print(f"{c[k]:5d} {k}")
for k in sorted(ex):
    if k[0].startswith("residual NOT"):
        print("\nexamples", k)
        for x in ex[k][:30]: print("  ", x)
