#!/usr/bin/env python3
"""Test C3: Mt4.0 allele by event type x like-for-like context x decision (valid probes only), incl. deletions in v6 by
short-allele run length. Usage: c3_breakdown.py <out/c1_probes.tsv> <out/indel_context.tsv>"""
import collections, csv, sys
rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["valid"] == "1"]
ctx = {(r["tname"], int(r["tpos"]) + 1, r["type"], r["len"]): r for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
def fine(r):
    c = ctx.get((r["v5_seq"], int(r["v5_pos_1based"]), r["type"], r["len"]))
    if c is None: return "SNV org" if r["organelle_like"] == "True" else "SNV"
    n = int(c["len"])
    if n >= 50: return ">=50"
    if n == 1:
        s = int(c["run_short"])
        return "1bp run(short) " + ("0" if s == 0 else "1" if s == 1 else "2-3" if s <= 3 else "4-7" if s <= 7 else "8-11" if s <= 11 else "12-19" if s <= 19 else "20-29" if s <= 29 else ">=30")
    ul, cs = int(c["unit_len"]), int(c["copies_short"])
    ub = "u1" if ul == 1 else "u2" if ul == 2 else "u3-6" if ul <= 6 else "u>=7"
    return f"2-49 {ub} copies(short) " + ("0" if cs == 0 else "1-2" if cs <= 2 else ">=3")
c = collections.defaultdict(collections.Counter)
for r in rows:
    c[(r["type"], r["decision"], fine(r))][r["mt4_allele"]] += 1
print(f"{'type':4s} {'decision':10s} {'context':28s} {'n':>6s} {'v5':>5s} {'v6':>6s} {'both':>4s} {'neith':>5s} {'%v6':>6s}")
for k in sorted(c):
    x = c[k]; inf = x["v5"] + x["v6"]
    print(f"{k[0]:4s} {k[1][:10]:10s} {k[2]:28s} {sum(x.values()):6d} {x['v5']:5d} {x['v6']:6d} {x['both']:4d} {x['neither']:5d} {(100*x['v6']/inf if inf else float('nan')):6.1f}")
