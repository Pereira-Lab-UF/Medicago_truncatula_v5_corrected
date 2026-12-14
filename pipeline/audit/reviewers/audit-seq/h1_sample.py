#!/usr/bin/env python3
"""Test H: stratified random sample of 40 corrected and 40 uncorrected sites; print v5 / v5c / v6 windows (+-20 bp,
v6 on the v5 strand) with the class, decision, context and the Mt4.0 probe call (if a valid probe exists).
Usage: h1_sample.py <out/f1_site_windows.tsv> <out/indel_context.tsv> <out/c1_probes.tsv> <seed>
"""
import collections
import csv
import random
import sys

W, CTX, PR, SEED = sys.argv[1:5]
random.seed(int(SEED))
ctx = {(r["tname"], int(r["tpos"]) + 1, r["type"], r["len"]): r for r in csv.DictReader(open(CTX), delimiter="\t")}
pr = {(r["v5_seq"], r["v5_pos_1based"], r["type"], r["len"]): r for r in csv.DictReader(open(PR), delimiter="\t")}
rows = list(csv.DictReader(open(W), delimiter="\t"))


def stratum(r):
    c = ctx.get((r["v5_seq"], int(r["v5_pos_1based"]), r["type"], r["len"]))
    t, n = r["type"], int(r["len"])
    if t == "SNV":
        return "SNV " + r["reason"][:30]
    if n >= 50:
        return f"{t} >=50"
    if n == 1:
        s = int(c["run_short"])
        return f"{t} 1bp short-run " + ("0-3" if s <= 3 else "4-11" if s <= 11 else "12-19" if s <= 19 else ">=20")
    return f"{t} 2-49 " + r["reason"][:40]


strata = collections.defaultdict(list)
for r in rows:
    strata[(r["decision"], stratum(r))].append(r)
plan = {"corrected": 40, "kept as v5": 40}
for dec, total in plan.items():
    keys = sorted(k for k in strata if k[0] == dec)
    per = max(1, total // len(keys))
    picked = []
    for k in keys:
        picked += random.sample(strata[k], min(per, len(strata[k])))
    rest = [r for k in keys for r in strata[k] if r not in picked]
    picked += random.sample(rest, max(0, total - len(picked)))
    print(f"\n==================== {dec}: {len(picked)} sites ====================")
    for r in picked:
        c = ctx.get((r["v5_seq"], int(r["v5_pos_1based"]), r["type"], r["len"]), {})
        p = pr.get((r["v5_seq"], r["v5_pos_1based"], r["type"], r["len"]))
        mt = (p["mt4_allele"] if p["valid"] == "1" else "probe not unique") if p else "not probed (neighbour)"
        print(f"\n{r['v5_seq']}:{r['v5_pos_1based']} {r['type']} {r['len']}  [{stratum(r)}]  reason: {r['reason']}")
        print(f"   context: hp={c.get('hp', '-')} copies={c.get('str_copies', '-')} unit={c.get('unit', '-')} short-run={c.get('run_short', '-')} "
              f"short-copies={c.get('copies_short', '-')} neighbour-in-window={r['neighbour_in_window']}  v5c==v6:{r['v5c_eq_v6']} v5c==v5:{r['v5c_eq_v5']}  Mt4.0: {mt}")
        print(f"   v5 : {r['v5_window']}")
        print(f"   v5c: {r['v5c_window']}")
        print(f"   v6 : {r['v6_window']}")
