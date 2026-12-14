#!/usr/bin/env python3
"""Test C4: Mt4.0 allele (valid probes) in the report's own classes (context on the v5 allele), INS and DEL separately.
Usage: c4_pipeline_classes.py <out/c1_probes.tsv>"""
import collections, csv, sys
rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")]
def k(r):
    t, n, hp, cp = r["type"], int(r["len"]), int(r["homopolymer_run"]), int(r["tandem_copies"])
    if t == "SNV": return "SNV, organelle-like" if r["organelle_like"] == "True" else "SNV, other"
    if n >= 50: return ">= 50 bp"
    if n == 1: return "1 bp, homopolymer >= 4" if hp >= 4 else "1 bp, homopolymer 2-3" if hp >= 2 else "1 bp, non-repetitive"
    return "2-49 bp, tandem repeat >= 3 copies" if cp >= 3 else "2-49 bp, non-repetitive" if cp == 0 else "2-49 bp, 1-2 tandem copies"
c = collections.defaultdict(collections.Counter)
for r in rows:
    key = (k(r), r["type"], r["decision"])
    c[key]["probed"] += 1
    if r["valid"] == "1":
        c[key]["valid"] += 1; c[key][r["mt4_allele"]] += 1
print(f"{'context (v5 allele, as in the report)':38s} {'type':4s} {'decision':10s} {'probed':>6s} {'valid':>6s} {'Mt4=v5':>7s} {'Mt4=v6':>7s} {'neither':>7s} {'%v6':>6s}")
for key in sorted(c):
    x = c[key]; inf = x["v5"] + x["v6"]
    print(f"{key[0]:38s} {key[1]:4s} {key[2][:10]:10s} {x['probed']:6d} {x['valid']:6d} {x['v5']:7d} {x['v6']:7d} {x['neither']:7d} {(100*x['v6']/inf if inf else float('nan')):6.1f}")
