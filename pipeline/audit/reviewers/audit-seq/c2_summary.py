#!/usr/bin/env python3
"""Test C summary: Mt4.0 allele at each probed v5/v6 difference, by class and decision, and by fine context.
Usage: c2_summary.py <out/c1_probes.tsv> <out/indel_context.tsv> [<out/b2_ncbi_sites_matched.tsv> <out/b2_frameshifts_in_unmodified_refseq_cds.tsv>]
"""
import collections
import csv
import sys

rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
ctx = {(r["tname"], int(r["tpos"]) + 1, r["type"], r["len"]): r for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}


def cls(r):
    t, n = r["type"], int(r["len"])
    if t == "SNV":
        return "SNV organelle-like" if r["organelle_like"] == "True" else "SNV other"
    if n >= 50:
        return f"{t} >= 50 bp"
    if t == "DEL":
        return "DEL 1 bp" if n == 1 else "DEL 2-49 bp"
    if n == 1:
        return "INS 1 bp"
    return "INS 2-49 bp"


def fine(r):
    c = ctx.get((r["v5_seq"], int(r["v5_pos_1based"]), r["type"], r["len"]))
    if c is None:
        return "-"
    n = int(c["len"])
    if n >= 50:
        return ">=50"
    if n == 1:
        s = int(c["run_short"])
        return "1bp short-run " + ("0" if s == 0 else "1" if s == 1 else "2-3" if s <= 3 else "4-7" if s <= 7 else
                                   "8-11" if s <= 11 else "12-19" if s <= 19 else "20-29" if s <= 29 else ">=30")
    ul, cs = int(c["unit_len"]), int(c["copies_short"])
    ub = "u1" if ul == 1 else "u2" if ul == 2 else "u3-6" if ul <= 6 else "u>=7"
    return f"2-49 {ub} short-copies " + ("0" if cs == 0 else "1-2" if cs <= 2 else ">=3")


def table(keyf, title, only_valid=True):
    c = collections.defaultdict(collections.Counter)
    for r in rows:
        if only_valid and r["valid"] != "1":
            continue
        c[keyf(r)][r["mt4_allele"]] += 1
    print(f"\n{title}")
    print(f"  {'class':95s} {'n':>6s} {'v5':>6s} {'v6':>6s} {'both':>5s} {'neith':>6s} {'%v6 of v5+v6':>12s}")
    for k in sorted(c):
        x = c[k]
        inf = x["v5"] + x["v6"]
        print(f"  {str(k):95s} {sum(x.values()):6d} {x['v5']:6d} {x['v6']:6d} {x['both']:5d} {x['neither']:6d} "
              f"{(100 * x['v6'] / inf if inf else float('nan')):11.1f}%")


print("probed events:", len(rows), " valid probe pairs:", sum(r["valid"] == "1" for r in rows))
v = collections.Counter((cls(r), r["valid"]) for r in rows)
print("validity by class:", {k: v[k] for k in sorted(v)})
table(lambda r: (cls(r), r["decision"], r["reason"][:55]), "Mt4.0 allele by class / decision / reason (valid probes)")
table(lambda r: (r["decision"], fine(r)), "Mt4.0 allele by decision and fine like-for-like context (indels)")
if len(sys.argv) > 4:
    key = {(r["v5_seq"], r["v5_pos_1based"]): r for r in rows}
    print("\nNCBI-matched events (A/B classes of b2) with a valid probe:")
    c = collections.Counter()
    for r in csv.DictReader(open(sys.argv[3]), delimiter="\t"):
        if r["class"][0] in "AB" and r["event_pos_1based"]:
            p = key.get((r["v5_seq"], r["event_pos_1based"]))
            c[(r["ncbi_kind"], r["v6_event"].rstrip("0123456789"), r["v5c_decision"], p["mt4_allele"] if p and p["valid"] == "1" else "no valid probe")] += 1
    for k in sorted(c):
        print(f"  {c[k]:4d} {k}")
    print("\nframeshifting indels inside UNMODIFIED RefSeq CDS (b2), Mt4.0 allele:")
    c = collections.Counter()
    for r in csv.DictReader(open(sys.argv[4]), delimiter="\t"):
        p = key.get((r["v5_seq"], r["v5_pos_1based"]))
        pos = "site in last 15% of CDS" if float(r["fraction_of_CDS_after_site"]) <= 0.15 else "site earlier in CDS"
        c[(r["type"], r["decision"], pos, p["mt4_allele"] if p and p["valid"] == "1" else "no valid probe")] += 1
    for k in sorted(c):
        print(f"  {c[k]:4d} {k}")
