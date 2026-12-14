#!/usr/bin/env python3
"""Test A2: the RNA-seq veto. Which RNA 'v5' verdicts exist, do they match an event key, what was decided there?
Also: RNA 'v5' verdicts that were NOT used as a veto (organelle flag) and the decision at those sites.
Usage: a2_veto.py <decisions.tsv.gz> <rna_votes_nm0.tsv> <rna_votes_unique_probes.tsv>
"""
import collections
import csv
import gzip
import sys

DEC, R1, R2 = sys.argv[1:4]
dec = {(r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"])): r
       for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t")}
votes = collections.defaultdict(dict)
for name, path, orgcol in (("nm0", R1, "organelle_like"), ("uniq", R2, "organelle_gene")):
    for r in csv.DictReader(open(path), delimiter="\t"):
        k = (r["tname"], int(r["tpos"]), r["type"], int(r["len"]))
        votes[k][name] = (r["verdict"], r[orgcol] == "True", r.get("unique", ""), r.get("votes_v5", r.get("n5")),
                          r.get("votes_v6", r.get("n6")))
print("sites with any vote:", len(votes), " matched to an event key:", sum(k in dec for k in votes))
unmatched = [k for k in votes if k not in dec]
print("unmatched vote keys:", len(unmatched), unmatched[:10])
# every site where either test says v5
v5sites = {k: v for k, v in votes.items() if any(x[0] == "v5" for x in v.values())}
tab = collections.Counter()
for k, v in sorted(v5sites.items()):
    org_flag = any(x[0] == "v5" and x[1] for x in v.values())
    nonorg_v5 = any(x[0] == "v5" and not x[1] for x in v.values())
    d = dec.get(k)
    key = (k[2], "veto-eligible" if nonorg_v5 else "org-flag only", d["decision"] if d else "NO EVENT",
           d["reason"][:45] if d else "", d["organelle_like"] if d else "")
    tab[key] += 1
for k in sorted(tab):
    print(f"{tab[k]:4d}", k)
# corrected sites where some RNA test said v5
print("\nCORRECTED despite an RNA v5 verdict:")
for k, v in sorted(v5sites.items()):
    d = dec.get(k)
    if d and d["decision"] == "corrected":
        print(k, d["reason"], "event organelle_like=", d["organelle_like"], "hp=", d["homopolymer_run"], v)
# conflicting verdicts between the two tests among corrected sites
print("\nCorrected sites: verdict combinations (nm0, uniq):")
c = collections.Counter()
for k, d in dec.items():
    if d["decision"] != "corrected":
        continue
    v = votes.get(k, {})
    c[(d["type"], v.get("nm0", ("-",))[0], v.get("uniq", ("-",))[0])] += 1
for k in sorted(c):
    print(f"{c[k]:6d}", k)
