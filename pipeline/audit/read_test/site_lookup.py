#!/usr/bin/env python3
"""Read counts of the v5 and v6 haplotype probes at named v5 positions.
Usage: site_lookup.py <seq:pos[:label]> ...   (pos 1-based v5; the cluster whose window holds it is reported)"""
import csv, os, sys
SRC = {"HM101": ["HM101_R1", "HM101_R2"], "EMS": ["EMS_R1", "EMS_R2"], "IBRC": ["IBRC_R1", "IBRC_R2"], "JCVI": ["JCVI_R1"]}
def load(p):
    d = {}
    for l in open(p):
        k, v = l.rstrip("\n").split("\t")
        if not k.startswith("#"): d[k] = int(v)
    return d
data = {}
for s, labs in SRC.items():
    tot = {}
    for lab in labs:
        p = f"counts/{lab}.counts.tsv"
        if not (os.path.exists(p) and os.path.getsize(p) > 0): p = f"counts/{lab}.partial.tsv"
        if not os.path.exists(p): continue
        for k, v in load(p).items(): tot[k] = tot.get(k, 0) + v
    if tot: data[s] = tot
g5, g6 = load("genome_v5.counts.tsv"), load("genome_v6.counts.tsv")
cl = list(csv.DictReader(open("probes.clusters.tsv"), delimiter="\t"))
for a in sys.argv[1:]:
    f = a.split(":"); seq, pos = f[0], int(f[1]); lab = f[2] if len(f) > 2 else ""
    hit = [c for c in cl if c["seq"] == seq and int(c["win_start0"]) <= pos - 1 < int(c["win_end0"])]
    if not hit: print(a, "-> no cluster"); continue
    for c in hit:
        k = c["cluster"]
        u = (g5.get(k + ".v5"), g6.get(k + ".v5"), g5.get(k + ".v6"), g6.get(k + ".v6"))
        print(f"{lab or a}: {k} {c['class']} | {c['decision']} ({c['reasons']}) | max_hp {c['max_hp']} | events {c['events']} | probe copies v5probe(v5,v6)=({u[0]},{u[1]}) v6probe(v5,v6)=({u[2]},{u[3]})")
        print("    " + "  ".join(f"{s}: v5={d.get(k+'.v5',0)} v6={d.get(k+'.v6',0)}" for s, d in data.items()))
