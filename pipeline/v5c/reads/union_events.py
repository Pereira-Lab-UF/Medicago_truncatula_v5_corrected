#!/usr/bin/env python3
"""Release 2, read test input: the first-round differences (events.tsv with their release-1 decisions) and the extended
candidates (C1b) in one table for the probe builder.
Usage: union_events.py <events_round1.tsv> <differences_decisions_r1.tsv> <events_extended.tsv> <out_events.tsv> <out_decisions.tsv>
"""
import csv
import sys

EV1, DEC1, EXT, OUT_EV, OUT_DEC = sys.argv[1:6]
old = list(csv.DictReader(open(EV1), delimiter="\t"))
new = list(csv.DictReader(open(EXT), delimiter="\t"))
cols = list(old[0].keys())
with open(OUT_EV, "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for r in old + new:
        fo.write("\t".join(r[c] for c in cols) + "\n")
with open(OUT_DEC, "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\ttype\tlen\tdecision\treason\n")
    for r in csv.DictReader(open(DEC1), delimiter="\t"):
        fo.write("\t".join([r["v5_seq"], r["v5_pos_1based"], r["type"], r["len"], r["decision"], r["reason"]]) + "\n")
    for r in new:
        fo.write("\t".join([r["tname"], str(int(r["tpos"]) + 1), r["type"], r["len"], "candidate",
                            "outside the strict blocks of the first alignment"]) + "\n")
print(len(old), "first-round differences,", len(new), "extended candidates")
