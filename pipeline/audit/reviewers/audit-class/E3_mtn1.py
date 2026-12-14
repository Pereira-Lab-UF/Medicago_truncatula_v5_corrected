#!/usr/bin/env python3
"""MtN1 cluster (v5 Chr6:8.04-8.11 Mb): for each 24-aa curator model, look downstream for the second exon of MtN1
(mature domain QVVAQIVPCKTRNRNFKSACIAVSGDDEECDHDCRRVGGWYGGSCKNQKCVCDC) in all 3 frames, with stops."""
import re, sys, pysam
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import V5GENOME
fa = pysam.FastaFile(V5GENOME)
CODON = {}
b = "TCAG"; aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, x in enumerate(b):
    for j, y in enumerate(b):
        for k, z in enumerate(b):
            CODON[x + y + z] = aas[16 * i + 4 * j + k]
tr = lambda s: "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
mature = "QVVAQIVPCKTRNRNFKSACIAVSGDDEECDHDCRRVGGWYGGSCKNQKCVCDC"
probes = ["CKTRNRNF", "CIAVSG", "DHDCRRVGGW", "GSCKNQKCVCDC", "CKNQKC", "RNRNF"]
loci = {"0458674 (24aa)": 8061434, "0458734 (24aa)": 8073623, "0458784 (24aa)": 8085639, "0458804 (24aa)": 8097837,
        "0458787 MtN1d (73aa)": None, "0458807 MtN1e (73aa)": None}
import subprocess
for name, start in loci.items():
    if start is None:
        continue
    seq = fa.fetch("MtrunA17Chr6", start - 1, start - 1 + 6000).upper()
    print(f"== {name} ORF start {start}; exon1 nt: {seq[:75]}")
    print(f"   first 30 nt after codon 19 (LLAA|...): {seq[57:87]}  (donor GT expected right after GCT GCT for a spliced MtN1)")
    for fr in range(3):
        p = tr(seq[fr:])
        for pr in probes:
            for m in re.finditer(pr, p):
                pos = fr + 3 * m.start()
                seg_start = max(0, m.start() - 40)
                seg = p[seg_start:m.start() + 40]
                print(f"   frame {fr} probe {pr} at +{pos} nt: ...{seg}...")
