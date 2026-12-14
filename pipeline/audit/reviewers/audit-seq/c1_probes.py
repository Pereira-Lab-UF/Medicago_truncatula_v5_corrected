#!/usr/bin/env python3
"""Test C: which allele does the older A17 assembly Mt4.0 (JCVI; Sanger BAC + Illumina/454, AllPaths) carry at each
v5/v6 difference?  Exact allele probes: the full equivalent-placement range of the event plus F-bp flanks (v5 sequence),
for the v5 allele and for the v6 allele. Only events with no other v5/v6 difference inside the probe span are probed.
A probe pair is VALID when the v5 probe occurs exactly once in v5 nuclear sequence and never in v6, and the v6 probe
occurs exactly once in v6 and never in v5 (both strands). Mt4.0 nuclear sequence is then searched on both strands
(the Mt4.0 chloroplast NC_003119.6 is counted separately; v5 CP/MT are counted separately).
Exact search: anchor = first K bases of each probe orientation, candidate hits verified by full string comparison.
Usage: c1_probes.py <decisions.tsv.gz> <v5.fa> <v6.fa> <mt4.fna.gz> <out.tsv> [F=20]
Extra probe list (optional, env EXTRA=<tsv with name, seq5>) is ignored here.
"""
import collections
import csv
import gzip
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter, rc, ins_range, del_range  # noqa: E402

DEC, V5, V6, MT4, OUT = sys.argv[1:6]
F = int(sys.argv[6]) if len(sys.argv) > 6 else 20
K = F
ORG5 = {"MtrunA17CP", "MtrunA17MT"}
ORG_MT4 = {"NC_003119.6"}
t0 = time.time()
ev = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"):
    ev[r["v5_seq"]].append(r)
probes = []          # (event row, lo, hi, P5, P6)
skipped = collections.Counter()
for name, s in fasta_iter(V5, keep=set(ev)):
    rows = sorted(ev[name], key=lambda r: int(r["v5_pos_1based"]))
    spans = []
    for r in rows:
        p, n, t = int(r["v5_pos_1based"]) - 1, int(r["len"]), r["type"]
        if t == "INS":
            pl, xl, pr = ins_range(s, p, r["v6_bases_v5_strand"])
            lo, hi = pl, pr
            p6mid = s[pl:pl] + xl + s[pl:pr]
        elif t == "DEL":
            pl, pr = del_range(s, p, n)
            lo, hi = pl, pr + n
            p6mid = s[pl:pr]            # v5[pl:pr+n] with n bases removed at pl (equivalent anywhere in the range)
        else:
            lo, hi = p, p + 1
            p6mid = r["v6_bases_v5_strand"]
        spans.append((lo, hi, r, p6mid))
    for i, (lo, hi, r, p6mid) in enumerate(spans):
        a, b = lo - F, hi + F
        clash = any(not (spans[j][1] <= a or spans[j][0] >= b) or (spans[j][0] == spans[j][1] and a < spans[j][0] < b)
                    for j in range(max(0, i - 40), min(len(spans), i + 40)) if j != i)
        if clash:
            skipped["other difference inside probe span"] += 1
            continue
        if a < 0 or b > len(s):
            skipped["sequence end"] += 1
            continue
        p5 = s[a:b]
        p6 = s[a:lo] + p6mid + s[hi:b]
        if "N" in p5 or "N" in p6:
            skipped["N in probe"] += 1
            continue
        probes.append((r, lo, hi, p5, p6))
print(f"probes built for {len(probes)} events; skipped {dict(skipped)}; {time.time() - t0:.0f}s", flush=True)

# anchor index: anchor -> list of (probe index, allele 0/1, orientation 0/1)
index = collections.defaultdict(list)
pseqs = []
for i, (r, lo, hi, p5, p6) in enumerate(probes):
    for al, p in ((0, p5), (1, p6)):
        for ori, q in ((0, p), (1, rc(p))):
            pseqs.append(q)
            index[q[:K]].append((i, al, ori, len(pseqs) - 1))
print("anchors:", len(index), flush=True)
counts = {}          # (genome, probe index, allele) -> hits


def scan(gname, path, org_names):
    t1 = time.time()
    get = index.get
    nn = 0
    for name, s in fasta_iter(path):
        g = gname + ("_org" if name in org_names else "")
        L = len(s)
        for j in range(L - K + 1):
            h = get(s[j:j + K])
            if h is None:
                continue
            for i, al, ori, qi in h:
                q = pseqs[qi]
                if s.startswith(q, j):
                    key = (g, i, al)
                    counts[key] = counts.get(key, 0) + 1
        nn += L
    print(f"scanned {gname}: {nn / 1e6:.0f} Mb in {time.time() - t1:.0f}s", flush=True)


scan("v5", V5, ORG5)
scan("v6", V6, set())
scan("mt4", MT4, ORG_MT4)
with open(OUT, "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\ttype\tlen\tdecision\treason\torganelle_like\thomopolymer_run\ttandem_copies\t"
             "range_lo\trange_hi\tp5_v5\tp5_v5org\tp5_v6\tp6_v6\tp6_v5\tp6_v5org\tvalid\tmt4_p5\tmt4_p6\tmt4cp_p5\tmt4cp_p6\t"
             "mt4_allele\tp5\tp6\n")
    for i, (r, lo, hi, p5, p6) in enumerate(probes):
        c = lambda g, al: counts.get((g, i, al), 0)
        valid = c("v5", 0) == 1 and c("v6", 0) == 0 and c("v6", 1) == 1 and c("v5", 1) == 0 and c("v5_org", 1) == 0
        m5, m6 = c("mt4", 0), c("mt4", 1)
        allele = ("v5" if m5 and not m6 else "v6" if m6 and not m5 else "both" if m5 and m6 else "neither")
        fo.write("\t".join(map(str, [r["v5_seq"], r["v5_pos_1based"], r["type"], r["len"], r["decision"], r["reason"],
                                     r["organelle_like"], r["homopolymer_run"], r["tandem_copies"], lo, hi,
                                     c("v5", 0), c("v5_org", 0), c("v6", 0), c("v6", 1), c("v5", 1), c("v5_org", 1),
                                     int(valid), m5, m6, c("mt4_org", 0), c("mt4_org", 1), allele, p5, p6])) + "\n")
print(f"done in {time.time() - t0:.0f}s")
