#!/usr/bin/env python3
"""Test E1: at each SNV, which base does the organelle genome carry?  Own windows (v5 +-500 bp), own minimap2 run against
the v5 chloroplast + mitochondrion (asm20), own cs walk. A site is 'resolvable' when an alignment with >= 90 % identity
over >= 500 bp covers the SNV (the pipeline's organelle-like definition). Reports v5 = organelle base / v6 = organelle
base / neither, plus mismatch density of the v5 window vs the organelle and C>T spectrum.
Usage: e1_organelle_base.py <decisions.tsv.gz> <v5.fa> <minimap2> <work_dir>
"""
import collections
import csv
import gzip
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter, rc  # noqa: E402

DEC, V5, MM2, W = sys.argv[1:5]
os.makedirs(W, exist_ok=True)
snv = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"):
    if r["type"] == "SNV":
        snv[r["v5_seq"]].append(r)
orgfa, winfa = os.path.join(W, "org.fa"), os.path.join(W, "snv_win.fa")
info = {}
with open(winfa, "w") as fw, open(orgfa, "w") as fo:
    for name, s in fasta_iter(V5):
        if name in ("MtrunA17CP", "MtrunA17MT"):
            fo.write(f">{name}\n{s}\n")
        for r in snv.get(name, []):
            p = int(r["v5_pos_1based"]) - 1
            a = max(0, p - 500)
            key = f"{name}:{p}"
            fw.write(f">{key}\n{s[a:p + 501]}\n")
            info[key] = (r, p - a)
paf = subprocess.run([MM2, "-cx", "asm20", "--cs", "-t", "1", "--secondary=no", orgfa, winfa], capture_output=True,
                     text=True, check=True).stdout
tok = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[+\-][a-z]+)")
best = {}
for line in paf.splitlines():
    f = line.split("\t")
    q, qs, qe, strand, t, ts = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7])
    match, alen = int(f[9]), int(f[10])
    r, off = info[q]
    if not (qs <= off < qe):
        continue
    cs = next(x[5:] for x in f[12:] if x.startswith("cs:Z:"))
    # walk: target forward; query forward ('+') or backward ('-')
    tpos, qpos = ts, (qs if strand == "+" else qe - 1)
    obase, mism = None, 0
    for m in tok.findall(cs):
        op, v = m[0], m[1:]
        if op == ":":
            n = int(v)
            for _ in range(n):
                if qpos == off:
                    obase = "MATCH"
                tpos += 1
                qpos += 1 if strand == "+" else -1
        elif op == "*":
            if qpos == off:
                obase = v[0].upper() if strand == "+" else rc(v[0].upper())   # organelle base, on the window strand
            mism += 1
            tpos += 1
            qpos += 1 if strand == "+" else -1
        elif op == "+":                     # bases in query (window) only
            qpos += len(v) if strand == "+" else -len(v)
        elif op == "-":                     # bases in target (organelle) only
            tpos += len(v)
    ident = match / alen
    cand = (alen >= 500 and ident >= 0.90, alen, ident, obase, mism, t, alen)
    if q not in best or cand[:2] > best[q][:2]:
        best[q] = cand
res = collections.Counter()
spec = collections.Counter()
dens = []
for q, (r, off) in info.items():
    b = best.get(q)
    flag = r["organelle_like"] == "True"
    if not b or not b[0]:
        res[(flag, "no >=90%/500bp organelle alignment over the site")] += 1
        continue
    v5b, v6b = r["v5_bases"], r["v6_bases_v5_strand"]
    ob = v5b if b[3] == "MATCH" else b[3]
    if ob is None:
        res[(flag, "site in an alignment gap")] += 1
        continue
    k = "v5 = organelle base" if v5b == ob and v6b != ob else "v6 = organelle base" if v6b == ob and v5b != ob else "neither"
    res[(flag, k)] += 1
    dens.append((flag, 1000 * b[4] / b[6]))
    if flag and k == "v5 = organelle base":
        spec[(v5b, v6b)] += 1
print("SNV classes by the pipeline's organelle_like flag (True/False) and own organelle-base call:")
for k in sorted(res, key=str):
    print(f"  {res[k]:5d}  organelle_like={k[0]}  {k[1]}")
d = sorted(x for f, x in dens if f)
if d:
    print(f"\norganelle-like SNV windows: median mismatches/kb (v5 window vs organelle) {d[len(d) // 2]:.2f}; "
          f"share identical (0 mismatches) {sum(1 for x in d if x == 0) / len(d):.2f}")
tot = sum(spec.values())
ct = sum(v for (a, b), v in spec.items() if (a, b) in (("C", "T"), ("G", "A")))
print(f"v5(org)->v6 changes: C>T or G>A {ct}/{tot} = {ct / tot:.2f}" if tot else "")
