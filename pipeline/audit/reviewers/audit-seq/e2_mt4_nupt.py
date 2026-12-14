#!/usr/bin/env python3
"""Test E2: Mt4.0 base at the organelle-like SNVs (and, as a control, at the other SNVs in the same regions), from
alignments of Mt4.0 (nuclear sequence, 1-Mb chunks) to v5 regions = SNV clusters + 10 kb of nuclear flank on each side.
An Mt4.0 alignment is taken as ORTHOLOGOUS only when it extends >= 2 kb beyond the first or last organelle-like SNV of
the cluster (into the flank). The Mt4.0 base is read from the cs string (target = v5 + strand).
Usage: e2_mt4_nupt.py prepare <decisions.tsv.gz> <v5.fa> <work_dir>
       e2_mt4_nupt.py call <decisions.tsv.gz> <work_dir>/regions.tsv <paf>
"""
import collections
import csv
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter  # noqa: E402

FL = 10000
if sys.argv[1] == "prepare":
    DEC, V5, W = sys.argv[2:5]
    os.makedirs(W, exist_ok=True)
    org = collections.defaultdict(list)
    for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"):
        if r["type"] == "SNV" and r["organelle_like"] == "True":
            org[r["v5_seq"]].append(int(r["v5_pos_1based"]) - 1)
    regs = []
    for t, v in org.items():
        v.sort()
        cs, ce = v[0], v[0]
        for p in v[1:] + [None]:
            if p is not None and p - ce <= 2000:
                ce = p
                continue
            regs.append((t, cs, ce))
            if p is not None:
                cs, ce = p, p
    with open(os.path.join(W, "regions.tsv"), "w") as fo, open(os.path.join(W, "regions.fa"), "w") as ff:
        fo.write("name\tseq\tstart\tend\tcluster_first\tcluster_last\n")
        seqs = {n: s for n, s in fasta_iter(V5, keep={r[0] for r in regs})}
        for t, cs, ce in regs:
            a, b = max(0, cs - FL), min(len(seqs[t]), ce + 1 + FL)
            name = f"{t}:{a}"
            fo.write(f"{name}\t{t}\t{a}\t{b}\t{cs}\t{ce}\n")
            ff.write(f">{name}\n{seqs[t][a:b]}\n")
    print("clusters:", len(regs), "total bp:", sum(min(ce + 1 + FL, 10 ** 12) - max(0, cs - FL) for _, cs, ce in regs))
    sys.exit(0)

DEC, REG, PAF = sys.argv[2:5]
reg = {r["name"]: r for r in csv.DictReader(open(REG), delimiter="\t")}
snvs = collections.defaultdict(list)       # region name -> SNV rows
regs_by_seq = collections.defaultdict(list)
for r in reg.values():
    regs_by_seq[r["seq"]].append(r)
for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"):
    if r["type"] != "SNV":
        continue
    p = int(r["v5_pos_1based"]) - 1
    for g in regs_by_seq.get(r["v5_seq"], ()):
        if int(g["start"]) <= p < int(g["end"]):
            snvs[g["name"]].append((p - int(g["start"]), r))
tok = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[+\-][a-z]+)")
aln = collections.defaultdict(list)
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    t, ts, te = f[5], int(f[7]), int(f[8])
    g = reg[t]
    cf, cl = int(g["cluster_first"]) - int(g["start"]), int(g["cluster_last"]) - int(g["start"])
    orth = ts <= cf - 2000 or te >= cl + 2000
    cs = next(x[5:] for x in f[12:] if x.startswith("cs:Z:"))
    aln[t].append((orth, te - ts, ts, te, cs, f[0], int(f[11]), f[4]))
res = collections.Counter()
out = []
# one call per SNV: the longest orthologous alignment over the site, across all regions that contain it
per_snv = {}
for name, lst in snvs.items():
    for off, r in lst:
        key = (r["v5_seq"], r["v5_pos_1based"])
        for c in aln.get(name, []):
            if c[0] and c[2] <= off < c[3]:
                if key not in per_snv or c[1] > per_snv[key][2][1]:
                    per_snv[key] = (off, r, c, name)
        if key not in per_snv:
            per_snv.setdefault(("none",) + key, (off, r, None, name))
seen = set()
for key, (off, r, best_c, name) in sorted(per_snv.items(), key=lambda x: str(x[0])):
    k2 = (r["v5_seq"], r["v5_pos_1based"])
    if key[0] == "none" and k2 in per_snv:
        continue
    if k2 in seen:
        continue
    seen.add(k2)
    if True:
        if best_c is None:
            res[(r["organelle_like"], r["decision"], "no orthologous Mt4.0 alignment over the site")] += 1
            continue
        orth, L, ts, te, cs, q, mq, strand = best_c
        tpos, base = ts, None
        for m in tok.findall(cs):
            op, v = m[0], m[1:]
            if op == ":":
                n = int(v)
                if tpos <= off < tpos + n:
                    base = r["v5_bases"]
                tpos += n
            elif op == "*":
                if tpos == off:
                    b = v[1].upper()
                    base = b if strand == "+" else b      # cs bases are on the target (+) strand
                tpos += 1
            elif op == "-":
                if tpos <= off < tpos + len(v):
                    base = "-"
                tpos += len(v)
            if tpos > off and base is not None:
                break
        k = ("Mt4.0 = v5 base" if base == r["v5_bases"] else "Mt4.0 = v6 base" if base == r["v6_bases_v5_strand"] else
             f"Mt4.0 other ({base})")
        res[(r["organelle_like"], r["decision"], k)] += 1
        out.append((r["v5_seq"], r["v5_pos_1based"], r["organelle_like"], r["decision"], r["v5_bases"], r["v6_bases_v5_strand"], base, q, mq, name, L))
print("SNVs inside the NUPT/NUMT cluster regions (organelle_like flag, decision, Mt4.0 base at the ORTHOLOGOUS locus):")
for k in sorted(res):
    print(f"  {res[k]:5d}  {k}")
with open(os.path.join(os.path.dirname(REG), "mt4_nupt_calls.tsv"), "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\torganelle_like\tdecision\tv5\tv6\tmt4\tmt4_query\tmapq\tregion\taln_len\n")
    for x in out:
        fo.write("\t".join(map(str, x)) + "\n")
