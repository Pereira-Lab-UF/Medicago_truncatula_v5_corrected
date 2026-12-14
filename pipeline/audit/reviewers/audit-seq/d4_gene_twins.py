#!/usr/bin/env python3
"""Test D4: for each r1.9 gene on a masked contig, project its span through the contig <-> chromosome-copy alignment
(primary, longest; cs walk) and ask whether r1.9 annotates a gene there on the chromosome (same strand after accounting
for alignment orientation), and whether its protein is identical / similar (DIAMOND table from D, if given).
Usage: d4_gene_twins.py <v5chr_to_contigs.paf> <r1.9.gff3> <masked_vs_chrom.tsv> <r1.9 prot.fasta>
"""
import collections
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter  # noqa: E402

PC, GFF, DMND, PROT = sys.argv[1:5]
MASKED = {"MtrunA17Chr0c%02d" % i for i in (12, 19, 20, 22, 27, 28, 29, 30, 31, 32)}
tok = re.compile(r"(:\d+|\*[a-z]{2}|\+[a-z]+|-[a-z]+)")
best = {}
for line in open(PC):
    f = line.rstrip("\n").split("\t")
    if f[5] in MASKED and "tp:A:P" in line:
        span = int(f[8]) - int(f[7])
        if f[5] not in best or span > best[f[5]][0]:
            q, off = f[0].rsplit(":", 1)
            cs = next(x[5:] for x in f[12:] if x.startswith("cs:Z:"))
            best[f[5]] = (span, q, int(off), int(f[2]), int(f[3]), f[4], int(f[7]), cs)


def mapper(b):
    span, q, off, qs, qe, strand, ts, cs = b
    m = {}
    t = ts
    qp = qs if strand == "+" else qe - 1
    for x in tok.findall(cs):
        if x[0] == ":":
            for _ in range(int(x[1:])):
                m[t] = off + qp
                t += 1
                qp += 1 if strand == "+" else -1
        elif x[0] == "*":
            m[t] = off + qp
            t += 1
            qp += 1 if strand == "+" else -1
        elif x[0] == "+":
            qp += (len(x) - 1) if strand == "+" else -(len(x) - 1)
        else:
            t += len(x) - 1
    return m


maps = {c: mapper(b) for c, b in best.items()}
genes = collections.defaultdict(list)
cgenes = []
for line in open(GFF):
    if line[0] == "#":
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "gene":
        continue
    m_ = re.search(r"ID=gene:([^;]+)", f[8]) or re.search(r"Name=([^;]+)", f[8])
    gid = m_.group(1)
    rec = (f[0], int(f[3]) - 1, int(f[4]), f[6], gid)
    if f[0] in MASKED:
        cgenes.append(rec)
    else:
        genes[f[0]].append(rec)
dm = collections.defaultdict(list)
for line in open(DMND):
    x = line.split("\t")
    dm[x[0]].append((x[1], float(x[2]), int(x[3]), int(x[4])))
prot = {k.split("_", 1)[1].replace("_", "") if False else k: v for k, v in fasta_iter(PROT, upper=False)}
res = collections.Counter()
for c, s, e, st, gid in sorted(cgenes):
    m = maps[c]
    pts = [m.get(p) for p in range(s, e) if p in m]
    if not pts:
        res["gene span not covered by the chromosome-copy alignment"] += 1
        print(gid, "not covered")
        continue
    q = best[c][1]
    lo, hi = min(pts), max(pts) + 1
    strand_ch = st if best[c][5] == "+" else ("-" if st == "+" else "+")
    over = [g for g in genes[q] if g[1] < hi and g[2] > lo]
    same = [g for g in over if g[3] == strand_ch]
    pid = "MtrunA17_" + gid.replace("MtrunA17", "")
    hits = dm.get(pid, [])
    twin = ""
    if same:
        tw = ["MtrunA17_" + g[4].replace("MtrunA17", "") for g in same]
        idt = [h for h in hits if h[0] in tw]
        twin = ",".join(tw) + (f" (DIAMOND {idt[0][1]:.0f}% over {idt[0][2]} aa)" if idt else "")
        exact = pid in prot and any(prot.get(t, "").rstrip("*") == prot[pid].rstrip("*") for t in tw)
        k = "twin gene at the chromosomal locus, identical protein" if exact else "twin gene at the chromosomal locus, protein differs" if pid in prot else "twin gene at the chromosomal locus (non-coding/no protein)"
    elif over:
        k = "gene at the chromosomal locus on the other strand only"
    else:
        k = "NO r1.9 gene at the chromosomal locus"
    res[k] += 1
    print(f"{gid}\t{c}:{s}-{e}{st}\t-> {q}:{lo}-{hi}{strand_ch}\t{k}\t{twin}")
print()
for k, v in sorted(res.items()):
    print(f"{v:4d}  {k}")
