#!/usr/bin/env python3
"""HiFi test, step 4: the Mt4.0 allele of every cluster, by the method of the long-read test.

The read test asks Mt4.0 only for exact probes with 20-bp flanks that are unique in both assemblies. Here the Mt4.0
assembly is scanned like a set of reads (hifiscan): for every cluster, the sequence between the two anchors in the
Mt4.0 copy that the tags (unique 31-mers of v6) place at the locus. This gives the Mt4.0 allele also where the probes
are not unique or too long (multi-copy sequence), and its length where it is neither the v5 nor the v6 allele.

An assembly is one long sequence per chromosome, so a copy counts as placed with 2 or more consistent tags (a share of
the expected tags is not asked). The allele is reported only when exactly one placed copy holds the two anchors.

C2_select.py uses the result where the exact probes give no Mt4.0 allele (rule M2). Where independent reads decide
as well, the allele of the placed copy agrees with them (C8b_readme.py prints the numbers).

Usage: H3_mt4_check.py <mt4.fna.gz> <targets.scan> <tags.scan> <targets.tsv> <hifiscan> <out.tsv>
Output: <out.tsv>: cluster, placed copies, allele (v6 allele, v5 allele, other ..., no single placed copy), lengths
"""
import collections
import csv
import gzip
import os
import subprocess
import sys

MT4, SCAN, TAGS, TG, HIFISCAN, OUT = sys.argv[1:7]
csv.field_size_limit(1 << 30)
tg = {r["target"]: r for r in csv.DictReader(open(TG), delimiter="\t") if r["kind"] == "site"}
sub = OUT + ".targets.scan.tmp"
with open(sub, "w") as fo:
    for line in open(SCAN):
        if line.split(" ", 1)[0] in tg:
            fo.write(line)
obs_path = OUT + ".obs.tmp"
with open(obs_path, "w") as fo:
    p = subprocess.Popen([HIFISCAN, sub, TAGS], stdin=subprocess.PIPE, stdout=fo, stderr=subprocess.DEVNULL)
    buf = []
    for line in gzip.open(MT4, "rt"):
        if line[0] == ">":
            if buf:
                p.stdin.write(("".join(buf).upper() + "\n").encode())
            buf = []
        else:
            buf.append(line.strip())
    if buf:
        p.stdin.write(("".join(buf).upper() + "\n").encode())
    p.stdin.close()
    assert p.wait() == 0
obs = collections.defaultdict(list)
for line in open(obs_path):
    if line.startswith("#Z"):
        continue
    t, strand, ok, bad, nexp, al = line.rstrip("\n").split("\t")
    if int(ok) >= 2:                       # an assembly is one long sequence: a share of the expected tags is not asked
        obs[t].append(al)
os.remove(obs_path)
os.remove(sub)
with open(OUT, "w") as fo:
    fo.write("cluster\tmt4_placed_copies\tmt4_allele\tmt4_allele_length\tv5_allele_length\tv6_allele_length\n")
    n = collections.Counter()
    for c in tg:
        a = obs.get(c, [])
        l6, l5 = len(tg[c]["allele_v6"]), len(tg[c]["allele_v5"])
        L = ""
        if len(a) != 1:
            res = "no single placed copy"
        else:
            al = a[0]
            s = tg[c]["allele_v6"] if al == "6" else tg[c]["allele_v5"] if al == "5" else "" if al == "." else al
            L = int(s[1:]) if s.startswith("*") else len(s)
            res = ("v6 allele" if al == "6" else "v5 allele" if al == "5" else "other, longer than both" if L > max(l5, l6) else
                   "other, shorter than both" if L < min(l5, l6) else "other, between or same length")
        n[res] += 1
        fo.write(f"{c}\t{len(a)}\t{res}\t{L}\t{l5}\t{l6}\n")
for k, v in n.most_common():
    print(f"{v:7d}  {k}")
