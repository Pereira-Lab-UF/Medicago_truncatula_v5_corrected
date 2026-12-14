#!/usr/bin/env python3
"""v5c step 3e (release 2): check the first-pass corrections against a re-alignment of v6, and list those to withdraw.

After the first pass (C2 + C3 without this check) v6 is aligned to the corrected genome. A correction that is right,
at a place where v5 and v6 correspond one to one, lies in sequence that exactly one confident alignment covers and
leaves no difference there. Where the two assemblies do not correspond one to one (copies of a repeat, tandem arrays,
duplications that one assembly holds once), another copy of v6 can align after the correction, a difference remains
or moves, two regions of v6 align to the place, or none does: the "error" was a difference between copies.

For every first-pass correction this script looks, in the primary MAPQ-60 alignments with divergence < MAXDE (default
0.02), for
  - a remaining difference within WINDOW bp (default 3),
  - the number of alignments that cover the site (0, 1, or more),
and reports the rates per decision rule. Corrections made without a direct comparison of two unique haplotypes are put
on the veto list when the re-alignment does not confirm them (a remaining difference, no alignment, or more than one):
  R2          the v6 haplotype is present in the reads, the v5 probe is not unique
  R3          the v5 haplotype is absent from the reads, the v6 probe is not unique
  class rule  no evidence at the site
  long-read rule  the long reads of the v6 plant carry the v6 haplotype; no independent evidence at the site
  M2          the Mt4.0 copy placed at the locus carries the v6 haplotype; the exact probes are not unique or too long
Corrections with a two-probe read verdict or an Mt4.0 comparison are reported but never withdrawn.

Usage: C3e_realignment_veto.py <v6_to_pass1.paf> <pass1 edits.tsv> <pass1 differences_decisions.tsv> <masked.bed>
                               <out veto.tsv> [MAXDE] [WINDOW]
Outputs: <out veto.tsv> (one row per withdrawn difference; C2 reads it), <out>_by_rule.tsv (rates per rule)
"""
import bisect
import collections
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import EditMap  # noqa: E402

PAF, EDITS, DEC, BED, OUT = sys.argv[1:6]
MAXDE = float(sys.argv[6]) if len(sys.argv) > 6 else 0.02
WINDOW = int(sys.argv[7]) if len(sys.argv) > 7 else 3
m = EditMap(EDITS)
masked = {l.split("\t")[0] for l in open(BED)}
tok = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[+\-][a-z]+|~[a-z]{2}[0-9]+[a-z]{2})")
rem = collections.defaultdict(list)                 # sequence -> [(v5 position, description)]
cov = collections.defaultdict(list)                 # sequence -> [(v5 start, v5 end)] of the qualifying alignments
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    if f[5] in ("MtrunA17CP", "MtrunA17MT") or f[5] in masked:
        continue
    tags = {x[:2]: x[5:] for x in f[12:]}
    if tags.get("tp") != "P" or int(f[11]) != 60 or float(tags["de"]) >= MAXDE:
        continue
    cov[f[5]].append((m.back(f[5], int(f[7]), "start"), m.back(f[5], int(f[8]) - 1, "start")))
    p = int(f[7])
    for tk in tok.findall(tags["cs"]):
        if tk[0] == ":":
            p += int(tk[1:])
            continue
        n = len(tk) - 1
        if tk[0] == "*":
            kind, n = "single-base", 1
        elif tk[0] == "+":
            kind = "insertion in v6"
        elif tk[0] == "-":
            kind = "deletion in v6"
        else:
            p += int(re.search(r"[0-9]+", tk).group(0))
            continue
        rem[f[5]].append((m.back(f[5], p, "start"), f"{kind} of {n} bp"))
        if tk[0] != "+":
            p += n
for t in rem:
    rem[t].sort()
pos = {t: [x[0] for x in v] for t, v in rem.items()}
# coverage depth as a step function per sequence
depth = {}
for t, iv in cov.items():
    ev = sorted([(a, 1) for a, b in iv] + [(b + 1, -1) for a, b in iv])
    xs, ds, d = [], [], 0
    for x, s in ev:
        d += s
        if xs and xs[-1] == x:
            ds[-1] = d
        else:
            xs.append(x)
            ds.append(d)
    depth[t] = (xs, ds)


def covered(t, p):
    xs, ds = depth.get(t, ([], []))
    i = bisect.bisect_right(xs, p) - 1
    return ds[i] if i >= 0 else 0


def rule(r):
    if r["evidence"] == "reads":
        if r["reason"].startswith("v6 haplotype present"):
            return "R2: v6 haplotype present in the reads, v5 probe not unique"
        if r["reason"].startswith("v5 haplotype absent"):
            return "R3: v5 haplotype absent from the reads, v6 probe not unique"
        return "R: two-probe read verdict"
    if r["evidence"] == "Mt4.0" and r["reason"].startswith("the Mt4.0 copy placed at the locus"):
        return "M2: the Mt4.0 copy placed at the locus carries the v6 haplotype (probes not unique or too long)"
    return {"Mt4.0": "M: Mt4.0 carries the v6 haplotype", "class rule": "C: class rule", "long reads": "H: long-read rule"}[r["evidence"]]


tot, bad, none, many, wd = (collections.Counter() for _ in range(5))
veto = []
for r in csv.DictReader(open(DEC), delimiter="\t"):
    if r["decision"] != "corrected":
        continue
    k = rule(r)
    tot[k] += 1
    p5 = int(r["v5_pos_1based"]) - 1
    lst = pos.get(r["v5_seq"], [])
    i = bisect.bisect_left(lst, p5 - WINDOW)
    why = []
    if i < len(lst) and lst[i] <= p5 + WINDOW:
        bad[k] += 1
        d = rem[r["v5_seq"]][i]
        why.append(f"v6 still differs from the corrected genome within {WINDOW} bp ({d[1]} at {d[0] + 1})")
    c = covered(r["v5_seq"], p5)
    if c == 0:
        none[k] += 1
        why.append("no confident alignment of v6 covers the site")
    elif c > 1:
        many[k] += 1
        why.append(f"{c} regions of v6 align to the site")
    if why and k.startswith(("C:", "H:", "R2", "R3", "M2")):
        wd[k] += 1
        veto.append((r["v5_seq"], r["v5_pos_1based"], r["type"], r["len"], r["probe_cluster"], k.split(":")[0], "; ".join(why)))
with open(OUT, "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\ttype\tlen\tcluster\trule\tnot_confirmed_because\n")
    for v in veto:
        fo.write("\t".join(v) + "\n")
with open(OUT.replace(".tsv", "_by_rule.tsv"), "w") as fo:
    fo.write(f"# first-pass corrections against the re-alignment of v6 to the first-pass genome (primary MAQ-60 alignments with\n"
             f"# divergence < {MAXDE:g}): a remaining difference within {WINDOW} bp; no alignment over the site; more than one.\n"
             f"# Corrections by rules R2, R3, M2, C and H with any of the three are withdrawn in the second pass\n".replace("MAQ", "MAPQ"))
    fo.write("rule\tcorrections_first_pass\twith_remaining_difference\tpercent\tnot_covered\tcovered_more_than_once\twithdrawn\n")
    for k in sorted(tot):
        fo.write(f"{k}\t{tot[k]}\t{bad[k]}\t{100 * bad[k] / tot[k]:.2f}\t{none[k]}\t{many[k]}\t{wd[k]}\n")
print(open(OUT.replace(".tsv", "_by_rule.tsv")).read())
print(f"{len(veto)} corrections on the veto list ({len({v[4] for v in veto if v[4]})} clusters) -> {OUT}")
