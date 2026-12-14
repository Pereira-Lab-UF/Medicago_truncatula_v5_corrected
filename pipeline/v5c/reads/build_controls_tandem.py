#!/usr/bin/env python3
"""Release 2, read test: control probes for tandem repeats (slippage of reads in repeats of units of 2 to 6 bp).

A read of a tandem repeat can come out one or two units short or long: the polymerase slips when the library is
amplified, and the more so the longer the repeat. At a site where v5 and v6 differ by one unit, reads of the true
length are then accompanied by reads of the other length, and a fixed threshold ('80 % of the reads') misreads deep
or strongly amplified read sets. The rate is measured here as for the homopolymers (build_controls.py): on repeats
on which v5 and v6 agree.

Control loci: maximal perfect tandem repeats of the v5 chromosomes (unit of 2-6 bp that is not itself a repeat of a
shorter unit, 3 copies or more, at most 90 bp with two more units), not within 150 bp of any v5/v6 difference. Probes
have the design of the test probes (build_probes.py): 20 bp of flank, the whole repeat, 20 bp of flank. Five probes
per locus: the repeat as it is (n), and with one or two units less or more (minus1, minus2, plus1, plus2). A locus is
used later only where the n probe occurs once in v5 and once in v6 and the four others in neither assembly.

Probe id: ctlT.<unit length>.<copies>.<serial>.<unit>.<tag>; copies = whole units in the repeat.
Usage: build_controls_tandem.py <v5.fa> <events_all.tsv> <out.patterns.tsv> [loci per unit class and copy number=150]
"""
import bisect
import collections
import csv
import random
import sys

import numpy as np

FA, EV, OUT = sys.argv[1:4]
PER = int(sys.argv[4]) if len(sys.argv) > 4 else 150
FLANK, MAXRUN = 20, 90
random.seed(20261112)


def read_fasta(path, want):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line[0] == ">":
            if name in want:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        elif name in want:
            buf.append(line.strip())
    if name in want:
        seqs[name] = "".join(buf).upper()
    return seqs


def uclass(unit):
    """class of a unit for the slippage rates: AT repeats slip most, so they are a class of their own"""
    if len(unit) == 2:
        return "AT" if unit in ("AT", "TA") else "2"
    return "3" if len(unit) == 3 else "4-6"


def primitive(unit):
    return not any(len(unit) % d == 0 and unit == unit[:d] * (len(unit) // d) for d in range(1, len(unit)))


CH = ["MtrunA17Chr%d" % i for i in range(1, 9)]
G = read_fasta(FA, set(CH))
ev = collections.defaultdict(list)
for r in csv.DictReader(open(EV), delimiter="\t"):
    ev[r["tname"]].append(int(r["tpos"]))
for t in ev:
    ev[t].sort()


def near_event(t, a, b, d=150):
    L = ev[t]
    i = bisect.bisect_left(L, a - d)
    return i < len(L) and L[i] <= b + d


loci = collections.defaultdict(list)       # (unit class, copies) -> [(chromosome, start, end, unit)]
for t in CH:
    s = G[t]
    arr = np.frombuffer(s.encode(), dtype=np.uint8)
    for u in range(2, 7):
        eq = (arr[:-u] == arr[u:]) & (arr[:-u] != ord("N"))
        d = np.diff(np.concatenate(([0], eq.view(np.int8), [0])))
        starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)          # eq is True on [start, end)
        keep = (ends - starts) >= 2 * u                                          # 3 copies or more
        for a, e in zip(starts[keep].tolist(), ends[keep].tolist()):
            b = e + u                                                            # the repeat is s[a:b]
            if b - a + 2 * u > MAXRUN or a < FLANK + 10 or b > len(s) - FLANK - 10:
                continue
            unit = s[a:a + u]
            if not primitive(unit) or "N" in s[a - FLANK:b + FLANK] or near_event(t, a, b):
                continue
            loci[(uclass(unit), (b - a) // u)].append((t, a, b, unit))
n = 0
with open(OUT, "w") as fo:
    for (uc, cp), v in sorted(loci.items()):
        v.sort()
        random.shuffle(v)
        for j, (t, a, b, unit) in enumerate(v[:PER]):
            s = G[t]
            fl, run, fr = s[a - FLANK:a], s[a:b], s[b:b + FLANK]
            u = len(unit)
            for tag, rep in (("n", run), ("minus1", run[u:]), ("minus2", run[2 * u:]), ("plus1", unit + run), ("plus2", unit * 2 + run)):
                fo.write(f"ctlT.{u}.{cp}.{uc}_{j}.{unit}.{tag}\t{fl}{rep}{fr}\n")
                n += 1
tot = collections.Counter()
for (uc, cp), v in loci.items():
    tot[(uc, min(cp, 30))] += min(PER, len(v))
print("tandem control probes", n, file=sys.stderr)
for uc in ("AT", "2", "3", "4-6"):
    print(uc, {cp: c for (x, cp), c in sorted(tot.items()) if x == uc}, file=sys.stderr)
