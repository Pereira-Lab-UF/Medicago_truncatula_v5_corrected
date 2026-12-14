#!/usr/bin/env python3
"""Control probes for the read test.
ctlR: random windows (41/61/81/101/121 bp) -> depth calibration by probe length.
ctlH: homopolymer runs of length n (4..24) with 20-bp flanks, plus the same probe with n-1 and n+1 bases.
      Kept later only where both assemblies agree (exact probe once in v5 and once in v6, n-1/n+1 probes absent):
      they show how often reads from a CORRECT run of length n appear one base short or long.
Usage: build_controls.py <v5.fa> <events.tsv> <out.tsv>"""
import bisect, collections, csv, random, re, sys
FA, EV, OUT = sys.argv[1:4]
random.seed(20261111)
def read_fasta(path, want):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line[0] == ">":
            if name in want: seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        elif name in want: buf.append(line.strip())
    if name in want: seqs[name] = "".join(buf).upper()
    return seqs
CH = ["MtrunA17Chr%d" % i for i in range(1, 9)]
G = read_fasta(FA, set(CH))
ev = collections.defaultdict(list)
for r in csv.DictReader(open(EV), delimiter="\t"):
    ev[r["tname"]].append(int(r["tpos"]))
for t in ev: ev[t].sort()
def near_event(t, a, b, d=150):
    L = ev[t]; i = bisect.bisect_left(L, a - d)
    return i < len(L) and L[i] <= b + d
with open(OUT, "w") as fo:
    n = 0
    for m in (41, 61, 81, 101, 121):
        k = 0
        while k < 600:
            t = random.choice(CH); p = random.randrange(1000, len(G[t]) - 1000); s = G[t][p:p + m]
            if "N" in s or near_event(t, p, p + m): continue
            fo.write(f"ctlR.{m}.{k}\t{s}\n"); k += 1; n += 1
    # homopolymer controls from two chromosomes
    runs = collections.defaultdict(list)
    for t in ("MtrunA17Chr2", "MtrunA17Chr7"):
        for mt in re.finditer(r"A{4,24}|T{4,24}|C{4,24}|G{4,24}", G[t]):
            a, b = mt.span(); L = b - a
            if a < 30 or b > len(G[t]) - 30 or near_event(t, a, b): continue
            fl, fr = G[t][a - 20:a], G[t][b:b + 20]
            if "N" in fl or "N" in fr or fl[-1] == G[t][a] or fr[0] == G[t][a]: continue
            runs[L].append((t, a, G[t][a], fl, fr))
    for L in range(4, 25):
        cand = runs[L]; random.shuffle(cand)
        for j, (t, a, base, fl, fr) in enumerate(cand[:250]):
            for tag, k in (("n", L), ("minus1", L - 1), ("plus1", L + 1)):
                fo.write(f"ctlH.{L}.{j}.{base}.{tag}\t{fl}{base * k}{fr}\n"); n += 1
    print("controls", n, {L: min(250, len(runs[L])) for L in range(4, 25)}, file=sys.stderr)
