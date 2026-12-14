#!/usr/bin/env python3
"""HiFi test, step 1: what to look for in the PacBio HiFi reads of the plant that was sequenced for v6.

For every cluster of nearby v5/v6 differences (the clusters of the read test, probes.clusters.tsv) the v5 haplotype and
the v6 haplotype are rebuilt (no length limit: long reads cross any of them). The v6 haplotype is located in the v6
assembly, and the target is written in v6 coordinates, forward strand of v6:
  variable stretch   the bases between the two 20-bp flanks of the cluster (the whole range over which the differences
                     can be shifted, so a homopolymer or a tandem repeat is inside it as a whole)
  anchors            the 31 bases before and the 31 bases after the variable stretch, from v6
  v6 allele, v5 allele   the variable stretch in the two assemblies
Controls, all from v6 and written as targets without a v5 allele:
  ctlR   random windows of 20 bp (how many reads cross a site, and how often a read is exact over 82 bp)
  ctlH   homopolymers of 8 to 45 bp, ctlD   dinucleotide repeats of 12 to 90 bp: only those whose window (anchors
         included) occurs exactly once in v6 and exactly once in v5, so that the two assemblies agree on the length.
         They give the share of reads that show a wrong length, by length of the repeat.
Tags: 31-mers at every 100th position of v6 that occur exactly once in v6 and not in the organelle genomes. They place
a read on the assembly.

Usage: H1_targets.py <events_all.tsv> <probes.clusters.tsv> <v5.fa> <v6.fa> <probecount> <out_dir>
Outputs in <out_dir>: targets.tsv (readable), targets.scan and tags.scan (for hifiscan), chroms.tsv, targets.log
"""
import collections
import csv
import os
import random
import re
import subprocess
import sys

EV, CL, V5, V6, PROBECOUNT, OUT = sys.argv[1:7]
K, FLANK, STEP = 31, 20, 100
ORGANELLES = ("MtrunA17CP", "MtrunA17MT")       # organelle genomes in the v5 FASTA
os.makedirs(OUT, exist_ok=True)
log = open(os.path.join(OUT, "targets.log"), "w")
COMP = str.maketrans("ACGTN", "TGCAN")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    log.write(s + "\n")
    log.flush()


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line[0] == ">":
            if name:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf).upper()
    return seqs


G5, G6 = read_fasta(V5), read_fasta(V6)
chroms = list(G6)
cidx = {c: i for i, c in enumerate(chroms)}
with open(os.path.join(OUT, "chroms.tsv"), "w") as fo:
    fo.write("index\tv6_sequence\tlength\n")
    for c in chroms:
        fo.write(f"{cidx[c]}\t{c}\t{len(G6[c])}\n")
events = {}
for r in csv.DictReader(open(EV), delimiter="\t"):
    events[(r["tname"], int(r["tpos"]), r["type"], int(r["len"]))] = r


def apply(seg, start, evs):
    """apply differences (v5 coordinates) to the v5 segment that starts at `start`, right to left; at the same position
    the SNV or deletion first, then the insertion before it (the rule of build_probes.py)"""
    for p, typ, n, ref, alt in sorted(evs, key=lambda e: (-e[0], e[1] == "INS")):
        q = p - start
        if typ == "SNV":
            assert seg[q] == ref
            seg = seg[:q] + alt + seg[q + 1:]
        elif typ == "DEL":
            assert seg[q:q + n] == ref
            seg = seg[:q] + seg[q + n:]
        else:
            seg = seg[:q] + alt + seg[q:]
    return seg


targets = []          # (id, kind, chrom, var_start, var_end, strand, L, R, mid6, mid5, note)
why = collections.Counter()
for r in csv.DictReader(open(CL), delimiter="\t"):
    c, t, ws, we = r["cluster"], r["seq"], int(r["win_start0"]), int(r["win_end0"])
    evs, first = [], None
    for x in r["events"].split(";"):
        p, typ, n = x.split(":")
        e = events[(t, int(p), typ, int(n))]
        evs.append((int(p), typ, int(n), e["ref"].upper(), e["alt"].upper()))
        first = first or e
    h5 = G5[t][ws:we]
    h6 = apply(h5, ws, evs)
    if "N" in h5 or "N" in h6:
        why["N in the window"] += 1
        continue
    if h5 == h6:
        why["haplotypes identical (compensating differences)"] += 1
        continue
    if ws + FLANK > min(e[0] for e in evs) or len(h5) < 2 * FLANK:
        why["at the end of a v5 sequence"] += 1
        continue
    if not first.get("v6_seq") or first["v6_seq"] not in G6 or first["v6_pos"] in ("", None):
        why["no v6 position"] += 1
        continue
    s6, strand = G6[first["v6_seq"]], first["v6_strand"]
    q = h6 if strand == "+" else rc(h6)
    p6 = int(first["v6_pos"])
    lo = max(0, p6 - len(q) - 3000)
    found, i = [], s6.find(q, lo, p6 + len(q) + 3000)
    while i >= 0:
        found.append(i)
        i = s6.find(q, i + 1, p6 + len(q) + 3000)
    if not found:
        why["v6 haplotype not found in v6 at the expected place"] += 1
        continue
    st = min(found, key=lambda x: abs(x - p6))
    a, b = st + FLANK, st + len(q) - FLANK
    if a - K < 0 or b + K > len(s6):
        why["at the end of a v6 sequence"] += 1
        continue
    mid5 = h5[FLANK:len(h5) - FLANK]
    targets.append((c, "site", first["v6_seq"], a, b, strand, s6[a - K:a], s6[b:b + K], s6[a:b], mid5 if strand == "+" else rc(mid5),
                    f"{len(found)} place(s) within 3 kb" if len(found) > 1 else ""))
    why["target"] += 1
say("clusters:", dict(why))

# ---- controls
random.seed(5)
ctl = []
tot = sum(len(G6[c]) for c in chroms)
while len(ctl) < 4000:
    x = random.randrange(tot)
    for c in chroms:
        if x < len(G6[c]):
            break
        x -= len(G6[c])
    if x < K or x + 20 + K > len(G6[c]):
        continue
    w = G6[c][x - K:x + 20 + K]
    if "N" in w or max(w.count(ch) for ch in "ACGT") > 0.6 * len(w):
        continue
    ctl.append((f"ctlR.{len(ctl)}", "ctlR", c, x, x + 20))
runs = collections.defaultdict(list)
for c in chroms:
    s = G6[c]
    for m in re.finditer(r"A{8,45}|C{8,45}|G{8,45}|T{8,45}", s):
        a, b = m.span()
        if (a == 0 or s[a - 1] != s[a]) and (b == len(s) or s[b] != s[a]) and a >= K and b + K <= len(s):
            runs[("H", "AT" if s[a] in "AT" else "CG", b - a)].append((c, a, b))
    for m in re.finditer(r"(?:AT){5,}|(?:TA){5,}|(?:AG){5,}|(?:GA){5,}|(?:CT){5,}|(?:TC){5,}|(?:AC){5,}|(?:CA){5,}|(?:GT){5,}|(?:TG){5,}"
                         r"|(?:CG){5,}|(?:GC){5,}", s):
        a, b = m.span()
        while a > 0 and s[a - 1] == s[a + 1]:          # the whole stretch of period 2, partial units included
            a -= 1
        while b < len(s) and s[b] == s[b - 2]:
            b += 1
        if b - a <= 90 and a >= K and b + K <= len(s):
            unit = "AT" if set(s[a:a + 2]) == set("AT") else "other"
            runs[("D", unit, b - a)].append((c, a, b))
for (kind, unit, n), v in sorted(runs.items()):
    v = sorted(set(v))
    random.shuffle(v)
    for c, a, b in v[:400 if kind == "H" else 300]:
        ctl.append((f"ctl{kind}.{unit}.{n}.{len(ctl)}", "ctl" + kind, c, a, b))
say("control candidates:", len(ctl))

# ---- how often do the control windows occur in v5 and v6, and which tag candidates are unique in v6?
pat = os.path.join(OUT, "tmp.patterns.tsv")
seen = collections.Counter()                  # a candidate that is found twice among the candidates (on either strand)
ntc = 0                                       # is not unique: it is not counted at all (satellite repeats would
for c in chroms:                              # otherwise give the counting program very long lists)
    s = G6[c]
    for p in range(0, len(s) - K, STEP):
        k = s[p:p + K]
        if "N" not in k:
            seen[min(k, rc(k))] += 1
            ntc += 1
with open(pat, "w") as fo:
    for cid, kind, c, a, b in ctl:
        fo.write(f"{cid}\t{G6[c][a - K:b + K]}\n")
    nt1 = 0
    for c in chroms:
        s = G6[c]
        for p in range(0, len(s) - K, STEP):
            k = s[p:p + K]
            if "N" not in k and seen[min(k, rc(k))] == 1 and max(k.count(ch) for ch in "ACGT") <= 24:
                fo.write(f"t:{cidx[c]}:{p}\t{k}\n")
                nt1 += 1
del seen
say("tag candidates:", ntc, "counted in v6:", nt1)


def count(fa):
    d = {}
    with open(fa) as fi:
        out = subprocess.run([PROBECOUNT, "-a", pat], stdin=fi, capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        k, v = line.split("\t")
        d[k] = int(v)
    return d


c6 = count(V6)
ctl_ids = {x[0] for x in ctl}
with open(pat, "w") as fo:                    # only the controls have to be counted in v5
    for cid, kind, c, a, b in ctl:
        fo.write(f"{cid}\t{G6[c][a - K:b + K]}\n")
c5 = count(V5)
kept = collections.Counter()
for cid, kind, c, a, b in ctl:
    if c6.get(cid) == 1 and c5.get(cid) == 1:
        s = G6[c]
        targets.append((cid, kind, c, a, b, "+", s[a - K:a], s[b:b + K], s[a:b], "", ""))
        kept[kind] += 1
say("controls that occur once in v6 and once in v5:", dict(kept))
# tags must not occur in the organelle genomes: the reads of the chloroplast and of the mitochondrion (hundreds of times
# deeper than the nuclear reads) would otherwise be placed on the nuclear copies of organelle DNA
uniq = [(c, p) for c in chroms for p in range(0, len(G6[c]) - K, STEP) if c6.get(f"t:{cidx[c]}:{p}") == 1]
org = os.path.join(OUT, "tmp.organelles.fa")
with open(org, "w") as fo:
    for name in ORGANELLES:
        fo.write(f">{name}\n{G5[name]}\n")
with open(pat, "w") as fo:
    for c, p in uniq:
        fo.write(f"t:{cidx[c]}:{p}\t{G6[c][p:p + K]}\n")
co = count(org)
os.remove(pat)
os.remove(org)
ntag = 0
with open(os.path.join(OUT, "tags.scan"), "w") as fo:
    for c, p in uniq:
        if co.get(f"t:{cidx[c]}:{p}") == 0:
            fo.write(f"{cidx[c]} {p} {G6[c][p:p + K]}\n")
            ntag += 1
say(f"tags (unique in v6, absent from the organelle genomes): {ntag}; unique in v6: {len(uniq)} of {ntc} candidates")
with open(os.path.join(OUT, "targets.tsv"), "w") as fo, open(os.path.join(OUT, "targets.scan"), "w") as fs:
    fo.write("target\tkind\tv6_seq\tvar_start0\tvar_end0\tstrand_of_v5\tanchor_left\tanchor_right\tallele_v6\tallele_v5\tnote\n")
    for cid, kind, c, a, b, strand, L, R, m6, m5, note in targets:
        if set(L + R) - set("ACGT"):
            continue
        fo.write("\t".join(map(str, [cid, kind, c, a, b, strand, L, R, m6, m5, note])) + "\n")
        n = max(len(m6), len(m5))
        fs.write(f"{cid} {cidx[c]} {a} {L} {R} {m6 or '-'} {m5 or '-'} {n + max(40, n // 2)}\n")
say("targets written:", len(targets))
