#!/usr/bin/env python3
"""v5c step 1: every base-level difference between v5 and v6 in confidently one-to-one sequence.

Input: v6_to_v5.paf (minimap2 -cx asm5 --cs --secondary=no; query = v6 split in 1-Mb chunks named <seq>:<offset0>,
target = v5 genome), the v5 genome and the v5 organelle sequences.
Strict blocks: primary alignments with mapq 60 and per-alignment divergence de < 0.001. v5 bases covered by two or more
strict blocks (sequence collapsed in v5) are excluded, as are hits to the v5 organelle sequences themselves.

cs bases are on the target (v5) + strand for both alignment strands (checked against both genomes in the comparison
analysis). Output columns: tname, tpos (0-based; INS = slot before v5 base tpos), type (SNV/INS/DEL), len, ref (v5 bases),
alt (v6 bases, v5 + strand), v6_seq/v6_pos/v6_strand (0-based v6 position of the event; v6 bases are on the v6 strand
given), hp (v5 homopolymer run of the inserted/deleted base touching the slot, 1-bp events),
str_copies (adjacent tandem copies of the event unit in v5), unit, organelle_like (SNVs only: the +-500 bp v5 window
aligns at >= 90 % identity over >= 500 bp to the v5 chloroplast or mitochondrion).

Usage: C1_events.py <v6_to_v5.paf> <v5.fa> <minimap2> <out_dir>
"""
import collections
import os
import re
import subprocess
import sys

PAF, V5, MM2, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)
ORG = ("MtrunA17CP", "MtrunA17MT")


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line[0] == ">":
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


tok = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[+\-][a-z]+|~[a-z]{2}[0-9]+[a-z]{2})")
strict, spans = [], collections.defaultdict(list)
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    tags = {x[:2]: x[5:] for x in f[12:]}
    if tags.get("tp") != "P" or int(f[11]) != 60 or float(tags["de"]) >= 0.001 or f[5] in ORG:
        continue
    qn, off = f[0].rsplit(":", 1)
    strict.append((f[5], int(f[7]), int(f[8]), tags["cs"], qn, int(f[2]) + int(off), int(f[3]) + int(off), f[4]))
    spans[f[5]].append((int(f[7]), int(f[8])))


def depth2(iv):
    ev = sorted([(s, 1) for s, e in iv] + [(e, -1) for s, e in iv])
    d, out, start = 0, [], None
    for p, x in ev:
        d += x
        if d >= 2 and start is None:
            start = p
        elif d < 2 and start is not None:
            out.append((start, p))
            start = None
    return out


dup = {t: depth2(iv) for t, iv in spans.items()}
events = []
for tn, ts, te, cs, qn, qs, qe, strand in strict:
    t = ts
    q = qs if strand == "+" else qe  # v6 position; for '-' alignments it walks down from the end
    for m in tok.findall(cs):
        op, v = m[0], m[1:]
        if op == ":":
            n = int(v)
            t += n
            q = q + n if strand == "+" else q - n
        elif op == "*":
            events.append((tn, t, "SNV", 1, v[0].upper(), v[1].upper(), qn, q if strand == "+" else q - 1, strand))
            t += 1
            q = q + 1 if strand == "+" else q - 1
        elif op == "+":
            n = len(v)
            events.append((tn, t, "INS", n, "", v.upper(), qn, q if strand == "+" else q - n, strand))
            q = q + n if strand == "+" else q - n
        elif op == "-":
            events.append((tn, t, "DEL", len(v), v.upper(), "", qn, q, strand))
            t += len(v)
    assert t == te and q == (qe if strand == "+" else qs), (tn, ts, te)


def in_dup(tn, p):
    return any(s <= p < e for s, e in dup.get(tn, ()))


events = [e for e in events if not in_dup(e[0], e[1])]


def period(s):
    for k in range(1, len(s) + 1):
        if len(s) % k == 0 and s[:k] * (len(s) // k) == s:
            return s[:k]


def run_at(seq, p, b):
    l = 0
    while p - 1 - l >= 0 and seq[p - 1 - l] == b:
        l += 1
    r = 0
    while p + r < len(seq) and seq[p + r] == b:
        r += 1
    return l + r


def str_copies(seq, p, unit, maxc=200):
    k, best = len(unit), 0
    for ph in range(k):
        u = unit[ph:] + unit[:ph]
        r, i = 0, p
        while seq[i:i + k] == u and r < maxc:
            r += 1
            i += k
        l, i = 0, p
        while i - k >= 0 and seq[i - k:i] == u and l < maxc:
            l += 1
            i -= k
        best = max(best, r + l)
    return best


v5 = read_fasta(V5)
upper = {}
rows, windows = [], []
for tn, p, typ, n, ref, alt, qn, qp, qstrand in sorted(events):
    seq = v5[tn]
    if tn not in upper:
        upper = {tn: seq.upper()}  # one chromosome at a time (events are sorted by chromosome)
    useq = upper[tn]
    if typ == "SNV":
        assert seq[p].upper() == ref, (tn, p, ref, seq[p])
        hp, cp, u = 0, 0, ""
        w0 = max(0, p - 500)
        windows.append((f"{tn}:{p}", seq[w0:p + 501], p - w0))
    else:
        s = alt if typ == "INS" else ref
        u = period(s)
        hp = run_at(useq, p, s[0]) if (len(u) == 1 and n < 50) else 0
        cp = str_copies(useq, p, u) if n < 50 else 0
    rows.append([tn, p, typ, n, ref, alt, hp, cp, u, qn, qp, qstrand])

# organelle-like SNV windows
wfa = os.path.join(OUT, "snv_windows.fa")
with open(wfa, "w") as fo:
    for name, s, off in windows:
        fo.write(f">{name}:{off}\n{s}\n")
ofa = os.path.join(OUT, "v5_organelles.fa")
with open(ofa, "w") as fo:
    for o in ORG:
        fo.write(f">{o}\n{v5[o]}\n")
paf = subprocess.run([MM2, "-cx", "asm20", "-t", "4", "--secondary=no", ofa, wfa], capture_output=True, text=True, check=True).stdout
org_like = set()
for line in paf.splitlines():
    f = line.split("\t")
    name, off = f[0].rsplit(":", 1)
    qs, qe, match, alen = int(f[2]), int(f[3]), int(f[9]), int(f[10])
    if alen >= 500 and match / alen >= 0.90 and qs <= int(off) < qe:
        org_like.add(name)
with open(os.path.join(OUT, "events.tsv"), "w") as fo:
    fo.write("tname\ttpos\ttype\tlen\tref\talt\thp\tstr_copies\tunit\tv6_seq\tv6_pos\tv6_strand\torganelle_like\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + f"\t{r[2] == 'SNV' and f'{r[0]}:{r[1]}' in org_like}\n")
c = collections.Counter(r[2] for r in rows)
print(f"strict alignments {len(strict)}; events {len(rows)} {dict(c)}; organelle-like SNVs {len(org_like)}")
