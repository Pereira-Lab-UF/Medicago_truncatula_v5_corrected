#!/usr/bin/env python3
"""Summarise chunked whole-genome alignments (minimap2 -cx asm5 --cs, query split in 1-Mb chunks named seq:offset).

Usage: paf_stats.py <query_vs_target.paf> <query.fai> <target.fai> <out_prefix> [min_mapq]
Writes <out_prefix>.uncovered.bed (query bases with no alignment; >= 1 kb runs), <out_prefix>.summary.txt and
<out_prefix>.target_depth.bed (target regions hit by >= 2 query alignments, i.e. collapsed in the target).
"""
import collections
import re
import sys

PAF, QFAI, TFAI, OUT = sys.argv[1:5]
MINQ = int(sys.argv[5]) if len(sys.argv) > 5 else 0
qlen = {l.split()[0]: int(l.split()[1]) for l in open(QFAI)}
tlen = {l.split()[0]: int(l.split()[1]) for l in open(TFAI)}
qiv, tiv = collections.defaultdict(list), collections.defaultdict(list)
snv = ins = dele = 0
indel_bp = collections.Counter()
matches = alen = 0
pairs = collections.Counter()      # (query seq, target seq, strand) -> aligned query bp
n_aln = 0
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    if int(f[11]) < MINQ:
        continue
    qn, off = f[0].rsplit(":", 1)
    qs, qe = int(f[2]) + int(off), int(f[3]) + int(off)
    ts, te = int(f[7]), int(f[8])
    tp = [x for x in f[12:] if x.startswith("tp:A:")]
    if tp and tp[0] != "tp:A:P":
        continue
    n_aln += 1
    qiv[qn].append((qs, qe))
    tiv[f[5]].append((ts, te))
    pairs[(qn, f[5], f[4])] += qe - qs
    matches += int(f[9]); alen += int(f[10])
    cs = [x for x in f[12:] if x.startswith("cs:Z:")]
    if cs:
        for op, val in re.findall(r"([:*+\-~])([0-9]+|[a-z]+)", cs[0][5:]):
            if op == "*":
                snv += 1
            elif op == "+":
                ins += 1; indel_bp["ins_" + ("1" if len(val) == 1 else "2-49" if len(val) < 50 else ">=50")] += 1
            elif op == "-":
                dele += 1; indel_bp["del_" + ("1" if len(val) == 1 else "2-49" if len(val) < 50 else ">=50")] += 1


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def depth2(iv):
    """regions covered by >= 2 intervals"""
    ev = sorted([(s, 1) for s, e in iv] + [(e, -1) for s, e in iv])
    d, out, start = 0, [], None
    for p, x in ev:
        d += x
        if d >= 2 and start is None:
            start = p
        elif d < 2 and start is not None:
            if p > start:
                out.append((start, p))
            start = None
    return out


lines = []
tot_q = sum(qlen.values()); cov_q = 0
with open(OUT + ".uncovered.bed", "w") as fb:
    for q in qlen:
        m = merge(qiv.get(q, []))
        c = sum(e - s for s, e in m); cov_q += c
        prev = 0
        for s, e in m + [[qlen[q], qlen[q]]]:
            if s - prev >= 1000:
                fb.write(f"{q}\t{prev}\t{s}\n")
            prev = max(prev, e)
        lines.append(f"query {q}: {qlen[q]} bp, aligned {c} ({100 * c / qlen[q]:.1f}%), unaligned {qlen[q] - c}")
tot_t = sum(tlen.values()); cov_t = 0; dup_t = 0
with open(OUT + ".target_depth.bed", "w") as fd:
    for t in tlen:
        m = merge(tiv.get(t, []))
        c = sum(e - s for s, e in m); cov_t += c
        d2 = depth2(tiv.get(t, []))
        dup_t += sum(e - s for s, e in d2)
        for s, e in d2:
            if e - s >= 1000:
                fd.write(f"{t}\t{s}\t{e}\n")
        lines.append(f"target {t}: {tlen[t]} bp, covered {c} ({100 * c / tlen[t]:.1f}%), covered by >=2 query alignments {sum(e - s for s, e in d2)}")
# synteny: per query seq, main target and the bp aligned elsewhere / on the other strand
syn = []
for q in qlen:
    tot = {(t, s): v for (qq, t, s), v in pairs.items() if qq == q}
    if not tot:
        continue
    (mt, ms), mv = max(tot.items(), key=lambda x: x[1])
    other_chr = sum(v for (t, s), v in tot.items() if t != mt)
    other_strand = sum(v for (t, s), v in tot.items() if t == mt and s != ms)
    syn.append(f"synteny {q}: main {mt} ({ms}) {mv} bp; on other sequences {other_chr} bp; inverted relative to main {other_strand} bp")
with open(OUT + ".summary.txt", "w") as fo:
    fo.write(f"alignments (primary, mapq>={MINQ}): {n_aln}\n")
    fo.write(f"query total {tot_q}, aligned {cov_q} ({100 * cov_q / tot_q:.2f}%), unaligned {tot_q - cov_q}\n")
    fo.write(f"target total {tot_t}, covered {cov_t} ({100 * cov_t / tot_t:.2f}%), uncovered {tot_t - cov_t}, covered >=2x {dup_t}\n")
    fo.write(f"aligned columns {alen}, matches {matches} (identity {100 * matches / max(1, alen):.4f}%)\n")
    fo.write(f"SNVs {snv}, insertions {ins}, deletions {dele}; per Mb aligned: SNV {1e6 * snv / max(1, alen):.1f}, indel {1e6 * (ins + dele) / max(1, alen):.1f}\n")
    fo.write(f"indel size classes: {dict(indel_bp)}\n")
    fo.write("\n".join(lines + syn) + "\n")
print(open(OUT + ".summary.txt").read()[:3000])
