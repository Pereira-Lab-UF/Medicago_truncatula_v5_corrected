#!/usr/bin/env python3
"""Test B2: positional / frame-equivalent matching between NCBI's model modifications (inserted bases are written as N
by NCBI, so only the position and the frame effect are informative) and the v5/v6 differences.
Frame effect: NCBI 'inserted n' = +n, 'deleted n' = -n; v6 INS = +n, v6 DEL = -n. Two changes are frame-equivalent when
the net shift is equal mod 3.
Part 2: frameshifting v5/v6 indels strictly inside RefSeq CDS: NCBI view and, for unmodified NCBI models, what the v6
base does to NCBI's own CDS (premature stop / read-through) and how far the site is from the CDS end.
Usage: b2_ncbi_match.py <out/b1_ncbi_sites.tsv> <refseq.gff.gz> <assembly_report> <v5.fa> <decisions.tsv.gz> <v6_to_v5.paf> <out_dir>
"""
import bisect
import collections
import csv
import gzip
import os
import re
import sys
from urllib.parse import unquote

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter, rc, ins_range, del_range  # noqa: E402

SITES, GFF, REP, V5, DEC, PAF, OUT = sys.argv[1:8]
CODON = {}
b = "TCAG"
aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, x in enumerate(b):
    for j, y in enumerate(b):
        for k, z in enumerate(b):
            CODON[x + y + z] = aa[16 * i + 4 * j + k]
tr = lambda s: "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))

ORG = {"MT": "MtrunA17MT", "Pltd": "MtrunA17CP"}
acc = {}
for line in open(REP):
    if line[0] != "#":
        f = line.rstrip("\n").split("\t")
        acc[f[6]] = ORG.get(f[0], f[0])
v5 = dict(fasta_iter(V5))

# events with equivalent ranges
evs = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"):
    t, p, n = r["v5_seq"], int(r["v5_pos_1based"]) - 1, int(r["len"])
    s = v5[t]
    if r["type"] == "INS" and n < 50:
        pl, _, pr = ins_range(s, p, r["v6_bases_v5_strand"])
        lo, hi, fr = pl, pr, n % 3
    elif r["type"] == "DEL" and n < 50:
        pl, pr = del_range(s, p, n)
        lo, hi, fr = pl, pr + n, (-n) % 3
    else:
        lo, hi, fr = p, p + max(1, n), 0
    evs[t].append((lo, hi, fr, r))
for t in evs:
    evs[t].sort(key=lambda x: x[0])
evlo = {t: [x[0] for x in v] for t, v in evs.items()}

# strict depth-1 coverage
iv = collections.defaultdict(list)
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    tags = {x[:2]: x[5:] for x in f[12:]}
    if tags.get("tp") != "P" or int(f[11]) != 60 or float(tags["de"]) >= 0.001 or f[5] in ("MtrunA17CP", "MtrunA17MT"):
        continue
    iv[f[5]].append((int(f[7]), int(f[8])))
dep1 = {}
for t, v in iv.items():
    e = sorted([(s, 1) for s, _ in v] + [(x, -1) for _, x in v])
    d, last, out = 0, None, []
    for p, x in e:
        if d == 1 and last is not None and p > last:
            if out and out[-1][1] == last:
                out[-1] = (out[-1][0], p)
            else:
                out.append((last, p))
        d += x
        last = p
    dep1[t] = out


def depth1(t, a, c):
    v = dep1.get(t, [])
    i = bisect.bisect_right(v, (a, 10 ** 12)) - 1
    return i >= 0 and v[i][0] <= a and c <= v[i][1]


def near(t, a, c, tol):
    lst, lo = evs.get(t, []), evlo.get(t, [])
    i = bisect.bisect_left(lo, a - tol - 60)
    out = []
    while i < len(lst) and lst[i][0] <= c + tol:
        x = lst[i]
        dist = 0 if (x[0] <= c and a <= x[1]) else min(abs(x[0] - c), abs(a - x[1]))
        if dist <= tol:
            out.append((dist, x))
        i += 1
    return sorted(out, key=lambda y: y[0])


# ---------------- part 1: each NCBI site ----------------
sites = list(csv.DictReader(open(SITES), delimiter="\t"))
res = []
for s in sites:
    t, kind, n = s["v5_seq"], s["kind(I=NCBI inserted, D=NCBI deleted)"], int(s["len"])
    p0 = int(s["pos_1based"]) - 1
    if kind == "I":
        a, c, fr = p0, p0, n % 3
    else:
        pl, pr = del_range(v5[t], p0, n)
        a, c, fr = pl, pr + n, (-n) % 3
    cand = near(t, a, c, 30)
    same = [x for d, x in cand if d == 0 and x[2] == fr and x[3]["type"] in ("INS", "DEL") and int(x[3]["len"]) == n
            and (x[3]["type"] == "INS") == (kind == "I")]
    feq = [(d, x) for d, x in cand if x[2] == fr and x[3]["type"] in ("INS", "DEL")]
    if same:
        cls, ev = "A: v6 has the same indel at an equivalent position", same[0][3]
    elif feq:
        cls, ev = f"B: v6 has a frame-equivalent indel within {feq[0][0]} bp (<= 30)", feq[0][1][3]
    elif cand:
        cls, ev = "C: v6 differs within 30 bp, not frame-equivalent", cand[0][1][3]
    elif depth1(t, a - 30, c + 30):
        cls, ev = "D: v6 == v5 within +-30 bp (strict 1:1 block)", None
    else:
        cls, ev = "E: not assessable (outside strict 1:1 blocks)", None
    res.append((t, kind, p0 + 1, n, s["transcript"], cls, ev["type"] + ev["len"] if ev else "",
                ev["decision"] if ev else "", ev["reason"] if ev else "", ev["v5_pos_1based"] if ev else ""))
with open(os.path.join(OUT, "b2_ncbi_sites_matched.tsv"), "w") as fo:
    fo.write("v5_seq\tncbi_kind\tpos_1based\tlen\ttranscript\tclass\tv6_event\tv5c_decision\treason\tevent_pos_1based\n")
    for x in res:
        fo.write("\t".join(map(str, x)) + "\n")
print("NCBI modification sites (182 inserted / 132 deleted) vs v6:")
c = collections.Counter((x[1], re.sub(r"within \d+ bp", "within <=30 bp", x[5])) for x in res)
for k in sorted(c):
    print(f"  {c[k]:4d}  {k}")
print("\n  of A+B (v6 supports NCBI's frame fix), v5c decision:")
c = collections.Counter((x[1], x[6].rstrip("0123456789"), x[7], x[8][:45]) for x in res if x[5][0] in "AB")
for k in sorted(c):
    print(f"  {c[k]:4d}  {k}")

# ---------------- part 2: frameshifting indels inside RefSeq CDS ----------------
def attrs(s):
    return {k: unquote(v) for k, v in (x.split("=", 1) for x in s.strip().split(";") if "=" in x)}


cds = collections.defaultdict(list)
modified, evidence = set(), {}
for line in gzip.open(GFF, "rt"):
    if line[0] == "#":
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    if f[2] == "mRNA":
        a_ = attrs(f[8])
        evidence[a_["ID"].replace("rna-", "")] = a_.get("model_evidence", "")
        if "modified relative" in a_.get("Note", ""):
            modified.add(a_["ID"].replace("rna-", ""))
    elif f[2] == "CDS":
        a_ = attrs(f[8])
        tx = a_.get("Parent", "").replace("rna-", "")
        cds[tx].append((acc.get(f[0], f[0]), int(f[3]) - 1, int(f[4]), f[6], int(f[7]) if f[7] != "." else 0))
        if "modified relative" in a_.get("Note", ""):
            modified.add(tx)
ncbi_by = collections.defaultdict(list)
for x in res:
    ncbi_by[x[0]].append(int(x[2]) - 1)
for t in ncbi_by:
    ncbi_by[t].sort()
iv_cds = collections.defaultdict(list)
for tx, segs in cds.items():
    t = segs[0][0]
    if any(s[0] != t for s in segs):
        continue
    segs.sort(key=lambda x: x[1])
    iv_cds[t].append((segs[0][1], segs[-1][2], tx))
for t in iv_cds:
    iv_cds[t].sort()
ivs = {t: [x[0] for x in v] for t, v in iv_cds.items()}


def containing(t, a, c):
    out = []
    v = iv_cds.get(t, [])
    i = bisect.bisect_right(ivs.get(t, []), a) - 1
    k = 0
    while i >= 0 and k < 60:
        s, e, tx = v[i]
        if s <= a and c <= e:
            # strictly inside one CDS segment, >= 3 bp from its ends
            for _, ss, ee, _, _ in cds[tx]:
                if ss + 3 <= a and c <= ee - 3:
                    out.append(tx)
                    break
        i -= 1
        k += 1
    return out


tab = collections.Counter()
rows2 = []
for t, lst in evs.items():
    for lo, hi, fr, r in lst:
        if r["type"] not in ("INS", "DEL") or int(r["len"]) >= 50 or fr == 0:
            continue
        txs = containing(t, lo, hi)
        if not txs:
            continue
        nb = [p for p in ncbi_by.get(t, []) if lo - 30 <= p <= hi + 30]
        unmod = [x for x in txs if x not in modified]
        if nb:
            view = "NCBI modified its model within 30 bp"
        elif unmod:
            view = "inside UNMODIFIED RefSeq CDS"
        else:
            view = "inside modified RefSeq CDS, no NCBI change within 30 bp"
        key = (r["type"], r["decision"], view)
        tab[key] += 1
        if view == "inside UNMODIFIED RefSeq CDS":
            tx = unmod[0]
            segs = sorted(cds[tx], key=lambda x: x[1])
            strand = segs[0][3]
            seq = v5[t]
            # spliced CDS on v5 and with the v6 change applied (on the + strand, then oriented)
            n = int(r["len"])
            p = int(r["v5_pos_1based"]) - 1
            parts, parts6 = [], []
            for _, ss, ee, _, _ in segs:
                parts.append(seq[ss:ee])
                if ss <= p < ee or (r["type"] == "INS" and ss < p <= ee):
                    if r["type"] == "INS":
                        parts6.append(seq[ss:p] + r["v6_bases_v5_strand"] + seq[p:ee])
                    else:
                        parts6.append(seq[ss:p] + seq[p + n:ee])
                else:
                    parts6.append(seq[ss:ee])
            c5, c6 = "".join(parts), "".join(parts6)
            if strand == "-":
                c5, c6 = rc(c5), rc(c6)
            # offset of the site in the CDS (transcript orientation)
            off = 0
            for _, ss, ee, _, _ in segs:
                if ss <= p < ee:
                    off += p - ss
                    break
                off += ee - ss
            if strand == "-":
                off = len(c5) - off
            p5, p6 = tr(c5), tr(c6)
            stop6 = p6.find("*")
            frac_after = 1 - off / len(c5)
            effect = ("v6 base gives premature stop at %d of %d codons" % (stop6, len(p5)) if 0 <= stop6 < len(p5) - 1
                      else "v6 base reads through the NCBI stop" if stop6 == -1 or stop6 >= len(p5) - 1 else "")
            rows2.append([t, r["v5_pos_1based"], r["type"], r["len"], r["decision"], tx, len(p5), round(frac_after, 3),
                          effect, evidence.get(tx, "")[:160]])
print("\nframeshifting v5/v6 indels (< 50 bp) strictly inside a RefSeq CDS segment:")
for k in sorted(tab):
    print(f"  {tab[k]:4d}  {k}")
with open(os.path.join(OUT, "b2_frameshifts_in_unmodified_refseq_cds.tsv"), "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\ttype\tlen\tdecision\trefseq_tx\tncbi_protein_len\tfraction_of_CDS_after_site\t"
             "effect_of_v6_base_on_NCBI_CDS\tncbi_model_evidence\n")
    for x in rows2:
        fo.write("\t".join(map(str, x)) + "\n")
c = collections.Counter((x[2], x[4], "premature stop" if "premature" in x[8] else "read-through/near end") for x in rows2)
print("\nfor indels inside UNMODIFIED RefSeq CDS, effect of the v6 base on NCBI's own CDS:")
for k in sorted(c):
    print(f"  {c[k]:4d}  {k}")
fa = sorted(x[7] for x in rows2 if x[4] == "corrected")
if fa:
    print("  corrected: median fraction of CDS after the site %.2f; sites in last 10%% of CDS: %d of %d" %
          (fa[len(fa) // 2], sum(1 for v in fa if v <= 0.10), len(fa)))
ev_rna = collections.Counter(("RNAseq 100% coverage" if "100% coverage" in x[9] else "partial/none RNAseq") for x in rows2 if x[4] == "corrected")
print("  corrected, NCBI model evidence:", dict(ev_rna))
