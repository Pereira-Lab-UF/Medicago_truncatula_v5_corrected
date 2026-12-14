#!/usr/bin/env python3
"""Test F1: (a) validate the corrections VCF against v5 (REF, left-alignment, SLOTR, order, overlaps);
(b) rebuild v5c = v5 + VCF + mask BED with own code and compare with the distributed v5c FASTA, sequence by sequence;
(c) at every corrected site: v5c window (+-20 bp) == v6 window (v6 coordinates/strand from the decisions table)?
    at every kept site: v5c window == v5 window?  (split by whether another event lies inside the window)
(d) CP/MT untouched; masked contigs fully N and same length.
Writes out/f1_site_windows.tsv (one row per event) and prints a summary.
Usage: f1_rebuild_windows.py <v5.fa> <corrections.vcf.gz> <masked.bed> <v5c.fa.gz> <v6.fa> <decisions.tsv.gz> <out_dir>
"""
import bisect
import collections
import csv
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter, rc, ins_range  # noqa: E402

V5, VCF, BED, V5C, V6, DEC, OUT = sys.argv[1:8]
W = 20

# ---- VCF ----
hdr_contigs, recs = {}, collections.defaultdict(list)
order_ok, last = True, {}
for line in gzip.open(VCF, "rt"):
    if line.startswith("##contig"):
        d = dict(x.split("=") for x in line.strip()[10:-1].split(","))
        hdr_contigs[d["ID"]] = int(d["length"])
    if line[0] == "#":
        continue
    f = line.rstrip("\n").split("\t")
    c, pos, ref, alt, info = f[0], int(f[1]), f[3], f[4], f[7]
    if c in last and pos < last[c]:
        order_ok = False
    last[c] = pos
    inf = dict(x.split("=", 1) for x in info.split(";"))
    recs[c].append((pos, ref, alt, inf))
print("VCF records", sum(len(v) for v in recs.values()), "sorted:", order_ok)
mask = collections.defaultdict(list)
for line in open(BED):
    c, a, b = line.split("\t")[:3]
    mask[c].append((int(a), int(b)))

# ---- decisions ----
dec = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"):
    dec[r["v5_seq"]].append(r)

print("loading v6 ...", flush=True)
v6 = dict(fasta_iter(V6))
vstat = collections.Counter()
stat = collections.Counter()
out_rows = []
it5c = fasta_iter(V5C)
for name, s5 in fasta_iter(V5):
    n5c, s5c = next(it5c)
    assert n5c == name, (n5c, name)
    vstat["contig_header_len_ok"] += hdr_contigs.get(name) == len(s5)
    # (a) validate + (b) rebuild
    parts, prev, ins_slots = [], 0, []
    snv_pos = set()
    # the distributed VCF lists each sequence's SNVs before its insertions (not position-sorted): sort here
    rl = sorted(recs.get(name, []), key=lambda x: (x[0], 0 if len(x[1]) == len(x[2]) else 1))
    poss = collections.Counter(p for p, _, _, _ in rl)
    vstat["records_sharing_POS"] += sum(v for v in poss.values() if v > 1)
    for pos, ref, alt, inf in rl:
        i = pos - 1
        vstat["ref_match_v5"] += s5[i:i + len(ref)] == ref
        vstat["records"] += 1
        if len(ref) == 1 and len(alt) == 1:          # SNV
            vstat["snv"] += 1
            parts += [s5[prev:i], alt]
            prev = i + 1
            snv_pos.add(i)
        elif len(alt) > len(ref) and len(ref) == 1:  # insertion, anchor-base convention
            vstat["ins"] += 1
            if pos == 1 and alt.endswith(ref) and not alt.startswith(ref):
                x, slot = alt[:-1], 0
            else:
                assert alt[0] == ref, (name, pos, ref, alt)
                x, slot = alt[1:], pos            # inserted bases go before v5 0-based base 'pos'
            # left-aligned?  cannot be shifted left if the anchor base differs from the last inserted base
            left_ok = slot == 0 or s5[slot - 1] != x[-1]
            vstat["ins_left_aligned"] += left_ok
            # SLOTR = rightmost equivalent slot (own computation on v5; SNV-free context assumed)
            _, _, pr = ins_range(s5, slot, x)
            vstat["slotr_match"] += int(inf.get("SLOTR", -1)) == pr
            parts += [s5[prev:slot], x]
            prev = slot
            ins_slots.append((slot, len(x)))
        else:
            vstat["other_record_type"] += 1
    parts.append(s5[prev:])
    t = "".join(parts)
    for a, b in mask.get(name, ()):
        t = t[:a] + "N" * (b - a) + t[b:]
    stat["seq_identical"] += t == s5c
    stat["seqs"] += 1
    if t != s5c:
        print("DIFFERENT:", name, len(t), len(s5c))
    if name in ("MtrunA17CP", "MtrunA17MT"):
        print(name, "v5c == v5:", s5c == s5, "records on it:", len(rl))
    if name in mask:
        print(name, "masked: all N", set(s5c) == {"N"}, "same length", len(s5c) == len(s5), "records:", len(rl))
    # (c) windows: v5 -> v5c mapping from the VCF insertions
    sl = [x[0] for x in ins_slots]
    cum = [0]
    for _, ln in ins_slots:
        cum.append(cum[-1] + ln)

    def to5c_base(x):          # v5 base x -> v5c base
        return x + cum[bisect.bisect_right(sl, x)]

    def to5c_slot(x):          # v5 slot x (before base x) -> v5c position where the corrected insertion at x starts
        return x + cum[bisect.bisect_left(sl, x)]

    evs = sorted(dec.get(name, []), key=lambda r: int(r["v5_pos_1based"]))
    ep = [int(r["v5_pos_1based"]) - 1 for r in evs]
    for j, r in enumerate(evs):
        p, n, typ = int(r["v5_pos_1based"]) - 1, int(r["len"]), r["type"]
        span = 0 if typ == "INS" else n
        lo, hi = bisect.bisect_left(ep, p - W - 60), bisect.bisect_right(ep, p + span + W + 60)
        neigh = any(abs(ep[k] - p) <= W + span + (int(evs[k]["len"]) if evs[k]["type"] == "DEL" else 0) for k in range(lo, hi) if k != j)
        q, strand = int(r["v6_pos_1based"]) - 1, r["v6_strand"]
        if typ == "INS":
            c = to5c_slot(p)
            if r["decision"] == "corrected":
                w5c = s5c[c - W:c + n + W]
            else:
                w5c = s5c[c - W:c + W]
            w5 = s5[p - W:p + W]
            w6 = v6[r["v6_seq"]][q - W:q + n + W]
        else:
            c = to5c_base(p)
            w5c = s5c[c - W:c + n + W] if not (typ == "DEL") else s5c[c - W:c + n + W]
            w5 = s5[p - W:p + n + W]
            w6 = v6[r["v6_seq"]][q - W:q + W] if typ == "DEL" else v6[r["v6_seq"]][q - W:q + 1 + W]
        if strand == "-":
            w6 = rc(w6)
        eq6, eq5 = w5c == w6, w5c == w5
        key = (r["decision"], typ, "isolated" if not neigh else "other event within window", eq6, eq5)
        stat[key] += 1
        out_rows.append([name, p + 1, typ, n, r["decision"], r["reason"], int(neigh), int(eq6), int(eq5), w5, w5c, w6])
for k in sorted(vstat):
    print(f"VCF {k}: {vstat[k]}")
print("rebuilt sequences identical to distributed v5c:", stat["seq_identical"], "of", stat["seqs"])
print("\nwindow checks (decision, type, neighbourhood, v5c==v6, v5c==v5): count")
for k in sorted(x for x in stat if isinstance(x, tuple)):
    print(f"  {stat[k]:7d}  {k}")
with open(os.path.join(OUT, "f1_site_windows.tsv"), "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\ttype\tlen\tdecision\treason\tneighbour_in_window\tv5c_eq_v6\tv5c_eq_v5\tv5_window\tv5c_window\tv6_window\n")
    for x in out_rows:
        fo.write("\t".join(map(str, x)) + "\n")
