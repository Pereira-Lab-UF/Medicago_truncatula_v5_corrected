#!/usr/bin/env python3
"""review-seq step 4a: is the corrected genome exactly 'published v5 + corrections.vcf.gz + masked_regions.bed'?
Own VCF parser / patcher; checks of the VCF (sorted, non-overlapping, REF = v5), of edits.tsv + snvs.tsv (second,
independent rebuild; placement ranges), of the cluster / evidence annotation, and of differences_not_applied.vcf.gz.
Usage: s4_genome.py <DATA> (run with the venv python for the pysam part)"""
import gzip
import sys
from collections import Counter, defaultdict

DATA = sys.argv[1]
O = DATA + "/v5c2"
V5 = DATA + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta"
NEW = O + "/MtrunA17r5.0c2.genome.fa"


def fasta(path):
    seqs, order, name, parts = {}, [], None, []
    with open(path, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                if name is not None:
                    seqs[name] = b"".join(parts)
                name, parts = line[1:].split()[0].decode(), []
                order.append(name)
            else:
                parts.append(line.rstrip())
    seqs[name] = b"".join(parts)
    return seqs, order


def tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(h, line.rstrip("\n").split("\t")))


v5raw, order5 = fasta(V5)
new, orderN = fasta(NEW)
print("sequences v5 / corrected:", len(order5), len(orderN), "same names and order:", order5 == orderN)
lower = sum(1 for n in order5 if v5raw[n] != v5raw[n].upper())
print("v5 sequences containing lower-case letters:", lower, "| corrected genome sequences with lower case:",
      sum(1 for n in orderN if new[n] != new[n].upper()))
alpha5, alphaN = Counter(), Counter()
for n in order5:
    for ch in set(v5raw[n]):
        alpha5[chr(ch)] += v5raw[n].count(bytes([ch]))
    for ch in set(new[n]):
        alphaN[chr(ch)] += new[n].count(bytes([ch]))
print("v5 alphabet:", dict(alpha5))
print("corrected alphabet:", dict(alphaN))
v5 = {n: s.upper() for n, s in v5raw.items()}
del v5raw

# ---------------------------------------------------------------- VCF
hdr_contigs, recs = [], defaultdict(list)
nrec = 0
last = None
unsorted = 0
with gzip.open(O + "/corrections.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("##contig"):
            x = line.strip()[len("##contig=<"):-1]
            d = dict(kv.split("=") for kv in x.split(","))
            hdr_contigs.append((d["ID"], int(d["length"])))
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        chrom, pos, ref, alt = f[0], int(f[1]), f[3], f[4]
        info = dict(kv.split("=", 1) for kv in f[7].split(";"))
        recs[chrom].append((pos - 1, ref, alt, info, f[6]))
        key = (order5.index(chrom), pos)
        if last is not None and key < last:
            unsorted += 1
        last = key
        nrec += 1
print("VCF records:", nrec, "| out of order:", unsorted, "| header contigs match v5 names+lengths:",
      hdr_contigs == [(n, len(v5[n])) for n in order5])
bad_ref = overlap = touching = noanchor = 0
kinds = Counter()
filt = Counter()
for chrom, rs in recs.items():
    prev_end = -1
    for p, ref, alt, info, flt in rs:
        filt[flt] += 1
        if v5[chrom][p:p + len(ref)] != ref.encode():
            bad_ref += 1
        if p < prev_end:
            overlap += 1
        elif p == prev_end:
            touching += 1
        prev_end = p + len(ref)
        if len(ref) == 1 and len(alt) == 1:
            kinds["SNV"] += 1
            if ref == alt:
                kinds["SNV ref==alt"] += 1
        else:
            if ref[0] != alt[0] and ref[-1] != alt[-1]:
                noanchor += 1
            kinds["ins" if len(ref) == 1 else "del" if len(alt) == 1 else "complex"] += 1
        if set(ref + alt) - set("ACGT"):
            kinds["non-ACGT allele"] += 1
print("REF mismatches vs v5:", bad_ref, "| overlapping REF spans:", overlap, "| touching REF spans:", touching,
      "| indel records without shared anchor base:", noanchor)
print("record kinds:", dict(kinds), "FILTER:", dict(filt))
mask = [(l.split("\t")[0], int(l.split("\t")[1]), int(l.split("\t")[2])) for l in open(O + "/masked_regions.bed")]
print("masked regions:", len(mask), "whole sequences:", all(a == 0 and b == len(v5[n]) for n, a, b in mask))
rebuilt = {}
for n in order5:
    s = v5[n]
    out, prev = [], 0
    for p, ref, alt, info, flt in recs.get(n, []):
        out.append(s[prev:p])
        out.append(alt.encode())
        prev = p + len(ref)
    out.append(s[prev:])
    rebuilt[n] = b"".join(out)
masked_with_records = [n for n, a, b in mask if n in recs]
for n, a, b in mask:
    x = bytearray(rebuilt[n])
    x[a:b] = b"N" * (b - a)
    rebuilt[n] = bytes(x)
same = sum(1 for n in order5 if rebuilt[n] == new[n])
print("REBUILD from VCF + BED: sequences identical to the corrected genome:", same, "of", len(order5),
      "| VCF records on masked sequences:", masked_with_records)
for n in order5:
    if rebuilt[n] != new[n]:
        print("  DIFFERENT:", n, len(rebuilt[n]), len(new[n]))
print("total length v5 / corrected:", sum(len(v5[n]) for n in order5), sum(len(new[n]) for n in order5),
      "| N in v5 / corrected:", sum(v5[n].count(b"N") for n in order5), sum(new[n].count(b"N") for n in order5))

# ---------------------------------------------------------------- edits.tsv + snvs.tsv
edits = defaultdict(list)
for r in tsv(O + "/edits.tsv"):
    edits[r["tname"]].append((int(r["left"]), r["kind"], int(r["right"]), int(r["len"]), r["seq"], r["evidence"], r["cluster"], int(r["alignment_pos0"])))
snvs = defaultdict(list)
for r in tsv(O + "/snvs.tsv"):
    snvs[r["tname"]].append((int(r["pos0"]), r["ref"], r["alt"], r["evidence"], r["cluster"]))
ne = sum(len(v) for v in edits.values())
ns = sum(len(v) for v in snvs.values())
print("edits.tsv rows:", ne, Counter(k for v in edits.values() for _, k, *_ in v), "| snvs.tsv rows:", ns)
rebuilt2 = {}
range_bad = Counter()
snv_ref_bad = 0
edit_order_bad = 0
for n in order5:
    s = bytearray(v5[n])
    for p, ref, alt, evd, cl in snvs.get(n, []):
        if s[p:p + 1] != ref.encode():
            snv_ref_bad += 1
        s[p:p + 1] = alt.encode()
    s = bytes(s)                       # v5 with base changes (the coordinate system of the edits)
    es = sorted(edits.get(n, []), key=lambda e: (e[0], e[1] != "I"))
    out, prev = [], 0
    for left, kind, right, ln, seq, evd, cl, ap in es:
        if left < prev:
            edit_order_bad += 1
        out.append(s[prev:left])
        if kind == "I":
            if len(seq) != ln:
                range_bad["I len != len(seq)"] += 1
            out.append(seq.encode())
            prev = left
            # placement range: slot x in [left, right] gives the same sequence with the rotated insert
            x, ins = left, seq.encode()
            if left > 0 and s[left - 1:left] == ins[-1:]:
                range_bad["I not leftmost"] += 1
            while x < len(s) and s[x:x + 1] == ins[:1]:
                ins = ins[1:] + ins[:1]
                x += 1
            if x != right:
                range_bad["I right differs (single-edit range)"] += 1
            if not (left <= ap <= max(right, left)):
                range_bad["I alignment_pos0 outside [left,right]"] += 1
        else:
            if s[left:left + ln] != seq.encode():
                range_bad["D seq != v5 bases"] += 1
            prev = left + ln
            if left > 0 and s[left - 1:left] == s[left + ln - 1:left + ln]:
                range_bad["D not leftmost"] += 1
            x = left
            while x + ln < len(s) and s[x:x + 1] == s[x + ln:x + ln + 1]:
                x += 1
            if x != right:
                range_bad["D right differs (single-edit range)"] += 1
            if not (left <= ap <= max(right, left)):
                range_bad["D alignment_pos0 outside [left,right]"] += 1
    out.append(s[prev:])
    rebuilt2[n] = b"".join(out)
for n, a, b in mask:
    rebuilt2[n] = b"N" * len(rebuilt2[n])
same2 = sum(1 for n in order5 if rebuilt2[n] == new[n])
print("REBUILD from snvs.tsv + edits.tsv + BED: identical:", same2, "of", len(order5), "| SNV ref mismatches:", snv_ref_bad,
      "| edits out of order/overlapping:", edit_order_bad)
print("placement-range checks (count of deviations; 'right differs' is expected for the edits C3 pins at the alignment position):", dict(range_bad))
pinned = sum(1 for v in edits.values() for e in v if e[0] == e[2] == e[7])
print("edits with left == right == alignment position:", pinned)

# ---------------------------------------------------------------- VCF content vs edits/snvs and vs the decisions table
dec = list(tsv(O + "/differences_decisions.tsv"))
corr = [r for r in dec if r["decision"] == "corrected"]
kept = [r for r in dec if r["decision"] != "corrected"]
print("decisions:", len(dec), "corrected:", len(corr), "not corrected:", len(kept))
cl_ev = defaultdict(set)
for r in corr:
    cl_ev[r["probe_cluster"]].add(r["evidence"].replace(" ", "_"))
cl_kept = {r["probe_cluster"] for r in kept}
print("clusters with both corrected and kept differences:", len(set(cl_ev) & cl_kept),
      "(expected only clusters that contain a difference of 50 bp or more)")
mixed_cl = set(cl_ev) & cl_kept
kept_by_cl = defaultdict(list)
for r in kept:
    kept_by_cl[r["probe_cluster"]].append(r)
print("  of these, clusters where a kept member is < 50 bp:", sum(1 for c in mixed_cl if any(int(r["len"]) < 50 for r in kept_by_cl[c])))
seen = set()
ev_bad = ndiff = 0
for chrom, rs in recs.items():
    for p, ref, alt, info, flt in rs:
        cls = info["CLUSTER"].split(",")
        want = set()
        for c in cls:
            seen.add(c)
            want |= cl_ev.get(c, {"MISSING"})
        if set(info["EVID"].split(",")) != want:
            ev_bad += 1
        ndiff += int(info["NDIFF"])
print("VCF records whose EVID differs from the evidence of their clusters:", ev_bad, "| corrected clusters missing from the VCF:",
      len(set(cl_ev) - seen), "| VCF clusters that are not corrected:", len(seen - set(cl_ev)))
print("sum NDIFF:", ndiff, "| corrected differences:", len(corr), "| snvs+edits rows:", ns + ne,
      "(insertions merged at one slot are one edit / one NDIFF)")
# corrections.tsv = corrected rows of the decisions table?
ct = list(tsv(O + "/corrections.tsv"))
k1 = sorted((r["tname"], int(r["tpos"]) + 1, r["type"], int(r["len"]), r["ref"], r["alt"], r["evidence"], r["cluster"]) for r in ct)
k2 = sorted((r["v5_seq"], int(r["v5_pos_1based"]), r["type"], int(r["len"]), r["v5_bases"], r["v6_bases_v5_strand"], r["evidence"], r["probe_cluster"]) for r in corr)
print("corrections.tsv rows:", len(ct), "identical to corrected rows of differences_decisions.tsv:", k1 == k2)
# every corrected difference, applied on its own to v5 at its alignment position, must be 'contained' in the genome:
# check per sequence that the total length change equals the sum over the corrected differences
dl = Counter()
for r in corr:
    dl[r["v5_seq"]] += int(r["len"]) if r["type"] == "INS" else -int(r["len"]) if r["type"] == "DEL" else 0
bad_len = [n for n in order5 if n not in {m[0] for m in mask} and len(new[n]) - len(v5[n]) != dl.get(n, 0)]
print("sequences whose length change differs from the sum of the corrected differences:", bad_len)
on_masked = Counter(r["v5_seq"] for r in corr if r["v5_seq"] in {m[0] for m in mask})
print("corrected differences on masked sequences:", dict(on_masked))
kept_masked = Counter(r["reason"][:60] for r in kept if r["v5_seq"] in {m[0] for m in mask})
print("not-corrected differences on masked sequences:", dict(kept_masked))

# ---------------------------------------------------------------- differences_not_applied.vcf.gz
na = []
last, unsorted = None, 0
with gzip.open(O + "/differences_not_applied.vcf.gz", "rt") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) for kv in f[7].split(";"))
        na.append((f[0], int(f[1]), f[3], f[4], info))
        key = (order5.index(f[0]), int(f[1]))
        if last is not None and key < last:
            unsorted += 1
        last = key
print("not-applied VCF records:", len(na), "| not-corrected differences:", len(kept), "| out of order:", unsorted)
want = Counter()
whywant = {}
for r in kept:
    p, typ = int(r["v5_pos_1based"]), r["type"]
    s = v5[r["v5_seq"]]
    if typ == "SNV":
        rec = (r["v5_seq"], p, r["v5_bases"], r["v6_bases_v5_strand"])
    else:
        if p < 2:
            rec = (r["v5_seq"], p, "EDGE", "EDGE")
        else:
            a = s[p - 2:p - 1].decode()
            rec = (r["v5_seq"], p - 1, a + r["v5_bases"], a + r["v6_bases_v5_strand"])
    want[rec] += 1
    why = "reads_v5" if r["evidence"] == "reads" else "mt4_v5" if r["evidence"] == "Mt4.0" else "ge50bp" if int(r["len"]) >= 50 else "unresolved"
    whywant.setdefault(rec, []).append((why, r["probe_cluster"]))
got = Counter((a, b, c, d) for a, b, c, d, _ in na)
print("record multiset equals the not-corrected differences:", got == want, "| missing:", sum((want - got).values()), "| extra:", sum((got - want).values()))
refbad = sum(1 for a, b, c, d, _ in na if v5[a][b - 1:b - 1 + len(c)] != c.encode())
whybad = sum(1 for a, b, c, d, i in na if (i["WHY"], i.get("CLUSTER", "")) not in whywant.get((a, b, c, d), []))
print("not-applied VCF REF mismatches:", refbad, "| WHY/CLUSTER not matching the decisions table:", whybad,
      "| WHY counts:", dict(Counter(i["WHY"] for *_, i in na)))
print("differences at v5 position 1 (anchor edge case):", sum(1 for r in dec if r["v5_pos_1based"] == "1"))

# ---------------------------------------------------------------- tabix / htslib readability
try:
    import pysam
    for name in ("corrections.vcf.gz", "differences_not_applied.vcf.gz"):
        vf = pysam.VariantFile(O + "/" + name)
        n1 = sum(1 for _ in vf)
        tb = pysam.TabixFile(O + "/" + name)
        n2 = sum(1 for c in tb.contigs for _ in tb.fetch(c))
        # a region query
        c0 = "MtrunA17Chr1"
        n3 = sum(1 for _ in tb.fetch(c0, 1_000_000, 2_000_000))
        print(f"{name}: htslib VariantFile records {n1}; tabix fetch over {len(tb.contigs)} contigs {n2}; {c0}:1-2Mb {n3}")
    with open(O + "/corrections.vcf.gz", "rb") as fh:
        head = fh.read(18)
        fh.seek(-28, 2)
        tail = fh.read()
    print("BGZF magic:", head[:4] == b"\x1f\x8b\x08\x04" and head[12:14] == b"BC", "| EOF block present:",
          tail == bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))
    plain = open(O + "/corrections.vcf").read()
    print("corrections.vcf (plain) identical to the decompressed .gz:", plain == gzip.open(O + "/corrections.vcf.gz", "rt").read())
except ImportError:
    print("pysam not available in this interpreter")
