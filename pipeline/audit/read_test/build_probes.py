#!/usr/bin/env python3
"""Independent read test, step 1: allele probes for every v5/v6 difference.

For each difference between v5 and v6 (S/v5c/events.tsv) build the v5 haplotype and the v6 haplotype of a window that
covers the whole range over which the difference can be shifted, plus FLANK bp on each side. Differences whose windows
overlap are joined into one cluster (one pair of haplotypes), so that a probe never spans a second, unaccounted
difference. For clusters in which only some differences were corrected, the v5c haplotype is a third probe.
This code is written from scratch (it does not use the pipeline's normalisation), so it also checks it.

Usage: build_probes.py <events.tsv> <differences_decisions.tsv> <v5.fa> <out_prefix> [flank=20] [maxlen=80]
Outputs: <out>.clusters.tsv (one row per cluster), <out>.patterns.tsv (probe_id <tab> sequence)
"""
import collections
import csv
import sys

EV, DEC, FA, OUT = sys.argv[1:5]
FLANK = int(sys.argv[5]) if len(sys.argv) > 5 else 20
MAXLEN = int(sys.argv[6]) if len(sys.argv) > 6 else 80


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


G = read_fasta(FA)
dec = {}
for r in csv.DictReader(open(DEC), delimiter="\t"):
    dec[(r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"]))] = (r["decision"], r["reason"])

events = collections.defaultdict(list)
bad = collections.Counter()
for r in csv.DictReader(open(EV), delimiter="\t"):
    t, p, typ, n = r["tname"], int(r["tpos"]), r["type"], int(r["len"])
    if t in ("MtrunA17CP", "MtrunA17MT"):
        continue
    s = G[t]
    ref, alt = r["ref"].upper(), r["alt"].upper()
    if typ == "SNV":
        if s[p] != ref:
            bad["SNV ref mismatch"] += 1
            continue
        a, b = p, p + 1
    elif typ == "DEL":
        if s[p:p + n] != ref:
            bad["DEL ref mismatch"] += 1
            continue
        lo = p
        while lo > 0 and s[lo - 1] == s[lo + n - 1]:
            lo -= 1
        hi = p
        while hi + n < len(s) and s[hi] == s[hi + n]:
            hi += 1
        a, b = lo, hi + n          # every placement of the deleted segment lies in [lo, hi+n)
    else:                           # INS: alt inserted before s[p]
        ins, lo = alt, p
        while lo > 0 and s[lo - 1] == ins[-1]:
            ins = ins[-1] + ins[:-1]
            lo -= 1
        ins2, hi = alt, p
        while hi < len(s) and s[hi] == ins2[0]:
            ins2 = ins2[1:] + ins2[0]
            hi += 1
        a, b = lo, hi               # equivalent slots lo..hi
    d = dec.get((t, p, typ, n), ("?", "?"))
    events[t].append(dict(p=p, typ=typ, n=n, ref=ref, alt=alt, a=a, b=b, hp=int(r["hp"]), cp=int(r["str_copies"]),
                          org=r["organelle_like"] == "True", decision=d[0], reason=d[1]))
print("skipped:", dict(bad), file=sys.stderr)


def apply(seg, start, evs):
    """apply events (v5 coordinates) to the v5 segment that starts at `start`; right to left"""
    # same position: the SNV/deletion at p first, then the insertion before p (so that offsets stay valid)
    for e in sorted(evs, key=lambda e: (-e["p"], e["typ"] == "INS")):
        q = e["p"] - start
        if e["typ"] == "SNV":
            assert seg[q] == e["ref"]
            seg = seg[:q] + e["alt"] + seg[q + 1:]
        elif e["typ"] == "DEL":
            assert seg[q:q + e["n"]] == e["ref"]
            seg = seg[:q] + seg[q + e["n"]:]
        else:
            seg = seg[:q] + e["alt"] + seg[q:]
    return seg


def label(evs):
    if len(evs) > 1:
        return "cluster of %d" % len(evs)
    e = evs[0]
    if e["typ"] == "SNV":
        return "SNV organelle-like" if e["org"] else "SNV other"
    kind = "INS" if e["typ"] == "INS" else "DEL"
    if e["n"] >= 50:
        return kind + " >=50 bp"
    if e["n"] == 1:
        ctx = "hp>=4" if e["hp"] >= 4 else "hp2-3" if e["hp"] >= 2 else "non-repetitive"
        return f"{kind} 1 bp, {ctx}"
    ctx = "tandem>=3" if e["cp"] >= 3 else "non-repetitive" if e["cp"] == 0 else "tandem1-2"
    return f"{kind} 2-49 bp, {ctx}"


fc = open(OUT + ".clusters.tsv", "w")
fp = open(OUT + ".patterns.tsv", "w")
fc.write("cluster\tseq\twin_start0\twin_end0\tn_events\tclass\tdecision\treasons\tmax_hp\tevents\tlen_v5\tlen_v6\tv5c_hap\tusable\n")
cid = 0
stats = collections.Counter()
for t in sorted(events):
    evs = sorted(events[t], key=lambda e: (e["a"], e["b"]))
    s = G[t]
    i = 0
    while i < len(evs):
        j, end = i + 1, evs[i]["b"]
        while j < len(evs) and evs[j]["a"] - FLANK < end + FLANK:
            end = max(end, evs[j]["b"])
            j += 1
        grp = evs[i:j]
        i = j
        ws, we = max(0, min(e["a"] for e in grp) - FLANK), min(len(s), end + FLANK)
        seg = s[ws:we]
        h5 = seg
        h6 = apply(seg, ws, grp)
        corr = [e for e in grp if e["decision"] == "corrected"]
        h5c = apply(seg, ws, corr)
        decs = sorted({e["decision"] for e in grp})
        decision = decs[0] if len(decs) == 1 else "mixed"
        usable = "yes"
        if "N" in h5 or "N" in h6:
            usable = "no: N in window"
        elif max(len(h5), len(h6)) > MAXLEN:
            usable = "no: probe longer than %d" % MAXLEN
        elif h5 == h6:
            usable = "no: haplotypes identical"      # compensating differences
        cid += 1
        c = f"c{cid}"
        v5c_hap = "v5" if h5c == h5 else "v6" if h5c == h6 else "other"
        fc.write("\t".join(map(str, [c, t, ws, we, len(grp), label(grp), decision,
                                    " | ".join(sorted({e["reason"] for e in grp})), max(e["hp"] for e in grp),
                                    ";".join(f"{e['p']}:{e['typ']}:{e['n']}" for e in grp), len(h5), len(h6), v5c_hap, usable])) + "\n")
        stats[(usable.split(":")[0], decision)] += 1
        if usable == "yes":
            fp.write(f"{c}.v5\t{h5}\n{c}.v6\t{h6}\n")
            if v5c_hap == "other" and "N" not in h5c and len(h5c) <= MAXLEN:
                fp.write(f"{c}.v5c\t{h5c}\n")
for k, v in sorted(stats.items()):
    print(v, k, file=sys.stderr)
print("clusters", cid, file=sys.stderr)
