#!/usr/bin/env python3
"""Independent read test, aggregate view (robust at low coverage).

For every class of v5/v6 difference: total reads carrying the v5 haplotype and the v6 haplotype, summed over all sites
whose two probes are unique (v5 probe once in v5 and never in v6; v6 probe once in v6 and never in v5).
For 1-bp homopolymer differences the share of v5-type reads is compared with what a CORRECT run of the v6 length
produces in the control homopolymers (reads one base short/long), by run length: if every difference of that class is a
v5 error, the two shares should be equal; the excess estimates the share of sites where v5 is right.
Usage: aggregate_reads.py <out.txt>   (run in the illumina directory, after analyze_reads.py conventions)
"""
import collections, csv, os, sys
OUT = sys.argv[1]
SRC = {"HM101": ["HM101_R1", "HM101_R2"], "EMS": ["EMS_R1", "EMS_R2"], "IBRC": ["IBRC_R1", "IBRC_R2"], "JCVI": ["JCVI_R1"]}
def load(p):
    d, meta = {}, {}
    for l in open(p):
        k, v = l.rstrip("\n").split("\t")
        if k.startswith("#"): meta[k[1:]] = int(v)
        else: d[k] = int(v)
    return d, meta
g5, _ = load("genome_v5.counts.tsv"); g6, _ = load("genome_v6.counts.tsv")
data, info = {}, {}
for s, labs in SRC.items():
    tot, reads, bases = collections.Counter(), 0, 0
    for lab in labs:
        p = f"counts/{lab}.counts.tsv"
        if not (os.path.exists(p) and os.path.getsize(p) > 0): p = f"counts/{lab}.partial.tsv"
        if not os.path.exists(p): continue
        d, m = load(p); tot.update(d); reads += m.get("reads", 0); bases += m.get("bases", 0)
    if reads: data[s] = tot; info[s] = (reads, bases)
rows = [r for r in csv.DictReader(open("probes.clusters.tsv"), delimiter="\t") if r["usable"] == "yes"]
fo = open(OUT, "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); fo.write(s + "\n")
for s in data:
    P(f"\n===== {s}: {info[s][0]/1e6:.1f} M reads, {info[s][1]/1e9:.2f} Gb ({info[s][1]/430e6:.1f}x)")
    # control profile
    prof = {}
    for n in range(4, 25):
        c = [0, 0, 0]
        for k in g5:
            if k.startswith(f"ctlH.{n}.") and k.endswith(".n"):
                b = k[:-2]
                if g5[k] == 1 and g6[k] == 1 and g5[b+".minus1"] == 0 and g6[b+".minus1"] == 0 and g5[b+".plus1"] == 0 and g6[b+".plus1"] == 0:
                    c[0] += data[s].get(b+".minus1", 0); c[1] += data[s].get(k, 0); c[2] += data[s].get(b+".plus1", 0)
        prof[n] = c
    agg = collections.defaultdict(lambda: [0, 0, 0])      # class -> [sites, reads v5, reads v6]
    hp = collections.defaultdict(lambda: [0, 0, 0])       # (decision, kind, v6 run) -> [sites, n5, n6]
    for r in rows:
        c = r["cluster"]; k5, k6 = c + ".v5", c + ".v6"
        if not (g5[k5] == 1 and g6[k5] == 0 and g6[k6] == 1 and g5[k6] == 0): continue
        n5, n6 = data[s].get(k5, 0), data[s].get(k6, 0)
        a = agg[(r["decision"], r["class"])]; a[0] += 1; a[1] += n5; a[2] += n6
        if r["n_events"] == "1" and r["class"].startswith(("INS 1 bp", "DEL 1 bp")):
            run6 = int(r["len_v6"]) - 40
            h = hp[(r["decision"], r["class"][:3], run6)]; h[0] += 1; h[1] += n5; h[2] += n6
    P("decision\tclass\tsites (unique probes)\treads with v5 haplotype\treads with v6 haplotype\t% v6")
    for k in sorted(agg):
        a = agg[k]; t = a[1] + a[2]
        P(f"{k[0]}\t{k[1]}\t{a[0]}\t{a[1]}\t{a[2]}\t{100*a[2]/t:.2f}" if t else f"{k[0]}\t{k[1]}\t{a[0]}\t0\t0\t-")
    for d in ("corrected", "kept as v5", "mixed"):
        t5 = sum(a[1] for k, a in agg.items() if k[0] == d); t6 = sum(a[2] for k, a in agg.items() if k[0] == d)
        if t5 + t6: P(f"ALL {d}: reads v5 {t5}, v6 {t6}, % v6 {100*t6/(t5+t6):.2f}")
    P("\n1-bp homopolymer differences by run length in v6, against control runs of that length on which v5 and v6 agree")
    P("decision\ttype\tv6 run\tsites\treads=v5 length\treads=v6 length\t% v5-type\tcontrol: % of reads one base off the same way (true run = v6 length)\tcontrol reads")
    for k in sorted(hp):
        d, kind, run6 = k; h = hp[k]; t = h[1] + h[2]
        if not t or not (4 <= run6 <= 24): continue
        c = prof[run6]; ct = sum(c)
        # insertion in v6: v5 run is one shorter -> v5-type reads look like 'n-1' reads of a true run of length run6; deletion in v6: v5 run one longer -> 'n+1'
        off = c[0] if kind == "INS" else c[2]
        ctl = f"{100*off/(off+c[1]):.2f}" if (off + c[1]) else "-"
        P(f"{d}\t{kind}\t{run6}\t{h[0]}\t{h[1]}\t{h[2]}\t{100*h[1]/t:.2f}\t{ctl}\t{ct}")
fo.close()
