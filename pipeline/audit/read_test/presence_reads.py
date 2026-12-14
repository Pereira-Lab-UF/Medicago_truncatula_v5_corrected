#!/usr/bin/env python3
"""Independent read test: is each haplotype PRESENT in the reads at single-copy depth?

For a probe that is unique to one assembly (once there, never in the other), the expected number of reads is taken from
control windows of the same length (unique and identical in v5 and v6). Per class of difference:
  presence(v6) = sum of reads with the v6 probe / sum of expected reads   (v6 probes unique to v6)
  presence(v5) = sum of reads with the v5 probe / sum of expected reads   (v5 probes unique to v5)
About 1 means the haplotype exists in essentially all of these loci in the sequenced plant; about 0 means it does not.
This also works where the other haplotype is not unique (organelle-derived copies, paralogous repeats).
Usage: presence_reads.py <out.txt> [max probe length HM101=100] [others=70]
"""
import collections, csv, os, sys
OUT = sys.argv[1]
MAXL = {"HM101": int(sys.argv[2]) if len(sys.argv) > 2 else 100}
DEF = int(sys.argv[3]) if len(sys.argv) > 3 else 70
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
def group(r):
    c, d = r["class"], r["decision"]
    if c.startswith("cluster"):
        org = "organelle" in r["reasons"]
        return (d, "cluster, with organelle-derived SNVs" if org else "cluster, other")
    if c.startswith(("INS 1 bp", "DEL 1 bp")):
        run5 = int(r["len_v5"]) - 40
        b = "run<=3" if run5 <= 3 else "run 4-11" if run5 <= 11 else "run 12-19" if run5 <= 19 else "run>=20"
        return (d, c.split(",")[0] + ", v5 " + b)
    return (d, c)
for s in data:
    maxl = MAXL.get(s, DEF)
    xs = (41, 61, 81, 101, 121); dep = {}
    for m in xs:
        ks = [k for k in g5 if k.startswith(f"ctlR.{m}.") and g5[k] == 1 and g6[k] == 1]
        dep[m] = sum(data[s].get(k, 0) for k in ks) / len(ks)
    def expect(m):
        if m <= 41: return dep[41]
        for a, b in zip(xs, xs[1:]):
            if m <= b: return dep[a] + (dep[b] - dep[a]) * (m - a) / (b - a)
        return dep[121]
    P(f"\n===== {s}: {info[s][0]/1e6:.1f} M reads, {info[s][1]/430e6:.1f}x raw; control reads per probe: " + ", ".join(f"{m} bp {dep[m]:.2f}" for m in xs) + f"; probes <= {maxl} bp")
    acc = collections.defaultdict(lambda: [0, 0.0, 0, 0, 0.0, 0])   # v6: sites, expected, observed ; v5: sites, expected, observed
    for r in rows:
        c = r["cluster"]; k5, k6 = c + ".v5", c + ".v6"
        a = acc[group(r)]
        l6, l5 = int(r["len_v6"]), int(r["len_v5"])
        if g6[k6] == 1 and g5[k6] == 0 and l6 <= maxl:
            a[0] += 1; a[1] += expect(l6); a[2] += data[s].get(k6, 0)
        if g5[k5] == 1 and g6[k5] == 0 and l5 <= maxl:
            a[3] += 1; a[4] += expect(l5); a[5] += data[s].get(k5, 0)
    P("decision\tclass\tv6-unique probes\texpected reads\tobserved\tpresence of v6 haplotype\tv5-unique probes\texpected reads\tobserved\tpresence of v5 haplotype")
    for k in sorted(acc):
        a = acc[k]
        p6 = f"{a[2]/a[1]:.2f}" if a[1] >= 5 else "-"
        p5 = f"{a[5]/a[4]:.2f}" if a[4] >= 5 else "-"
        P(f"{k[0]}\t{k[1]}\t{a[0]}\t{a[1]:.0f}\t{a[2]}\t{p6}\t{a[3]}\t{a[4]:.0f}\t{a[5]}\t{p5}")
fo.close()
