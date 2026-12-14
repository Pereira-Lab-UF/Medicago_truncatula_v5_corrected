#!/usr/bin/env python3
"""Independent read test for SNV sites: is the v6 haplotype (and the v5 haplotype) present in A17 reads?

At SNVs the v5 haplotype is often not unique (it equals the organelle genome or a paralogous copy), so the two-probe
verdict of analyze_reads.py cannot be used. Here each haplotype is tested on its own: a probe that is unique to its
assembly (once there, never in the other) should be seen at about single-copy depth if that haplotype exists in the
sequenced plants. Expected reads come from control windows of the same length; reads are pooled over all read sets.
  present: observed >= 30 % of expected;  absent: 0 reads where >= 8 are expected;  low: in between.
Groups: organelle-derived SNVs (reason 'SNV in nuclear organelle-derived copy') and SNVs elsewhere; clusters that hold
both kinds, or indels as well, are reported as 'mixed cluster'.
Usage: snv_presence.py <out_prefix>   (run in the read-test directory)
"""
import collections, csv, os, sys
OUT = sys.argv[1]
SRC = {"HM101": ["HM101_R1", "HM101_R2"], "EMS": ["EMS_R1", "EMS_R2"], "IBRC": ["IBRC_R1", "IBRC_R2"], "JCVI": ["JCVI_R1"]}
def load(p):
    d = {}
    for l in open(p):
        k, v = l.rstrip("\n").split("\t")
        if not k.startswith("#"): d[k] = int(v)
    return d
g5, g6 = load("genome_v5.counts.tsv"), load("genome_v6.counts.tsv")
data = {}
for s, labs in SRC.items():
    tot = collections.Counter()
    for lab in labs:
        p = f"counts/{lab}.counts.tsv"
        if not (os.path.exists(p) and os.path.getsize(p) > 0): p = f"counts/{lab}.partial.tsv"
        if os.path.exists(p): tot.update(load(p))
    if tot: data[s] = tot
xs = (41, 61, 81, 101, 121); dep = {}
for s in data:
    dep[s] = {}
    for m in xs:
        ks = [k for k in g5 if k.startswith(f"ctlR.{m}.") and g5[k] == 1 and g6[k] == 1]
        dep[s][m] = sum(data[s].get(k, 0) for k in ks) / len(ks)
def expect(s, m):
    d = dep[s]
    if m <= 41: return d[41]
    for a, b in zip(xs, xs[1:]):
        if m <= b: return d[a] + (d[b] - d[a]) * (m - a) / (b - a)
    return d[121]
def call(exp, obs):
    if exp < 8: return "untestable (expected < 8 reads)"
    if obs == 0: return "absent"
    return "present" if obs >= 0.3 * exp else "low"
rows = [r for r in csv.DictReader(open("probes.clusters.tsv"), delimiter="\t") if r["usable"] == "yes"]
tab = collections.defaultdict(collections.Counter)
fo = open(OUT + ".tsv", "w")
fo.write("cluster\tseq\twin_start0\tgroup\tdecision\tevents\tv6_probe_unique\tv6_expected\tv6_observed\tv6_call\tv5_probe_unique\tv5_expected\tv5_observed\tv5_call\n")
for r in rows:
    reasons = [x.strip() for x in r["reasons"].split("|")]
    org = any(x.startswith("SNV in nuclear organelle-derived copy") for x in reasons)
    oth = any(x.startswith("SNV outside organelle-derived copies") for x in reasons)
    rna = any(x.startswith("RNA-seq supports the v5 base") for x in reasons)
    if not (org or oth or rna) or ":SNV" not in r["events"]: continue
    only_snv = all(":SNV" in e for e in r["events"].split(","))
    grp = ("organelle-derived SNVs" if org and not oth else "SNVs elsewhere" if oth and not org else "SNVs kept by RNA veto" if rna and not (org or oth) else "both kinds")
    if not only_snv: grp += " + indel (mixed cluster)"
    k = r["cluster"]; res = {}
    for h, own, other, L in (("v6", g6, g5, int(r["len_v6"])), ("v5", g5, g6, int(r["len_v5"]))):
        uniq = own.get(f"{k}.{h}") == 1 and other.get(f"{k}.{h}", 0) == 0
        exp = sum(expect(s, L) for s in data); obs = sum(data[s].get(f"{k}.{h}", 0) for s in data)
        res[h] = (uniq, exp, obs, call(exp, obs) if uniq else "probe not unique")
        tab[(grp, r["decision"], h)][res[h][3]] += 1
    fo.write("\t".join([k, r["seq"], r["win_start0"], grp, r["decision"], r["events"]] +
                       [str(x) if not isinstance(x, float) else f"{x:.1f}" for h in ("v6", "v5") for x in res[h]]) + "\n")
    # joint verdict
    j = res["v6"][3], res["v5"][3]
    tab[(grp, r["decision"], "joint")][f"v6 {j[0]} / v5 {j[1]}"] += 1
fo.close()
with open(OUT + ".summary.txt", "w") as f2:
    def P(s):
        print(s); f2.write(s + "\n")
    P("read sets pooled: " + ", ".join(data) + "; expected reads per 41-bp probe: " + ", ".join(f"{s} {dep[s][41]:.1f}" for s in data))
    for key in sorted(tab):
        if key[2] == "joint": continue
        c = tab[key]; n = c["present"] + c["low"] + c["absent"]
        P(f"{key[0]} | {key[1]} | {key[2]} haplotype: testable {n}: present {c['present']} ({100*c['present']/max(n,1):.1f} %), low {c['low']}, absent {c['absent']} ({100*c['absent']/max(n,1):.1f} %); untestable {c['untestable (expected < 8 reads)']}; probe not unique {c['probe not unique']}")
    P("\njoint calls (clusters where both probes are unique and testable):")
    for key in sorted(tab):
        if key[2] != "joint": continue
        c = tab[key]
        keep = {k: v for k, v in c.items() if "not unique" not in k and "untestable" not in k}
        if keep: P(f"{key[0]} | {key[1]}: " + "; ".join(f"{k}: {v}" for k, v in sorted(keep.items(), key=lambda x: -x[1])))
