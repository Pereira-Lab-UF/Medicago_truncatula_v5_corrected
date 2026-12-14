#!/usr/bin/env python3
"""Independent read test, step 3: which haplotype do independent A17 Illumina reads carry at each v5/v6 difference?

Inputs (current directory): probes.clusters.tsv, genome_{v5,v6}.counts.tsv, counts/<label>.counts.tsv (or .partial.tsv).
Datasets: HM101 (SRR1028837; US HapMap / JCVI A17, 2x151), EMS (SRR8468999; A17 api mutant, INRA Toulouse, 2x100),
IBRC (DRR030129; Japan, 2x100), JCVI (SRR965430; JCVI A17, 2x101).
A site is testable when its v5 probe occurs once in v5 and never in v6, and its v6 probe once in v6 and never in v5.
Verdict per dataset (>= MINR reads over both probes): 'v6' if >= 80 % of reads carry the v6 haplotype, 'v5' if <= 20 %.
For 1-bp indels in homopolymers a second verdict uses the error profile measured on control homopolymers where v5 and v6
agree (reads one base short / long), as a log-likelihood ratio (|LLR| >= 3).
Usage: analyze_reads.py <out_prefix> [min_reads=5]
"""
import collections, csv, glob, math, os, sys
OUT = sys.argv[1]
MINR = int(sys.argv[2]) if len(sys.argv) > 2 else 5
SRC = {"HM101": ["HM101_R1", "HM101_R2"], "EMS": ["EMS_R1", "EMS_R2"], "IBRC": ["IBRC_R1", "IBRC_R2"], "JCVI": ["JCVI_R1"]}


def load(p):
    d, meta = {}, {}
    for l in open(p):
        k, v = l.rstrip("\n").split("\t")
        if k.startswith("#"):
            meta[k[1:]] = int(v)
        else:
            d[k] = int(v)
    return d, meta


g5, _ = load("genome_v5.counts.tsv")
g6, _ = load("genome_v6.counts.tsv")
data, info = {}, {}
for src, labels in SRC.items():
    tot, reads, bases, used = collections.Counter(), 0, 0, []
    for lab in labels:
        p = f"counts/{lab}.counts.tsv"
        if not (os.path.exists(p) and os.path.getsize(p) > 0):
            p = f"counts/{lab}.partial.tsv"
        if not os.path.exists(p):
            continue
        d, m = load(p)
        tot.update(d); reads += m.get("reads", 0); bases += m.get("bases", 0); used.append(os.path.basename(p))
    if used:
        data[src] = tot
        info[src] = (reads, bases, used)
srcs = list(data)
rep = open(OUT + ".summary.txt", "w")


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); rep.write(s + "\n")


P("# datasets")
for s in srcs:
    r, b, u = info[s]
    P(f"{s}: {r/1e6:.1f} M reads, {b/1e9:.2f} Gb (= {b/430e6:.1f}x of 430 Mb), mean read {b/max(r,1):.0f} bp; files {u}")

# ---- depth calibration: random control windows unique in both genomes
P("\n# control windows (unique in v5 and v6): mean reads per probe, by probe length")
depth = {}
for s in srcs:
    row = []
    for m in (41, 61, 81, 101, 121):
        ks = [k for k in g5 if k.startswith(f"ctlR.{m}.") and g5[k] == 1 and g6[k] == 1]
        v = sorted(data[s].get(k, 0) for k in ks)
        mean = sum(v) / len(v)
        depth[(s, m)] = mean
        row.append(f"{m} bp: mean {mean:.1f}, median {v[len(v)//2]}, zero {sum(x == 0 for x in v)}/{len(v)}")
    P(s, "|", "; ".join(row))


def expect(s, m):
    xs = (41, 61, 81, 101, 121)
    if m <= 41:
        return depth[(s, 41)]
    for a, b in zip(xs, xs[1:]):
        if m <= b:
            return depth[(s, a)] + (depth[(s, b)] - depth[(s, a)]) * (m - a) / (b - a)
    return depth[(s, 121)]


# ---- homopolymer error profile from control runs on which v5 and v6 agree
P("\n# control homopolymers (v5 and v6 agree on the length n): share of reads showing n-1 / n / n+1")
prof = {}
for s in srcs:
    P(s)
    for n in range(4, 25):
        c = [0, 0, 0]; sites = 0
        for k in g5:
            if not (k.startswith(f"ctlH.{n}.") and k.endswith(".n")):
                continue
            b = k[:-2]
            if not (g5[k] == 1 and g6[k] == 1 and g5[b + ".minus1"] == 0 and g6[b + ".minus1"] == 0 and g5[b + ".plus1"] == 0 and g6[b + ".plus1"] == 0):
                continue
            sites += 1
            c[0] += data[s].get(b + ".minus1", 0); c[1] += data[s].get(k, 0); c[2] += data[s].get(b + ".plus1", 0)
        t = sum(c)
        if t:
            prof[(s, n)] = ((c[0] + 0.5) / (t + 1.5), (c[1] + 0.5) / (t + 1.5), (c[2] + 0.5) / (t + 1.5))
            P(f"  n={n:2d}: sites {sites}, reads {t}, n-1 {100*c[0]/t:.2f} %, n {100*c[1]/t:.2f} %, n+1 {100*c[2]/t:.2f} %, reads/site {t/sites:.1f}")


def llr_hp(s, run5, run6, n5, n6):
    """log-likelihood ratio truth=v6 vs truth=v5 for a 1-bp homopolymer difference (run lengths run5, run6 = run5 +- 1)"""
    def pr(n):
        return prof.get((s, min(max(n, 4), 24)))
    a, b = pr(run6), pr(run5)
    if a is None or b is None or max(run5, run6) > 24:
        return None
    if run6 == run5 + 1:      # v6 longer: reads showing run5 are 'n-1' of truth v6; reads showing run6 are 'n+1' of truth v5
        p6_v6, p5_v6 = a[1], a[0]
        p5_v5, p6_v5 = b[1], b[2]
    else:                      # v6 shorter
        p6_v6, p5_v6 = a[1], a[2]
        p5_v5, p6_v5 = b[1], b[0]
    p6_v6, p5_v6 = p6_v6 / (p6_v6 + p5_v6), p5_v6 / (p6_v6 + p5_v6)
    p5_v5, p6_v5 = p5_v5 / (p5_v5 + p6_v5), p6_v5 / (p5_v5 + p6_v5)
    return n6 * math.log(p6_v6 / p6_v5) + n5 * math.log(p5_v6 / p5_v5)


# ---- sites
rows = list(csv.DictReader(open("probes.clusters.tsv"), delimiter="\t"))
out = open(OUT + ".sites.tsv", "w")
out.write("cluster\tseq\twin_start0\tn_events\tclass\tdecision\tmax_hp\tevents\tlen_v5\tlen_v6\tuniq\t" +
          "\t".join(f"{s}_v5\t{s}_v6\t{s}_verdict\t{s}_llr" for s in srcs) + "\n")
tab = {s: collections.defaultdict(collections.Counter) for s in srcs}
tab_llr = {s: collections.defaultdict(collections.Counter) for s in srcs}
orgtab = {s: collections.Counter() for s in srcs}
per_site = {}
for r in rows:
    if r["usable"] != "yes":
        continue
    c = r["cluster"]
    k5, k6 = c + ".v5", c + ".v6"
    u5 = g5[k5] == 1 and g6[k5] == 0
    u6 = g6[k6] == 1 and g5[k6] == 0
    uniq = "both" if u5 and u6 else "v6 only" if u6 else "v5 only" if u5 else "neither"
    single = r["n_events"] == "1"
    cls = r["class"]
    line = [c, r["seq"], r["win_start0"], r["n_events"], cls, r["decision"], r["max_hp"], r["events"], r["len_v5"], r["len_v6"], uniq]
    hp1 = single and cls.startswith(("INS 1 bp", "DEL 1 bp"))
    hpbin = ""
    if hp1:
        run5 = int(r["len_v5"]) - 40
        hpbin = "run<=3" if run5 <= 3 else "run 4-7" if run5 <= 7 else "run 8-11" if run5 <= 11 else "run 12-15" if run5 <= 15 else "run 16-24" if run5 <= 24 else "run>24"
    key = (r["decision"], cls if not hp1 else cls.split(",")[0] + ", " + hpbin)
    for s in srcs:
        n5, n6 = data[s].get(k5, 0), data[s].get(k6, 0)
        verdict, llr = "", ""
        if uniq == "both":
            if n5 + n6 < MINR:
                verdict = "low coverage"
            else:
                f = n6 / (n5 + n6)
                verdict = "v6" if f >= 0.8 else "v5" if f <= 0.2 else "mixed"
            tab[s][key][verdict] += 1
            if hp1 and n5 + n6 >= MINR:
                v = llr_hp(s, int(r["len_v5"]) - 40, int(r["len_v6"]) - 40, n5, n6)
                if v is not None:
                    llr = f"{v:.1f}"
                    tab_llr[s][key]["v6" if v >= 3 else "v5" if v <= -3 else "undecided"] += 1
        # organelle-derived copies: the v5 probe also matches the organelle genome; ask only whether the v6 haplotype exists
        if "SNV in nuclear organelle-derived copy" in r["reasons"] and "SNV outside organelle-derived copies" not in r["reasons"]:
            if u6:
                e = expect(s, int(r["len_v6"]))
                orgtab[s]["v6 hap absent (0 reads)" if n6 == 0 else "v6 hap at >= 30 % of nuclear depth" if n6 >= 0.3 * e else "v6 hap present, low"] += 1
        line += [n5, n6, verdict, llr]
        per_site.setdefault(c, {})[s] = (n5, n6, verdict, uniq, key)
    out.write("\t".join(map(str, line)) + "\n")
out.close()

for s in srcs:
    P(f"\n# {s}: sites with unique probes on both haplotypes; reads >= {MINR}; verdict by 80 % rule")
    P("decision\tclass\ttestable\treads=v6\treads=v5\tmixed\tlow coverage\t% v6 of decided")
    for key in sorted(tab[s]):
        t = tab[s][key]
        dec = t["v6"] + t["v5"]
        P(f"{key[0]}\t{key[1]}\t{t['v6']+t['v5']+t['mixed']}\t{t['v6']}\t{t['v5']}\t{t['mixed']}\t{t['low coverage']}\t{100*t['v6']/dec:.1f}" if dec else f"{key[0]}\t{key[1]}\t0\t0\t0\t{t['mixed']}\t{t['low coverage']}\t-")
    for d in ("corrected", "kept as v5", "mixed"):
        t = collections.Counter()
        for key in tab[s]:
            if key[0] == d:
                t.update(tab[s][key])
        dec = t["v6"] + t["v5"]
        if dec:
            P(f"TOTAL {d}: testable {dec + t['mixed']}, reads=v6 {t['v6']} ({100*t['v6']/(dec+t['mixed']):.2f} %), reads=v5 {t['v5']} ({100*t['v5']/(dec+t['mixed']):.2f} %), mixed {t['mixed']}")
    P(f"# {s}: 1-bp homopolymer indels, likelihood verdict with the control error profile (|LLR| >= 3)")
    for key in sorted(tab_llr[s]):
        t = tab_llr[s][key]
        P(f"{key[0]}\t{key[1]}\tv6 {t['v6']}\tv5 {t['v5']}\tundecided {t['undecided']}")
    P(f"# {s}: organelle-derived SNV sites with a v6 probe unique to v6: {dict(orgtab[s])}")

# ---- agreement between sources
if len(srcs) >= 2:
    P("\n# agreement between read sets (sites decided in both, unique probes)")
    for i in range(len(srcs)):
        for j in range(i + 1, len(srcs)):
            a, b = srcs[i], srcs[j]
            c = collections.Counter()
            for cid, d in per_site.items():
                if a in d and b in d and d[a][2] in ("v5", "v6") and d[b][2] in ("v5", "v6"):
                    c[(d[a][4][0], d[a][2], d[b][2])] += 1
            P(a, "vs", b, dict(sorted(c.items())))
rep.close()
