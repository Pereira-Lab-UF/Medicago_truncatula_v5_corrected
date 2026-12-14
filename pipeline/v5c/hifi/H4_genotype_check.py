#!/usr/bin/env python3
"""HiFi test, control: which plant do the long reads come from?

The v6 project sequenced two accessions, A17 and R108, and deposited the reads of both under one accession (GSA
CRA027262: runs CRR1954560-67 and CRR1954568-74). The long-read test must use the A17 reads. This script shows which
run is which, with an R108 assembly that is independent of the v6 project (R108 v1.0, GCA_002024945.1, 2017).

Method. The random control windows of H1_targets.py are 82 bp of the A17 assembly v6 (two 31-bp anchors and 20 bp
between them). hifiscan is run on the R108 assembly as on reads (one sequence per line), which tells for every window
whether R108 holds the same sequence. A17 reads hold the A17 sequence at every window; R108 reads hold it only where
R108 is identical. The same is done for the probes across the chr4/chr8 junctions (junctions/): counted in the R108
assembly, in a part of the run that was used, and in a part of the other run.

Usage: H4_genotype_check.py <targets.tsv> <r108_assembly.obs[.gz]> <out_prefix>
                            <label>=<fold coverage>=<obs.gz>[,<obs.gz>...] [<label>=<fold>=<obs.gz>...]
                            [--junctions <r108_assembly.counts.tsv> <label>=<counts.tsv> ...]
Outputs: <out_prefix>.control_windows.tsv, <out_prefix>.junction_probes.tsv (with --junctions)
"""
import collections
import csv
import gzip
import statistics
import sys

csv.field_size_limit(1 << 30)
args = sys.argv[1:]
junc = []
if "--junctions" in args:
    i = args.index("--junctions")
    args, junc = args[:i], args[i + 1:]
TG, R108, OUT = args[:3]
RUNS = [a.split("=", 2) for a in args[3:]]


def op(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


tg = {r["target"]: r for r in csv.DictReader(open(TG), delimiter="\t")}
ctl = {t for t, r in tg.items() if r["kind"] == "ctlR"}
has = collections.Counter()                 # control window -> copies of R108 with the exact A17 sequence
for line in op(R108):
    x = line.rstrip("\n").split("\t")
    if x[0] == "#Z":
        if x[1] in ctl:
            has[x[1]] += int(x[2]) + int(x[5])
    elif x[0] in ctl and x[5] == "6":
        has[x[0]] += 1
cls = {t: "identical in R108" if has[t] else "different in R108" for t in ctl}
with open(OUT + ".control_windows.tsv", "w") as fo:
    fo.write("# Random control windows of the A17 assembly v6 (82 bp), by whether the R108 assembly holds the same sequence.\n"
             "# reads_with_the_A17_sequence: reads that hold both anchors and the exact A17 sequence between them, placed or not.\n"
             "# reads_by_share_of_A17_tags: of the reads with a consistent tag and 20 or more expected tags, how many hold\n"
             "# 90 % or more, and how many under 50 %, of the unique A17 31-mers that a read of the locus must hold.\n")
    fo.write("reads\tfold_coverage\twindows_class\twindows\tmean_reads_with_the_A17_sequence\twindows_without_such_a_read\t"
             "reads_with_90pct_of_A17_tags\treads_with_under_50pct_of_A17_tags\n")
    for label, fold, paths in RUNS:
        n6 = collections.Counter()
        hi = lo = nr = 0
        for path in paths.split(","):
            for line in op(path):
                x = line.rstrip("\n").split("\t")
                if x[0] == "#Z":
                    if x[1] in ctl:
                        n6[x[1]] += int(x[2]) + int(x[5])
                    continue
                if x[0] not in ctl:
                    continue
                ok, nexp = int(x[2]), int(x[4])
                n6[x[0]] += x[5] == "6"
                if nexp >= 20:
                    nr += 1
                    hi += ok >= 0.9 * nexp
                    lo += ok < 0.5 * nexp
        for c in ("identical in R108", "different in R108"):
            v = [n6[t] for t in ctl if cls[t] == c]
            fo.write(f"{label}\t{fold}\t{c}\t{len(v)}\t{statistics.mean(v):.2f}\t{sum(x == 0 for x in v)}\t"
                     f"{100 * hi / max(1, nr):.1f} %\t{100 * lo / max(1, nr):.1f} %\n")
            print(label, c, len(v), f"{statistics.mean(v):.2f}", sum(x == 0 for x in v))
if junc:
    def load(p):
        d = {}
        for l in open(p):
            k, v = l.rstrip("\n").split("\t")
            if not k.startswith("#"):
                d[k] = int(v)
        return d
    r108 = load(junc[0])
    runs = [(a.split("=", 1)[0], load(a.split("=", 1)[1])) for a in junc[1:]]
    grp = collections.defaultdict(list)
    for k in r108:
        if k.startswith("junc."):
            grp[".".join(k.split(".")[:2])[5:]].append(k)
    for L in ("41", "61"):
        for k in r108:
            if k.startswith(f"ctlR.{L}."):
                grp[f"control probes of {L} bp, " + ("in R108" if r108[k] else "not in R108")].append(k)
    with open(OUT + ".junction_probes.tsv", "w") as fo:
        fo.write("# Exact probes of 41 and 61 bp tiled across the four junctions of the chr4/chr8 arms (v5 arrangement: the A17\n"
                 "# translocation; v6 arrangement: no translocation), and control probes: in how many the R108 assembly holds the\n"
                 "# probe, and the matches per probe in the reads (minimum-maximum for the junctions, median for the controls).\n")
        fo.write("probes\tnumber\tin_the_R108_assembly\t" + "\t".join(f"matches_{lab}" for lab, _ in runs) + "\n")
        for g in sorted(grp):
            ks = grp[g]
            cells = [f"{statistics.median(d[k] for k in ks):g}" if g.startswith("control") else f"{min(d[k] for k in ks)}-{max(d[k] for k in ks)}"
                     for _, d in runs]
            fo.write(f"{g}\t{len(ks)}\t{sum(r108[k] > 0 for k in ks)}\t" + "\t".join(cells) + "\n")
            print(g, len(ks), sum(r108[k] > 0 for k in ks), *cells)
