#!/usr/bin/env python3
"""Release 2, read test: reads across the chr4/chr8 arm-exchange junctions, per read set.

Junction probes (pipeline/audit/read_test/junction_probes.py): 41-mers and 61-mers tiled across each of the two
junctions of the v5 arrangement and of the v6 arrangement, plus flank probes 300 bp left and right of each junction.
A read can contain several of the tiled probes, so two numbers are given: the matches summed over the probes, and the
largest count on a single probe (a lower bound for the number of different reads).

Usage: junction_table.py <all.patterns.tsv> <genome_v5.counts> <genome_v6.counts> <read_sets.tsv> <out.tsv>
"""
import collections
import sys

PAT, G5, G6, SETS, OUT = sys.argv[1:6]


def load(p):
    d, meta = {}, {}
    for l in open(p):
        k, v = l.rstrip("\n").split("\t")
        if k.startswith("#"):
            meta[k[1:]] = int(v)
        else:
            d[k] = int(v)
    return d, meta


pat = dict(l.rstrip("\n").split("\t") for l in open(PAT))
g5, _ = load(G5)
g6, _ = load(G6)
sets = collections.defaultdict(list)
for l in open(SETS):
    f = l.rstrip("\n").split("\t")
    if f[0] in ("read_set", "") or l.startswith("#"):
        continue
    p = dict(x.rstrip("\n").split("\t") for x in open(f[3]))
    c, meta = load(f[2])
    sets[f[0]].append(({p[k]: v for k, v in c.items() if k in p}, meta.get("reads", 0), meta.get("bases", 0)))
J = [("v5_Chr4", "v5 Chr4:46,925,617 (junction of the v5 arrangement)"), ("v5_Chr8", "v5 Chr8:37,031,548 (junction of the v5 arrangement)"),
     ("v6_chr4", "v6 chr4:52,279,218 (junction of the v6 arrangement)"), ("v6_chr8", "v6 chr8:44,346,387 (junction of the v6 arrangement)")]
with open(OUT, "w") as fo:
    fo.write("# exact matches of junction probes in whole-genome Illumina reads of the A17 read sets of the read test\n")
    fo.write("# in_v5 / in_v6: how many of the junction probes occur in each assembly (each junction exists in one assembly only)\n")
    fo.write("read_set\treads\tfold_coverage\tjunction\tprobes\tprobes_in_v5\tprobes_in_v6\tmatches_41bp_probes\tmatches_61bp_probes\t"
             "largest_count_on_one_probe\tprobes_with_reads\tleft_flank_matches\tright_flank_matches\n")
    for s, files in sets.items():
        reads = sum(f[1] for f in files)
        fold = sum(f[2] for f in files) / 430e6
        for key, name in J:
            ks = [k for k in pat if k.startswith(f"junc.{key}.")]

            def n(k):
                return sum(f[0].get(pat[k], 0) for f in files)
            c41 = sum(n(k) for k in ks if k.split(".")[2] == "41")
            c61 = sum(n(k) for k in ks if k.split(".")[2] == "61")
            fl = sum(n(k) for k in pat if k.startswith(f"juncflank.{key}.L"))
            fr = sum(n(k) for k in pat if k.startswith(f"juncflank.{key}.R"))
            fo.write(f"{s}\t{reads}\t{fold:.1f}\t{name}\t{len(ks)}\t{sum(g5.get(k, 0) > 0 for k in ks)}\t{sum(g6.get(k, 0) > 0 for k in ks)}\t"
                     f"{c41}\t{c61}\t{max(n(k) for k in ks)}\t{sum(n(k) > 0 for k in ks)}\t{fl}\t{fr}\n")
print(open(OUT).read())
