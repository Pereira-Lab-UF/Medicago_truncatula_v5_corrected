#!/usr/bin/env python3
"""Make a non-redundant "counting" GTF: no two genes left whose exons overlap substantially on the same strand.

featureCounts, HTSeq, Cell Ranger and STARsolo discard a read that falls on the exons of two genes on the same
strand, so a redundant model (a partial copy, a read-through, a lifted v5 model inside an EviAnn model) takes the
reads of the real gene with it. Genes are taken in priority order (gene_biotype rank, then model source, then
coding length, then exonic length, longest first). A gene is kept unless its exons overlap those of an already kept
gene on the same strand by >= --min-frac (0.2) of either gene's exonic length, or >= --min-frac-coding (0.5) when both
genes are protein-coding, so that two distinct coding genes sharing a UTR are both kept. Small overlaps (adjacent
genes sharing a UTR end) are left alone.

Usage: gtf_resolve_overlaps.py <in.gtf.gz> <out.gtf.gz> <excluded.tsv> [--drop class,class] [--min-frac 0.2]
                               [--min-frac-coding 0.5]
  --drop: gene_biotype values left out whatever their overlaps (v6: partial_model,readthrough)
"""
import argparse
import collections
import gzip
import re

RANK = {"protein_coding": 0, "lncRNA": 1, "ncRNA": 2, "pseudogene": 3, "transposable_element": 3, "gene_fragment": 3,
        "lncRNA_candidate": 4, "unsupported_orf": 4, "tRNA": 5, "rRNA": 5, "miRNA": 5}
SOURCE_RANK = {"rebuilt": 0, "EviAnn": 1, "v5_liftoff": 2, "": 1,
               "r1.9": 1, "r1.9_merged_v6model": 1, "r1.9_v6model": 1, "new_from_v6": 2,  # v5c sources
               "r1.9_merged_refseqmodel": 1, "r1.9_refseqmodel": 1, "r1.9_cds_refit": 1, "r1.9_merged_readthrough": 1}
BIN = 100_000

ap = argparse.ArgumentParser()
ap.add_argument("gtf")
ap.add_argument("out")
ap.add_argument("excluded")
ap.add_argument("--drop", default="")
ap.add_argument("--min-frac", type=float, default=0.2)
ap.add_argument("--min-frac-coding", type=float, default=0.5)
args = ap.parse_args()
DROP = set(filter(None, args.drop.split(",")))


def attr(col9, key):
    m = re.search(key + r' "([^"]*)"', col9)
    return m.group(1) if m else ""


exons, cds, info = collections.defaultdict(list), collections.defaultdict(list), {}
for line in gzip.open(args.gtf, "rt"):
    if line.startswith("#"):
        continue
    f = line.split("\t")
    if f[2] == "gene":
        info[attr(f[8], "gene_id")] = dict(chr=f[0], strand=f[6], biotype=attr(f[8], "gene_biotype"),
                                           source=attr(f[8], "gene_source"))
    elif f[2] == "exon":
        exons[attr(f[8], "gene_id")].append((int(f[3]), int(f[4])))
    elif f[2] == "CDS":
        cds[attr(f[8], "gene_id")].append((int(f[3]), int(f[4])))


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def inter(a, b):
    i = j = t = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo <= hi:
            t += hi - lo + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return t


for g in info:
    info[g]["ex"] = merge(exons[g])
    info[g]["len"] = sum(e - s + 1 for s, e in info[g]["ex"])
    info[g]["cds"] = sum(e - s + 1 for s, e in merge(cds[g]))
order = sorted(info, key=lambda g: (RANK.get(info[g]["biotype"], 4), SOURCE_RANK.get(info[g]["source"], 1), -info[g]["cds"],
                                    -info[g]["len"], g))
pos = {g: i for i, g in enumerate(order)}
kept, bins, excluded = set(), collections.defaultdict(list), []
for g in order:
    d = info[g]
    if d["biotype"] in DROP:
        excluded.append([g, d["biotype"], d["source"], "redundant model class (" + d["biotype"] + ")", "", "", "", ""])
        continue
    lo, hi = d["ex"][0][0], d["ex"][-1][1]
    cand = {k for b in range(lo // BIN, hi // BIN + 1) for k in bins[(d["chr"], d["strand"], b)]}
    hit = None
    for k in sorted(cand, key=pos.get):
        o = inter(d["ex"], info[k]["ex"])
        t = args.min_frac_coding if d["biotype"] == info[k]["biotype"] == "protein_coding" else args.min_frac
        if o and (o / d["len"] >= t or o / info[k]["len"] >= t):
            hit = (k, o)
            break
    if hit:
        k, o = hit
        excluded.append([g, d["biotype"], d["source"], "exons overlap a higher-priority gene on the same strand", k,
                         info[k]["biotype"], f"{o / d['len']:.2f}", f"{o / info[k]['len']:.2f}"])
        continue
    kept.add(g)
    for b in range(lo // BIN, hi // BIN + 1):
        bins[(d["chr"], d["strand"], b)].append(g)

with gzip.open(args.out, "wt", compresslevel=9) as fo:
    for line in gzip.open(args.gtf, "rt"):
        if line.startswith("#"):
            fo.write(line if not line.startswith("#converted") else line.rstrip("\n") + "; overlaps resolved by gtf_resolve_overlaps.py\n")
        elif attr(line.split("\t")[8], "gene_id") in kept:
            fo.write(line)
with open(args.excluded, "w") as fo:
    fo.write("gene_id\tgene_biotype\tgene_source\treason\tkept_overlapping_gene\tkept_gene_biotype\t"
             "overlap_frac_of_excluded\toverlap_frac_of_kept\n")
    for r in sorted(excluded):
        fo.write("\t".join(r) + "\n")
print(f"kept {len(kept)} of {len(info)} genes; excluded by class: {dict(collections.Counter(r[1] for r in excluded))}")
