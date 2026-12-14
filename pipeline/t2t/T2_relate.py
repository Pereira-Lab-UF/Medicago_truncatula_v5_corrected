#!/usr/bin/env python3
"""Relate EviAnn transcripts on A17 T2T v6.0 to the v5 (r1.9) genes lifted over by Liftoff.

For every EviAnn transcript and every lifted v5 protein-coding gene, CDS overlap (bp, same strand)
is measured. Outputs (in <out_dir>):
  v5_lift.tsv   one row per v5 gene: lifted position, Liftoff coverage / identity / ORF status
  tx_v5.tsv     one row per EviAnn coding transcript: overlapping v5 genes as
                gene:fraction_of_v5_CDS:fraction_of_tx_CDS, and the v5 gene with an identical protein
  braker.tsv    BRAKER3 transcripts with a usable CDS (the published proteome IDs), for cross-reference

Usage: T2_relate.py <eviann_tx.tsv> <v5_identical.tsv> <liftoff polished gff3> <braker gff3> <out_dir>
"""
import bisect
import collections
import csv
import os
import sys

TX, IDENT, LIFT, BRAKER, OUT = sys.argv[1:6]
os.makedirs(OUT, exist_ok=True)


def attrs(col9):
    return dict(kv.split("=", 1) for kv in col9.strip().rstrip(";").split(";") if "=" in kv)


def segs(s):
    return [tuple(map(int, x.split("-"))) for x in s.split(",") if x]


def ilen(iv):
    return sum(b - a + 1 for a, b in iv)


def union(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def inter(x, y):
    """Total overlap (bp) between two sorted, non-overlapping interval lists."""
    i = j = n = 0
    while i < len(x) and j < len(y):
        lo, hi = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
        if hi >= lo:
            n += hi - lo + 1
        if x[i][1] < y[j][1]:
            i += 1
        else:
            j += 1
    return n


# ---------------------------------------------------------------- lifted v5 genes
v5 = {}
id2lt, tx2gene = {}, {}
cds = collections.defaultdict(list)
for line in open(LIFT):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = attrs(f[8])
    if f[2] == "gene":
        lt = a.get("locus_tag", a["ID"])
        if a.get("extra_copy_number", "0") != "0" or lt in v5:
            continue  # extra copies are not used
        id2lt[a["ID"]] = lt
        v5[lt] = dict(gene_id=lt, chr=f[0], strand=f[6], start=int(f[3]), end=int(f[4]), coverage=a.get("coverage", ""),
                      sequence_id=a.get("sequence_ID", ""), valid_orf="", matches_ref_protein="", partial=a.get("partial_mapping", ""))
    elif f[2] == "mRNA" and a.get("Parent") in id2lt:
        lt = id2lt[a["Parent"]]
        tx2gene[a["ID"]] = lt
        v5[lt]["valid_orf"] = a.get("valid_ORF", "")
        v5[lt]["matches_ref_protein"] = a.get("matches_ref_protein", "")
    elif f[2] == "CDS" and a.get("Parent") in tx2gene:
        cds[tx2gene[a["Parent"]]].append((int(f[3]), int(f[4])))
for lt, r in v5.items():
    r["cds"] = union(cds.get(lt, []))
    r["coding"] = bool(r["cds"])

idx = collections.defaultdict(list)  # (chr, strand) -> sorted [(start, end, gene)]
for lt, r in v5.items():
    if r["coding"]:
        idx[(r["chr"], r["strand"])].append((r["cds"][0][0], r["cds"][-1][1], lt))
for v in idx.values():
    v.sort()
starts = {k: [x[0] for x in v] for k, v in idx.items()}
maxlen = max(b - a for v in idx.values() for a, b, _ in v)


def hits(chr_, strand, iv):
    lst = idx.get((chr_, strand), [])
    if not lst or not iv:
        return []
    out = []
    i = bisect.bisect_left(starts[(chr_, strand)], iv[0][0] - maxlen)
    while i < len(lst) and lst[i][0] <= iv[-1][1]:
        a, b, g = lst[i]
        if b >= iv[0][0]:
            n = inter(iv, v5[g]["cds"])
            if n:
                out.append((g, n / ilen(v5[g]["cds"]), n / ilen(iv)))
        i += 1
    return sorted(out, key=lambda x: -x[1] * x[2])


ident = {}
for r in csv.DictReader(open(IDENT), delimiter="\t"):
    ident[r["prot_key"]] = set(r["v5_genes"].split(","))

with open(os.path.join(OUT, "tx_v5.tsv"), "w") as fo:
    fo.write("tx_id\tgene_id\tv5_overlaps\tv5_identical_here\n")
    n = 0
    for r in csv.DictReader(open(TX), delimiter="\t"):
        if r["biotype"] != "protein_coding":
            iv = union(segs(r["exons"]))
        else:
            iv = union(segs(r["cds"]))
        h = hits(r["chr"], r["strand"], iv)
        same = [g for g, _, _ in h if g in ident.get(r["prot_key"], ())]
        fo.write(f"{r['tx_id']}\t{r['gene_id']}\t" + ",".join(f"{g}:{a:.3f}:{b:.3f}" for g, a, b in h) + f"\t{','.join(same)}\n")
        n += 1

with open(os.path.join(OUT, "v5_lift.tsv"), "w") as fo:
    cols = ["gene_id", "chr", "strand", "start", "end", "coverage", "sequence_id", "valid_orf", "matches_ref_protein", "partial", "cds"]
    fo.write("\t".join(cols) + "\n")
    for lt, r in v5.items():
        r["cds"] = ",".join(f"{a}-{b}" for a, b in r["cds"])
        fo.write("\t".join(str(r[c]) for c in cols) + "\n")

# ---------------------------------------------------------------- BRAKER3 transcripts (published IDs)
bt, bc = {}, collections.defaultdict(list)
for line in open(BRAKER):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = attrs(f[8])
    if f[2] == "mRNA":
        bt[a["ID"]] = dict(gene=a.get("Parent", ""), chr=f[0], strand=f[6], start=int(f[3]), end=int(f[4]), source=f[1])
    elif f[2] == "CDS":
        bc[a["Parent"]].append((int(f[3]), int(f[4])))
with open(os.path.join(OUT, "braker.tsv"), "w") as fo:
    fo.write("tx_id\tgene_id\tchr\tstrand\tstart\tend\tsource\tcds\tcds_len\n")
    for t, r in bt.items():
        c = union(bc.get(t, []))
        fo.write(f"{t}\t{r['gene']}\t{r['chr']}\t{r['strand']}\t{r['start']}\t{r['end']}\t{r['source']}\t"
                 + ",".join(f"{a}-{b}" for a, b in c) + f"\t{ilen(c)}\n")
print(f"{len(v5)} lifted v5 genes ({sum(r['coding'] for r in v5.values())} coding); {n} EviAnn transcripts; {len(bt)} BRAKER transcripts")
