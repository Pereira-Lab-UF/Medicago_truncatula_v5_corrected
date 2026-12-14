#!/usr/bin/env python3
"""v5c step 7: the final annotation on the ORIGINAL v5 coordinates (MtrunA17r5.0-20161119-ANR.genome.fasta).

For use with data already aligned to the published v5 genome (re-counting existing BAM files with the improved gene set).
r1.9 transcripts kept from INRAE get their original r1.9 coordinates back exactly. Transcripts that come from v6 (merged
split genes, replacement models, isoforms, new genes) are mapped back through the correction list; bases that exist only
in v5c are dropped. A transcript whose CDS contains such bases cannot be translated correctly on the original sequence:
it is flagged with v5_cds_note (its exon structure is still right for read counting).
Usage: C7_backlift.py <MtrunA17r5.0c.gff3> <r1.9 gff3.gz> <insertions.tsv> <out.gff3> <v5.fa.fai>
"""
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import Mapper, fmt_attrs, read_gff  # noqa: E402

V5C_GFF, R19, INS, OUT, FAI = sys.argv[1:6]
m = Mapper(INS)
feats = read_gff(V5C_GFF)
orig = read_gff(R19)
orig_kids = collections.defaultdict(list)
orig_tx = {}
for f in orig:
    if f[2] in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA"):
        orig_tx[f[8]["ID"]] = f
    for p in f[8].get("Parent", "").split(","):
        if f[2] in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR"):
            orig_kids[p].append(f)
orig_mirna = {f[8]["ID"]: f for f in orig if f[2] == "miRNA"}
TX = {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"}
GENES = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
genes, txs, kids, extra = {}, {}, collections.defaultdict(list), collections.defaultdict(list)
for f in feats:
    if f[2] in GENES:
        genes[f[8]["ID"]] = f
    elif f[2] in TX:
        txs[f[8]["ID"]] = f
    elif f[2] == "miRNA":
        extra[f[8]["Parent"]].append(f)
    else:
        kids[f[8].get("Parent", "")].append(f)


def back(f):
    s = m.back(f[0], f[3] - 1, "start") + 1
    e = m.back(f[0], f[4] - 1, "end") + 1
    return s, e


out_tx = collections.defaultdict(list)
stats = collections.Counter()
for tid, t in txs.items():
    src = t[8].get("source_transcript", "")
    new_kids = []
    if src.startswith("r1.9 ") and src[5:] in orig_tx:
        o = orig_tx[src[5:]]
        ts, te = o[3], o[4]
        ok = orig_kids[src[5:]]
        types = {k[2] for k in kids[tid]}
        for k in ok:
            if k[2] in types or (k[2] == "exon" and "exon" in types):
                g = list(k)
                g[8] = {kk: vv for kk, vv in k[8].items() if kk not in ("ID", "Parent")}
                g[8]["Parent"] = tid
                new_kids.append(g)
        if "exon" not in {k[2] for k in ok}:  # r1.9 tRNA/rRNA/miRNA precursors had no exon lines
            pass
        stats["r1.9 transcript, original coordinates"] += 1
        note = ""
    else:
        ts, te = back(t)
        cds_ins = 0
        for k in kids[tid]:
            s, e = back(k)
            if e < s:
                stats["feature dropped (only v5c-specific bases)"] += 1
                continue
            g = list(k)
            g[3], g[4] = s, e
            new_kids.append(g)
            if k[2] == "CDS":
                cds_ins += (k[4] - k[3]) - (e - s)
        note = "CDS contains bases absent from the original v5 sequence; translate on v5c" if cds_ins else ""
        stats["v6-derived transcript, mapped back" + (" (CDS needs v5c bases)" if cds_ins else "")] += 1
    g = list(t)
    g[3], g[4] = ts, te
    g[8] = dict(t[8])
    if note:
        g[8]["v5_cds_note"] = note
    out_tx[t[8]["Parent"]].append((g, new_kids))
with open(OUT, "w") as fo:
    fo.write("##gff-version 3\n")
    for l in open(FAI):
        n, ln = l.split("\t")[:2]
        fo.write(f"##sequence-region {n} 1 {ln}\n")
    order = sorted(genes, key=lambda k: (genes[k][0], min(x[0][3] for x in out_tx[k])))
    for gid in order:
        gf = list(genes[gid])
        gf[3] = min(x[0][3] for x in out_tx[gid])
        gf[4] = max(x[0][4] for x in out_tx[gid])
        fo.write("\t".join(map(str, gf[:8])) + "\t" + fmt_attrs(gf[8]) + "\n")
        for t, ks in out_tx[gid]:
            fo.write("\t".join(map(str, t[:8])) + "\t" + fmt_attrs(t[8]) + "\n")
            for k in sorted(ks, key=lambda x: (x[3], x[2])):
                fo.write("\t".join(map(str, k[:8])) + "\t" + fmt_attrs(k[8]) + "\n")
        for x in extra.get(gid, []):
            o = orig_mirna.get(x[8]["ID"])
            y = list(x)
            if o:
                y[3], y[4] = o[3], o[4]
            fo.write("\t".join(map(str, y[:8])) + "\t" + fmt_attrs(y[8]) + "\n")
for k, v in sorted(stats.items()):
    print(f"{v:7d} {k}")
