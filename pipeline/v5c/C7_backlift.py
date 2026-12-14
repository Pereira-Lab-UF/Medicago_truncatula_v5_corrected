#!/usr/bin/env python3
"""v5c step 7 (release 2): the final annotation on the ORIGINAL v5 coordinates (MtrunA17r5.0-20161119-ANR.genome.fasta).

For use with data already aligned to the published v5 genome (re-counting existing BAM files with the improved gene set).
- r1.9 transcripts kept from INRAE get their original r1.9 coordinates back exactly. Those that had no exon lines in
  r1.9 (tRNA, rRNA, miRNA precursors, many ncRNA) get one exon spanning the transcript, so that every transcript has
  exons.
- Transcripts that come from v6 or RefSeq models (merged split genes, replacement models, isoforms, new genes), and
  r1.9 transcripts whose CDS was re-fitted or read through into the adjacent gene in this work, are mapped back
  through the edit list. When the CDS of such a transcript has a different length on the original sequence (it spans
  an inserted or deleted base), it cannot be translated there: its CDS and UTR lines are left out on these
  coordinates and the transcript carries v5_cds_note. Its exons are still right for read counting. A CDS that
  contains a corrected single base is kept, with a note that it encodes another protein on the original sequence.
Usage: C7_backlift.py <corrected-genome gff3> <r1.9 gff3.gz> <edits.tsv> <out.gff3> <v5.fa.fai>
"""
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import EditMap, fmt_attrs, read_gff  # noqa: E402

V5C_GFF, R19, INS, OUT, FAI = sys.argv[1:6]
m = EditMap(INS)
snv = collections.defaultdict(set)                  # corrected single bases: sequence -> v5 positions (1-based)
_p = os.path.join(os.path.dirname(os.path.abspath(INS)), "snvs.tsv")
if os.path.exists(_p):
    for _l in list(open(_p))[1:]:
        _f = _l.split("\t")
        snv[_f[0]].add(int(_f[1]) + 1)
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
    changed_here = t[8].get("evidence", "").startswith(("CDS re-fitted", "CDS of two adjacent"))
    if src.startswith("r1.9 ") and src[5:] in orig_tx and not changed_here:
        o = orig_tx[src[5:]]
        ts, te = o[3], o[4]
        ok = orig_kids[src[5:]]
        types = {k[2] for k in kids[tid]}
        otypes = {k[2] for k in ok}
        for k in ok:
            if k[2] in types or (k[2] == "exon" and "exon" in types):
                g = list(k)
                g[8] = {kk: vv for kk, vv in k[8].items() if kk not in ("ID", "Parent")}
                g[8]["Parent"] = tid
                new_kids.append(g)
        if "exon" not in otypes:              # r1.9 tRNA/rRNA/miRNA precursors and many ncRNA had no exon lines
            new_kids.append([o[0], ".", "exon", ts, te, ".", o[6], ".", {"ID": tid + ".exon1", "Parent": tid}])
            stats["r1.9 transcript without exon lines: one exon written"] += 1
        for k in kids[tid]:                   # features this work added to an r1.9 transcript (a CDS entered by hand)
            if k[2] in ("CDS", "five_prime_UTR", "three_prime_UTR") and k[2] not in otypes:
                s, e = back(k)
                g = list(k)
                g[3], g[4] = s, e
                new_kids.append(g)
        stats["r1.9 transcript, original coordinates"] += 1
        note = ""
    else:
        ts, te = back(t)
        cds_diff, n_snv = False, 0
        for k in kids[tid]:
            s, e = back(k)
            if e < s:
                stats["feature dropped (only bases that the original sequence lacks)"] += 1
                if k[2] == "CDS":
                    cds_diff = True
                continue
            g = list(k)
            g[3], g[4] = s, e
            new_kids.append(g)
            if k[2] == "CDS" and (k[4] - k[3]) != (e - s):
                cds_diff = True
            if k[2] == "CDS":
                n_snv += sum(1 for q in snv.get(k[0], ()) if s <= q <= e)
        note = ""
        if cds_diff:
            # the CDS has another length on the original sequence: not translatable there
            new_kids = [k for k in new_kids if k[2] not in ("CDS", "five_prime_UTR", "three_prime_UTR")]
            note = "CDS spans a corrected insertion or deletion; no CDS on the original coordinates (translate on the corrected genome)"
        elif n_snv:
            note = (f"the CDS contains {n_snv} corrected single base(s): on the original sequence it does not encode the protein of "
                    "the corrected genome")
        stats[("r1.9 transcript with a CDS changed in this work" if changed_here else "v6- or RefSeq-derived transcript") + ", mapped back"
              + (" (CDS left out)" if cds_diff else "")] += 1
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
