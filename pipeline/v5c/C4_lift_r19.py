#!/usr/bin/env python3
"""v5c step 4 (release 2): lift the INRAE r1.9 models (with this project's corrected descriptions) from v5 to the
corrected genome and test every CDS and every intron.

Lifting is gene-aware (v5c_lib.EditMap.feature): an inserted or deleted base whose equivalent placements straddle a
feature boundary is placed outside the feature. At exon-intron boundaries that rule is checked against the splice
dinucleotides: when an intron that is canonical on v5 (GT-AG, GC-AG, AT-AC) would lose its dinucleotide, the edit is
placed inside the exon instead (the intron side of such a boundary is the dinucleotide itself). The exon then changes
length, and the CDS test below decides what becomes of the model.

For each protein-coding transcript the CDS is rebuilt from the lifted CDS segments and compared with the CDS on v5:
  identical        same protein
  changed_ok       protein changed (base change or in-frame change), ORF still valid
  disrupted        valid on v5; frameshift, internal stop, or start or stop codon lost on the corrected sequence
  repaired         invalid on v5, valid on the corrected sequence
  invalid_both     invalid on both
  masked           on a hard-masked contig
Outputs in <out_dir>: r19_on_<short>.gff3, r19_cds_check.tsv, r19_splice_check.tsv
Usage: C4_lift_r19.py <r1.9 gff3.gz> <v5.fa> <corrected.fa> <edits.tsv> <snvs.tsv> <out_dir> <short>
"""
import bisect
import collections
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import EditMap, fmt_attrs, orf_status, rc, read_fasta, read_gff, translate  # noqa: E402

GFF, V5, NEW, EDITS, SNVS, OUT, SHORT = sys.argv[1:8]
m = EditMap(EDITS)
feats = read_gff(GFF)
v5 = read_fasta(V5)
new = read_fasta(NEW)
snv = collections.defaultdict(list)
for r in csv.DictReader(open(SNVS), delimiter="\t"):
    snv[r["tname"]].append(int(r["pos0"]))
for t in snv:
    snv[t].sort()
TX = {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA"}
CANON = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}
tx_of = {}                                   # feature index -> transcript id (children of transcripts)
tx_feats = collections.defaultdict(list)
tx_ids = {f[8]["ID"] for f in feats if f[2] in TX}
for i, f in enumerate(feats):
    p = f[8].get("Parent", "")
    if p in tx_ids:
        tx_of[i] = p
        tx_feats[p].append(i)
strand_of = {f[8]["ID"]: f[6] for f in feats if f[2] in TX}


def lift(f, force=(), collect=None):
    s, e, n = m.feature_n(f[0], f[3] - 1, f[4], force, collect)
    return s + 1, e, n


EDIT_EV = {}                                   # (sequence, left, kind) -> text for the per-gene list
for r in csv.DictReader(open(EDITS), delimiter="\t"):
    EDIT_EV[(r["tname"], int(r["left"]), r["kind"])] = (f"{r['tname']}:{int(r['left']) + 1}:" + ("insertion" if r["kind"] == "I" else "deletion")
                                                        + f" of {r['len']} bp:{r.get('evidence', '')}")
SNV_EV = {}
for r in csv.DictReader(open(SNVS), delimiter="\t"):
    SNV_EV[(r["tname"], int(r["pos0"]))] = f"{r['tname']}:{int(r['pos0']) + 1}:{r['ref']}>{r['alt']}:{r.get('evidence', '')}"


lifted = [None] * len(feats)
nin = [0] * len(feats)
inside = [None] * len(feats)                   # edits placed inside each feature
for i, f in enumerate(feats):
    col = []
    s, e, n = lift(f, (), col)
    g = list(f)
    g[3], g[4] = s, e
    lifted[i], nin[i], inside[i] = g, n, col


def splice(genome, seqid, exons, strand):
    """[(intron index, donor, acceptor)] for sorted exon intervals (1-based inclusive)"""
    out = []
    s = genome[seqid]
    for i in range(len(exons) - 1):
        a, b = exons[i][1], exons[i + 1][0]          # intron = a+1 .. b-1
        left, right = s[a:a + 2].upper(), s[b - 3:b - 1].upper()
        out.append((i, left, right) if strand == "+" else (i, rc(right), rc(left)))
    return out


# ---- introns: canonical on v5, not canonical after the default lift -> place the edit inside the exon
splice_rows, forced = [], {}
counts = collections.Counter()
for tid, idx in tx_feats.items():
    ex = sorted((i for i in idx if feats[i][2] == "exon"), key=lambda i: feats[i][3])
    if len(ex) < 2:
        continue
    seqid, strand = feats[ex[0]][0], strand_of[tid]
    if set(new[seqid][:1000]) == {"N"}:
        continue
    o = splice(v5, seqid, [(feats[i][3], feats[i][4]) for i in ex], strand)
    n1 = splice(new, seqid, [(lifted[i][3], lifted[i][4]) for i in ex], strand)
    bad = [k for k in range(len(o)) if (o[k][1], o[k][2]) in CANON and (n1[k][1], n1[k][2]) not in CANON]
    counts["introns"] += len(o)
    counts["canonical on v5"] += sum((x[1], x[2]) in CANON for x in o)
    if not bad:
        continue
    force = set()
    for k in bad:
        # the two exon boundaries of this intron, as v5 0-based boundary coordinates
        force.add(feats[ex[k]][4])                 # end of the exon before the intron
        force.add(feats[ex[k + 1]][3] - 1)         # start of the exon after it
    for i in idx:
        col = []
        s, e, n = lift(feats[i], force, col)
        lifted[i][3], lifted[i][4], nin[i], inside[i] = s, e, n, col
    n2 = splice(new, seqid, [(lifted[i][3], lifted[i][4]) for i in ex], strand)
    forced[tid] = force
    for k in bad:
        ok = (n2[k][1], n2[k][2]) in CANON
        counts["introns repaired by placing the edit in the exon" if ok else "introns still non-canonical"] += 1
        splice_rows.append((tid, seqid, feats[ex[k]][4] + 1, feats[ex[k + 1]][3] - 1, strand, f"{o[k][1]}-{o[k][2]}",
                            f"{n1[k][1]}-{n1[k][2]}", f"{n2[k][1]}-{n2[k][2]}", "repaired" if ok else "still non-canonical"))
with open(os.path.join(OUT, "r19_splice_check.tsv"), "w") as fo:
    fo.write(f"# r1.9 introns: {counts['introns']}; canonical on v5: {counts['canonical on v5']}; "
             f"lost the dinucleotide under the default placement: {len(splice_rows)}; "
             f"repaired by placing the edit in the exon: {counts['introns repaired by placing the edit in the exon']}; "
             f"still non-canonical: {counts['introns still non-canonical']}\n")
    fo.write("transcript\tseq\tv5_intron_start\tv5_intron_end\tstrand\tv5_donor_acceptor\tdefault_lift\tafter_placing_in_exon\toutcome\n")
    for r in splice_rows:
        fo.write("\t".join(map(str, r)) + "\n")
# gene and transcript spans from their children (keeps parents consistent with the gene-aware child coordinates)
kids = collections.defaultdict(list)
for g in lifted:
    for p in g[8].get("Parent", "").split(","):
        if p:
            kids[p].append(g)
for g in lifted:
    if g[2] in TX and kids.get(g[8]["ID"]):
        g[3] = min(k[3] for k in kids[g[8]["ID"]])
        g[4] = max(k[4] for k in kids[g[8]["ID"]])
for g in lifted:
    if g[2] == "gene" and kids.get(g[8]["ID"]):
        g[3] = min(k[3] for k in kids[g[8]["ID"]])
        g[4] = max(k[4] for k in kids[g[8]["ID"]])


def cds_seq(genome, segs, strand):
    s = "".join(genome[c][a - 1:b] for c, a, b in sorted(segs, key=lambda x: x[1])).upper()
    return rc(s) if strand == "-" else s


def n_snv(c, a, b):
    v = snv.get(c, [])
    return bisect.bisect_left(v, b) - bisect.bisect_left(v, a - 1)


orig = {f[8]["ID"]: f for f in feats if "ID" in f[8]}
cds_o, cds_l, ncorr = collections.defaultdict(list), collections.defaultdict(list), collections.Counter()
detail = collections.defaultdict(list)
for i, (f, g) in enumerate(zip(feats, lifted)):
    if f[2] == "CDS":
        p = f[8]["Parent"]
        cds_o[p].append((f[0], f[3], f[4]))
        cds_l[p].append((g[0], g[3], g[4]))
        ncorr[p] += nin[i] + n_snv(f[0], f[3], f[4])
        detail[p] += [EDIT_EV[(f[0], l, k)] for l, k in inside[i]]
        v = snv.get(f[0], [])
        detail[p] += [SNV_EV[(f[0], x)] for x in v[bisect.bisect_left(v, f[3] - 1):bisect.bisect_left(v, f[4])]]
rows, cnt = [], collections.Counter()
STOPS = ("TAA", "TAG", "TGA")
for tid in cds_o:
    t = orig[tid]
    a = cds_seq(v5, cds_o[tid], t[6])
    b = cds_seq(new, cds_l[tid], t[6])
    sa, sb = orf_status(a), orf_status(b)
    pa, pb = translate(a), translate(b)
    if b and set(b) == {"N"}:
        st, sb, pb = "masked", "masked", ""
    elif sa == "ok" and sb == "ok" and ((a[:3] == "ATG" and b[:3] != "ATG") or (a[-3:] in STOPS and b[-3:] not in STOPS)):
        st, sb = "disrupted", "start" if b[:3] != "ATG" else "nostop"       # a correction removes the start or the stop codon
    elif sa == "ok" and sb == "ok":
        st = "identical" if pa == pb else "changed_ok"
    elif sa == "ok":
        st = "disrupted"
    elif sb == "ok":
        st = "repaired"
    else:
        st = "invalid_both"
    cnt[st] += 1
    rows.append((t[8].get("locus_tag", tid), tid, st, sa, sb, len(a), len(b), ncorr[tid], "; ".join(detail[tid]),
                 "yes" if tid in forced else "", pa.rstrip("*"), pb.rstrip("*")))
with open(os.path.join(OUT, "r19_cds_check.tsv"), "w") as fo:
    fo.write("gene_id\ttranscript\tstatus\tv5_orf\tnew_orf\tv5_cds_len\tnew_cds_len\tcorrections_in_cds\tcorrections_in_cds_detail\t"
             "splice_boundary_rule\tv5_protein\tnew_protein\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")
with open(os.path.join(OUT, f"r19_on_{SHORT}.gff3"), "w") as fo:
    fo.write("##gff-version 3\n")
    for g in lifted:
        fo.write("\t".join([g[0], g[1], g[2], str(g[3]), str(g[4]), g[5], g[6], g[7], fmt_attrs(g[8])]) + "\n")
print(dict(cnt))
print(dict(counts))
