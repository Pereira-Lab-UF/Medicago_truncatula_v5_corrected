#!/usr/bin/env python3
"""v5c step 4: lift the INRAE r1.9 models (with this project's corrected descriptions) from v5 to v5c and test every CDS.

Each feature is lifted with the gene-aware rule (v5c_lib.Mapper.feature): an inserted base whose equivalent placements
straddle a feature boundary is placed outside the feature. For each protein-coding transcript the CDS is rebuilt from the
lifted CDS segments on v5c and compared with the CDS on v5:
  identical        same protein
  changed_ok       protein changed (SNV/in-frame change), ORF still valid
  disrupted        valid on v5, frameshift or internal stop on v5c (a correction falls inside the CDS)
  repaired         invalid on v5, valid on v5c
  invalid_both     invalid on both
Outputs: r19_on_v5c.gff3 and r19_cds_check.tsv in <out_dir>.
Usage: C4_lift_r19.py <r1.9 gff3.gz> <v5.fa> <v5c.fa> <insertions.tsv> <out_dir>
"""
import collections
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import Mapper, fmt_attrs, orf_status, rc, read_fasta, read_gff, translate  # noqa: E402

GFF, V5, V5C, INS, OUT = sys.argv[1:6]
m = Mapper(INS)
feats = read_gff(GFF)
v5 = read_fasta(V5)
v5c = read_fasta(V5C)
TX = {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA"}
lifted = []
for f in feats:
    s, e = m.feature(f[0], f[3] - 1, f[4])
    g = list(f)
    g[3], g[4] = s + 1, e
    lifted.append(g)
# gene and transcript spans from their children (keeps parents consistent with the gene-aware child coordinates)
kids = collections.defaultdict(list)
for g in lifted:
    for p in g[8].get("Parent", "").split(","):
        if p:
            kids[p].append(g)
by_id = {g[8]["ID"]: g for g in lifted if "ID" in g[8]}
for g in lifted:
    if g[2] in TX and kids.get(g[8]["ID"]):
        g[3] = min(k[3] for k in kids[g[8]["ID"]])
        g[4] = max(k[4] for k in kids[g[8]["ID"]])
for g in lifted:
    if g[2] == "gene" and kids.get(g[8]["ID"]):
        g[3] = min(k[3] for k in kids[g[8]["ID"]])
        g[4] = max(k[4] for k in kids[g[8]["ID"]])


def cds_seq(genome, segs, strand):
    s = "".join(genome[c][a - 1:b] for c, a, b in sorted(segs, key=lambda x: x[1]))
    return rc(s) if strand == "-" else s.upper()


orig = {f[8]["ID"]: f for f in feats if "ID" in f[8]}
cds_o, cds_l = collections.defaultdict(list), collections.defaultdict(list)
for f, g in zip(feats, lifted):
    if f[2] == "CDS":
        p = f[8]["Parent"]
        cds_o[p].append((f[0], f[3], f[4]))
        cds_l[p].append((g[0], g[3], g[4]))
rows, cnt = [], collections.Counter()
for tid in cds_o:
    t = orig[tid]
    a = cds_seq(v5, cds_o[tid], t[6])
    b = cds_seq(v5c, cds_l[tid], t[6])
    sa, sb = orf_status(a), orf_status(b)
    pa, pb = translate(a), translate(b)
    if sa == "ok" and sb == "ok":
        st = "identical" if pa == pb else "changed_ok"
    elif sa == "ok":
        st = "disrupted"
    elif sb == "ok":
        st = "repaired"
    else:
        st = "invalid_both"
    cnt[st] += 1
    n_ins = sum(len(m.inside_insertions(c, s - 1, e)) for c, s, e in cds_o[tid])
    rows.append((t[8].get("locus_tag", tid), tid, st, sa, sb, len(a), len(b), n_ins, pa.rstrip("*"), pb.rstrip("*")))
with open(os.path.join(OUT, "r19_cds_check.tsv"), "w") as fo:
    fo.write("gene_id\ttranscript\tstatus\tv5_orf\tv5c_orf\tv5_cds_len\tv5c_cds_len\tinsertions_in_cds\tv5_protein\tv5c_protein\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")
with open(os.path.join(OUT, "r19_on_v5c.gff3"), "w") as fo:
    fo.write("##gff-version 3\n")
    for g in lifted:
        fo.write("\t".join([g[0], g[1], g[2], str(g[3]), str(g[4]), g[5], g[6], g[7], fmt_attrs(g[8])]) + "\n")
print(dict(cnt))
