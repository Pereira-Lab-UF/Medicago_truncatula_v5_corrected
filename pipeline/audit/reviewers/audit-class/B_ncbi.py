#!/usr/bin/env python3
"""Test B: what does NCBI RefSeq (Gnomon, RS_2025_04, same v5 assembly) annotate at each r1.9 protein-coding locus?

For every r1.9 protein-coding gene (published v5 coordinates, published CDS), on the same strand:
  - NCBI protein-coding mRNAs whose CDS overlaps the r1.9 CDS, with the in-frame part (same codon position);
  - NCBI pseudogenes (exons) overlapping the r1.9 CDS;
  - NCBI lncRNA / other non-coding transcripts overlapping the r1.9 CDS;
  - NCBI coding CDS on the opposite strand.
Pairwise identity r1.9 protein vs NCBI protein from an independent DIAMOND run (data/r19_vs_ncbi.tsv).
Writes out/B_ncbi_per_gene.tsv and prints cross-tabs against the v5c class.
"""
import collections
import sys

import pandas as pd

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import (A, GENE_TABLE, IDMAP, Index, inframe_overlap, iv_overlap, load_ncbi, load_r19, merge_iv, parse_me)

r19, _ = load_r19()
print("r1.9 coding models:", len(r19))
ngenes, ntx = load_ncbi()
print("NCBI genes:", len(ngenes), "transcripts:", len(ntx))

# --- v5c fate of each r1.9 coding gene
gt = pd.read_csv(GENE_TABLE, sep="\t", dtype=str, keep_default_na=False)
idm = pd.read_csv(IDMAP, sep="\t", dtype=str, keep_default_na=False)
cls = dict(zip(gt.gene_id, gt.gene_class))
src = dict(zip(gt.gene_id, gt.gene_source))
fate = {}
for r in idm.itertuples():
    g = r.r19_gene_id
    if g not in r19:
        continue
    f = r.fate
    if f.startswith("merged into"):
        fate[g] = "merged_into_other"
    elif f.startswith("removed"):
        fate[g] = "removed_masked"
    elif "CDS disrupted by sequence correction" in f:
        fate[g] = "pseudogene_disrupted"
    elif g in cls:
        c = cls[g]
        fate[g] = c if src[g] == "r1.9" else c + "(" + src[g] + ")"
    else:
        fate[g] = "?"

# --- NCBI indices
coding = [m for m in ntx.values() if m.kind == "mRNA" and m.cds]
nc_tx = [m for m in ntx.values() if m.kind != "mRNA" and m.exons and ngenes.get(m.gid, {}).get("biotype") not in ("protein_coding",)]
pseudo = [g for g in ngenes.values() if g["biotype"] in ("pseudogene", "transcribed_pseudogene")]
for g in pseudo:
    if not g["exons"]:
        # transcribed pseudogenes have transcript children with exons
        g["exons"] = [iv for m in ntx.values() if m.gid == g["id"] for iv in m.exons]
    g["exons"] = merge_iv(g["exons"] or [(g["start"], g["end"])])
cidx = Index([(m.seq, m.strand, m.cds[0][0], m.cds[-1][1], m) for m in coding])
pidx = Index([(g["seq"], g["strand"], g["start"], g["end"], g) for g in pseudo])
nidx = Index([(m.seq, m.strand, m.exons[0][0], m.exons[-1][1], m) for m in nc_tx])
print("NCBI coding mRNAs", len(coding), "pseudogenes", len(pseudo), "non-coding transcripts", len(nc_tx))

# --- DIAMOND r1.9 vs NCBI
pair = {}
for line in open(A + "/data/r19_vs_ncbi.tsv"):
    f = line.rstrip("\n").split("\t")
    k = (f[0], f[1])
    if k in pair:
        continue
    qcov = (int(f[7]) - int(f[6]) + 1) / int(f[12])
    scov = (int(f[9]) - int(f[8]) + 1) / int(f[13])
    pair[k] = (float(f[2]), qcov, scov, int(f[12]), int(f[13]))

UNINF = ("uncharacterized", "hypothetical", "unknown protein")
rows = []
other = {"+": "-", "-": "+"}
for g, m in r19.items():
    L = m.cds_len()
    cds = m.cds
    s, e = cds[0][0], cds[-1][1]
    best = None
    any_ov = 0
    for n in cidx.query(m.seq, m.strand, s, e):
        tot, inf = inframe_overlap(m, n)
        any_ov = max(any_ov, tot)
        if inf and (best is None or inf > best[0] or (inf == best[0] and n.cds_len() < best[1].cds_len())):
            best = (inf, n)
    opp = 0
    for n in cidx.query(m.seq, other[m.strand], s, e):
        opp = max(opp, iv_overlap(cds, n.cds))
    pse, pse_desc, pse_me = 0, "", ""
    for p in pidx.query(m.seq, m.strand, s, e):
        x = iv_overlap(cds, p["exons"])
        if x > pse:
            pse, pse_desc, pse_me = x, p["desc"], p.get("model_evidence", "")
    pse_span = 0
    for p in pidx.query(m.seq, m.strand, s, e):
        pse_span = max(pse_span, max(0, min(e, p["end"]) - max(s, p["start"]) + 1))
    ncov, ntype = 0, ""
    for n in nidx.query(m.seq, m.strand, s, e):
        x = iv_overlap(cds, merge_iv(n.exons))
        if x > ncov:
            ncov, ntype = x, ngenes.get(n.gid, {}).get("biotype", n.kind)
    o = dict(gene_id=g, fate=fate.get(g, "?"), chr=m.seq, strand=m.strand, cds_len=L, aa=L // 3 - 1,
             ncbi_any_cds_ov=any_ov / L, ncbi_inframe=0.0, ncbi_tx="", ncbi_prot="", ncbi_gene="", ncbi_product="",
             ncbi_cds_len=0, ncbi_inframe_of_ncbi=0.0, ncbi_exception="", ncbi_lowq=False, pid="", qcov="", scov="", rnaseq_cov=0, intron_samples=0,
             proteins=0, ests=0, mrnas=0, model_evidence="",
             ncbi_pseudo_ov=pse / L, ncbi_pseudo_span=pse_span, ncbi_pseudo_desc=pse_desc, ncbi_pseudo_me=pse_me,
             ncbi_nc_ov=ncov / L, ncbi_nc_type=ntype, ncbi_opp_ov=opp / L)
    if best:
        inf, n = best
        pid = n.info.get("protein_id", "")
        o.update(ncbi_inframe=inf / L, ncbi_tx=n.tid, ncbi_prot=pid, ncbi_gene=n.gid, ncbi_product=n.info.get("product", ""),
                 ncbi_cds_len=n.cds_len(), ncbi_inframe_of_ncbi=inf / n.cds_len(), model_evidence=n.info.get("model_evidence", ""),
                 ncbi_exception=n.info.get("cds_exception", ""), ncbi_lowq=bool(n.info.get("lowq")))
        o.update(parse_me(n.info.get("model_evidence", "")))
        h = pair.get((g, pid))
        if h:
            o.update(pid=h[0], qcov=round(h[1], 3), scov=round(h[2], 3))
    rows.append(o)

d = pd.DataFrame(rows)


def cat(r):
    if r.ncbi_inframe >= 0.5:
        if r.pid != "" and r.pid >= 95 and r.qcov >= 0.9 and r.scov >= 0.9:
            sub = "identical"
        else:
            sub = "same-frame"
        name = "uncharacterized" if any(u in r.ncbi_product.lower() for u in UNINF) else "named"
        return f"NCBI coding ({sub}, {name})"
    if r.ncbi_inframe > 0:
        return "NCBI coding (partial same-frame <50%)"
    if r.ncbi_any_cds_ov > 0:
        return "NCBI coding (other frame)"
    if r.ncbi_pseudo_ov > 0:
        return "NCBI pseudogene"
    if r.ncbi_nc_ov > 0:
        return "NCBI lncRNA/ncRNA"
    if r.ncbi_opp_ov > 0:
        return "NCBI coding opposite strand only"
    return "nothing"


d["ncbi_cat"] = d.apply(cat, axis=1)


def cat3(c):
    if c.startswith("NCBI coding (identical") or c.startswith("NCBI coding (same-frame"):
        return "NCBI protein-coding, same frame >=50%"
    if c.startswith("NCBI coding"):
        return "NCBI coding, partial/other frame"
    return c


d["ncbi_cat3"] = d.ncbi_cat.map(cat3)
d.to_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", index=False)
order = ["protein_coding", "protein_coding(r1.9_merged_v6model)", "protein_coding(r1.9_v6model)", "merged_into_other", "removed_masked",
         "unsupported_orf", "pseudogene", "pseudogene_disrupted", "gene_fragment", "transposable_element", "lncRNA_candidate", "lncRNA"]
pd.set_option("display.width", 250)
ct = pd.crosstab(d.fate, d.ncbi_cat3).reindex(order).fillna(0).astype(int)
print("\n== counts: v5c fate x NCBI at locus (same strand unless noted)\n", ct.to_string())
print("\n== row %\n", (ct.div(ct.sum(1), axis=0) * 100).round(1).to_string())
ct2 = pd.crosstab(d.fate, d.ncbi_cat).reindex(order).fillna(0).astype(int)
print("\n== detailed counts\n", ct2.T.to_string())
