#!/usr/bin/env python3
"""Build the per-merge table (own parsing of the published GFF3s and the raw r1.9 release).
Outputs (out/): merges.tsv, merged_prot.faa, piece_prot.faa, r19_models.pkl, merged_models.pkl"""
import collections, pickle, sys, re
sys.path.insert(0, __import__("os").path.dirname(__file__))
from lib import *
import pysam

OUT = A + "/out"
sm = tsv(R + "/results/v5c/evidence/split_genes_merged.tsv")
dec = tsv(R + "/results/v5c/evidence/annotation_decisions.tsv.gz")
# the one single-piece replacement accepted by the merge step
single = [r for r in dec if r["step"] == "merge" and r["outcome"] == "accepted" and "replaces the model of" in r["detail"]]
merged_ids = {r["gene_id"] for r in sm}

print("reading r1.9 GFF", flush=True)
r19 = read_models(R19_GFF, key=lambda a: a.get("locus_tag", a["ID"]))
print(len(r19), "r1.9 genes", flush=True)
print("reading v5c GFFs", flush=True)
keep = merged_ids | {r["id"] for r in single}
m_v5 = read_models(V5C_ON_V5_GFF, keep=keep)
m_c = read_models(V5C_GFF, keep=keep)
print(len(m_v5), len(m_c), flush=True)

names = {r["locus_tag"]: r for r in tsv(R19_NAMES)}
v5t = {r["gene_id"]: r for r in tsv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz")}
v6t = {r["gene_id"]: r for r in tsv(S + "/t2t/out/v6_genes_reviewed.tsv")}
v6tx = {r["transcript_id"]: r for r in tsv(S + "/t2t/out/v6_transcripts.tsv")}
evtx = {r["tx_id"]: r for r in tsv(S + "/t2t/work/eviann_tx.tsv")}
r19prot = read_fasta(R19_PROT)
v6prot = read_fasta(R + "/results/t2t/MtA17_T2T_v6.0.proteins.faa.gz")
fa = pysam.FastaFile(V5C_FA)


def cds_seq(fa, ch, cds, strand):
    s = "".join(fa.fetch(ch, a - 1, b) for a, b in sorted(cds)).upper()
    return rc(s) if strand == "-" else s


def rep_tx(g):
    # representative = <gene>.1
    t = [t for t in g["txs"].values() if t["id"].endswith(".1")]
    return t[0] if t else sorted(g["txs"].values(), key=lambda t: t["id"])[0]


def piece_cds(p):
    g = r19[p]
    cds = merge_iv([c for t in g["txs"].values() for c in t["cds"]])
    return cds


rows = []
fm = open(OUT + "/merged_prot.faa", "w")
fp = open(OUT + "/piece_prot.faa", "w")
seen_p = set()
for r in sm + [dict(gene_id=x["id"], merged_from=x["id"], change="single-piece replacement", v6_gene_ids=x["detail"].split()[0]) for x in single]:
    mid = r["gene_id"]
    pieces = [p for p in r["merged_from"].split(";") if p]
    g5, gc = m_v5[mid], m_c[mid]
    t5, tc = rep_tx(g5), rep_tx(gc)
    strand, ch = g5["strand"], g5["chr"]
    # merged protein from the v5c genome
    prot = translate(cds_seq(fa, gc["chr"], tc["cds"], strand)).rstrip("*")
    v6id = r["v6_gene_ids"].split(";")[0]
    v6r = v6t.get(v6id, {})
    rep6 = v6r.get("representative_transcript", "")
    p6 = v6prot.get(rep6, "").rstrip("*")
    same6 = prot == p6
    src = v6tx.get(rep6, {}).get("source_transcript", "")
    ev = evtx.get(src, {})
    # pieces in 5'->3' order
    pc = {p: piece_cds(p) for p in pieces}
    order = sorted(pieces, key=lambda p: pc[p][0][0] if pc[p] else r19[p]["start"])
    if strand == "-":
        order = order[::-1]
    mcds = t5["cds"]
    pinfo = []
    for p in order:
        cl = ilen(pc[p])
        cov = ovl(pc[p], mcds) / cl if cl else 0
        nm = names.get(p, {}).get("acronym", "")
        pinfo.append(dict(id=p, cds_len=cl, aa=len(r19prot.get(p, "")), cov_by_merged=round(cov, 3), name=nm,
                          desc=v5t.get(p, {}).get("corrected_description", ""), conf=v5t.get(p, {}).get("confidence", "")))
        if p not in seen_p and p in r19prot:
            fp.write(f">{p}\n{r19prot[p].rstrip('*')}\n")
            seen_p.add(p)
    # gaps between consecutive pieces (genomic, bp between CDS spans)
    gaps = []
    for a, b in zip(order, order[1:]):
        A_, B_ = pc[a], pc[b]
        if strand == "+":
            gaps.append(B_[0][0] - A_[-1][1] - 1)
        else:
            gaps.append(A_[0][0] - B_[-1][1] - 1)
    # fraction of merged CDS that lies in any piece CDS
    allp = merge_iv([c for p in pieces for c in pc[p]])
    mfrac_in_pieces = ovl(mcds, allp) / ilen(mcds)
    fm.write(f">{mid}\n{prot}\n")
    rows.append(dict(
        merge_id=mid, kind={"merged split gene": "eviann", "model rebuilt from RefSeq protein": "rebuilt"}.get(r["change"], r["change"]),
        chr=ch, strand=strand, v5_start=g5["start"], v5_end=g5["end"], v5c_start=gc["start"], v5c_end=gc["end"],
        n_pieces=len(pieces), pieces=";".join(order), piece_aa=";".join(str(x["aa"]) for x in pinfo),
        piece_cds_len=";".join(str(x["cds_len"]) for x in pinfo), piece_cov_by_merged=";".join(str(x["cov_by_merged"]) for x in pinfo),
        min_piece_cov=min(x["cov_by_merged"] for x in pinfo), gaps_bp=";".join(map(str, gaps)), max_gap=max(gaps) if gaps else 0,
        merged_aa=len(prot), sum_piece_aa=sum(x["aa"] for x in pinfo), merged_cds_frac_in_pieces=round(mfrac_in_pieces, 3),
        merged_eq_v6prot=same6, v6_gene=v6id, v6_rep=rep6, v6_relation=v6r.get("relation_to_v5", ""), v6_model_source=v6r.get("model_source", ""),
        v6_tx_evidence=v6r.get("transcript_evidence", ""), v6_coding_evidence=v6r.get("coding_evidence", ""),
        eviann_src=src, eviann_evidence=ev.get("evidence", ""), eviann_evprot=ev.get("evidence_protein", "").split(":")[0],
        eviann_evtx=ev.get("evidence_transcript", "").split(":")[0],
        names=";".join(x["name"] for x in pinfo), descs=" | ".join(x["desc"] for x in pinfo), confs=";".join(x["conf"] for x in pinfo),
        merged_desc=v6r.get("corrected_description", ""), v6_best_sprot=v6r.get("best_swissprot", ""), v6_ncbi=v6r.get("ncbi_refseq", ""),
        v6_model_note=v6r.get("model_note", ""), v6_flag=v6r.get("gene_model_flag", ""),
        n_merged_tx=len(gc["txs"]), merged_cds_v5=",".join(f"{a}-{b}" for a, b in mcds),
        merged_exons_v5=",".join(f"{a}-{b}" for a, b in t5["exons"]),
        merged_cds_v5c=",".join(f"{a}-{b}" for a, b in tc["cds"]), merged_exons_v5c=",".join(f"{a}-{b}" for a, b in tc["exons"]),
        pieces_cds_v5=" | ".join(",".join(f"{a}-{b}" for a, b in pc[p]) for p in order)))
fm.close(); fp.close()
write_tsv(OUT + "/merges.tsv", rows)
pickle.dump(r19, open(OUT + "/r19_models.pkl", "wb"))
c = collections.Counter((r["kind"], r["eviann_evidence"] or "-", r["merged_eq_v6prot"]) for r in rows)
for k, v in sorted(c.items()):
    print(v, k)
print("rows", len(rows))
