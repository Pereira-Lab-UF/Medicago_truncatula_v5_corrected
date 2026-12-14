#!/usr/bin/env python3
"""B2: Mt4.0 (JCVI; a different assembly and annotation pipeline of A17) and protein-level RefSeq support.
(a) INRAE correspondence table v5 gene -> Mt4.0v2 gene: do all pieces map to one common Mt4.0 gene (support), or to
    different Mt4.0 genes that share none (Mt4.0 keeps them separate)?
(b) protein: is the merged protein near-identical (>=95 % id, >=90 % of both) to a Mt4.0 protein (UniProt, Mt4.0 entries)
    and to a RefSeq protein; are the piece proteins each near-identical to a different Mt4.0 / RefSeq protein?
    For RefSeq the encoding locus is checked (same chr/strand and CDS overlap with the merged model).
Writes out/b3_mt4_refseqprot.tsv"""
import collections, os, pickle, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *

OUT = A + "/out"
corr = collections.defaultdict(set)
for line in open(S + "/src/inrae/20220812_CorrespondanceTables/JCVI-Mt4.0v2-gene.tsv"):
    if line.startswith("#"):
        continue
    x = line.rstrip("\n").split("\t")
    corr[x[0]].add(x[6])


def hits(path):
    h = collections.defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        q = f[0]
        qs, qe, ss, se, ql, sl = map(int, (f[4], f[5], f[6], f[7], f[10], f[11]))
        h[q].append(dict(sid=f[1], pid=float(f[2]), qcov=(qe - qs + 1) / ql, scov=(se - ss + 1) / sl, bits=float(f[9]), qlen=ql, slen=sl))
    return h


mt4 = hits(A + "/dmnd/q_mt4.tsv")
rsq = hits(A + "/dmnd/q_refseq.tsv")
rs = pickle.load(open(OUT + "/refseq_models.pkl", "rb"))
prot_loc = {m["protein_id"]: m for m in rs["mrna"].values() if m.get("protein_id")}


def near_identical(hl, pid=95, cov=0.9):
    return [h for h in hl if h["pid"] >= pid and h["qcov"] >= cov and h["scov"] >= cov]


def mt4_locus(sid):
    loc = sid.split("|")[1] if "|" in sid else sid
    return loc.replace("MTR_", "Medtr")


rows = []
for r in tsv(OUT + "/merges.tsv"):
    ps = r["pieces"].split(";")
    mid = r["merge_id"]
    # (a) correspondence
    sets = [corr.get(p, set()) for p in ps]
    common = set.intersection(*sets) if all(sets) else set()
    mapped = [s for s in sets if s]
    union = set().union(*sets) if sets else set()
    if common:
        corr_call = "support"
    elif len(mapped) >= 2 and not common:
        # any two mapped pieces sharing a gene?
        share = any(sets[i] & sets[j] for i in range(len(sets)) for j in range(i + 1, len(sets)) if sets[i] and sets[j])
        corr_call = "partial" if share else "separate"
    else:
        corr_call = "uninformative"
    # (b) proteins
    mh = near_identical(mt4.get("M:" + mid, []))
    m_loci = {mt4_locus(h["sid"]) for h in mh}
    mt4_prot_same = bool(mh)
    mt4_prot_here = bool(m_loci & union)
    piece_mt4 = []
    for p in ps:
        ph = near_identical(mt4.get("P:" + p, []))
        piece_mt4.append({mt4_locus(h["sid"]) for h in ph})
    # pieces each near-identical to Mt4.0 proteins, and no Mt4.0 protein shared between pieces
    mt4_prot_separate = all(piece_mt4) and not any(piece_mt4[i] & piece_mt4[j] for i in range(len(ps)) for j in range(i + 1, len(ps)))
    rh = near_identical(rsq.get("M:" + mid, []))
    mc = [tuple(map(int, x.split("-"))) for x in r["merged_cds_v5"].split(",")]
    here = []
    for h in rh:
        m = prot_loc.get(h["sid"])
        here.append(bool(m and m["chr"] == r["chr"] and m["strand"] == r["strand"] and ovl(m["cds"], mc) > 0))
    rs_same_here = any(here)
    rs_same_elsewhere_only = bool(rh) and not any(here)
    piece_rs = []
    for p in ps:
        ph = near_identical(rsq.get("P:" + p, []))
        piece_rs.append({h["sid"] for h in ph})
    rs_prot_separate = all(piece_rs) and not any(piece_rs[i] & piece_rs[j] for i in range(len(ps)) for j in range(i + 1, len(ps)))
    best_m = max(mt4.get("M:" + mid, []), key=lambda h: h["bits"], default=None)
    rows.append(dict(merge_id=mid, kind=r["kind"], n_pieces=len(ps), mt4_corr=corr_call,
                     mt4_genes_per_piece=" | ".join(",".join(sorted(s)) for s in sets),
                     mt4_prot_same=mt4_prot_same, mt4_prot_same_here=mt4_prot_here, mt4_prot_loci=",".join(sorted(m_loci)),
                     mt4_best=f"{best_m['sid']}:{best_m['pid']:.1f}:{best_m['qcov']:.2f}:{best_m['scov']:.2f}" if best_m else "",
                     mt4_prot_separate=mt4_prot_separate,
                     refseq_prot_same_here=rs_same_here, refseq_prot_same_elsewhere_only=rs_same_elsewhere_only,
                     refseq_prot_ids=",".join(h["sid"] for h in rh), refseq_prot_separate=rs_prot_separate))
write_tsv(OUT + "/b3_mt4_refseqprot.tsv", rows)
for kind in ("eviann", "rebuilt"):
    sub = [r for r in rows if r["kind"] == kind]
    print(kind, len(sub))
    print("  mt4 corr:", collections.Counter(r["mt4_corr"] for r in sub))
    print("  mt4 prot same:", sum(r["mt4_prot_same"] for r in sub), "here:", sum(r["mt4_prot_same_here"] for r in sub),
          "separate:", sum(r["mt4_prot_separate"] for r in sub))
    print("  refseq prot same here:", sum(r["refseq_prot_same_here"] for r in sub), "elsewhere only:",
          sum(r["refseq_prot_same_elsewhere_only"] for r in sub), "separate:", sum(r["refseq_prot_separate"] for r in sub))
