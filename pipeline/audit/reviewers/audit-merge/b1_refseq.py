#!/usr/bin/env python3
"""B1: positional RefSeq (NCBI Gnomon, RS_2025_04, same v5 assembly) support for each merge.
For each merge: is there one RefSeq gene (one mRNA) whose CDS overlaps every piece (>=30 % and >=50 % of each piece's CDS)?
Or do the pieces fall in different RefSeq genes? Also: concordance of that RefSeq CDS with the merged CDS.
Writes out/b1_refseq.tsv and out/refseq_models.pkl"""
import collections, pickle, sys, bisect
sys.path.insert(0, __import__("os").path.dirname(__file__))
from lib import *

OUT = A + "/out"
sm = ncbi_seqmap()
genes, mrna, cds = {}, {}, collections.defaultdict(list)
with opn(NCBI_GFF) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        if f[2] not in ("gene", "mRNA", "CDS", "pseudogene"):
            continue
        a = attrs(f[8])
        ch = sm.get(f[0], f[0])
        if f[2] in ("gene", "pseudogene"):
            genes[a["ID"]] = dict(id=a["ID"], name=a.get("Name", ""), desc=a.get("description", ""), biotype=a.get("gene_biotype", ""),
                                  chr=ch, strand=f[6], start=int(f[3]), end=int(f[4]), type=f[2])
        elif f[2] == "mRNA":
            mrna[a["ID"]] = dict(id=a["ID"], gene=a.get("Parent", ""), chr=ch, strand=f[6], product=a.get("product", ""))
        elif f[2] == "CDS":
            p = a.get("Parent", "")
            if p in mrna:
                cds[p].append((int(f[3]), int(f[4])))
                mrna[p]["protein_id"] = a.get("protein_id", "")
                mrna[p]["note"] = a.get("Note", "")
                mrna[p]["exception"] = a.get("exception", "")
for m in mrna.values():
    m["cds"] = merge_iv(cds.get(m["id"], []))
coding = [m for m in mrna.values() if m["cds"]]
print(len(genes), "RefSeq genes;", len(coding), "coding mRNAs", flush=True)
idx = collections.defaultdict(list)
for m in coding:
    idx[(m["chr"], m["strand"])].append((m["cds"][0][0], m["cds"][-1][1], m["id"]))
for k in idx:
    idx[k].sort()
starts = {k: [x[0] for x in v] for k, v in idx.items()}
MAXL = max(b - a for v in idx.values() for a, b, _ in v)


def near(ch, st, s, e):
    v = idx.get((ch, st), [])
    i = bisect.bisect_left(starts.get((ch, st), []), s - MAXL)
    out = []
    while i < len(v) and v[i][0] <= e:
        if v[i][1] >= s:
            out.append(mrna[v[i][2]])
        i += 1
    return out


pickle.dump(dict(genes=genes, mrna={k: v for k, v in mrna.items() if v["cds"]}), open(OUT + "/refseq_models.pkl", "wb"))
r19 = pickle.load(open(OUT + "/r19_models.pkl", "rb"))


def gcds(p):
    return merge_iv([c for t in r19[p]["txs"].values() for c in t["cds"]])


rows = []
for r in tsv(OUT + "/merges.tsv"):
    pieces = r["pieces"].split(";")
    pc = {p: gcds(p) for p in pieces}
    ch, st = r["chr"], r["strand"]
    lo = min(c[0][0] for c in pc.values())
    hi = max(c[-1][1] for c in pc.values())
    mc = [tuple(map(int, x.split("-"))) for x in r["merged_cds_v5"].split(",")]
    cand = near(ch, st, min(lo, mc[0][0]), max(hi, mc[-1][1]))
    # per piece: RefSeq genes overlapping >=30 % of its CDS
    per_piece = {}
    for p in pieces:
        L = ilen(pc[p])
        per_piece[p] = {m["id"]: ovl(pc[p], m["cds"]) / L for m in cand}
    best_span, best_m = None, None
    for m in cand:
        fr = [per_piece[p][m["id"]] for p in pieces]
        score = (min(fr), sum(fr))
        if best_span is None or score > best_span:
            best_span, best_m = score, m
    span30 = best_span is not None and best_span[0] >= 0.3
    span50 = best_span is not None and best_span[0] >= 0.5
    # genes hit per piece (>=30 %)
    gp = []
    for p in pieces:
        gs = sorted({mrna[mid]["gene"] for mid, fr in per_piece[p].items() if fr >= 0.3})
        gp.append(gs)
    covered = [bool(x) for x in gp]
    distinct = set(g for x in gp for g in x)
    # 'separate': every piece in >=1 RefSeq gene, no single mRNA spans all pieces at >=30 %, and >=2 distinct genes
    separate = all(covered) and not span30 and len(distinct) >= 2
    jac = mcov = rcov = ""
    if best_m is not None and span30:
        o = ovl(mc, best_m["cds"])
        mcov = round(o / ilen(mc), 3)
        rcov = round(o / ilen(best_m["cds"]), 3)
    rows.append(dict(merge_id=r["merge_id"], kind=r["kind"], n_pieces=len(pieces),
                     refseq_span30=span30, refseq_span50=span50, refseq_separate=separate,
                     pieces_with_refseq=sum(covered), n_refseq_genes_on_pieces=len(distinct),
                     best_mrna=best_m["id"] if best_m else "", best_protein=best_m.get("protein_id", "") if best_m else "",
                     best_gene=genes.get(best_m["gene"], {}).get("name", "") if best_m else "",
                     best_product=best_m["product"] if best_m else "",
                     best_min_piece_frac=round(best_span[0], 3) if best_span else "",
                     merged_cds_cov_by_refseq=mcov, refseq_cds_cov_by_merged=rcov,
                     refseq_low_quality="LOW QUALITY" in (best_m["product"] if best_m else ""),
                     refseq_genome_modified=("modified relative" in (best_m.get("note", "") if best_m else "")),
                     piece_refseq_genes=" | ".join(",".join(genes.get(g, {}).get("name", g) for g in x) for x in gp)))
write_tsv(OUT + "/b1_refseq.tsv", rows)
c = collections.Counter((r["kind"], r["refseq_span30"], r["refseq_span50"], r["refseq_separate"]) for r in rows)
for k, v in sorted(c.items(), key=str):
    print(v, k)
