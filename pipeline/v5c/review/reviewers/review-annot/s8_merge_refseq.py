#!/usr/bin/env python3
import sys, collections, csv
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from rv_lib import tsv, fasta
D = sys.argv[1]; R = D + "/v5c2/review/review-annot"
rows = list(csv.DictReader(open(R + "/s5_merges.tsv"), delimiter="\t"))
junc = collections.defaultdict(list)
for r in csv.DictReader(open(R + "/s6_junctions.tsv"), delimiter="\t"): junc[r["gene"]].append(r)
ovl = collections.defaultdict(list)
for r in tsv(R + "/r19_refseq_overlap.tsv"): ovl[r["gene_id"]].append(r)
rs = {r["tx"]: r for r in tsv(R + "/refseq_tx.tsv")}
RSP = fasta(R + "/blast/refseq.faa"); M = fasta(R + "/blast/merged.faa")
bl = collections.defaultdict(lambda: collections.defaultdict(list))
for l in open(R + "/blast/merged_vs_refseq.tsv"):
    q, s, pid, ln, ql, sl, qs, qe, ss, se, ev, bs, nid = l.split("\t")
    bl[q][s].append((int(qs), int(qe), int(ss), int(se), int(nid), int(ln)))
def cov(iv, L):
    iv = sorted(iv); t = 0; cur = None
    for a, b in iv:
        if cur is None: cur = [a, b]
        elif a <= cur[1] + 1: cur[1] = max(cur[1], b)
        else: t += cur[1] - cur[0] + 1; cur = [a, b]
    if cur: t += cur[1] - cur[0] + 1
    return t / L if L else 0
order = ["TWICE(tandem-copy signature)", "SIDE_ONLY(no homolog spans)", "mixed", "NOJUNCTION", "no homolog", "weak(1 homolog spans)", "SUPPORTED"]
out = []
for r in rows:
    g = r["gene"]; pieces = r["pieces"].split(";")
    per = {}
    for p in pieces:
        per[p] = {}
        for o in ovl.get(p, []):
            if int(o["same_frame_bp"]) >= min(30, 0.3 * int(o["r19_cds_bp"])): per[p][o["refseq_tx"]] = o
    txs = collections.Counter(t for p in pieces for t in per[p])
    span_all = [t for t, n in txs.items() if n == len(pieces)]
    span_some = [t for t, n in txs.items() if n >= 2]
    genes_per_piece = [{rs[t]["gene_name"] for t in per[p]} for p in pieces]
    npw = sum(1 for x in genes_per_piece if x)
    if span_all: cat = "RS_ONE"
    elif span_some: cat = "RS_PARTIAL_SPAN"
    elif npw >= 2: cat = "RS_SEPARATE"
    elif npw == 1: cat = "RS_ONE_PIECE_ONLY"
    else: cat = "RS_NONE"
    # protein comparison with the best candidate RefSeq protein at the locus
    cand = span_all or span_some or [t for p in pieces for t in per[p]]
    best = (0, "", 0, 0, 0)
    for t in dict.fromkeys(cand):
        pr = rs[t]["prot"]
        h = bl.get(g, {}).get(pr)
        if not h or pr not in RSP: continue
        qc, sc = cov([(x[0], x[1]) for x in h], len(M[g])), cov([(x[2], x[3]) for x in h], len(RSP[pr]))
        idn = sum(x[4] for x in h) / max(1, sum(x[5] for x in h))
        sc_ = min(qc, sc) * idn
        if sc_ > best[0]: best = (sc_, pr, round(qc, 3), round(sc, 3), round(idn, 3), len(RSP[pr]))
    jv = min((j["verdict"] for j in junc[g]), key=order.index)
    exc = ";".join(sorted({rs[t]["cds_exception"] for t in cand if rs[t]["cds_exception"] != "|"}))[:100]
    out.append(dict(gene=g, refseq_cat=cat, n_refseq_genes=len(set().union(*genes_per_piece)) if genes_per_piece else 0, best_refseq=best[1], rs_aa=best[5] if best[1] else "", qcov=best[2], scov=best[3], ident=best[4],
                    same_as_refseq=bool(best[1] and best[2] >= 0.97 and best[3] >= 0.97 and best[4] >= 0.98), homolog_junction=jv, refseq_exception=exc,
                    **{k: r[k] for k in ("source", "merged_aa", "piece_aa", "piece_cov", "pp_cov", "pp_id", "tier", "manual", "flags", "desc", "pieces", "change")}))
with open(R + "/s8_merge_summary.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(out)
c = collections.Counter((o["source"], o["refseq_cat"], o["same_as_refseq"]) for o in out)
for k, v in sorted(c.items()): print(v, k)
print()
c = collections.Counter((o["homolog_junction"], o["refseq_cat"], o["same_as_refseq"]) for o in out)
for k, v in sorted(c.items()): print(v, k)
