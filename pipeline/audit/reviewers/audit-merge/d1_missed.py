#!/usr/bin/env python3
"""D: split genes that were NOT merged. Groups of >=2 r1.9 protein-coding genes (same strand) that one RefSeq mRNA spans
(CDS overlap >=30 % of each r1.9 gene's CDS), and whether one Mt4.0 gene also spans them (INRAE correspondence table),
and what v5c did with them. Writes out/d1_missed.tsv"""
import bisect, collections, os, pickle, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *

OUT = A + "/out"
r19 = pickle.load(open(OUT + "/r19_models.pkl", "rb"))
rs = pickle.load(open(OUT + "/refseq_models.pkl", "rb"))
corr = collections.defaultdict(set)
for line in open(S + "/src/inrae/20220812_CorrespondanceTables/JCVI-Mt4.0v2-gene.tsv"):
    if not line.startswith("#"):
        x = line.rstrip("\n").split("\t")
        corr[x[0]].add(x[6])
idmap = {r["r19_gene_id"]: r for r in tsv(R + "/results/v5c/tables/id_map_r1.9_to_v5c.tsv.gz")}
merged_group = {}
for r in tsv(R + "/results/v5c/evidence/split_genes_merged.tsv"):
    for p in r["merged_from"].split(";"):
        merged_group[p] = r["gene_id"]
v2v6 = {r["v5_gene_id"]: r for r in tsv(R + "/results/t2t/v5_to_v6.tsv")}
dec = collections.defaultdict(list)
for r in tsv(R + "/results/v5c/evidence/annotation_decisions.tsv.gz"):
    if r["step"] == "merge" and r["outcome"] != "accepted":
        for g in r["detail"].replace(";", " ").replace(",", " ").split():
            if g.startswith("MtrunA17_"):
                dec[g].append(r["detail"])

cds = {}
idx = collections.defaultdict(list)
for gid, g in r19.items():
    c = merge_iv([x for t in g["txs"].values() for x in t["cds"]])
    if c:
        cds[gid] = c
        idx[(g["chr"], g["strand"])].append((c[0][0], c[-1][1], gid))
for k in idx:
    idx[k].sort()
starts = {k: [x[0] for x in v] for k, v in idx.items()}
MAXL = max(b - a for v in idx.values() for a, b, _ in v)
groups = {}
for m in rs["mrna"].values():
    k = (m["chr"], m["strand"])
    v = idx.get(k, [])
    i = bisect.bisect_left(starts.get(k, []), m["cds"][0][0] - MAXL)
    hit = []
    while i < len(v) and v[i][0] <= m["cds"][-1][1]:
        a, b, gid = v[i]
        if b >= m["cds"][0][0]:
            fr = ovl(cds[gid], m["cds"]) / ilen(cds[gid])
            if fr >= 0.3:
                hit.append(gid)
        i += 1
    if len(hit) >= 2:
        key = tuple(sorted(hit))
        groups.setdefault(key, []).append(m)
rows = []
for key, ms in groups.items():
    already = len({merged_group.get(g) for g in key}) == 1 and merged_group.get(key[0]) is not None
    partly = any(g in merged_group for g in key)
    sets = [corr.get(g, set()) for g in key]
    mt4_common = bool(set.intersection(*sets)) if all(sets) else False
    mt4_sep = len([s for s in sets if s]) >= 2 and not any(sets[i] & sets[j] for i in range(len(sets)) for j in range(i + 1, len(sets)) if sets[i] and sets[j])
    fates = [idmap.get(g, {}).get("fate", "")[:40] for g in key]
    v6rel = [v2v6.get(g, {}).get("v6_relations", v2v6.get(g, {}).get("relation", "")) for g in key]
    rows.append(dict(r19_genes=";".join(key), n=len(key), refseq=",".join(sorted({m.get("protein_id", "") for m in ms})),
                     refseq_product=ms[0]["product"], merged_in_v5c=already, partly_merged=partly and not already,
                     mt4_common=mt4_common, mt4_separate=mt4_sep, mt4=" | ".join(",".join(sorted(s)) for s in sets),
                     fates=" | ".join(fates), v6=" | ".join(v6rel), rejected=" || ".join(sorted({d for g in key for d in dec.get(g, [])}))[:300]))
write_tsv(OUT + "/d1_missed.tsv", rows)
c = collections.Counter((r["merged_in_v5c"], r["partly_merged"], r["mt4_common"], r["mt4_separate"]) for r in rows)
print("RefSeq mRNAs spanning >=2 r1.9 genes: groups", len(rows))
for k, v in sorted(c.items(), key=str):
    print(v, "merged=%s partly=%s mt4_common=%s mt4_separate=%s" % k)
nm = [r for r in rows if not r["merged_in_v5c"] and not r["partly_merged"] and r["mt4_common"]]
print("NOT merged, RefSeq and Mt4.0 both span:", len(nm))
print("  their v5c fates:", collections.Counter(r["fates"] for r in nm).most_common(8))
print("  with a logged merge rejection:", sum(1 for r in nm if r["rejected"]))
