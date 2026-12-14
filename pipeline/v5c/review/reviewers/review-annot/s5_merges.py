#!/usr/bin/env python3
"""merged genes: lengths, containment of pieces, piece-piece similarity, internal repeats, audit verdicts"""
import sys, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from rv_lib import fasta, tsv
D = sys.argv[1]; R = D + "/v5c2/review/review-annot"
REPO = "/home/user/Medicago_truncatula_v5_fix_gene_description"
genes = {r["gene_id"]: r for r in tsv(D + "/v5c2/assembly/genes.tsv")}
M = fasta(R + "/blast/merged.faa")
P = {}
for k, v in fasta(R + "/blast/pieces.faa").items():
    p, g = k.split("|"); P[(g, p)] = v
p5 = fasta(R + "/r19_v5.faa")
def cov(iv, L):
    iv = sorted(iv); t = 0; cur = None
    for a, b in iv:
        if cur is None: cur = [a, b]
        elif a <= cur[1] + 1: cur[1] = max(cur[1], b)
        else: t += cur[1] - cur[0] + 1; cur = [a, b]
    if cur: t += cur[1] - cur[0] + 1
    return t / L if L else 0
def ovl(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)
# piece -> merged
pm = collections.defaultdict(list)
for l in open(R + "/blast/pieces_vs_merged.tsv"):
    q, s, pid, ln, ql, sl, qs, qe, ss, se, ev, bs, nid = l.split("\t")
    p, g = q.split("|")
    if s == g: pm[(g, p)].append((float(pid), int(qs), int(qe), int(ss), int(se), int(nid), float(bs)))
pp = collections.defaultdict(list)
for l in open(R + "/blast/pieces_vs_pieces.tsv"):
    q, s, pid, ln, ql, sl, qs, qe, ss, se, ev, bs, nid = l.split("\t")
    p, g = q.split("|"); p2, g2 = s.split("|")
    if g == g2 and p != p2: pp[(g, p, p2)].append((float(pid), int(qs), int(qe), int(ss), int(se), int(nid), float(bs)))
mm = collections.defaultdict(list)
for l in open(R + "/blast/merged_vs_merged.tsv"):
    q, s, pid, ln, ql, sl, qs, qe, ss, se, ev, bs, nid = l.split("\t")
    if q == s:
        qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
        if ovl((qs, qe), (ss, se)) < 0.2 * min(qe - qs + 1, se - ss + 1) and qs < ss:
            mm[q].append((float(pid), qs, qe, ss, se, int(nid)))
MREV = {r["pieces"]: r for r in tsv(REPO + "/pipeline/v5c/data/merge_review.tsv")}
out = []
for g, seq in M.items():
    r = genes[g]
    pieces = r["merged_from"].split(";")
    lens = [len(p5.get(p, "")) for p in pieces]
    L = len(seq)
    rowf = []
    if L <= max(lens): rowf.append("merged_not_longer_than_longest_piece")
    if L < 0.8 * sum(lens): rowf.append(f"merged<0.8*sum(pieces)")
    if L > 1.5 * sum(lens) and L - sum(lens) > 100: rowf.append("merged>1.5*sum(pieces)")
    # containment
    reg = {}
    pc = []
    for p, pl in zip(pieces, lens):
        h = [x for x in pm.get((g, p), []) if x[0] >= 80]
        c = cov([(x[1], x[2]) for x in h], pl)
        pc.append(round(c, 2))
        reg[p] = [(x[3], x[4]) for x in h]
        if pl and c < 0.5: rowf.append(f"piece_{p}_not_contained(cov={c:.2f},len={pl})")
    # same region of the merged protein used by two pieces
    for i in range(len(pieces)):
        for j in range(i + 1, len(pieces)):
            a, b = reg[pieces[i]], reg[pieces[j]]
            o = sum(ovl(x, y) for x in a for y in b)
            sm = min(lens[i], lens[j])
            if sm and o > 0.3 * sm: rowf.append(f"pieces_{i}_{j}_map_to_same_region({o}aa)")
    # piece vs piece
    best_pp = (0, 0, "")
    for i in range(len(pieces)):
        for j in range(len(pieces)):
            if i == j: continue
            h = pp.get((g, pieces[i], pieces[j]), [])
            if not h: continue
            c = cov([(x[1], x[2]) for x in h], lens[i])
            ident = sum(x[5] for x in h) / max(1, sum(x[2] - x[1] + 1 for x in h))
            if lens[i] <= lens[j] and c > best_pp[0]: best_pp = (round(c, 2), round(ident, 2), f"{pieces[i]}({lens[i]})~{pieces[j]}({lens[j]})")
    if best_pp[0] >= 0.5: rowf.append(f"pieces_similar(cov_shorter={best_pp[0]},id={best_pp[1]})")
    # internal repeat
    h = mm.get(g, [])
    rep_cov = cov([(x[1], x[2]) for x in h] + [(x[3], x[4]) for x in h], L)
    rep_id = max([x[0] for x in h] or [0])
    if rep_cov >= 0.6: rowf.append(f"internal_repeat(cov={rep_cov:.2f},maxid={rep_id:.0f})")
    key = ";".join(sorted(pieces))
    rev = MREV.get(key)
    # audit groups sharing >= 2 pieces with this merge
    related = []
    for k, v in MREV.items():
        ks = set(k.split(";"))
        if k != key and len(ks & set(pieces)) >= 2:
            related.append(f"{k}:{v['audit_verdict'] or '-'}/{v['manual_verdict'] or '-'}/{v['evidence_tier'][:2]}")
    out.append(dict(gene=g, source=r["gene_source"], n_pieces=len(pieces), merged_aa=L, piece_aa=";".join(map(str, lens)), piece_cov=";".join(map(str, pc)),
                    pp_cov=best_pp[0], pp_id=best_pp[1], pp_pair=best_pp[2], rep_cov=round(rep_cov, 2), rep_id=rep_id,
                    audit=(rev["audit_verdict"] or "-") if rev else "NA", manual=(rev["manual_verdict"] or "-") if rev else "NA",
                    tier=rev["evidence_tier"][:3] if rev else "NA", related=" | ".join(related), merge_support=r["merge_support"][:60],
                    change=r["change"][:60], desc=r["description"][:60], flags=" | ".join(rowf), pieces=";".join(pieces)))
import csv
with open(R + "/s5_merges.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(out)
c = collections.Counter()
for o in out:
    for f in o["flags"].split(" | "):
        if f: c[f.split("(")[0].split("_MtrunA")[0].rstrip("0123456789_")] += 1
    c[("audit", o["audit"], o["manual"], o["tier"])] += 1
    if o["related"]: c["has related audit group"] += 1
for k, v in sorted(c.items(), key=str): print(v, k)
print("flagged merges:", sum(1 for o in out if o["flags"]), "of", len(out))
