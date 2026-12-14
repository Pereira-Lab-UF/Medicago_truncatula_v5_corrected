#!/usr/bin/env python3
"""Which of the three split-fix acceptance rules (T2T_METHODS s.2 / T4_gene_evidence.py) does each EviAnn merge satisfy?
Own re-implementation of the rules as documented and coded, on the project's own hit files, plus checks the project did
not make: is the RefSeq protein behind rule 3 (or a rule-1 'RefSeq paralog') encoded at this locus or elsewhere; is the
rule-2 subject a RefSeq protein; do the rule-2 ranges follow the genomic order of the pieces; how long are they.
Writes out/b6_rules.tsv"""
import collections, os, pickle, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *

OUT = A + "/out"
W5, W6 = S + "/work", S + "/t2t/work"


def best_hits(path, n):
    out = collections.defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(out[f[0]]) >= n:
            continue
        out[f[0]].append(dict(sid=f[1], pid=float(f[2]), qcov=(int(f[7]) - int(f[6]) + 1) / int(f[12]),
                              scov=(int(f[9]) - int(f[8]) + 1) / int(f[13]), s_from=int(f[8]), s_to=int(f[9]), slen=int(f[13])))
    return out


ev = {}
for kind, n in (("sprot", 10), ("ath", 5), ("ncbi", 3)):
    ev[kind] = best_hits(f"{W5}/hits_{kind}.tsv", n)
    for k, v in best_hits(f"{W6}/hits_{kind}.tsv", n).items():
        ev[kind][k] = v
print("hits loaded", flush=True)
tx = {r["tx_id"]: r for r in tsv(W6 + "/eviann_tx.tsv")}
rel = {r["tx_id"]: r for r in tsv(W6 + "/tx_v5.tsv")}
ident = {r["prot_key"]: r["v5_genes"].split(",") for r in tsv(W6 + "/v5_identical.tsv")}
v6tx = {r["transcript_id"]: r for r in tsv(S + "/t2t/out/v6_transcripts.tsv")}
rs = pickle.load(open(OUT + "/refseq_models.pkl", "rb"))
prot_loc = {}
for m in rs["mrna"].values():
    if m.get("protein_id"):
        prot_loc[m["protein_id"]] = m


def ov_list(t):
    out = []
    for x in rel[t]["v5_overlaps"].split(","):
        if x:
            g, a, b = x.split(":")
            out.append((g, float(a), float(b)))
    return out


def full_len(key):
    best, src = (0.0, 0.0), None
    for kind in ("sprot", "ath", "ncbi"):
        for h in ev[kind].get(key, [])[:1]:
            if h["pid"] >= 40 and (kind != "ncbi" or h["pid"] < 95) and min(h["qcov"], h["scov"]) > min(best):
                best, src = (h["qcov"], h["scov"]), (kind, h["sid"])
    return best, src


def complementary(parts, order):
    rng = {}
    for p in parts:
        for kind in ("sprot", "ath", "ncbi"):
            for h in ev[kind].get(p, []):
                if h["pid"] >= 30:
                    rng.setdefault((kind, h["sid"]), {}).setdefault(p, (h["s_from"], h["s_to"]))
    found = []
    for (kind, sid), d in rng.items():
        if len(d) < 2:
            continue
        iv = sorted(d.values())
        if all(min(a[1], b[1]) - max(a[0], b[0]) < 0.2 * min(a[1] - a[0], b[1] - b[0]) for a, b in zip(iv, iv[1:])):
            ps = [p for p in order if p in d]
            in_order = all(d[a][0] < d[b][0] for a, b in zip(ps, ps[1:]))
            minlen = min(b - a + 1 for a, b in d.values())
            found.append(dict(kind=kind, sid=sid, in_order=in_order, minlen=minlen, nparts=len(d)))
    return found


def at_locus(pid, ch, st, cds):
    m = prot_loc.get(pid)
    if not m:
        return "not in RefSeq GFF"
    if m["chr"] != ch or m["strand"] != st:
        return "elsewhere"
    return "here" if ovl(m["cds"], cds) > 0 else "elsewhere"


rows = []
for r in tsv(OUT + "/merges.tsv"):
    if r["kind"] != "eviann":
        continue
    t = r["eviann_src"]
    order = r["pieces"].split(";")
    parts = [g for g, a, b in ov_list(t) if a >= 0.3]
    k = tx[t]["prot_key"]
    key = ident[k][0] if k in ident else k
    (q, sc), src1 = full_len(key)
    part_cov = max(min(full_len(p)[0]) for p in parts) if parts else 0
    r1 = q >= 0.7 and sc >= 0.7 and part_cov < 0.8 and sc >= part_cov + 0.15
    comp = complementary(parts, order)
    r2 = bool(comp)
    mc = [tuple(map(int, x.split("-"))) for x in r["merged_cds_v5"].split(",")]
    r3hits = [h for h in ev["ncbi"].get(key, []) if h["pid"] >= 95 and h["qcov"] >= 0.9 and h["scov"] >= 0.9]
    r3 = bool(r3hits)
    r3loc = ";".join(sorted({at_locus(h["sid"], r["chr"], r["strand"], mc) for h in r3hits}))
    r1_ncbi = r1 and src1 and src1[0] == "ncbi"
    r1loc = at_locus(src1[1], r["chr"], r["strand"], mc) if r1_ncbi else ""
    comp_ncbi_only = r2 and all(c["kind"] == "ncbi" for c in comp)
    comp_ncbi_here = r2 and all(c["kind"] == "ncbi" and at_locus(c["sid"], r["chr"], r["strand"], mc) == "here" for c in comp)
    comp_any_in_order = r2 and any(c["in_order"] for c in comp)
    comp_best_minlen = max((c["minlen"] for c in comp), default=0)
    rules = "+".join(n for n, ok in (("R1", r1), ("R2", r2), ("R3", r3)) if ok) or "none"
    rows.append(dict(merge_id=r["merge_id"], eviann_tx=t, parts_in_rule=";".join(parts), parts_match_pieces=set(parts) == set(order),
                     rules=rules, r1=r1, r1_q=round(q, 2), r1_s=round(sc, 2), r1_src="|".join(src1) if src1 else "", r1_part_cov=round(part_cov, 2),
                     r1_via_refseq_paralog=bool(r1_ncbi), r1_refseq_locus=r1loc,
                     r2=r2, r2_n_subjects=len(comp), r2_only_refseq_subjects=comp_ncbi_only, r2_only_refseq_here=comp_ncbi_here,
                     r2_any_in_genomic_order=comp_any_in_order, r2_max_minrange=comp_best_minlen,
                     r3=r3, r3_refseq=";".join(h["sid"] for h in r3hits), r3_locus=r3loc))
write_tsv(OUT + "/b6_rules.tsv", rows)
print(collections.Counter(r["rules"] for r in rows).most_common())
print("R3 only, locus:", collections.Counter(r["r3_locus"] for r in rows if r["rules"] == "R3"))
print("R3 any, locus:", collections.Counter(r["r3_locus"] for r in rows if r["r3"]))
print("R2 only: only RefSeq subjects", sum(1 for r in rows if r["rules"] == "R2" and r["r2_only_refseq_subjects"]),
      "of which RefSeq at this locus", sum(1 for r in rows if r["rules"] == "R2" and r["r2_only_refseq_here"]),
      "; none in genomic order", sum(1 for r in rows if r["rules"] == "R2" and not r["r2_any_in_genomic_order"]))
print("R1 via RefSeq paralog:", collections.Counter(r["r1_refseq_locus"] for r in rows if r["r1_via_refseq_paralog"]))
print("parts used by rule != listed pieces:", sum(1 for r in rows if not r["parts_match_pieces"]))
