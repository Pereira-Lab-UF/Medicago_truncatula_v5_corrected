#!/usr/bin/env python3
"""Group EviAnn transcripts into genes, pick a representative transcript and collect the evidence
used to classify each gene model.

Genes are re-derived from EviAnn's own gene grouping: transcripts of one EviAnn gene whose CDS do not
overlap are split into separate genes (suffix .a, .b ...), as EviAnn groups by exon overlap and so
joins neighbouring genes through UTRs or read-through transcripts.

Representative transcript: the one whose protein is identical to the overlapping v5 protein (so the v5
label applies to it); otherwise the longest transcript with transcript evidence; otherwise the longest.

Relation to v5 (CDS overlap with lifted v5 protein-coding genes, same strand; a v5 gene counts when
>=30 % of its CDS or of the transcript CDS is shared):
  same      representative protein identical to that v5 gene's protein
  modified  one v5 gene, protein differs
  merged    the representative transcript spans >=2 v5 genes
  new       no v5 protein-coding gene

Evidence for the representative protein comes from the v5 work directory when the protein is
identical to a v5 protein, otherwise from the v6 work directory.

Usage: T4_gene_evidence.py <v6_work> <v5_work> <out gene_evidence.tsv>
"""
import collections
import csv
import gzip
import os
import sys

W6, W5, OUT = sys.argv[1:4]
csv.field_size_limit(10 ** 9)

TE_PFAM = {"RVT_1", "RVT_2", "RVT_3", "zf-RVT", "Retrotran_gag_2", "Retrotran_gag_3", "Retrotrans_gag", "MULE", "Pol_BBD",
           "SH3_retrovirus", "RVP_2", "RT_RNaseH", "RT_RNaseH_2", "Transposase_21", "Transposase_23", "Transposase_24",
           "Transposase_28", "gag_pre-integrs", "rve", "Integrase_H2C2", "hAT-like_RNase-H", "Ty3_capsid", "gag-asp_proteas",
           "Plant_tran", "Transposase_mut", "DBD_Tnp_Mut", "Retrotransp-rel", "UBN2", "UBN2_2", "UBN2_3", "DUF4216", "DUF4218",
           "Transpos_assoc", "Helitron_like_N", "Tnp_P_element", "DDE_Tnp_1", "DDE_Tnp_1_7", "Transposase_1", "HTH_Tnp_Tc5",
           "PEG10_N-capsid", "Dimer_Tnp_hAT", "DDE_Tnp_4", "Retrotran_gag_3", "RNase_H2-Ydr279", "Exo_endo_phos_2"}


def rtsv(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def segs(s):
    return [tuple(map(int, x.split("-"))) for x in s.split(",") if x]


def best_hits(path, n=1):
    out = collections.defaultdict(list)
    if not os.path.exists(path):
        return out
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(out[f[0]]) >= n:
            continue
        out[f[0]].append(dict(sid=f[1], pid=float(f[2]), qcov=(int(f[7]) - int(f[6]) + 1) / int(f[12]),
                              scov=(int(f[9]) - int(f[8]) + 1) / int(f[13]), bits=float(f[11]), slen=int(f[13]),
                              s_from=int(f[8]), s_to=int(f[9]), title=f[14]))
    return out


ev = {}
for kind, n in (("sprot", 10), ("ath", 5), ("ncbi", 3), ("v5", 5)):
    ev[kind] = best_hits(os.path.join(W5, f"hits_{kind}.tsv"), n)
    for k, v in best_hits(os.path.join(W6, f"hits_{kind}.tsv"), n).items():
        ev[kind][k] = v
pfam = collections.defaultdict(list)
for wd in (W5, W6):
    for r in (rtsv(os.path.join(wd, "pfam_domains.tsv")) if os.path.exists(os.path.join(wd, "pfam_domains.tsv")) else []):
        pfam[r["gene_id"]].append(r["pfam_name"])

tx = {r["tx_id"]: r for r in rtsv(os.path.join(W6, "eviann_tx.tsv"))}
rel = {r["tx_id"]: r for r in rtsv(os.path.join(W6, "tx_v5.tsv"))}
ident = {r["prot_key"]: r["v5_genes"].split(",") for r in rtsv(os.path.join(W6, "v5_identical.tsv"))}
braker = collections.defaultdict(list)
for r in rtsv(os.path.join(W6, "braker.tsv")):
    if int(r["cds_len"]) > 3:
        braker[(r["chr"], r["strand"])].append((segs(r["cds"]), r["gene_id"], r["tx_id"]))


def ov_list(t):
    out = []
    for x in rel[t]["v5_overlaps"].split(","):
        if x:
            g, a, b = x.split(":")
            out.append((g, float(a), float(b)))
    return out


def overlaps(a, b):
    i = j = 0
    while i < len(a) and j < len(b):
        if min(a[i][1], b[j][1]) >= max(a[i][0], b[j][0]):
            return True
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return False


# ---------------------------------------------------------------- split EviAnn genes into CDS clusters
def full_len(key, q=0.7, sc=0.7):
    """Best Swiss-Prot / Arabidopsis alignment of a protein: (qcov, scov) of the best qualifying hit."""
    best = (0.0, 0.0)
    for kind in ("sprot", "ath", "ncbi"):
        for h in ev[kind].get(key, [])[:1]:
            if h["pid"] >= 40 and (kind != "ncbi" or h["pid"] < 95) and min(h["qcov"], h["scov"]) > min(best):
                best = (h["qcov"], h["scov"])  # RefSeq: paralogs only (an identical RefSeq model is rule 3)
    return best


def complementary(parts):
    """v5 parts whose Swiss-Prot / Arabidopsis / RefSeq hits fall on the same protein in (nearly)
    non-overlapping ranges: halves of one split gene."""
    rng = {}
    for p in parts:
        for kind in ("sprot", "ath", "ncbi"):
            for h in ev[kind].get(p, []):
                if h["pid"] >= 30:
                    rng.setdefault(h["sid"], {}).setdefault(p, (h["s_from"], h["s_to"]))
    for sid, d in rng.items():
        if len(d) < 2:
            continue
        iv = sorted(d.values())
        if all(min(a[1], b[1]) - max(a[0], b[0]) < 0.2 * min(a[1] - a[0], b[1] - b[0]) for a, b in zip(iv, iv[1:])):
            return True
    return False


def v5_key(t):
    k = tx[t]["prot_key"]
    return ident[k][0] if k in ident else k


def cluster(ts):
    groups = []
    for t in sorted(ts, key=lambda t: -int(tx[t]["cds_len"])):
        c = sorted(segs(tx[t]["cds"]))
        hit = [i for i, grp in enumerate(groups) if any(overlaps(c, sorted(segs(tx[u]["cds"]))) for u in grp)]
        if not hit:
            groups.append([t])
        else:
            groups[hit[0]].append(t)
            for i in sorted(hit[1:], reverse=True):  # a transcript bridging groups joins them
                groups[hit[0]].extend(groups.pop(i))
    return sorted(groups, key=lambda grp: min(int(tx[u]["start"]) for u in grp))


# Transcripts whose CDS spans >=2 v5 genes are either a fix of a v5 split gene (the joined protein
# aligns end-to-end to a known protein while none of the v5 parts does) or a read-through/chimera.
by_gene = collections.defaultdict(list)
for t, r in tx.items():
    by_gene[r["gene_id"]].append(t)
clusters, fusion_note = [], {}
for g, ts in by_gene.items():
    if tx[ts[0]]["biotype"] != "protein_coding":
        clusters.append((g, g, ts, ""))
        continue
    fused = {t: [x[0] for x in ov_list(t) if x[1] >= 0.3] for t in ts}
    fused = {t: v for t, v in fused.items() if len(v) >= 2}
    good = []
    for t, parts in fused.items():
        k = v5_key(t)
        q, sc = full_len(k)
        part_cov = max(min(full_len(p, 0, 0)) for p in parts)
        if q >= 0.7 and sc >= 0.7 and part_cov < 0.8 and sc >= part_cov + 0.15:
            good.append(t)  # joined protein aligns end-to-end to a known protein, the v5 parts do not
        elif complementary(parts):
            good.append(t)  # the v5 parts align to different, adjacent regions of the same protein
        elif any(h["pid"] >= 95 and h["qcov"] >= 0.9 and h["scov"] >= 0.9 for h in ev["ncbi"].get(k, [])):
            good.append(t)  # NCBI RefSeq independently models the joined protein
    rt = [t for t in fused if t not in good]
    keep = [t for t in ts if t not in rt]
    groups = cluster(keep) if keep else []
    tag = "abcdefghijklmnopqrstuvwxyz"
    names = [g] if len(groups) == 1 else [f"{g}.{tag[i]}" for i in range(len(groups))]
    for nm, grp in zip(names, groups):
        note = ""
        if any(t in good for t in grp):
            note = "split-fix"
        clusters.append((nm, g, grp, note))
    if rt:
        clusters.append((f"{g}.rt", g, rt, "readthrough"))


def hit_txt(h):
    return f"{h['sid']}|{h['title'][:90]}|{h['pid']:.0f}|{h['qcov']:.2f}|{h['scov']:.2f}" if h else ""


cols = ["gene_id", "eviann_gene_id", "biotype", "chr", "strand", "start", "end", "n_tx", "tx_ids", "tx_support", "evidence_types",
        "evidence_protein", "rep_tx", "rep_prot_key", "rep_aa", "rep_cds", "evidence_key", "rep_v5_identical", "relation", "v5_genes",
        "v5_overlaps_rep", "sprot", "sprot_hits", "ath", "ncbi", "v5_best", "pfam", "te_domain", "braker_genes", "braker_tx"]
rows = []
for gid, eg, ts, cnote in clusters:
    rs = [tx[t] for t in ts]
    bio = rs[0]["biotype"]
    evs = sorted({r["evidence"] for r in rs})
    support = "yes" if set(evs) & {"complete", "transcript_only"} or bio == "lncRNA" else "no"
    o = dict(gene_id=gid, eviann_gene_id=eg, biotype=bio, chr=rs[0]["chr"], strand=rs[0]["strand"],
             start=min(int(r["start"]) for r in rs), end=max(int(r["end"]) for r in rs), n_tx=len(ts), tx_ids=",".join(ts),
             tx_support=support, evidence_types=",".join(evs))
    if bio != "protein_coding":
        o.update(rep_tx=ts[0], relation="lncRNA", v5_genes=";".join(x[0] for x in ov_list(ts[0])))
        rows.append(o)
        continue
    main = {}
    for t in ts:
        for g, a, b in ov_list(t):
            if a >= 0.3 or b >= 0.3:
                main[g] = max(main.get(g, 0), a)
    same = [(t, g) for t in ts for g in rel[t]["v5_identical_here"].split(",") if g]
    if cnote == "split-fix":  # the joined transcript is the representative
        same = []
    if same:
        rep, rep_v5 = max(same, key=lambda x: (main.get(x[1], 0), int(tx[x[0]]["aa_len"])))
    else:
        rep_v5 = ""
        cand = [t for t in ts if tx[t]["evidence"] in ("complete", "transcript_only")] or ts
        if cnote == "split-fix":
            cand = [t for t in ts if len([x for x in ov_list(t) if x[1] >= 0.3]) >= 2] or cand
        rep = max(cand, key=lambda t: int(tx[t]["aa_len"]))
    rr = tx[rep]
    rep_main = [(g, a, b) for g, a, b in ov_list(rep) if a >= 0.3 or b >= 0.3]
    if cnote == "readthrough":
        relation = "readthrough"
    elif rep_v5:
        relation = "same"
    elif cnote == "split-fix":
        relation = "merged (v5 split fixed)"
    elif len([x for x in rep_main if x[1] >= 0.3]) >= 2:
        relation = "merged"
    elif main:
        relation = "modified"
    else:
        relation = "new"
    key = rep_v5 if rep_v5 else rr["prot_key"]
    if not rep_v5 and rr["prot_key"] in ident:  # identical to a v5 protein of another locus (paralog copy)
        key = ident[rr["prot_key"]][0]
    sp = ev["sprot"].get(key, [])
    doms = pfam.get(key, [])
    bh = []
    cds = sorted(segs(rr["cds"]))
    for c, bg, bt in braker.get((rr["chr"], rr["strand"]), []):
        if c and c[0][0] <= cds[-1][1] and c[-1][1] >= cds[0][0] and overlaps(cds, c):
            bh.append((bg, bt))
    o.update(rep_tx=rep, rep_prot_key=rr["prot_key"], rep_aa=rr["aa_len"], rep_cds=rr["cds"], evidence_key=key,
             evidence_protein=rr["evidence_protein"].split(":")[0], rep_v5_identical=rep_v5, relation=relation,
             v5_genes=";".join(sorted(main, key=lambda g: -main[g])),
             v5_overlaps_rep=",".join(f"{g}:{a:.2f}:{b:.2f}" for g, a, b in ov_list(rep)),
             sprot=hit_txt(sp[0]) if sp else "", sprot_hits=" ; ".join(hit_txt(h) for h in sp[1:5]),
             ath=hit_txt(ev["ath"].get(key, [None])[0]), ncbi=hit_txt(ev["ncbi"].get(key, [None])[0]),
             v5_best="" if rep_v5 else hit_txt(next((h for h in ev["v5"].get(rr["prot_key"], [])), None)),
             pfam=",".join(doms), te_domain="yes" if TE_PFAM & set(doms) else "no",
             braker_genes=",".join(sorted({b for b, _ in bh})), braker_tx=",".join(sorted({t for _, t in bh})))
    rows.append(o)

with open(OUT, "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
c = collections.Counter((r["biotype"], r.get("relation", ""), r["tx_support"]) for r in rows)
print(f"{len(by_gene)} EviAnn genes -> {len(rows)} genes after CDS-cluster split")
for k, v in sorted(c.items()):
    print(f"{v:7d}  {k}")
