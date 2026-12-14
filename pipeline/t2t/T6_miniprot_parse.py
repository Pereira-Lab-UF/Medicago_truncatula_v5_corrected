#!/usr/bin/env python3
"""Parse miniprot --gff output (T5 pairs) and keep, for each pair, the best alignment on the gene's
own region, converted to genome coordinates.

Output columns: gene_id, purpose, template_source, template, template_len, identity, positive,
q_from, q_to, template_cov, frameshifts, stops, has_stop_codon, chr, strand, start, end, cds,
rep_cds_overlap (fraction of the representative CDS covered by the alignment's CDS, same strand),
disablements_in_gene (frameshifts + in-frame stops in alignment CDS segments that overlap the
representative CDS)

Usage: T6_miniprot_parse.py <mp.gff> <pairs.tsv> <gene_evidence.tsv> <out.tsv>
"""
import collections
import csv
import sys

GFF, PAIRS, GE, OUT = sys.argv[1:5]
csv.field_size_limit(10 ** 9)

pairs = {(r["gene_id"], r["purpose"]): r for r in csv.DictReader(open(PAIRS), delimiter="\t")}
rep = {}
for r in csv.DictReader(open(GE), delimiter="\t"):
    if r.get("rep_cds"):
        rep[r["gene_id"]] = (r["strand"], [tuple(map(int, x.split("-"))) for x in r["rep_cds"].split(",")])


def attrs(col9):
    return dict(kv.split("=", 1) for kv in col9.strip().rstrip(";").split(";") if "=" in kv)


alns = {}
order = []
paf = None
for line in open(GFF):
    if line.startswith("##PAF"):
        f = line.rstrip("\n").split("\t")
        tags = dict((t.split(":", 2)[0], t.split(":", 2)[2]) for t in f[13:] if t.count(":") >= 2)
        paf = dict(q=f[1], qlen=int(f[2]), qs=int(f[3]), qe=int(f[4]), strand=f[5], t=f[6], AS=int(tags.get("AS", 0)),
                   fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)))
        continue
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = attrs(f[8])
    if f[2] == "mRNA":
        q_gene, q_purpose = paf["q"].split("|")[:2]
        t_gene, t_purpose, chr_, off = f[0].split("|")
        own = (q_gene, q_purpose) == (t_gene, t_purpose)
        alns[a["ID"]] = dict(paf, own=own, gene=q_gene, purpose=q_purpose, chr=chr_, off=int(off), identity=float(a.get("Identity", 0)),
                             positive=float(a.get("Positive", 0)), cds=[], dis=[], stop=False)
    elif f[2] == "CDS" and a.get("Parent") in alns:
        alns[a["Parent"]]["cds"].append((int(f[3]), int(f[4])))
        alns[a["Parent"]]["dis"].append((int(f[3]), int(f[4]), int(a.get("Frameshift", 0)) + int(a.get("StopCodon", 0))))
    elif f[2] == "stop_codon" and a.get("Parent") in alns:
        alns[a["Parent"]]["stop"] = True

def inter(a, b):
    n = 0
    for s1, e1 in a:
        for s2, e2 in b:
            n += max(0, min(e1, e2) - max(s1, s2) + 1)
    return n


# best alignment on the gene's own region, preferring alignments that overlap the gene's own CDS
# (a neighbouring paralog in the flank can score higher)
best = {}
for x in alns.values():
    if not x["own"]:
        continue
    x["gcds"] = sorted((s + x["off"] - 1, e + x["off"] - 1) for s, e in x["cds"])
    x["ov"], x["dis_in"] = None, ""
    if x["gene"] in rep:
        st, rc = rep[x["gene"]]
        x["ov"] = inter(x["gcds"], rc) / sum(e - s + 1 for s, e in rc) if st == x["strand"] else 0.0
        lo, hi = rc[0][0], rc[-1][1]
        x["dis_in"] = sum(n for s_, e_, n in x["dis"] if s_ + x["off"] - 1 <= hi and e_ + x["off"] - 1 >= lo)
    k = (x["gene"], x["purpose"])
    rank = ((x["ov"] or 0) > 0, x["AS"])
    if k not in best or rank > best[k][0]:
        best[k] = (rank, x)
best = {k: v[1] for k, v in best.items()}


cols = ["gene_id", "purpose", "template_source", "template", "template_len", "identity", "positive", "q_from", "q_to",
        "template_cov", "frameshifts", "stops", "has_stop_codon", "chr", "strand", "start", "end", "cds", "rep_cds_overlap",
        "disablements_in_gene"]
with open(OUT, "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for k, p in pairs.items():
        x = best.get(k)
        if not x:
            fo.write("\t".join([p["gene_id"], p["purpose"], p["template_source"], p["template"], p["template_len"]] + [""] * (len(cols) - 5)) + "\n")
            continue
        cds = x["gcds"]
        ov = "" if x["ov"] is None else f"{x['ov']:.2f}"
        fo.write("\t".join(str(v) for v in [
            p["gene_id"], p["purpose"], p["template_source"], p["template"], x["qlen"], x["identity"], x["positive"],
            x["qs"] + 1, x["qe"], f"{(x['qe'] - x['qs']) / x['qlen']:.3f}", x["fs"], x["st"], "yes" if x["stop"] else "no",
            x["chr"], x["strand"], cds[0][0] if cds else "", cds[-1][1] if cds else "",
            ",".join(f"{s}-{e}" for s, e in cds), ov, x["dis_in"]]) + "\n")
print(f"{len(alns)} alignments, {len(best)} pairs with an alignment on their own region -> {OUT}")
