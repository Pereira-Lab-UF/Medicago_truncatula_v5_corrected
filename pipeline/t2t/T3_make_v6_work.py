#!/usr/bin/env python3
"""Build a work directory in the format read by 06_tf_classify.py and 07_integrate.py, for the
EviAnn proteins that are not identical to a v5 protein (gene_id = prot_key).

  genes.tsv              one row per protein; no published description. Carried over from the v5
                         gene whose CDS it overlaps most (>=50 % of that gene's CDS): Mt4.0 IDs, and
                         the curated LeGOO name when the v5 table supports it.
                         NCBI RefSeq fields come from the best DIAMOND hit to a RefSeq protein of the
                         same genome (>=95 % identity, >=80 % coverage both ways).
  iprscan_condensed.tsv  InterProScan (INRAE r87 run) of the closest v5 protein, copied only when the
                         protein is near-identical (>=95 % identity, >=90 % coverage both ways)
  ncbi_protein_gene.tsv  copied from the v5 work directory
Homology (hits_*.tsv) and Pfam (pfam_domains.tsv) files are produced by 02/03 in the same directory.

Usage: T3_make_v6_work.py <v6_work> <v5_work> <v5 final table> <ncbi feature_table.txt.gz>
"""
import collections
import csv
import gzip
import os
import shutil
import sys

W6, W5, TABLE, NCBI_FT = sys.argv[1:5]
csv.field_size_limit(10 ** 9)


def rtsv(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def best_hits(path):
    out = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] in out:
            continue
        qcov = (int(f[7]) - int(f[6]) + 1) / int(f[12])
        scov = (int(f[9]) - int(f[8]) + 1) / int(f[13])
        out[f[0]] = (f[1], float(f[2]), qcov, scov)
    return out


v5tab = {r["gene_id"]: r for r in rtsv(TABLE)}
v5genes = {r["gene_id"]: r for r in rtsv(os.path.join(W5, "genes.tsv"))}
tx = list(rtsv(os.path.join(W6, "eviann_tx.tsv")))
rel = {r["tx_id"]: r for r in rtsv(os.path.join(W6, "tx_v5.tsv"))}
seqs = set()
for line in open(os.path.join(W6, "proteins.faa")):
    if line.startswith(">"):
        seqs.add(line[1:].strip())

# NCBI gene symbol / description
ncbi_gene = {}
with gzip.open(NCBI_FT, "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[0] == "gene" and len(f) > 15:
            ncbi_gene[f[15]] = (f[14], f[13])
pgene = {}
for line in open(os.path.join(W5, "ncbi_protein_gene.tsv")):
    f = line.rstrip("\n").split("\t")
    pgene[f[0]] = f[1]

ncbi_best = best_hits(os.path.join(W6, "hits_ncbi.tsv"))
v5_best = best_hits(os.path.join(W6, "hits_v5.tsv"))

# representative transcript and best-overlapping v5 gene per protein
info = {}
for r in tx:
    k = r["prot_key"]
    if k not in seqs or k in info:
        continue
    ov = [x.split(":") for x in rel[r["tx_id"]]["v5_overlaps"].split(",") if x]
    ov = [(g, float(a), float(b)) for g, a, b in ov]
    info[k] = (r, ov)

cols = list(next(rtsv(os.path.join(W5, "genes.tsv"))).keys())
n_cur, n_ncbi, n_ipr = 0, 0, 0
ipr_rows = {r["gene_id"]: r for r in rtsv(os.path.join(W5, "iprscan_condensed.tsv"))}
ipr_out = []
with open(os.path.join(W6, "genes.tsv"), "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for k, (r, ov) in info.items():
        o = {c: "" for c in cols}
        o.update(gene_id=k, release="v6_eviann", biotype="protein_coding", chr=r["chr"], start=r["start"], end=r["end"],
                 strand=r["strand"], protein_length=r["aa_len"])
        main = [x for x in ov if x[1] >= 0.5]
        if main:
            g = max(main, key=lambda x: x[1] * x[2])[0]
            v = v5genes.get(g, {})
            o["mt4_gene_ids"] = "|".join(x for x in {m for x_ in main for m in v5genes.get(x_[0], {}).get("mt4_gene_ids", "").split("|")} if x)
            t = v5tab.get(g, {})
            if len(main) == 1 and v.get("curated_product") and "not supported" not in t.get("corrected_description", ""):
                for c in ("curated_name", "curated_product", "curated_pubmed"):
                    o[c] = v[c]
                n_cur += 1
        h = ncbi_best.get(k)
        if h and h[1] >= 95 and h[2] >= 0.8 and h[3] >= 0.8 and h[0] in pgene:
            gid = pgene[h[0]]
            sym, desc = ncbi_gene.get(gid, ("", ""))
            o.update(ncbi_geneid=gid, ncbi_symbol=sym, ncbi_description=desc)
            n_ncbi += 1
        h = v5_best.get(k)
        if h and h[1] >= 95 and h[2] >= 0.9 and h[3] >= 0.9 and h[0] in ipr_rows:
            x = dict(ipr_rows[h[0]])
            x["gene_id"] = k
            ipr_out.append(x)
            n_ipr += 1
        w.writerow(o)
with open(os.path.join(W6, "iprscan_condensed.tsv"), "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(next(iter(ipr_rows.values())).keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(ipr_out)
shutil.copy(os.path.join(W5, "ncbi_protein_gene.tsv"), os.path.join(W6, "ncbi_protein_gene.tsv"))
print(f"{len(info)} proteins; curated names carried {n_cur}; RefSeq match {n_ncbi}; InterProScan carried {n_ipr}")
