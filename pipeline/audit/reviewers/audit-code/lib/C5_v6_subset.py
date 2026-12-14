#!/usr/bin/env python3
"""v5c step 5a: the v6 gene models to project onto v5c with Liftoff: every protein_coding, lncRNA and lncRNA_candidate
gene of the A17 T2T v6.0 set (all GFF3), with their transcripts, exons, CDS and UTRs.
Usage: C5_v6_subset.py <MtA17_T2T_v6.0.all.gff3.gz> <out.gff3>
Then (run_v5c.sh): liftoff -g out.gff3 -f types.txt (gene, ncRNA_gene) -polish <v5c genome> <v6 genome>
"""
import gzip
import sys
from urllib.parse import unquote

SRC, OUT = sys.argv[1:3]
KEEP = {"protein_coding", "lncRNA", "lncRNA_candidate"}
lines, genes, tx = [], set(), set()
for line in gzip.open(SRC, "rt"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    if f[2] in ("gene", "ncRNA_gene") and unquote(a.get("gene_class", "")) in KEEP:
        genes.add(a["ID"])
    lines.append((f, a))
with open(OUT, "w") as fo:
    fo.write("##gff-version 3\n")
    for f, a in lines:
        if f[2] in ("gene", "ncRNA_gene"):
            if a["ID"] in genes:
                fo.write("\t".join(f) + "\n")
        elif a.get("Parent") in genes:
            tx.add(a["ID"])
            fo.write("\t".join(f) + "\n")
    for f, a in lines:
        if f[2] in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR") and any(p in tx for p in a.get("Parent", "").split(",")):
            fo.write("\t".join(f) + "\n")
print(f"genes {len(genes)}, transcripts {len(tx)}")
