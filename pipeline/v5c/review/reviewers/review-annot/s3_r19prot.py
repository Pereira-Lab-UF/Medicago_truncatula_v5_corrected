#!/usr/bin/env python3
"""my own r1.9 proteins from the published genome + r1.9 gene/CDS coordinates (v5)"""
import sys, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from rv_lib import fasta, attrs, gff, revcomp, xlate
D, OUT = sys.argv[1], sys.argv[2]
REPO = "/home/user/Medicago_truncatula_v5_fix_gene_description"
G = fasta(D + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta")
gene, tx, cds, exon = {}, {}, collections.defaultdict(list), collections.defaultdict(list)
for n, f, line in gff(REPO + "/results/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz"):
    a = attrs(f[8])
    if f[2] == "gene":
        gene[a["ID"]] = (a.get("locus_tag", a["ID"]), f[0], int(f[3]), int(f[4]), f[6])
    elif f[2] in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA"):
        tx[a["ID"]] = (gene[a["Parent"]][0], f[2], f[0], int(f[3]), int(f[4]), f[6])
    elif f[2] == "CDS":
        cds[a["Parent"]].append((int(f[3]), int(f[4])))
    elif f[2] == "exon":
        exon[a["Parent"]].append((int(f[3]), int(f[4])))
ntx = collections.Counter(v[0] for v in tx.values())
print("genes", len(gene), "tx", len(tx), "genes with >1 tx", sum(v > 1 for v in ntx.values()))
with open(OUT + ".faa", "w") as fo, open(OUT + ".tsv", "w") as ft:
    ft.write("gene_id\ttx\ttype\tseq\tstart\tend\tstrand\tcds\texons\taa\tstatus\n")
    for t, (gid, typ, seq, s, e, st) in tx.items():
        c = sorted(cds.get(t, []))
        ex = sorted(exon.get(t, [])) or [(s, e)]
        p, status = "", ""
        if c:
            nt = "".join(G[seq][a - 1:b] for a, b in c).upper()
            if st == "-": nt = revcomp(nt)
            p = xlate(nt)
            fl = []
            if len(nt) % 3: fl.append("len%3")
            if "*" in p[:-1]: fl.append("internal_stop")
            if not nt.startswith("ATG"): fl.append("no_ATG")
            if not p.endswith("*"): fl.append("no_stop")
            status = ",".join(fl) or "ok"
            p = p.rstrip("*")
            fo.write(f">{gid}\n{p}\n")
        ft.write("\t".join(map(str, [gid, t, typ, seq, s, e, st, ",".join(f"{a}-{b}" for a, b in c), ",".join(f"{a}-{b}" for a, b in ex), len(p), status])) + "\n")
