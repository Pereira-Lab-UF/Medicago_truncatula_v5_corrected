import sys, collections, gzip
sys.path.insert(0, ".")
from rv_lib import tsv, fasta
D = sys.argv[1]
genes = {r["gene_id"]: r for r in tsv(D + "/v5c2/assembly/genes.tsv")}
ps = [l.split("\t")[0] for l in open("s11_pseudo.tsv")][1:]
G = fasta(D + "/v5c2/MtrunA17r5.0c2.genome.fa")
RSP = fasta("blast/refseq.faa")
p5 = fasta("r19_v5.faa")
V6P = fasta("/home/user/Medicago_truncatula_v5_fix_gene_description/results/t2t/MtA17_T2T_v6.0.proteins.faa.gz")
v6by = collections.defaultdict(list)
for k in V6P: v6by[k.rsplit(".", 1)[0]].append(k)
ov = collections.defaultdict(set)
for r in tsv("r19_refseq_overlap.tsv"):
    if r["prot"]: ov[r["gene_id"]].add(r["prot"])
FL = 5000
with open("mp/regions.fa", "w") as fr, open("mp/templates.faa", "w") as ft, open("mp/regions.tsv", "w") as fo:
    for g in ps:
        r = genes[g]; s, e = int(r["start"]), int(r["end"]); seq = r["chr"]
        off = max(0, s - 1 - FL); end = min(len(G[seq]), e + FL)
        fr.write(f">{g}\n{G[seq][off:end]}\n"); fo.write(f"{g}\t{seq}\t{off}\t{end}\t{r['strand']}\t{s}\t{e}\n")
        if p5.get(g): ft.write(f">{g}|r19|{g}\n{p5[g]}\n")
        for x in sorted(ov.get(g, [])):
            if x in RSP: ft.write(f">{g}|refseq|{x}\n{RSP[x]}\n")
        for g6 in r["v6_gene_ids"].split(";"):
            for k in v6by.get(g6, []): ft.write(f">{g}|v6|{k}\n{V6P[k].rstrip('*.')}\n")
