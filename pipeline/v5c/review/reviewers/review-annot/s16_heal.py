import sys, collections
sys.path.insert(0, ".")
from rv_lib import fasta, gff, attrs, xlate, revcomp, tsv
D = sys.argv[1]
G = fasta(D + "/v5c2/MtrunA17r5.0c2.genome.fa")
genes = {r["gene_id"]: r for r in tsv(D + "/v5c2/assembly/genes.tsv")}
g2 = {}; t2g = {}; cds = collections.defaultdict(list); loc = {}
for n, f, line in gff(D + "/v5c2/r19_on_v5c2.gff3"):
    a = attrs(f[8])
    if f[2] == "gene": g2[a["ID"]] = a.get("locus_tag", a["ID"]); loc[g2[a["ID"]]] = (f[0], f[6])
    elif f[2] == "mRNA": t2g[a["ID"]] = g2[a["Parent"]]
    elif f[2] == "CDS" and a["Parent"] in t2g: cds[t2g[a["Parent"]]].append((int(f[3]), int(f[4])))
idx = collections.defaultdict(list)
for g, c in cds.items():
    c.sort(); idx[loc[g]].append((c[0][0], c[-1][1], g))
for k in idx: idx[k].sort()
def orf(seq, segs, st):
    nt = "".join(G[seq][a - 1:b] for a, b in sorted(segs)).upper()
    if st == "-": nt = revcomp(nt)
    p = xlate(nt)
    return len(nt) % 3 == 0 and "*" not in p[:-1] and p.endswith("*") and nt.startswith("ATG"), len(p) - 1
ps = [l.split("\t")[0] for l in open("s11_pseudo.tsv")][1:]
out = []
for g in ps:
    seq, st = loc[g]; c = cds[g]; v = idx[(seq, st)]
    i = next(k for k, x in enumerate(v) if x[2] == g)
    for j in (i - 1, i + 1):
        if j < 0 or j >= len(v): continue
        n = v[j][2]; cn = cds[n]
        left, right = (c, cn) if c[0][0] < cn[0][0] else (cn, c)
        gap = right[0][0] - left[-1][1] - 1
        if gap < 0 or gap > 3000: continue
        variants = {"run-through (one exon across the junction)": left[:-1] + [(left[-1][0], right[0][1])] + right[1:], "CDS segments concatenated (intron kept)": left + right}
        # also allow dropping the upstream stop codon / shifting junction by up to 2 bases for the concatenation
        for name, segs in variants.items():
            ok, aa = orf(seq, segs, st)
            if ok:
                out.append((g, n, gap, name, aa, len(xlate("".join(G[seq][a - 1:b] for a, b in c))) , genes.get(n, {}).get("gene_class", "merged/absent"), genes.get(n, {}).get("protein_length", ""),
                            genes[g]["curated_name"], genes[g]["description"][:40], genes.get(n, {}).get("description", "")[:40]))
                break
print("disrupted pseudogenes whose CDS joins the CDS of the adjacent r1.9 gene into one complete ORF on the corrected genome:", len({o[0] for o in out}))
for o in out: print(*o, sep="\t")
