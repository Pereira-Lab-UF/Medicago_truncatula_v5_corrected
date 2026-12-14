import sys, collections, csv
sys.path.insert(0, ".")
from rv_lib import gff, attrs, tsv
D = sys.argv[1]
def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
def sub(a, b):
    """bases of a not in b"""
    res = []; b = merge(b)
    for s, e in merge(a):
        cur = s
        for x, y in b:
            if y < cur or x > e: continue
            if x > cur: res.append((cur, x - 1))
            cur = max(cur, y + 1)
        if cur <= e: res.append((cur, e))
    return res
L = lambda iv: sum(e - s + 1 for s, e in iv)
# r1.9 lifted CDS per gene
g2 = {}; t2g = {}; cds19 = collections.defaultdict(list)
for n, f, line in gff(D + "/v5c2/r19_on_v5c2.gff3"):
    a = attrs(f[8])
    if f[2] == "gene": g2[a["ID"]] = a.get("locus_tag", a["ID"])
    elif f[2] == "mRNA": t2g[a["ID"]] = g2[a["Parent"]]
    elif f[2] == "CDS" and a["Parent"] in t2g: cds19[t2g[a["Parent"]]].append((int(f[3]), int(f[4])))
# final
gene = {}; tg = {}; cdsF = collections.defaultdict(list); exF = collections.defaultdict(list)
for n, f, line in gff(D + "/v5c2/assembly/MtrunA17r5.0c2.gff3"):
    a = attrs(f[8])
    if f[2] in ("gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"): gene[a["ID"]] = (f[0], f[6], a)
    elif "Parent" in a and a["Parent"] in gene: tg[a["ID"]] = a["Parent"]
    elif f[2] == "CDS": cdsF[tg[a["Parent"]]].append((int(f[3]), int(f[4])))
    elif f[2] == "exon": exF[tg[a["Parent"]]].append((int(f[3]), int(f[4])))
idx = collections.defaultdict(list)
for g, (seq, st, a) in gene.items():
    for s, e in merge(exF[g]): idx[(seq, st)].append((s, e, g))
genes = {r["gene_id"]: r for r in tsv(D + "/v5c2/assembly/genes.tsv")}
out = []
for g, r in genes.items():
    if r["gene_source"] in ("r1.9", "new_from_v6"): continue
    pieces = r["merged_from"].split(";") if r["merged_from"] else [g]
    old = [x for p in pieces for x in cds19.get(p, [])]
    if not old: continue
    lost = sub(old, cdsF[g])
    lostn = L(lost)
    if lostn < 240: continue
    seq, st, a = gene[g]
    # covered by other genes' exons?
    other = [(s, e) for s, e, o in idx[(seq, st)] if o != g and any(s <= y and e >= x for x, y in lost)]
    still = L(sub(lost, other + cdsF[g]))
    out.append((lostn, still, g, r["gene_source"], L(merge(old)), L(merge(cdsF[g])), r["protein_length"], ";".join(str(len(x)) for x in []), r["merged_from"], r["description"][:40]))
out.sort(reverse=True)
print("replaced/merged genes that drop >= 240 bp of the r1.9 CDS of their pieces:", len(out))
print("lost_bp\tnot_in_any_gene\tgene\tsource\tr19_cds_bp\tnew_cds_bp(all isoforms)\taa\tpieces\tdesc")
for o in out[:45]: print(*o[:7], o[8], o[9], sep="\t")
