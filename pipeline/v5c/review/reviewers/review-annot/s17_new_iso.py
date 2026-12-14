import sys, collections, bisect
sys.path.insert(0, ".")
from rv_lib import fasta, gff, attrs, tsv
D = sys.argv[1]; REPO = "/home/user/Medicago_truncatula_v5_fix_gene_description"
genes = {r["gene_id"]: r for r in tsv(D + "/v5c2/assembly/genes.tsv")}
gene = {}; tx = {}; ex = collections.defaultdict(list); cds = collections.defaultdict(list); gtx = collections.defaultdict(list)
for n, f, line in gff(D + "/v5c2/assembly/MtrunA17r5.0c2.gff3"):
    a = attrs(f[8])
    if f[2] in ("gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"): gene[a["ID"]] = (f[0], f[6], int(f[3]), int(f[4]), a)
    elif f[2] in ("exon", "CDS"):
        (ex if f[2] == "exon" else cds)[a["Parent"]].append((int(f[3]), int(f[4])))
    elif "Parent" in a and a["Parent"] in gene and f[2] != "miRNA":
        tx[a["ID"]] = (a["Parent"], f[1], a); gtx[a["Parent"]].append(a["ID"])
def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out
def ov(a, b):
    return sum(max(0, min(x[1], y[1]) - max(x[0], y[0]) + 1) for x in a for y in b)
gex = {g: merge([x for t in gtx[g] for x in ex[t]]) for g in gene}
gcds = {g: merge([x for t in gtx[g] for x in cds[t]]) for g in gene}
idx = collections.defaultdict(list)
for g, (seq, st, s, e, a) in gene.items(): idx[(seq, st)].append((s, e, g))
for k in idx: idx[k].sort()
st_ = {k: [x[0] for x in v] for k, v in idx.items()}
LONG = max(e - s for v in idx.values() for s, e, g in v) + 1
def neigh(g):
    seq, st, s, e, a = gene[g]; v = idx[(seq, st)]
    i = bisect.bisect_left(st_[(seq, st)], s - LONG); out = []
    while i < len(v) and v[i][0] <= e:
        if v[i][1] >= s and v[i][2] != g: out.append(v[i][2])
        i += 1
    return out
L = lambda iv: sum(e - s + 1 for s, e in iv)
# ---- new genes
c = collections.Counter(); bad = []
for g, r in genes.items():
    if r["gene_source"] != "new_from_v6": continue
    c[("new", r["gene_class"])] += 1
    for o in neigh(g):
        x = ov(gex[g], gex[o])
        if not x: continue
        xc = ov(gcds[g] or gex[g], gcds[o]) if gcds[o] else 0
        big = not (x < 0.2 * L(gex[g]) and x < 0.2 * L(gex[o]) and not (gcds[g] and gcds[o] and ov(gcds[g], gcds[o])))
        c["new gene: exon overlap with another gene (same strand)"] += 1
        if xc: c["ERR new gene overlaps the CDS of another gene"] += 1; bad.append((g, o, x, xc, r["gene_class"], genes[o]["gene_class"]))
        elif big: c["ERR overlap exceeds the 20 % UTR allowance"] += 1; bad.append((g, o, x, xc, r["gene_class"], genes[o]["gene_class"]))
print(dict(c)); print(bad[:10])
# ---- IDs
OLD = {r["v6_gene_id"]: r["release1_gene_id"] for r in tsv(REPO + "/pipeline/v5c/data/release1_new_gene_ids.tsv")}
R1 = {r["gene_id"]: r for r in tsv(REPO + "/results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz")}
print("release-1 table genes:", len(R1), "of which MtrunA17c_ IDs:", sum(k.startswith("MtrunA17c_") for k in R1), "; release1_new_gene_ids rows:", len(OLD))
c = collections.Counter(); ex_ = collections.defaultdict(list)
newids = {g: r for g, r in genes.items() if r["gene_source"] == "new_from_v6"}
for g, r in newids.items():
    v6 = r["v6_gene_ids"]
    if not g.startswith("MtrunA17c_"): c["ERR new gene without MtrunA17c_ ID"] += 1
    tag = r["chr"].replace("MtrunA17", "")
    if not g.startswith(f"MtrunA17c_{tag}g"): c["ERR ID chromosome tag != sequence"] += 1; ex_["tag"].append((g, r["chr"]))
    if v6 in OLD:
        if OLD[v6] == g: c["release-1 ID kept"] += 1
        else: c["ERR release-1 gene got another ID"] += 1; ex_["other"].append((g, v6, OLD[v6]))
        if "not in release 1" in r["change"]: c["  flagged 'not in release 1' although in the release-1 list"] += 1; ex_["flag"].append((g, v6, OLD[v6]))
    else:
        c["new in release 2"] += 1
        if g in R1 or g in OLD.values(): c["ERR release-2-only gene reuses a release-1 ID"] += 1; ex_["reuse"].append((g, v6))
        if "not in release 1" not in r["change"]: c["ERR new-in-release-2 gene lacks the 'not in release 1' note"] += 1
    if g in R1:
        r1 = R1[g]
        k = [k for k in r1 if "v6" in k and "gene" in k]
        if k and r1[k[0]] != v6: c["ERR same ID, other v6 gene in the release-1 table"] += 1; ex_["r1v6"].append((g, v6, r1[k[0]]))
# release-1 new genes that disappeared
gone = [(v, k) for k, v in OLD.items() if v not in genes]
print(dict(c)); print({k: v[:6] for k, v in ex_.items()}); print("release-1 new genes absent from release 2:", len(gone), gone[:5])
# also r1.9-ID genes: did any release-1 MtrunA17c ID become something else
# ---- isoforms
c = collections.Counter(); exi = collections.defaultdict(list)
def frames(segs, strand):
    d = {}; acc = 0
    segs = sorted(segs) if strand == "+" else sorted(segs, reverse=True)
    for a, b in segs:
        rng = range(a, b + 1) if strand == "+" else range(b, a - 1, -1)
        for p in rng: d[p] = acc % 3; acc += 1
    return d
for g, r in genes.items():
    if r["gene_source"] != "r1.9" or int(r["n_transcripts"]) < 2: continue
    ts = gtx[g]; seq, st = gene[g][0], gene[g][1]
    f0 = frames(cds[ts[0]], st) if cds[ts[0]] else {}
    chains = collections.Counter()
    for t in ts:
        e = sorted(ex[t]); chains[(tuple((e[i][1], e[i + 1][0]) for i in range(len(e) - 1)), e[0][0], e[-1][1], tuple(sorted(cds[t])))] += 1
    if any(v > 1 for v in chains.values()): c["genes with duplicate transcripts"] += 1
    for t in ts[1:]:
        c["isoforms"] += 1
        if tx[t][1] != "v5c_v6model": c["ERR isoform not from v6"] += 1
        if not cds[t]: c["isoform without CDS"] += 1; continue
        ft = frames(cds[t], st)
        shared = [p for p in ft if p in f0]
        same = sum(1 for p in shared if ft[p] == f0[p])
        if not shared: c["ERR isoform CDS does not overlap the r1.9 CDS"] += 1; exi["noov"].append(t)
        elif same == 0: c["isoform CDS overlaps the r1.9 CDS only in another frame"] += 1; exi["frame"].append(t)
        elif same < 0.5 * len(shared): c["isoform shares <50 % of the overlapping CDS frame"] += 1; exi["part"].append(t)
        for o in neigh(g):
            if ov(sorted(ex[t]), gex[o]): c["ERR isoform exon overlaps another gene (same strand)"] += 1; exi["ovl"].append((t, o))
print(dict(c)); print({k: v[:8] for k, v in exi.items()})
