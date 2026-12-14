"""GTF checks: syntax, gene/transcript records vs exons, gene sets vs GFF3 and exclusions, independent re-derivation of the
counting-GTF exclusions (rule of gtf_resolve_overlaps.py re-implemented), scRNA = counting minus tRNA/rRNA/miRNA."""
import sys, collections, gzip, re, csv
sys.path.insert(0, "lib")
from agff import read_gff, merge
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
AN = B + "/annotation"; AO = AN + "/original_v5_coordinates"
ATTR = re.compile(r'^(\s*[A-Za-z_][A-Za-z0-9_]* "[^"\t;]*";)+\s*$')
def parse_gtf(p):
    genes, tx, ex, cds, lines, bad = {}, {}, collections.defaultdict(list), collections.defaultdict(list), 0, collections.Counter()
    feat = collections.Counter(); tx_gene = {}; frames = []
    for l in gzip.open(p, "rt"):
        if l.startswith("#"): continue
        lines += 1
        f = l.rstrip("\n").split("\t")
        if len(f) != 9: bad["not 9 columns"] += 1; continue
        feat[f[2]] += 1
        if not ATTR.match(f[8]): bad["attribute syntax"] += 1
        a = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
        if "gene_id" not in a: bad["no gene_id"] += 1
        s, e = int(f[3]), int(f[4])
        if s > e or s < 1: bad["start>end"] += 1
        if f[2] == "gene":
            if a["gene_id"] in genes: bad["duplicate gene record"] += 1
            genes[a["gene_id"]] = (f[0], f[6], s, e, a)
            continue
        if "transcript_id" not in a: bad["no transcript_id on non-gene line"] += 1; continue
        t = a["transcript_id"]
        if t in tx_gene and tx_gene[t] != a["gene_id"]: bad["transcript_id in two genes"] += 1
        tx_gene[t] = a["gene_id"]
        if f[2] == "transcript":
            if t in tx: bad["duplicate transcript record"] += 1
            tx[t] = (f[0], f[6], s, e, a)
        elif f[2] == "exon": ex[t].append((s, e, f[0], f[6]))
        elif f[2] == "CDS": cds[t].append((s, e, f[7]))
    for t, v in ex.items():
        v.sort()
        if t not in tx: bad["exon without transcript record"] += 1; continue
        c, st, s, e, a = tx[t]
        if (v[0][0], v[-1][1]) != (s, e): bad["transcript span != exon span"] += 1
        if {x[2] for x in v} != {c} or {x[3] for x in v} != {st}: bad["exon seq/strand differs from transcript"] += 1
        for x, y in zip(v, v[1:]):
            if y[0] <= x[1]: bad["overlapping exons in transcript"] += 1
    for t in tx:
        if t not in ex: bad["transcript without exon"] += 1
    gt = collections.defaultdict(list)
    for t, (c, st, s, e, a) in tx.items(): gt[a["gene_id"]].append((s, e, c, st))
    for g, v in gt.items():
        if g not in genes: bad["transcript of a gene without gene record"] += 1; continue
        c, st, s, e, a = genes[g]
        if (min(x[0] for x in v), max(x[1] for x in v)) != (s, e): bad["gene span != transcript spans"] += 1
        if {x[2] for x in v} != {c} or {x[3] for x in v} != {st}: bad["transcript seq/strand differs from gene"] += 1
    for g in genes:
        if g not in gt: bad["gene without transcript"] += 1
    # CDS frame check (GTF frame = GFF3 phase convention)
    fr = collections.Counter()
    for t, v in cds.items():
        st = tx[t][1]
        v = sorted(v, reverse=(st == "-"))
        acc = 0; ok = True
        for s, e, ph in v:
            if str((3 - acc % 3) % 3) != ph: ok = False
            acc += e - s + 1
        fr[("frames consistent" if ok else "frames inconsistent", "len%3==0" if acc % 3 == 0 else "len%3!=0")] += 1
    return dict(genes=genes, tx=tx, ex=ex, lines=lines, bad=bad, feat=feat, frames=fr)
def gff_gene_set(p):
    fs = read_gff(p, {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"})
    return {f.get("ID"): f for f in fs}
res = {}
for name, p in (("v5c all", AN + "/MtrunA17r5.0c.all.gtf.gz"), ("v5c counting", AN + "/MtrunA17r5.0c.counting.gtf.gz"),
                ("v5c scRNA", AN + "/MtrunA17r5.0c.scRNA.gtf.gz"), ("orig counting", AO + "/MtrunA17r5.0c_on_MtrunA17r5.0.counting.gtf.gz"),
                ("orig scRNA", AO + "/MtrunA17r5.0c_on_MtrunA17r5.0.scRNA.gtf.gz")):
    r = parse_gtf(p); res[name] = r
    print(f"{name}: lines {r['lines']} genes {len(r['genes'])} transcripts {len(r['tx'])} features {dict(r['feat'])}")
    print(f"   violations {dict(r['bad'])}; CDS frames {dict(r['frames'])}")
G5c = gff_gene_set(AN + "/MtrunA17r5.0c.gff3.gz")
Go = gff_gene_set(AO + "/MtrunA17r5.0c_on_MtrunA17r5.0.gff3.gz")
print("GFF3 genes v5c", len(G5c), "orig", len(Go), "same IDs:", set(G5c) == set(Go))
print("all.gtf gene set == GFF3 gene set:", set(res["v5c all"]["genes"]) == set(G5c))
# gene records vs GFF3 gene spans
mism = [g for g, (c, st, s, e, a) in res["v5c all"]["genes"].items() if (c, st, s, e) != (G5c[g].seq, G5c[g].strand, G5c[g].start, G5c[g].end)]
print("all.gtf gene span/seq/strand != GFF3 gene:", len(mism), mism[:3])
# biotype vs gene_class
bt = collections.Counter((a["gene_biotype"], G5c[g].get("gene_class")) for g, (c, st, s, e, a) in res["v5c all"]["genes"].items())
print("gene_biotype vs gene_class:", dict(bt))
# exclusions
excl = {r["gene_id"]: r for r in csv.DictReader(open(AN + "/counting_gtf_excluded.tsv"), delimiter="\t")}
allg, cntg = set(res["v5c all"]["genes"]), set(res["v5c counting"]["genes"])
print("counting = all - excluded:", cntg == allg - set(excl), "excluded", len(excl), "all-counting", len(allg - cntg))
# independent re-derivation of the exclusion rule
RANK = {"protein_coding": 0, "lncRNA": 1, "ncRNA": 2, "pseudogene": 3, "transposable_element": 3, "gene_fragment": 3,
        "lncRNA_candidate": 4, "unsupported_orf": 4, "tRNA": 5, "rRNA": 5, "miRNA": 5}
SRC = {"r1.9": 1, "r1.9_merged_v6model": 1, "r1.9_v6model": 1, "new_from_v6": 2}
def rederive(r):
    info = {}
    exg = collections.defaultdict(list)
    for t, v in r["ex"].items():
        g = r["tx"][t][4]["gene_id"]
        exg[g] += [(s, e) for s, e, _, _ in v]
    cdsl = collections.Counter()
    for l in []: pass
    return exg
def exclusions(gtf_path):
    genes, ex, cds = {}, collections.defaultdict(list), collections.defaultdict(list)
    for l in gzip.open(gtf_path, "rt"):
        if l.startswith("#"): continue
        f = l.split("\t"); a = dict(re.findall(r'(\S+) "([^"]*)"', f[8]))
        if f[2] == "gene": genes[a["gene_id"]] = (f[0], f[6], a["gene_biotype"], a.get("gene_source", ""))
        elif f[2] == "exon": ex[a["gene_id"]].append((int(f[3]), int(f[4])))
        elif f[2] == "CDS": cds[a["gene_id"]].append((int(f[3]), int(f[4])))
    M = {g: merge(v) for g, v in ex.items()}
    ln = {g: sum(e - s + 1 for s, e in v) for g, v in M.items()}
    cl = {g: sum(e - s + 1 for s, e in merge(cds.get(g, []))) for g in genes}
    order = sorted(genes, key=lambda g: (RANK.get(genes[g][2], 4), SRC.get(genes[g][3], 1), -cl[g], -ln[g], g))
    kept = collections.defaultdict(list); out = {}
    for g in order:
        c, st, b, s_ = genes[g]
        hit = None
        for k in kept[(c, st)]:          # brute force over kept genes on the same seq/strand with overlapping span
            if M[k][-1][1] < M[g][0][0] or M[k][0][0] > M[g][-1][1]: continue
            # overlap bp
            i = j = o = 0; A, Bv = M[g], M[k]
            while i < len(A) and j < len(Bv):
                lo, hi = max(A[i][0], Bv[j][0]), min(A[i][1], Bv[j][1])
                if lo <= hi: o += hi - lo + 1
                if A[i][1] < Bv[j][1]: i += 1
                else: j += 1
            t = 0.5 if b == genes[k][2] == "protein_coding" else 0.2
            if o and (o / ln[g] >= t or o / ln[k] >= t):
                if hit is None or order.index(k) < order.index(hit[0]): hit = (k, o)
        if hit: out[g] = hit[0]
        else: kept[(c, st)].append(g)
    return out
mine = exclusions(AN + "/MtrunA17r5.0c.all.gtf.gz")
print("re-derived exclusions:", len(mine), "same set as counting_gtf_excluded.tsv:", set(mine) == set(excl),
      "same kept_overlapping_gene:", sum(mine[g] == excl[g]["kept_overlapping_gene"] for g in mine if g in excl))
print("   only mine:", sorted(set(mine) - set(excl))[:5], "only theirs:", sorted(set(excl) - set(mine))[:5])
print("excluded by biotype:", dict(collections.Counter(r["gene_biotype"] for r in excl.values())))
print("excluded by (biotype, kept_gene_biotype):", dict(collections.Counter((r["gene_biotype"], r["kept_gene_biotype"]) for r in excl.values())))
# scRNA
sc, cnt = res["v5c scRNA"], res["v5c counting"]
drop = {g for g, v in cnt["genes"].items() if v[4]["gene_biotype"] in ("tRNA", "rRNA", "miRNA")}
print("scRNA = counting - tRNA/rRNA/miRNA:", set(sc["genes"]) == set(cnt["genes"]) - drop, len(drop))
# orig GTFs: same gene sets as v5c ones?
print("orig counting gene set == v5c counting gene set:", set(res["orig counting"]["genes"]) == set(cnt["genes"]),
      "orig scRNA == v5c scRNA:", set(res["orig scRNA"]["genes"]) == set(sc["genes"]))
excl_o = {r["gene_id"] for r in csv.DictReader(open(AO + "/counting_gtf_excluded.tsv"), delimiter="\t")}
print("orig exclusions == v5c exclusions:", excl_o == set(excl))
# transcripts of the GTF vs GFF3 transcripts
fs = read_gff(AN + "/MtrunA17r5.0c.gff3.gz", {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"})
print("all.gtf transcripts == GFF3 transcripts:", set(res["v5c all"]["tx"]) == {f.get("ID") for f in fs})
