"""Every v6-derived transcript in the v5c GFF3 (isoforms, merged, replaced, new genes) vs its Liftoff projection and vs the
v6 original (exon count, CDS length, protein); added isoforms vs other genes (exon overlap, both strands); merged-gene ID
rule (piece holding the start codon)."""
import sys, collections, gzip, random, json
sys.path.insert(0, "lib")
import pysam
from agff import read_gff, spliced, tr, merge, overlap_bp
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
R = "/home/user/Medicago_truncatula_v5_fix_gene_description"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
v5c = pysam.FastaFile("ref/v5c.fa"); v6 = pysam.FastaFile("ref/v6.fa")
TXT = ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript", "transcript")
def load(path, keep=None):
    fs = read_gff(path)
    tx, ex, cd, genes = {}, collections.defaultdict(list), collections.defaultdict(list), {}
    for f in fs:
        if f.type in TXT: tx[f.get("ID")] = f
        elif f.type in ("gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"): genes[f.get("ID")] = f
    for f in fs:
        if f.type in ("exon", "CDS"):
            for p in f.parents():
                (ex if f.type == "exon" else cd)[p].append((f.start, f.end))
    for d in (ex, cd):
        for k in d: d[k].sort()
    return genes, tx, ex, cd
G, T, E, C = load(B + "/annotation/MtrunA17r5.0c.gff3.gz")
_, LT, LE, LC = load(S + "/v5c/liftoff/v6_on_v5c.gff3_polished")
_, VT, VE, VC = load(R + "/results/t2t/MtA17_T2T_v6.0.all.gff3.gz")
prot6 = {}
name = None
for l in gzip.open(R + "/results/t2t/MtA17_T2T_v6.0.proteins.faa.gz", "rt"):
    if l[0] == ">": name = l[1:].split()[0]; prot6[name] = []
    else: prot6[name].append(l.strip())
prot6 = {k: "".join(v).rstrip("*.") for k, v in prot6.items()}
def ident(a, b):
    if a == b: return 1.0
    return sum(x == y for x, y in zip(a, b)) / max(len(a), len(b), 1)
res = collections.Counter(); ex = collections.defaultdict(list)
gkind = {}
for gid, g in G.items():
    src = g.get("gene_source")
    gkind[gid] = {"r1.9": "isoform", "r1.9_merged_v6model": "merged", "r1.9_v6model": "replaced", "new_from_v6": "new"}[src]
low = []
for tid, t in T.items():
    s = t.get("source_transcript")
    if not s.startswith("v6 "): continue
    v6id = s[3:]; k = gkind[t.get("Parent")]
    # 1. identical to the Liftoff projection?
    if v6id not in LT:
        res[(k, "source transcript not in Liftoff output")] += 1; continue
    lt = LT[v6id]
    same_ex = E[tid] == LE[v6id] and t.seq == lt.seq and t.strand == lt.strand
    same_cd = C.get(tid, []) == LC.get(v6id, []) or (not C.get(tid) and t.type in ("lnc_RNA",))
    res[(k, "exons == Liftoff", same_ex)] += 1
    res[(k, "CDS == Liftoff (or dropped for lncRNA)", same_cd)] += 1
    if not same_ex and len(ex[(k, "exon mismatch")]) < 5: ex[(k, "exon mismatch")].append((tid, v6id))
    # 2. vs the v6 original
    if v6id in VE:
        ne5, ne6 = len(E[tid]), len(VE[v6id])
        res[(k, "exon count == v6", ne5 == ne6)] += 1
        if ne5 != ne6 and len(ex[(k, "exon count differs")]) < 5: ex[(k, "exon count differs")].append((tid, v6id, ne5, ne6))
        if C.get(tid) and VC.get(v6id):
            l5 = sum(b - a + 1 for a, b in C[tid]); l6 = sum(b - a + 1 for a, b in VC[v6id])
            res[(k, "CDS length == v6", l5 == l6)] += 1
    else:
        res[(k, "v6 transcript not in v6 GFF3")] += 1
    # 3. protein vs v6
    if C.get(tid):
        p = tr(spliced(v5c, t.seq, C[tid], t.strand)).rstrip("*")
        q = prot6.get(v6id)
        if q is None:
            res[(k, "no v6 protein")] += 1
        else:
            i = ident(p, q)
            b = "identical" if i == 1 else ">=0.98" if i >= 0.98 else "<0.98"
            res[(k, "protein vs v6", b)] += 1
            if i < 0.98:
                low.append((k, tid, v6id, round(i, 3), len(p), len(q)))
# 4. added isoforms: exon overlap with OTHER genes
gex = collections.defaultdict(list)
for tid, t in T.items():
    gex[t.get("Parent")] += E[tid]
gm = {gid: merge(v) for gid, v in gex.items()}
idx = collections.defaultdict(list)
for gid, g in G.items():
    idx[g.seq].append((g.start, g.end, gid))
for k in idx: idx[k].sort()
import bisect
starts = {k: [x[0] for x in v] for k, v in idx.items()}
LONG = max(g.end - g.start for g in G.values()) + 1
ov = collections.Counter(); ovex = []
for tid, t in T.items():
    if not t.get("source_transcript").startswith("v6 ") or gkind[t.get("Parent")] != "isoform": continue
    me = merge(E[tid]); own = t.get("Parent")
    v = idx[t.seq]; i = bisect.bisect_left(starts[t.seq], t.start - LONG)
    hits = set()
    while i < len(v) and v[i][0] <= t.end:
        s2, e2, g2 = v[i]
        if g2 != own and e2 >= t.start and overlap_bp(me, gm[g2]) > 0:
            hits.add((g2, "same strand" if G[g2].strand == t.strand else "opposite strand"))
        i += 1
    kinds = {h[1] for h in hits}
    ov["same strand" in kinds, "opposite strand" in kinds] += 1
    if "same strand" in kinds and len(ovex) < 10: ovex.append((tid, sorted(hits)))
    if hits and "same strand" not in kinds and len(ex["opposite-strand overlap examples"]) < 5:
        ex["opposite-strand overlap examples"].append((tid, sorted(hits)[:2]))
# own-gene: does the isoform overlap its own gene's r1.9 CDS (rule) - and same-strand overlap of its exons with other genes
for k, v in sorted(res.items(), key=str): print(k, v)
print("added isoforms: (exon overlap with another gene on same strand, on opposite strand) ->", dict(ov))
print("same-strand overlap examples:", ovex[:5])
for k, v in ex.items(): print("EX", k, v[:5])
print("v6-derived coding transcripts with protein identity < 0.98 to v6:", len(low), collections.Counter(x[0] for x in low))
for x in low[:15]: print("  ", x)
with open("out/e01_low_identity.tsv", "w") as fo:
    fo.write("kind\ttranscript\tv6_transcript\tidentity\tlen_v5c\tlen_v6\n")
    for x in low: fo.write("\t".join(map(str, x)) + "\n")
# 5. merged genes: ID = piece holding the start codon?
r19 = collections.defaultdict(list)
for f in read_gff(S + "/v5c/r19_on_v5c.gff3", {"CDS", "mRNA"}):
    if f.type == "CDS":
        r19[f.get("Parent").split(":", 1)[1] if ":" in f.get("Parent") else f.get("Parent")].append((f.start, f.end))
lt2tx = {}
for f in read_gff(S + "/v5c/r19_on_v5c.gff3", {"mRNA"}):
    lt2tx[f.get("locus_tag")] = f.get("ID").split(":", 1)[1] if ":" in f.get("ID") else f.get("ID")
mr = collections.Counter(); mex = []
for gid, g in G.items():
    if gkind[gid] != "merged": continue
    pieces = g.get("merged_from").split(";")
    rep = next(t for t in T.values() if t.get("Parent") == gid and t.get("ID") == gid + ".1")
    cds = C[rep.get("ID")]
    start = cds[0][0] if g.strand == "+" else cds[-1][1]
    holders = [p for p in pieces if any(a <= start <= b for a, b in r19.get(lt2tx.get(p, ""), []))]
    if holders:
        mr["ID == piece holding start" if gid == holders[0] else "ID != piece holding start"] += 1
        if gid != holders[0] and len(mex) < 5: mex.append((gid, holders, pieces))
    else:
        mr["no piece holds the start codon (5'-most rule)"] += 1
    # each piece covered by the merged model (CDS or exon overlap)
    allex = merge([e for t in T.values() if t.get("Parent") == gid for e in E[t.get("ID")]]) if False else None
print("merged genes, ID rule:", dict(mr), mex)
