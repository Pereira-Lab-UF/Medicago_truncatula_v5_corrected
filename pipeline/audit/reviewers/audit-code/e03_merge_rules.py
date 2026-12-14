import sys, collections
sys.path.insert(0, "lib")
from agff import read_gff, merge, overlap_bp
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
fs = read_gff(B + "/annotation/MtrunA17r5.0c.gff3.gz")
G = {f.get("ID"): f for f in fs if f.type in ("gene",)}
E = collections.defaultdict(list); C = collections.defaultdict(list); par = {}
for f in fs:
    if f.type == "mRNA": par[f.get("ID")] = f.get("Parent")
for f in fs:
    if f.type in ("exon", "CDS") and f.get("Parent") in par:
        (E if f.type == "exon" else C)[par[f.get("Parent")]].append((f.start, f.end))
r = read_gff(S + "/v5c/r19_on_v5c.gff3")
rg = {f.get("locus_tag"): f for f in r if f.type == "gene"}
rt = {f.get("ID"): f.get("locus_tag") for f in r if f.type == "mRNA"}
rc_ = collections.defaultdict(list); re_ = collections.defaultdict(list)
for f in r:
    if f.type in ("CDS", "exon") and f.get("Parent") in rt:
        (rc_ if f.type == "CDS" else re_)[rt[f.get("Parent")]].append((f.start, f.end))
res = collections.Counter(); ex = []
for gid, g in G.items():
    if g.get("gene_source") != "r1.9_merged_v6model": continue
    pieces = g.get("merged_from").split(";")
    mex = merge(E[gid])
    for p in pieces:
        cov = overlap_bp(merge(rc_[p] or re_[p]), mex)
        res["piece overlaps merged model" if cov else "piece NOT overlapping merged model"] += 1
        res["piece on same strand" if rg[p].strand == g.strand else "piece on other strand"] += 1
    rep_cds = sorted(C[gid])  # union over transcripts; start of representative computed below
    # 5'-most piece
    five = sorted(pieces, key=lambda p: rg[p].start if g.strand == "+" else -rg[p].end)[0]
    res[("ID is 5'-most piece", gid == five)] += 1
    if gid != five and len(ex) < 5: ex.append((gid, five, pieces))
print(dict(res)); print(ex)
