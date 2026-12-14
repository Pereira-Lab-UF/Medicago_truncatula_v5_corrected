"""Added isoforms: opposite-strand exon overlaps that the gene's r1.9 transcript did not already have; the same-strand case;
merged genes without a start-codon piece: is the ID the 5'-most piece?"""
import sys, collections, bisect
sys.path.insert(0, "lib")
from agff import read_gff, merge, overlap_bp
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
fs = read_gff(B + "/annotation/MtrunA17r5.0c.gff3.gz")
G = {f.get("ID"): f for f in fs if f.type in ("gene", "ncRNA_gene", "pseudogene", "transposable_element_gene")}
T = {f.get("ID"): f for f in fs if f.type in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript")}
E = collections.defaultdict(list); C = collections.defaultdict(list)
for f in fs:
    if f.type == "exon": E[f.get("Parent")].append((f.start, f.end))
    if f.type == "CDS": C[f.get("Parent")].append((f.start, f.end))
gex = collections.defaultdict(list)
for t, f in T.items(): gex[f.get("Parent")] += E[t]
gm = {g: merge(v) for g, v in gex.items()}
idx = collections.defaultdict(list)
for gid, g in G.items(): idx[g.seq].append((g.start, g.end, gid))
for k in idx: idx[k].sort()
st = {k: [x[0] for x in v] for k, v in idx.items()}
LONG = max(g.end - g.start for g in G.values()) + 1
def others(seq, s, e, own):
    v = idx[seq]; i = bisect.bisect_left(st[seq], s - LONG); out = []
    while i < len(v) and v[i][0] <= e:
        if v[i][2] != own and v[i][1] >= s: out.append(v[i][2])
        i += 1
    return out
newov = collections.Counter(); exs = []
for tid, t in T.items():
    if not t.get("source_transcript").startswith("v6 ") or G[t.get("Parent")].get("gene_source") != "r1.9": continue
    own = t.get("Parent")
    r19 = [x for x in T.values() if x.get("Parent") == own and x.get("source_transcript").startswith("r1.9")] if False else None
    me = merge(E[tid])
    for o in others(t.seq, t.start, t.end, own):
        x = overlap_bp(me, gm[o])
        if not x: continue
        same = G[o].strand == t.strand
        # did the gene's r1.9 transcript(s) already overlap that gene?
        r19ex = merge([e for tt in T.values() if False for e in []])
        newov[("same" if same else "opposite")] += 1
        if same: exs.append((tid, o, x, G[o].get("gene_source"), G[o].get("gene_class"), sum(b - a + 1 for a, b in gm[o]), sum(b - a + 1 for a, b in me)))
print("isoform-gene overlap pairs by strand:", dict(newov))
print("same-strand cases (isoform, other gene, overlap bp, other source, other class, other exonic bp, isoform exonic bp):", exs)
# pre-existing vs new opposite-strand overlaps: compare with the gene's r1.9 transcript exons
r19tx = collections.defaultdict(list)
for t, f in T.items():
    if f.get("source_transcript").startswith("r1.9 "): r19tx[f.get("Parent")] += E[t]
c = collections.Counter(); genes_new = set()
for tid, t in T.items():
    if not t.get("source_transcript").startswith("v6 ") or G[t.get("Parent")].get("gene_source") != "r1.9": continue
    own = t.get("Parent"); me = merge(E[tid]); base = merge(r19tx[own])
    hits_new = False
    for o in others(t.seq, t.start, t.end, own):
        if G[o].strand == t.strand: continue
        if overlap_bp(me, gm[o]) and not overlap_bp(base, gm[o]):
            hits_new = True
    c[hits_new] += 1
    if hits_new: genes_new.add(own)
print("added isoforms overlapping an opposite-strand gene that the r1.9 transcript of the same gene did not overlap:", c[True], "of", sum(c.values()), "isoforms; genes:", len(genes_new))
