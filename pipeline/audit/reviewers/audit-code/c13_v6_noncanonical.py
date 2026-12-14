"""v6-derived introns that are non-canonical on v5c: are they non-canonical in v6 too?"""
import sys, collections
sys.path.insert(0, "lib")
import pysam
from agff import read_gff, rc
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
R = "/home/user/Medicago_truncatula_v5_fix_gene_description"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
v5c = pysam.FastaFile("ref/v5c.fa"); v6 = pysam.FastaFile("ref/v6.fa")
CANON = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}
def introns(path, want=None):
    fs = read_gff(path)
    tx = {f.get("ID"): f for f in fs if f.type in ("mRNA", "lnc_RNA", "transcript", "ncRNA")}
    ex = collections.defaultdict(list)
    for f in fs:
        if f.type == "exon":
            for p in f.parents(): ex[p].append((f.start, f.end))
    return tx, {t: [(a[1] + 1, b[0] - 1) for a, b in zip(sorted(v), sorted(v)[1:])] for t, v in ex.items()}
def dn(fa, seq, strand, s, e):
    d, a = fa.fetch(seq, s - 1, s + 1).upper(), fa.fetch(seq, e - 2, e).upper()
    return (rc(a), rc(d)) if strand == "-" else (d, a)
ct, ci = introns(B + "/annotation/MtrunA17r5.0c.gff3.gz")
vt, vi = introns(R + "/results/t2t/MtA17_T2T_v6.0.all.gff3.gz")
res = collections.Counter(); ex = []
for tid, t in ct.items():
    s = t.get("source_transcript")
    if not s.startswith("v6 "): continue
    v6id = s[3:]
    for k, (a, b) in enumerate(ci.get(tid, [])):
        d5 = dn(v5c, t.seq, t.strand, a, b)
        if d5 in CANON: continue
        vv = vi.get(v6id, [])
        d6 = dn(v6, vt[v6id].seq, vt[v6id].strand, *vv[k]) if k < len(vv) else None
        res[("non-canonical on v5c", "v6 canonical" if d6 in CANON else "v6 non-canonical too")] += 1
        ex.append((tid, v6id, d5, d6))
print(dict(res)); print(ex[:12])
