"""Back-lifted exons/CDS of v6-derived transcripts (orig-coordinate GFF3) vs their v5c exons: own v5c->v5 map from the VCF.
For each feature: v5c sequence with the inserted bases removed must equal the v5 sequence at the back-lifted coordinates
(SNV-corrected positions excepted), and the back-lifted span must be exactly the v5 bases of the v5c feature."""
import sys, collections, gzip, bisect
sys.path.insert(0, "lib")
import pysam
from agff import read_gff
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
v5 = pysam.FastaFile("ref/v5.fa"); v5c = pysam.FastaFile("ref/v5c.fa")
ins = collections.defaultdict(list); snv = collections.defaultdict(set)
for l in gzip.open(B + "/evidence/corrections_v5_coordinates.vcf.gz", "rt"):
    if l[0] == "#": continue
    c, pos, _, ref, alt = l.split("\t")[:5]
    if len(alt) > len(ref): ins[c].append((int(pos), len(alt) - 1))      # slot (0-based) = POS, n bases
    else: snv[c].add(int(pos) - 1)
blocks = {}
for c, v in ins.items():
    v.sort(); cum = 0; bl = []
    for slot, n in v:
        bl.append((slot + cum, slot + cum + n, cum)); cum += n          # v5c [start, end) of inserted block, inserted before it
    blocks[c] = (bl, [b[0] for b in bl])
def to_v5(c, y):
    """v5c 0-based base -> (v5 base or None if inserted)"""
    if c not in blocks: return y
    bl, st = blocks[c]
    k = bisect.bisect_right(st, y) - 1
    if k < 0: return y
    s, e, cum = bl[k]
    if y < e: return None
    return y - cum - (e - s)
def load(p):
    fs = read_gff(p)
    tx = {f.get("ID"): f for f in fs if f.type in ("mRNA", "lnc_RNA", "ncRNA", "pseudogenic_transcript")}
    k = collections.defaultdict(list)
    for f in fs:
        if f.type in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR"):
            k[(f.get("Parent"), f.type)].append((f.start, f.end))
    return tx, k
ct, ck = load(B + "/annotation/MtrunA17r5.0c.gff3.gz")
ot, ok_ = load(B + "/annotation/original_v5_coordinates/MtrunA17r5.0c_on_MtrunA17r5.0.gff3.gz")
res = collections.Counter(); ex = []
for tid, t in ct.items():
    if not t.get("source_transcript").startswith("v6 "): continue
    for typ in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR"):
        a = sorted(ck.get((tid, typ), [])); b = sorted(ok_.get((tid, typ), []))
        exp = []
        for s, e in a:
            v = [to_v5(t.seq, y) for y in range(s - 1, e)]
            v = [x for x in v if x is not None]
            if v: exp.append((min(v) + 1, max(v) + 1))
        if exp != b:
            res[(typ, "back-lifted coords differ from own map")] += 1
            if len(ex) < 5: ex.append((tid, typ, a[:2], b[:2], exp[:2]))
        else:
            res[(typ, "ok")] += 1
    # transcript span
    sp = [x for x in (to_v5(t.seq, y) for y in (t.start - 1,)) ]
print(dict(res)); print(ex)
