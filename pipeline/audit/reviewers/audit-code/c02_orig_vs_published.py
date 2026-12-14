"""Original-coordinate GFF3 vs the published r1.9 GFF3 (r1.9 transcripts must be identical), and v6-derived transcripts:
translation on v5 (orig GFF3) vs v5c (v5c GFF3), and the v5_cds_note flag."""
import sys, collections
sys.path.insert(0, "lib")
import pysam
from agff import read_gff, spliced, tr
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
PUB = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"
COR = "/home/user/Medicago_truncatula_v5_fix_gene_description/results/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz"
v5 = pysam.FastaFile("ref/v5.fa"); v5c = pysam.FastaFile("ref/v5c.fa")
SUBT = ("exon", "CDS", "five_prime_UTR", "three_prime_UTR")
def model(path):
    fs = read_gff(path)
    tx, kids = {}, collections.defaultdict(lambda: collections.defaultdict(list))
    for f in fs:
        if f.type in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"):
            tx[f.get("ID")] = f
    for f in fs:
        if f.type in SUBT:
            for p in f.parents():
                kids[p][f.type].append((f.start, f.end))
    for p in kids:
        for k in kids[p]:
            kids[p][k].sort()
    return tx, kids
pub_tx, pub_k = model(PUB)
cor_tx, cor_k = model(COR)
o_tx, o_k = model(B + "/annotation/original_v5_coordinates/MtrunA17r5.0c_on_MtrunA17r5.0.gff3.gz")
c_tx, c_k = model(B + "/annotation/MtrunA17r5.0c.gff3.gz")
print("published r1.9 transcripts", len(pub_tx), "corrected-descr r1.9", len(cor_tx), "orig-coord", len(o_tx), "v5c", len(c_tx))
res = collections.Counter(); ex = collections.defaultdict(list)
for tid, t in o_tx.items():
    src = t.get("source_transcript")
    if src.startswith("r1.9 "):
        rid = src[5:]
        for name, TX, K in (("published", pub_tx, pub_k), ("corrected_descr", cor_tx, cor_k)):
            if rid not in TX:
                res[(name, "r1.9 source transcript missing")] += 1; continue
            p = TX[rid]
            same_span = (p.start, p.end, p.seq, p.strand) == (t.start, t.end, t.seq, t.strand)
            res[(name, "span identical", same_span)] += 1
            for k in SUBT:
                a, b = K[rid].get(k, []), o_k[tid].get(k, [])
                if a == b:
                    res[(name, k, "identical")] += 1
                else:
                    kind = "missing in orig-coord GFF3" if a and not b else "extra in orig-coord GFF3" if b and not a else "different"
                    res[(name, k, kind)] += 1
                    if len(ex[(name, k, kind)]) < 3: ex[(name, k, kind)].append((tid, a[:2], b[:2]))
    else:
        # v6-derived: translate the CDS on v5 (orig coords) and on v5c (v5c coords)
        if "CDS" not in c_k[tid]:
            res[("v6", "no CDS")] += 1
            continue
        a = spliced(v5, t.seq, o_k[tid]["CDS"], t.strand)
        b = spliced(v5c, c_tx[tid].seq, c_k[tid]["CDS"], c_tx[tid].strand)
        pa, pb = tr(a), tr(b)
        note = bool(t.get("v5_cds_note"))
        lenchg = len(a) != len(b)
        same = pa == pb
        res[("v6 CDS", "flagged" if note else "not flagged", "len differs" if lenchg else "same len", "protein same" if same else "protein differs")] += 1
        if (not same and not note) and len(ex["unflagged differing"]) < 10:
            diffpos = [i for i, (x, y) in enumerate(zip(pa, pb)) if x != y]
            ex["unflagged differing"].append((tid, t.seq, len(a), len(b), diffpos[:5], [(pa[i], pb[i]) for i in diffpos[:5]]))
        if note and same and len(ex["flagged but same"]) < 10:
            ex["flagged but same"].append((tid, len(a), len(b)))
for k, v in sorted(res.items(), key=str):
    print(k, v)
for k, v in ex.items():
    print("EX", k, v)
