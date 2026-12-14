"""Splice-site dinucleotides of every intron: r1.9 transcripts on v5 (published GFF3) vs the same transcripts in the
delivered v5c GFF3 on the v5c genome; v6-derived transcripts on v5c. Flags introns whose canonical donor/acceptor is lost."""
import sys, collections
sys.path.insert(0, "lib")
import pysam
from agff import read_gff, rc
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
PUB = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
v5 = pysam.FastaFile("ref/v5.fa"); v5c = pysam.FastaFile("ref/v5c.fa")
def introns(path):
    fs = read_gff(path)
    tx = {f.get("ID"): f for f in fs if f.type in ("mRNA", "ncRNA", "lnc_RNA", "pseudogenic_transcript", "tRNA", "rRNA", "pre_miRNA")}
    ex = collections.defaultdict(list)
    for f in fs:
        if f.type == "exon":
            for p in f.parents(): ex[p].append((f.start, f.end))
    out = {}
    for t, v in ex.items():
        v.sort()
        out[t] = (tx[t], [(a[1] + 1, b[0] - 1) for a, b in zip(v, v[1:])])
    return out
def dinuc(fa, seq, strand, s, e):
    d, a = fa.fetch(seq, s - 1, s + 1).upper(), fa.fetch(seq, e - 2, e).upper()
    if strand == "-":
        d, a = rc(a), rc(d)
    return d, a
CANON = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}
pub = introns(PUB); v5cI = introns(B + "/annotation/MtrunA17r5.0c.gff3.gz")
cnt = collections.Counter(); lost = []
for tid, (t, iv) in v5cI.items():
    src = t.get("source_transcript")
    if src.startswith("r1.9 "):
        if src[5:] not in pub:
            cnt["r1.9: no exon features in published GFF3 (single-exon by construction)"] += 1
            continue
        pt, piv = pub[src[5:]]
        if len(piv) != len(iv):
            cnt["r1.9: intron count differs"] += 1; continue
        for (ps, pe), (cs, ce) in zip(piv, iv):
            a = dinuc(v5, pt.seq, pt.strand, ps, pe); b = dinuc(v5c, t.seq, t.strand, cs, ce)
            ca, cb = a in CANON, b in CANON
            cnt[("r1.9", "v5 canonical" if ca else "v5 non-canonical", "v5c canonical" if cb else "v5c non-canonical", "same" if a == b else "changed")] += 1
            if a != b:
                lost.append((tid, t.seq, cs, ce, t.strand, a, b, (pe - ps) - (ce - cs)))
    else:
        for cs, ce in iv:
            b = dinuc(v5c, t.seq, t.strand, cs, ce)
            cnt[("v6-derived", "v5c canonical" if b in CANON else "v5c non-canonical")] += 1
for k, v in sorted(cnt.items(), key=str): print(k, v)
print("r1.9 introns whose splice dinucleotides changed between v5 and v5c:", len(lost))
for x in lost[:40]: print("  ", x)
with open("out/c03_splice_changed.tsv", "w") as fo:
    fo.write("transcript\tseq\tintron_start_v5c\tintron_end_v5c\tstrand\tv5_donor_acceptor\tv5c_donor_acceptor\tintron_len_change(v5-v5c)\n")
    for x in lost: fo.write("\t".join(map(str, x)) + "\n")
