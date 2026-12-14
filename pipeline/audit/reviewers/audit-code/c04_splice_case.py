import sys, csv, collections
sys.path.insert(0, "lib")
import pysam
from agff import read_gff, rc
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
v5 = pysam.FastaFile("ref/v5.fa"); v5c = pysam.FastaFile("ref/v5c.fa")
ins = collections.defaultdict(list)
for r in csv.DictReader(open(S + "/v5c/insertions.tsv"), delimiter="\t"):
    ins[r["tname"]].append((int(r["slot_left"]), int(r["slot_right"]), r["seq"]))
PUB = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"
pub = collections.defaultdict(list)
for f in read_gff(PUB, {"exon"}):
    for p in f.parents(): pub[p].append((f.seq, f.start, f.end, f.strand))
c5 = collections.defaultdict(list)
for f in read_gff(S + "/v5c/assembly/MtrunA17r5.0c.gff3", {"exon"}):
    for p in f.parents(): c5[p].append((f.seq, f.start, f.end, f.strand))
lift = collections.defaultdict(list)
for line in open(sys.argv[2]):
    pass
for tid in sys.argv[1].split(","):
    e5 = sorted(pub[tid], key=lambda x: x[1]); ec = sorted(c5[tid], key=lambda x: x[1])
    seq, strand = e5[0][0], e5[0][3]
    print("==", tid, strand, "exons v5:", [(a, b) for _, a, b, _ in e5])
    print("   exons v5c:", [(a, b) for _, a, b, _ in ec])
    for (_, a1, b1, _), (_, a2, b2, _) in zip(e5, e5[1:]):
        # intron v5 = b1+1 .. a2-1 ; show insertions touching either boundary
        for pl, pr, x in ins[seq]:
            if pl - 1 <= b1 <= pr + 1 or pl - 1 <= a2 - 1 <= pr + 1:
                print(f"   intron v5 {b1+1}-{a2-1}: insertion slot_left={pl} slot_right={pr} seq={x}")
                lo = min(pl, b1, a2 - 1) - 8; hi = max(pr, b1, a2) + 8
                print("     v5  ", lo + 1, v5.fetch(seq, lo, hi), "  exon end(1-based)", b1, " next exon start", a2)
