import sys, collections
sys.path.insert(0, "lib")
import pysam
from agff import read_gff, spliced, tr
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
PUB = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"
v5 = pysam.FastaFile("ref/v5.fa"); v5c = pysam.FastaFile("ref/v5c.fa")
def cds_of(path):
    fs = read_gff(path, {"mRNA", "CDS"})
    t = {f.get("ID"): f for f in fs if f.type == "mRNA"}; c = collections.defaultdict(list)
    for f in fs:
        if f.type == "CDS": c[f.get("Parent")].append((f.start, f.end))
    return t, c
for name, path, fa in (("v5c", B + "/annotation/MtrunA17r5.0c.gff3.gz", v5c), ("orig", B + "/annotation/original_v5_coordinates/MtrunA17r5.0c_on_MtrunA17r5.0.gff3.gz", v5)):
    t, c = cds_of(path)
    for tid, segs in c.items():
        s = spliced(fa, t[tid].seq, segs, t[tid].strand)
        st, sp = s[:3] == "ATG", s[-3:] in ("TAA", "TAG", "TGA")
        if not (st and sp):
            print(name, tid, t[tid].get("source_transcript"), "start ok" if st else "NO START " + s[:3], "stop ok" if sp else "NO STOP " + s[-3:], t[tid].get("v5_cds_note")[:20])
pt, pc = cds_of(PUB)
n = sum(1 for tid, segs in pc.items() if not (spliced(v5, pt[tid].seq, segs, pt[tid].strand)[:3] == "ATG"))
m = sum(1 for tid, segs in pc.items() if spliced(v5, pt[tid].seq, segs, pt[tid].strand)[-3:] not in ("TAA", "TAG", "TGA"))
print("published r1.9 on v5: CDS without ATG start:", n, "without stop:", m, "of", len(pc))
