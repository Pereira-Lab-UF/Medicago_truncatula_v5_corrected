import sys, collections
sys.path.insert(0, "lib")
from agff import read_gff
P = sys.argv[1]
fs = read_gff(P, {"CDS", "mRNA"})
strand = {f.get("ID"): f.strand for f in fs if f.type == "mRNA"}
cds = collections.defaultdict(list)
for f in fs:
    if f.type == "CDS":
        for p in f.parents():
            cds[p].append(f)
first_nonzero = []
for t, v in cds.items():
    v.sort(key=lambda f: f.start)
    first = v[0] if v[0].strand == "+" else v[-1]
    if first.phase != "0":
        first_nonzero.append((t, first.phase))
print(P.split("/")[-1], "transcripts with CDS", len(cds), "first CDS phase != 0:", len(first_nonzero), first_nonzero[:5])
