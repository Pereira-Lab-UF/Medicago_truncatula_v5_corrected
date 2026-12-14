import sys
sys.path.insert(0, sys.argv[1])
import ipr_lib
seqs = ipr_lib.read_fasta(sys.argv[2])
ids = [l.strip() for l in open(sys.argv[3]) if l.strip()]
miss = [g for g in ids if g not in seqs]
with open(sys.argv[4], "w") as fh:
    for g in ids:
        if g in seqs:
            fh.write(f">{g}\n{seqs[g].rstrip('*')}\n")
print("written", len(ids) - len(miss), "missing", miss)
