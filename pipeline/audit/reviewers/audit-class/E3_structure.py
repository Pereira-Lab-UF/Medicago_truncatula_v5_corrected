#!/usr/bin/env python3
"""Raw gene structure of selected r1.9 models on the published v5 genome: exons, splice sites, start/stop, translation."""
import sys
import pandas as pd, pysam
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S, load_r19, read_fasta, R19_PROT, V5GENOME
CODON = {}
bases = "TCAG"; aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(bases):
    for j, b in enumerate(bases):
        for k, c in enumerate(bases):
            CODON[a + b + c] = aas[16 * i + 4 * j + k]
def rc(s): return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))
def tr(s): return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
fa = pysam.FastaFile(V5GENOME)
r19, _ = load_r19()
prot = read_fasta(R19_PROT)
ids = sys.argv[1].split(",")
chk = pd.read_csv(S + "/v5c/r19_cds_check.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
for g in ids:
    m = r19[g]
    cds = sorted(m.cds)
    seq = "".join(fa.fetch(m.seq, a - 1, b) for a, b in cds).upper()
    if m.strand == "-": seq = rc(seq)
    p = tr(seq)
    introns = [(cds[i][1] + 1, cds[i + 1][0] - 1) for i in range(len(cds) - 1)]
    ss = []
    for a, b in introns:
        s = fa.fetch(m.seq, a - 1, b).upper()
        if m.strand == "-": s = rc(s)
        ss.append(f"{s[:2]}-{s[-2:]}({b - a + 1}bp)")
    ck = chk.loc[g] if g in chk.index else None
    print(f"== {g} {m.seq}:{cds[0][0]}-{cds[-1][1]} ({m.strand}) CDS exons {len(cds)} CDS {len(seq)} bp (mod3={len(seq)%3}); "
          f"start {seq[:3]} stop {seq[-3:]}; internal stops {p[:-1].count('*')}; introns {' '.join(ss) or '-'}")
    print(f"   product: {m.info.get('product','')}; INRAE protein {len(prot[g].rstrip('*'))} aa; same as my translation: {p.rstrip('*') == prot[g].rstrip('*')}"
          + (f"; project CDS check v5={ck.get('v5_orf','?')} v5c={ck.get('v5c_orf','?')} status={ck.get('status','?')}" if ck is not None else ""))
    print(f"   {p}")
