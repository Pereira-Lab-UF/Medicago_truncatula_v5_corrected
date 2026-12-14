#!/usr/bin/env python3
"""E2 prep: proteins of the 191 disrupted r1.9 models (old, v5) and of their v5c replacements (new, translated from v5c)."""
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *
import pysam
OUT = A + "/out"
dis = [r for r in tsv(R + "/results/v5c/evidence/r1.9_cds_changed_by_corrections.tsv") if r["cds_status_on_corrected_sequence"] in ("disrupted", "invalid_both")]
ids = {r["gene_id"] for r in dis}
prot = read_fasta(R19_PROT)
g = read_models(V5C_GFF, keep=ids)
fa = pysam.FastaFile(V5C_FA)
with open(A + "/dmnd/e_query.faa", "w") as fo:
    for r in dis:
        gid = r["gene_id"]
        fo.write(f">old:{gid}\n{prot.get(gid, '').rstrip('*')}\n")
        if gid in g and g[gid]["attrs"].get("gene_source") == "r1.9_v6model":
            t = [t for t in g[gid]["txs"].values() if t["id"].endswith(".1")][0]
            s = "".join(fa.fetch(g[gid]["chr"], a - 1, b) for a, b in t["cds"]).upper()
            s = rc(s) if g[gid]["strand"] == "-" else s
            fo.write(f">new:{gid}\n{translate(s).rstrip('*')}\n")
print(len(dis))
