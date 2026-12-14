#!/usr/bin/env python3
"""Stream a FASTA as fixed-size chunks named <seq>:<offset0>. Usage: chunk_stream.py <fa> <size> <name_prefix_to_keep|ALL> [exclude_prefix]"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter
fa, size, keep = sys.argv[1], int(sys.argv[2]), sys.argv[3]
excl = sys.argv[4] if len(sys.argv) > 4 else None
out = sys.stdout
for n, s in fasta_iter(fa, upper=True):
    if keep != "ALL" and not n.startswith(keep):
        continue
    if excl and n.startswith(excl):
        continue
    for i in range(0, len(s), size):
        out.write(f">{n}:{i}\n{s[i:i + size]}\n")
