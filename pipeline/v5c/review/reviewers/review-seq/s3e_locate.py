#!/usr/bin/env python3
"""locate a subset of probes in a genome (positions, both strands). Usage: s3e_locate.py <patterns.tsv> <ids.txt> <genome.fa> <out.tsv>"""
import sys
import numpy as np
PAT, IDS, FA, OUT = sys.argv[1:5]
want = {l.strip() for l in open(IDS) if l.strip()}
K = 31
comp = bytes.maketrans(b"ACGT", b"TGCA")
code = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    code[ch] = i
def key_of(s):
    k = 0
    for ch in s[:K]:
        k = (k << 2) | int(code[ch])
    return k
seedmap, maxlen = {}, 0
for line in open(PAT):
    a, b = line.rstrip("\n").split("\t")
    if a not in want:
        continue
    p = b.upper().encode()
    maxlen = max(maxlen, len(p))
    rc = p.translate(comp)[::-1]
    seedmap.setdefault(key_of(p), []).append((p, a, "+"))
    if rc != p:
        seedmap.setdefault(key_of(rc), []).append((rc, a, "-"))
seeds = np.array(sorted(seedmap), dtype=np.uint64)
fo = open(OUT, "w")
CH = 12_000_000
def process(name, seq):
    n = len(seq); start = 0
    while start < n:
        end = min(n, start + CH); buf = seq[start:min(n, end + maxlen)]
        if len(buf) >= K:
            arr = code[np.frombuffer(buf, dtype=np.uint8)]
            m = len(buf) - K + 1
            keys = np.zeros(m, dtype=np.uint64); a64 = arr.astype(np.uint64) & np.uint64(3)
            for j in range(K):
                keys <<= np.uint64(2); keys |= a64[j:j + m]
            cs = np.concatenate(([0], np.cumsum(arr == 4, dtype=np.int64)))
            valid = (cs[K:K + m] - cs[:m]) == 0
            idx = np.searchsorted(seeds, keys); idx[idx >= len(seeds)] = len(seeds) - 1
            hit = np.nonzero((seeds[idx] == keys) & valid)[0]
            for p, k in zip(hit.tolist(), keys[hit].tolist()):
                if p >= end - start:
                    continue
                for q, i, strand in seedmap[k]:
                    if buf[p:p + len(q)] == q:
                        fo.write(f"{i}\t{name}\t{start + p}\t{strand}\n")
        start = end
name, parts = None, []
for line in open(FA, "rb"):
    if line[:1] == b">":
        if name is not None:
            process(name, b"".join(parts).upper())
        name, parts = line[1:].split()[0].decode(), []
    else:
        parts.append(line.strip())
process(name, b"".join(parts).upper())
fo.close()
