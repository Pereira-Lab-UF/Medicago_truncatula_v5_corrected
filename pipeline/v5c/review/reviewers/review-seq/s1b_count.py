#!/usr/bin/env python3
"""review-seq: own exact counter of probes in a genome (both strands, overlapping matches), numpy 2-bit k-mer keys.
Independent of pipeline/audit/read_test/probecount.c. Usage: s1b_count.py <patterns.tsv> <genome.fa[.gz]> <out.tsv>"""
import gzip
import sys

import numpy as np

PAT, FA, OUT = sys.argv[1:4]
K = 31
CHUNK = 12_000_000
comp = bytes.maketrans(b"ACGT", b"TGCA")
ids, pats = [], []
for line in open(PAT):
    a, b = line.rstrip("\n").split("\t")
    ids.append(a)
    pats.append(b.upper().encode())
counts = np.zeros(len(ids), dtype=np.int64)
code = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    code[ch] = i
    code[ord(chr(ch).lower())] = i


def key_of(s):
    k = 0
    for ch in s[:K]:
        k = (k << 2) | int(code[ch])
    return k


seedmap = {}
maxlen = 0
for i, p in enumerate(pats):
    if len(p) < K or set(p) - set(b"ACGT"):
        counts[i] = -1
        continue
    maxlen = max(maxlen, len(p))
    rc = p.translate(comp)[::-1]
    for q in ({p, rc}):
        seedmap.setdefault(key_of(q), []).append((q, i))
seeds = np.array(sorted(seedmap), dtype=np.uint64)
print("patterns", len(ids), "seeds", len(seeds), "maxlen", maxlen, file=sys.stderr)


def scan(buf):
    """buf: bytes (upper or lower); count all matches that START in buf[:len(buf)] (caller handles overlap)"""
    n = len(buf)
    if n < K:
        return []
    arr = code[np.frombuffer(buf, dtype=np.uint8)]
    bad = (arr == 4)
    m = n - K + 1
    keys = np.zeros(m, dtype=np.uint64)
    a64 = arr.astype(np.uint64) & np.uint64(3)
    for j in range(K):
        keys <<= np.uint64(2)
        keys |= a64[j:j + m]
    cs = np.concatenate(([0], np.cumsum(bad, dtype=np.int64)))
    valid = (cs[K:K + m] - cs[:m]) == 0
    idx = np.searchsorted(seeds, keys)
    idx[idx >= len(seeds)] = len(seeds) - 1
    hit = np.nonzero((seeds[idx] == keys) & valid)[0]
    return hit, keys[hit]


def process(seq, final_counts):
    """seq: bytes of one whole sequence"""
    seq = seq.upper()
    n = len(seq)
    start = 0
    while start < n:
        end = min(n, start + CHUNK)
        ext = min(n, end + maxlen)          # allow matches starting before `end` to extend past it
        buf = seq[start:ext]
        r = scan(buf)
        if len(r):
            hit, hk = r
            for p, k in zip(hit.tolist(), hk.tolist()):
                if p >= end - start:        # starts in the next chunk
                    continue
                for q, i in seedmap[k]:
                    if buf[p:p + len(q)] == q:
                        final_counts[i] += 1
        start = end


op = gzip.open if FA.endswith(".gz") else open
name, parts, nseq, nb = None, [], 0, 0
with op(FA, "rb") as fh:
    for line in fh:
        if line[:1] == b">":
            if name is not None:
                s = b"".join(parts)
                process(s, counts)
                nseq += 1
                nb += len(s)
                print(name, len(s), file=sys.stderr, flush=True) if len(s) > 5_000_000 else None
            name, parts = line[1:].split()[0].decode(), []
        else:
            parts.append(line.strip())
    s = b"".join(parts)
    process(s, counts)
    nseq += 1
    nb += len(s)
with open(OUT, "w") as fo:
    for i, c in zip(ids, counts.tolist()):
        fo.write(f"{i}\t{c}\n")
    fo.write(f"#reads\t{nseq}\n#bases\t{nb}\n")
