#!/usr/bin/env python3
"""Read a part of an unaligned BAM file (PacBio HiFi reads) as a byte stream on stdin and write the read sequences to
stdout, one per line. The file is never stored: the bytes come from fetch_range.py.

The stream holds the bytes of the file from offset <start>. It may start and end anywhere:
  - the first complete BGZF block at or after <start> is found by its header (and by the header of the block after it);
  - blocks are read as long as they start before <end> (give the fetcher 128 kb more than <end>);
  - with start = 0 the BAM header is parsed; otherwise the first record is found by the fixed fields of an unaligned
    record (refID = -1, pos = -1, no CIGAR, flag 4, mate fields -1/-1/0) and by the record that must follow it.
A read that crosses the border between two parts is lost in both; nothing is read twice.

Usage: bam2seq.py <start> <end or 0> < bytes > sequences     (statistics on stderr)
"""
import struct
import sys
import zlib

import numpy as np

START, END = int(sys.argv[1]), int(sys.argv[2])
LUT = "=ACMGRSVTWYHKDBN"
LUT16 = np.array([ord(LUT[b >> 4]) | (ord(LUT[b & 15]) << 8) for b in range(256)], dtype="<u2")
MAGIC = b"\x1f\x8b\x08\x04"
inp, out = sys.stdin.buffer, sys.stdout.buffer
buf = bytearray()
bufoff = START           # file offset of buf[0]
eof = False


def need(n):
    """make sure that buf holds n bytes; False at the end of the stream"""
    global eof
    while len(buf) < n and not eof:
        chunk = inp.read(1 << 20)
        if not chunk:
            eof = True
        else:
            buf.extend(chunk)
    return len(buf) >= n


def block_at(i):
    """total size of the BGZF block that starts at buf[i], or 0 if there is no block header there"""
    if not need(i + 18) or buf[i:i + 4] != MAGIC or buf[i + 12:i + 16] != b"BC\x02\x00":
        return 0
    return struct.unpack_from("<H", buf, i + 16)[0] + 1


def blocks():
    """yield the uncompressed data of consecutive BGZF blocks"""
    global bufoff
    i = 0
    if START:
        while True:                                   # first block header that is followed by another block header
            if not need(i + 4):
                return
            j = buf.find(MAGIC, i)
            if j < 0:
                del buf[:max(0, len(buf) - 3)]
                bufoff += i
                i = 0
                if not need(4) or eof:
                    return
                continue
            n = block_at(j)
            if n and need(j + n + 18) and block_at(j + n):
                i = j
                break
            i = j + 1
    while True:
        if END and bufoff + i >= END:
            return
        n = block_at(i)
        if not n or not need(i + n):
            return
        xlen = struct.unpack_from("<H", buf, i + 10)[0]
        data = zlib.decompress(bytes(buf[i + 12 + xlen:i + n - 8]), -15)
        i += n
        if i > (4 << 20):
            del buf[:i]
            bufoff += i
            i = 0
        yield data


def plausible(d, p):
    """is there an unaligned BAM record at d[p]? -> its total length (with the 4-byte size field) or 0"""
    if p + 36 > len(d):
        return 0
    bs, refid, pos, lrn, mapq, binn, ncig, flag, lseq, nref, npos, tlen = struct.unpack_from("<iiiBBHHHiiii", d, p)
    if refid != -1 or pos != -1 or ncig != 0 or not flag & 4 or nref != -1 or npos != -1 or tlen != 0:
        return 0
    if not (0 < lseq < 500000 and 2 <= lrn):
        return 0
    core = 32 + lrn + (lseq + 1) // 2 + lseq
    if not core <= bs < core + 200000:
        return 0
    return bs + 4


data = bytearray()
reads = bases = skipped = 0
synced = False
gen = blocks()
for blk in gen:
    data.extend(blk)
    p = 0
    if not synced:
        if START == 0:
            if len(data) < 12:
                continue
            assert data[:4] == b"BAM\x01", "not a BAM file"
            lt = struct.unpack_from("<i", data, 4)[0]
            if len(data) < 12 + lt:
                continue
            p = 8 + lt
            nref = struct.unpack_from("<i", data, p)[0]
            p += 4
            assert nref == 0, "the BAM file has reference sequences: not an unaligned file"
            synced = True
        else:
            if len(data) < (1 << 20):                 # a read of 20 kb takes about 35 kb: look in 1 Mb
                continue
            q = 0
            while q + 36 <= len(data):
                n = plausible(data, q)
                if n and q + n + 36 <= len(data) and plausible(data, q + n):
                    break
                q += 1
            else:
                raise SystemExit("no BAM record found in the first megabyte")
            skipped = q
            p = q
            synced = True
    while p + 4 <= len(data):
        bs = struct.unpack_from("<i", data, p)[0]
        if p + 4 + bs > len(data):
            break
        lrn = data[p + 12]
        ncig = struct.unpack_from("<H", data, p + 16)[0]
        lseq = struct.unpack_from("<i", data, p + 20)[0]
        o = p + 36 + lrn + 4 * ncig
        seq = LUT16[np.frombuffer(data, dtype=np.uint8, count=(lseq + 1) // 2, offset=o)].tobytes()[:lseq]
        out.write(seq)
        out.write(b"\n")
        reads += 1
        bases += lseq
        p += 4 + bs
    del data[:p]
out.flush()
print(f"BAM2SEQ start {START} end {END} reads {reads} bases {bases} skipped_bytes {skipped} left_over {len(data)}", file=sys.stderr, flush=True)
