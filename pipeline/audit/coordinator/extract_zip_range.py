#!/usr/bin/env python3
"""Extract entries from the leading byte range of a zip (local file headers), without the central directory.
Usage: extract_zip_range.py <head.bin> <outdir> <name substring> [...]"""
import os, struct, sys, zlib
src, outdir, wants = sys.argv[1], sys.argv[2], sys.argv[3:]
os.makedirs(outdir, exist_ok=True)
with open(src, "rb") as f:
    size = os.path.getsize(src); pos = 0
    while pos + 30 <= size:
        f.seek(pos); h = f.read(30)
        if h[:4] != b"PK\x03\x04": break
        flag, comp = struct.unpack("<HH", h[6:10]); csize, usize = struct.unpack("<II", h[18:26]); fl, el = struct.unpack("<HH", h[26:30])
        name = f.read(fl).decode("utf8", "replace"); f.read(el)
        data_start = pos + 30 + fl + el
        if flag & 8: raise SystemExit("data descriptor entries not supported")
        if any(w in name for w in wants) and not name.endswith("/"):
            out = os.path.join(outdir, os.path.basename(name))
            if data_start + csize > size: print("incomplete:", name); break
            d = zlib.decompressobj(-15) if comp == 8 else None
            with open(out, "wb") as fo:
                left = csize
                while left:
                    chunk = f.read(min(1 << 22, left)); left -= len(chunk)
                    fo.write(d.decompress(chunk) if d else chunk)
                if d: fo.write(d.flush())
            print("extracted", out, os.path.getsize(out), "expected", usize)
        pos = data_start + csize
