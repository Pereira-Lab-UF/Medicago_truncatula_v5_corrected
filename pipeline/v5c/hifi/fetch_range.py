#!/usr/bin/env python3
"""Fetch the bytes [start, end) of a URL in parallel byte-range chunks (curl, with retries) and write them to stdout in
order. For slow or unstable links, and for files that are too large to store: the output is piped into the next program.

Usage: fetch_range.py <url> <start> <end or 0 = end of file> <workers> <chunk_mb> <tmpdir>
"""
import concurrent.futures as cf
import os
import subprocess
import sys
import time

url, start, end = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
workers, chunk, tmp = int(sys.argv[4]), int(sys.argv[5]) << 20, sys.argv[6]
os.makedirs(tmp, exist_ok=True)


def size():
    for _ in range(20):
        out = subprocess.run(["curl", "-sS", "-I", "--max-time", "60", url], capture_output=True, text=True).stdout
        for line in out.splitlines():
            if line.lower().startswith("content-length:"):
                n = int(line.split(":")[1])
                if n > 1000:
                    return n
        time.sleep(5)
    raise SystemExit("no size")


total = size()
end = min(end, total) if end else total
ranges = [(a, min(a + chunk, end) - 1) for a in range(start, end, chunk)]


def get(i):
    """one chunk; a connection that is reset or stalls is dropped and the rest of the chunk is asked for again"""
    a, b = ranges[i]
    path, piece = os.path.join(tmp, f"part{i}"), os.path.join(tmp, f"part{i}.piece")
    open(path, "wb").close()
    for attempt in range(400):
        have = os.path.getsize(path)
        if have == b - a + 1:
            return path
        if os.path.exists(piece):
            os.remove(piece)
        subprocess.run(["curl", "-sS", "--connect-timeout", "30", "--max-time", "900", "--speed-limit", "20000", "--speed-time", "20",
                        "-r", f"{a + have}-{b}", "-o", piece, url], capture_output=True)
        got = os.path.getsize(piece) if os.path.exists(piece) else 0
        if 0 < got <= b - a + 1 - have:              # keep what arrived, also from a connection that broke
            with open(path, "ab") as fo, open(piece, "rb") as fi:
                fo.write(fi.read())
            os.remove(piece)
            continue
        time.sleep(min(30, 1 + attempt))
    raise RuntimeError(f"chunk {i} failed")


out = sys.stdout.buffer
t0 = time.time()
with cf.ThreadPoolExecutor(workers) as ex:
    pending = {}
    nxt = 0
    for i in range(len(ranges)):
        pending[i] = ex.submit(get, i)
        while len(pending) >= workers * 2 or (i == len(ranges) - 1 and pending):
            path = pending.pop(nxt).result()
            with open(path, "rb") as f:
                out.write(f.read())
            os.remove(path)
            nxt += 1
            if nxt % 10 == 0 or nxt == len(ranges):
                done = ranges[nxt - 1][1] + 1 - start
                print(f"{done / 1e9:.2f} of {(end - start) / 1e9:.2f} GB, {done / 1e6 / (time.time() - t0):.2f} MB/s",
                      file=sys.stderr, flush=True)
out.flush()
print("FETCH_DONE", file=sys.stderr, flush=True)
