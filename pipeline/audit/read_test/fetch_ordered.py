#!/usr/bin/env python3
"""Fetch the first <max_bytes> of a URL in parallel byte-range chunks (curl, with retries) and write them to stdout in
order. For slow or unstable links. Usage: fetch_ordered.py <url> <max_bytes or 0=all> [workers=4] [chunk_mb=16] <tmpdir>"""
import concurrent.futures as cf
import os
import subprocess
import sys
import time

url, maxb = sys.argv[1], int(sys.argv[2])
workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
chunk = (int(sys.argv[4]) if len(sys.argv) > 4 else 16) << 20
tmp = sys.argv[5]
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
if maxb:
    total = min(total, maxb)
ranges = [(a, min(a + chunk, total) - 1) for a in range(0, total, chunk)]


def get(i):
    a, b = ranges[i]
    path = os.path.join(tmp, f"part{i}")
    for attempt in range(60):
        subprocess.run(["curl", "-sS", "--max-time", "600", "-r", f"{a}-{b}", "-o", path, url], capture_output=True)
        if os.path.exists(path) and os.path.getsize(path) == b - a + 1:
            return path
        time.sleep(min(60, 3 * (attempt + 1)))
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
            if nxt % 20 == 0:
                done = ranges[nxt - 1][1] + 1
                print(f"{done / 1e9:.2f} of {total / 1e9:.2f} GB, {done / 1e6 / (time.time() - t0):.2f} MB/s", file=sys.stderr, flush=True)
out.flush()
print("FETCH_DONE", file=sys.stderr)
