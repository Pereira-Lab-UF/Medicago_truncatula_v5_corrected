#!/usr/bin/env python3
"""Test C (part 4): MtExpress V3 (INRAE; 1,899 RNA-seq samples, 620 groups, 77 projects incl. nodules, seeds, flowers),
release 'zz_complete_dataset', TMM-normalised salmon values for r1.9 gene IDs. Per gene: max TMM, number of samples with
TMM >= 1 / >= 5, number of projects with >= 2 samples >= 1, top groups. Resumable; stores summaries only.
Usage: C_mtexpress.py <gene_list.tsv: gene_id<TAB>set> <out.tsv>"""
import sys, time, urllib.request, os
B = "https://lipm-browsers.toulouse.inrae.fr/expression-atlas-api/public/v3/zz_complete_dataset/{}/byReplicate"
genes = [l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if l.strip()]
out = sys.argv[2]
done = set()
if os.path.exists(out):
    done = {l.split("\t")[0] for l in open(out)}
fo = open(out, "a")
if not done:
    fo.write("gene_id\tset\tn_samples\tmax_tmm\tn_ge1\tn_ge5\tn_proj_ge1x2\ttop_groups\n")
import threading, concurrent.futures
lock = threading.Lock()
def one(gs):
    g, s = gs
    txt = ""
    for attempt in range(3):
        try:
            req = urllib.request.Request(B.format(g), headers={"User-Agent": "audit-script/1.0"})
            txt = urllib.request.urlopen(req, timeout=120).read().decode()
            break
        except Exception:
            time.sleep(5)
    L = txt.split("\n")
    try:
        i = next(k for k, l in enumerate(L) if l.startswith("#tmm"))
        hdr = L[i].split("\t")[1:]
        val = [float(x) for x in L[i + 1].split("\t")[1:]]
    except Exception:
        row = f"{g}\t{s}\tNA\tNA\tNA\tNA\tNA\t\n"
    else:
        proj = {}
        for h, v in zip(hdr, val):
            p = h.split(":")[0]
            if v >= 1:
                proj[p] = proj.get(p, 0) + 1
        top = sorted(zip(val, hdr), reverse=True)[:3]
        row = (f"{g}\t{s}\t{len(val)}\t{max(val):.3f}\t{sum(v >= 1 for v in val)}\t{sum(v >= 5 for v in val)}\t"
               f"{sum(1 for p, n in proj.items() if n >= 2)}\t" + "; ".join(f"{h}={v:.1f}" for v, h in top) + "\n")
    with lock:
        fo.write(row); fo.flush()
todo = [gs for gs in genes if gs[0] not in done]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
    list(ex.map(one, todo))
print("done")
