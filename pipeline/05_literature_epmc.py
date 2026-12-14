#!/usr/bin/env python3
"""Count Europe PMC articles that mention each gene's Mt4.0 identifier(s).

v5 locus tags (MtrunA17_Chr...) are not tokenised by the Europe PMC index, but the
Mt4.0v2 IDs (Medtr...) that most Medicago papers use are. The v5->v4 correspondence
comes from the INRAE minimap2 tables (01_prepare_inputs.py, column mt4_gene_ids).

Usage: 05_literature_epmc.py <genes.tsv> <out.tsv> [threads]
Resumable: genes already present in <out.tsv> are skipped.
"""
import concurrent.futures as cf
import csv
import os
import sys
import time

import requests

genes_tsv, out = sys.argv[1], sys.argv[2]
threads = int(sys.argv[3]) if len(sys.argv) > 3 else 4
URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

done = set()
if os.path.exists(out):
    with open(out) as fh:
        done = {l.split("\t")[0] for l in fh}

todo = []
with open(genes_tsv) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        ids = [x for x in (r.get("mt4_gene_ids") or "").split("|") if x.startswith("Medtr")][:4]
        if ids and r["gene_id"] not in done:
            todo.append((r["gene_id"], ids))

sess = requests.Session()


def query(item):
    gid, ids = item
    q = " OR ".join(f'"{i}"' for i in ids)
    for attempt in range(5):
        try:
            r = sess.get(URL, params=dict(query=q, format="json", pageSize=25, resultType="lite"), timeout=60)
            if r.status_code == 200:
                d = r.json()
                pm = [x.get("pmid") or x.get("id") for x in d.get("resultList", {}).get("result", [])]
                return gid, ",".join(ids), d.get("hitCount", 0), ";".join(p for p in pm if p)
        except (requests.RequestException, ValueError):
            pass
        time.sleep(2 ** attempt)
    return gid, ",".join(ids), -1, ""


with open(out, "a") as fo, cf.ThreadPoolExecutor(threads) as ex:
    for i, res in enumerate(ex.map(query, todo)):
        fo.write("\t".join(map(str, res)) + "\n")
        if i % 500 == 0:
            fo.flush()
            print(i, len(todo), flush=True)
