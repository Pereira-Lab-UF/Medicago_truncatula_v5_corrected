#!/usr/bin/env python3
"""Structural check of GTF files (as written by gff_to_gtf.py): unique gene IDs, each transcript in one gene, on the
gene's chromosome and strand and within its bounds, with exons inside the transcript, not overlapping each other, and
spanning it exactly. Usage: check_gtf.py <file.gtf.gz> [...]"""
import gzip, re, sys, collections
for path in sys.argv[1:]:
    gene, tx, txg, err = {}, {}, {}, collections.Counter()
    exons = collections.defaultdict(list)
    for line in gzip.open(path, "rt"):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) != 9: err["ncol"] += 1; continue
        g = re.search(r'gene_id "([^"]+)"', f[8]); 
        if not g: err["no gene_id"] += 1; continue
        g = g.group(1); s, e = int(f[3]), int(f[4])
        if s > e or s < 1: err["bad coords"] += 1
        if f[2] == "gene":
            if g in gene: err["dup gene"] += 1
            gene[g] = (f[0], f[6], s, e); continue
        t = re.search(r'transcript_id "([^"]+)"', f[8])
        if not t: err["no transcript_id"] += 1; continue
        t = t.group(1)
        if t in txg and txg[t] != g: err["tx in 2 genes"] += 1
        txg[t] = g
        if f[2] == "transcript": tx[t] = (f[0], f[6], s, e)
        elif f[2] == "exon": exons[t].append((f[0], f[6], s, e))
    for t, (c, st, s, e) in tx.items():
        gc, gs_, gs, ge = gene[txg[t]]
        if (c, st) != (gc, gs_) or s < gs or e > ge: err["tx outside gene"] += 1
        ex = exons.get(t, [])
        if not ex: err["tx without exon"] += 1
        if any((x[0], x[1]) != (c, st) or x[2] < s or x[3] > e for x in ex): err["exon outside tx"] += 1
        ex = sorted(ex, key=lambda x: x[2])
        if any(ex[i][3] >= ex[i + 1][2] for i in range(len(ex) - 1)): err["overlapping exons in tx"] += 1
        if ex and (ex[0][2] != s or ex[-1][3] != e): err["tx bounds != exon bounds"] += 1
    print(path.split("/")[-1], len(gene), "genes", len(tx), "tx", dict(err) or "OK")
