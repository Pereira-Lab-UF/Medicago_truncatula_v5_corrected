"""Segment-level sweep: any two CDS segments of DIFFERENT genes overlapping on the same seq+strand (and opposite strand)."""
import gzip, collections, sys
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
path = sys.argv[1] if len(sys.argv) > 1 else S + "/v5c/bundle/MtrunA17r5.0c_bundle/annotation/MtrunA17r5.0c.gff3.gz"
op = gzip.open if path.endswith(".gz") else open
par, cls, segs = {}, {}, []
for l in op(path, "rt"):
    if l.startswith("#"): continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    if f[2] in ("gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"): cls[a["ID"]] = a.get("gene_class", "")
    elif f[2] in ("mRNA",): par[a["ID"]] = a["Parent"]
    elif f[2] == "CDS": segs.append((f[0], f[6], int(f[3]), int(f[4]), a["Parent"]))
for mode in ("same strand", "any strand"):
    ev = sorted(((s, st if mode == "same strand" else "*", a, b, par[t]) for s, st, a, b, t in segs))
    pairs = set(); act = []; cur = None
    for s, st, a, b, g in ev:
        if (s, st) != cur: act = []; cur = (s, st)
        act = [x for x in act if x[1] >= a]
        for a2, b2, g2 in act:
            if g2 != g: pairs.add(tuple(sorted((g, g2))))
        act.append((a, b, g))
    pc = {p for p in pairs if cls[p[0]] == cls[p[1]] == "protein_coding"}
    print(f"{mode}: gene pairs with overlapping CDS segments: {len(pairs)} (both protein_coding: {len(pc)})", sorted(pairs)[:3])
