#!/usr/bin/env python3
"""Independent structural check of a GFF3 against a genome. usage: s1_structure.py <gff3> <genome.fa> <outprefix> [masked.bed]"""
import sys, collections, re
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from rv_lib import fasta, attrs, gff, revcomp, xlate

GFF, FA, OUT = sys.argv[1:4]
BED = sys.argv[4] if len(sys.argv) > 4 else None
G = fasta(FA)
LEN = {k: len(v) for k, v in G.items()}
masked = collections.defaultdict(list)
if BED:
    for l in open(BED):
        f = l.split("\t")
        masked[f[0]].append((int(f[1]), int(f[2])))
GT = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
TT = {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"}
CT = {"exon", "CDS", "five_prime_UTR", "three_prime_UTR"}
err = collections.Counter()
ex_err = collections.defaultdict(list)


def E(kind, what):
    err[kind] += 1
    if len(ex_err[kind]) < 8:
        ex_err[kind].append(what)


genes, txs = {}, {}
kids = collections.defaultdict(lambda: collections.defaultdict(list))   # tx -> type -> [(s,e,phase)]
gene_tx = collections.defaultdict(list)
gene_extra = collections.defaultdict(list)
types = collections.Counter()
ids = collections.Counter()
order = []
seqregion = {}
for l in open(GFF):
    if l.startswith("##sequence-region"):
        p = l.split()
        seqregion[p[1]] = int(p[3])
for k, v in seqregion.items():
    if LEN.get(k) != v:
        E("sequence-region length != genome", f"{k} {v} {LEN.get(k)}")
for k in LEN:
    if k not in seqregion:
        E("genome sequence without sequence-region", k)
cds_ids = collections.defaultdict(set)
for n, f, line in gff(GFF):
    if f is None:
        E("line without 9 columns", str(n)); continue
    seq, src, typ, s, e, sc, st, ph, a = f
    s, e = int(s), int(e)
    a = attrs(a)
    types[(typ, src)] += 1
    if seq not in LEN:
        E("unknown seqid", f"{n} {seq}"); continue
    if not (1 <= s <= e <= LEN[seq]):
        E("coordinates outside sequence or start>end", f"{n} {seq}:{s}-{e}")
    if st not in "+-":
        E("strand not +/-", f"{n} {typ} {st}")
    for ms, me in masked.get(seq, ()):
        if s <= me and e > ms:
            E("feature on masked region", f"{n} {seq}:{s}-{e} {a.get('ID')}")
    i = a.get("ID")
    if typ in GT:
        if i in genes: E("duplicate gene ID", i)
        genes[i] = (seq, s, e, st, typ, a, src)
        order.append(i)
        if "Parent" in a: E("gene with Parent", i)
    elif typ in TT:
        if i in txs or i in genes: E("duplicate transcript ID", i)
        txs[i] = (seq, s, e, st, typ, a, src)
        gene_tx[a.get("Parent")].append(i)
    elif typ in CT:
        p = a.get("Parent", "")
        if "," in p: E("multi-parent child", f"{n} {p}")
        kids[p][typ].append((s, e, ph, seq, st))
        if typ == "CDS":
            cds_ids[i].add(p)
            if ph not in "012": E("CDS phase not 0/1/2", f"{n} {p} {ph}")
        elif typ == "exon":
            ids[i] += 1
            if ph != ".": E("exon with phase", f"{n}")
    elif typ == "miRNA":
        gene_extra[a.get("Parent")].append((seq, s, e, st, a))
        ids[i] += 1
    else:
        E("unexpected feature type", f"{n} {typ}")
for i, c in ids.items():
    if c > 1: E("duplicate exon/miRNA ID", i)
for i, ps in cds_ids.items():
    if len(ps) > 1: E("CDS ID shared between transcripts", f"{i} {sorted(ps)[:3]}")
    if i is None: E("CDS without ID", "")
both = set(genes) & set(txs)
if both: E("ID used for gene and transcript", sorted(both)[:3])
# parents
for t, (seq, s, e, st, typ, a, src) in txs.items():
    p = a.get("Parent")
    if p not in genes:
        E("transcript parent missing", t); continue
    g = genes[p]
    if g[0] != seq or g[3] != st: E("transcript seq/strand != gene", t)
    if s < g[1] or e > g[2]: E("transcript outside gene span", t)
for p in kids:
    if p not in txs: E("child feature with unknown parent transcript", p)
for p in gene_extra:
    if p not in genes: E("miRNA parent is not a gene", str(p))
    else:
        g = genes[p]
        for seq, s, e, st, a in gene_extra[p]:
            if seq != g[0] or st != g[3] or s < g[1] or e > g[2]: E("miRNA outside its gene", a.get("ID"))
# gene level
cls_type = collections.Counter()
for gid, (seq, s, e, st, typ, a, src) in genes.items():
    ts = gene_tx.get(gid, [])
    if not ts:
        E("gene without transcript", gid); continue
    lo, hi = min(txs[t][1] for t in ts), max(txs[t][2] for t in ts)
    if (lo, hi) != (s, e): E("gene span != union of transcripts", f"{gid} {s}-{e} vs {lo}-{hi}")
    cls_type[(a.get("gene_class"), typ, src, a.get("gene_source"), ",".join(sorted({txs[t][4] for t in ts})))] += 1
# order check: sorted by seq, start
prev = None
for gid in order:
    k = (genes[gid][0], genes[gid][1])
    if prev and k < prev: E("genes not sorted", gid)
    prev = k
# transcripts
CANON = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}
sp = collections.Counter()
sp_ex = collections.defaultdict(list)
intron_len = collections.defaultdict(collections.Counter)
cds_stat = collections.Counter()
rows = []
prot_out = open(OUT + ".proteins.faa", "w")
for t, (seq, s, e, st, typ, a, src) in txs.items():
    gid = a.get("Parent")
    if gid not in genes: continue
    ga = genes[gid][5]
    gsrc, gcls = ga.get("gene_source", ""), ga.get("gene_class", "")
    k = kids.get(t, {})
    ex = sorted((x[0], x[1]) for x in k.get("exon", []))
    for typ2 in k:
        for x in k[typ2]:
            if x[3] != seq or x[4] != st: E("child seq/strand != transcript", f"{t} {typ2}")
    if not ex:
        E("transcript without exon", t); continue
    if (ex[0][0], ex[-1][1]) != (s, e): E("transcript span != exons", f"{t} {s}-{e} vs {ex[0][0]}-{ex[-1][1]}")
    for i in range(len(ex) - 1):
        if ex[i + 1][0] <= ex[i][1]: E("overlapping exons", t)
        elif ex[i + 1][0] == ex[i][1] + 1: E("abutting exons (0-bp intron)", t)
    # introns
    origin = src + "|" + gsrc
    for i in range(len(ex) - 1):
        a_, b_ = ex[i][1], ex[i + 1][0]
        L = b_ - a_ - 1
        d, ac = G[seq][a_:a_ + 2].upper(), G[seq][b_ - 3:b_ - 1].upper()
        if st == "-": d, ac = revcomp(ac), revcomp(d)
        c = "GT-AG" if (d, ac) == ("GT", "AG") else "GC-AG" if (d, ac) == ("GC", "AG") else "AT-AC" if (d, ac) == ("AT", "AC") else "other"
        if L < 4: c = "tiny(<4bp)"
        sp[(origin, typ, c)] += 1
        intron_len[origin]["<10" if L < 10 else "<30" if L < 30 else "<60" if L < 60 else ">=60"] += 1
        if c in ("other", "tiny(<4bp)") and len(sp_ex[(origin, typ, c)]) < 2000:
            sp_ex[(origin, typ, c)].append(f"{t}\t{seq}:{a_ + 1}-{b_ - 1}\t{st}\t{d}-{ac}\t{L}")
    cds = sorted((x[0], x[1], x[2]) for x in k.get("CDS", []))
    utr5 = sorted((x[0], x[1]) for x in k.get("five_prime_UTR", []))
    utr3 = sorted((x[0], x[1]) for x in k.get("three_prime_UTR", []))
    if typ != "mRNA":
        if cds or utr5 or utr3: E("non-mRNA transcript with CDS/UTR", f"{t} {typ}")
        continue
    if not cds:
        cds_stat[(origin, gcls, "mRNA without CDS")] += 1
        rows.append((gid, t, origin, gcls, "noCDS", 0, "", "", "", ""))
        continue
    # CDS nesting in exons: each CDS in one exon; internal boundaries coincide with exon boundaries
    j = 0
    okn = True
    for ci, (cs, ce, ph) in enumerate(cds):
        while j < len(ex) and ex[j][1] < cs: j += 1
        if j >= len(ex) or not (ex[j][0] <= cs and ce <= ex[j][1]):
            okn = False; break
        if ci > 0 and cs != ex[j][0]: okn = False
        if ci < len(cds) - 1 and ce != ex[j][1]: okn = False
        if ci > 0 and cds[ci - 1][1] >= cs: okn = False
    # consecutive CDS segments must be in consecutive exons
    if okn:
        idx = []
        for cs, ce, ph in cds:
            idx.append(next(i for i, x in enumerate(ex) if x[0] <= cs and ce <= x[1]))
        if idx != list(range(idx[0], idx[0] + len(idx))): okn = False
    if not okn: E("CDS not nested in / contiguous over exons", t)
    # UTR + CDS = exons
    cov = sorted([(x[0], x[1]) for x in cds] + utr5 + utr3)
    m = []
    for x in cov:
        if m and x[0] <= m[-1][1]: E("CDS/UTR overlap", t)
        if m and x[0] == m[-1][1] + 1: m[-1][1] = x[1]
        else: m.append([x[0], x[1]])
    if [tuple(x) for x in m] != ex: E("CDS+UTR != exons", t)
    lo, hi = cds[0][0], cds[-1][1]
    for u in utr5:
        if (st == "+" and u[1] >= lo) or (st == "-" and u[0] <= hi): E("5'UTR on wrong side", t)
    for u in utr3:
        if (st == "+" and u[0] <= hi) or (st == "-" and u[1] >= lo): E("3'UTR on wrong side", t)
    # phases
    segs = cds if st == "+" else cds[::-1]
    acc = 0
    for cs, ce, ph in segs:
        exp = (3 - acc % 3) % 3
        if str(exp) != ph:
            E("wrong CDS phase", f"{t} {cs}-{ce} {ph} expected {exp}"); break
        acc += ce - cs + 1
    nt = "".join(G[seq][cs - 1:ce] for cs, ce, ph in cds).upper()
    if st == "-": nt = revcomp(nt)
    p = xlate(nt)
    flags = []
    if len(nt) % 3: flags.append("len%3")
    if "*" in p[:-1]: flags.append("internal_stop")
    if not nt.startswith("ATG"): flags.append("no_ATG")
    if not p.endswith("*"): flags.append("no_stop")
    if "N" in nt: flags.append("N_in_CDS")
    if "X" in p: flags.append("X")
    fl = ",".join(flags) or "ok"
    cds_stat[(origin, gcls, fl)] += 1
    rows.append((gid, t, origin, gcls, fl, len(nt), nt[:3], nt[-3:], str(len(p.rstrip("*"))), ""))
    prot_out.write(f">{t} gene={gid} class={gcls} source={gsrc} status={fl}\n{p.rstrip('*')}\n")
prot_out.close()
# genes: protein_coding must have a CDS-bearing mRNA
has_cds = collections.defaultdict(int)
for r in rows:
    if r[4] != "noCDS": has_cds[r[0]] += 1
n_pc_nocds = [g for g, v in genes.items() if v[5].get("gene_class") == "protein_coding" and not has_cds.get(g)]
if n_pc_nocds: E("protein_coding gene without CDS", ",".join(n_pc_nocds[:5]) + f" n={len(n_pc_nocds)}")
with open(OUT + ".report.txt", "w") as fo:
    def P(*x):
        print(*x); print(*x, file=fo)
    P("genes", len(genes), "transcripts", len(txs))
    P("\nfeature types (type, source):")
    for k, v in sorted(types.items()): P("  ", v, *k)
    P("\ngene_class / gene feature type / source / gene_source / transcript types:")
    for k, v in sorted(cls_type.items(), key=lambda x: str(x)): P("  ", v, *k)
    P("\nERRORS:")
    for k, v in sorted(err.items()): P("  ", v, k, "| e.g.", ex_err[k][:4])
    if not err: P("   none")
    P("\nCDS status by (transcript source|gene_source, gene_class, status):")
    for k, v in sorted(cds_stat.items()): P("  ", v, *k)
    P("\nsplice sites by (transcript source|gene_source, transcript type, class):")
    for k, v in sorted(sp.items()): P("  ", v, *k)
    P("\nintron length bins by origin:")
    for k, v in sorted(intron_len.items()): P("  ", k, dict(v))
with open(OUT + ".tx.tsv", "w") as fo:
    fo.write("gene\ttranscript\torigin\tgene_class\tcds_status\tcds_len\tfirst\tlast\taa\tx\n")
    for r in rows: fo.write("\t".join(map(str, r)) + "\n")
with open(OUT + ".noncanonical_introns.tsv", "w") as fo:
    for k, v in sp_ex.items():
        for x in v: fo.write("\t".join(k) + "\t" + x + "\n")
