"""Structural invariants of a delivered GFF3 against its genome.
Usage: c01_gff_invariants.py <gff3[.gz]> <genome.fa (indexed)> <out_prefix>"""
import sys, collections, json
sys.path.insert(0, "lib")
import pysam
from agff import read_gff, spliced, tr, merge, subtract

GFF, FA, OUT = sys.argv[1:4]
fa = pysam.FastaFile(FA)
L = dict(zip(fa.references, fa.lengths))
fs = read_gff(GFF)
V = collections.defaultdict(list)          # violation type -> examples
def bad(k, ex):
    V[k].append(ex)

GENE_T = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
TX_T = {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"}
byid = collections.defaultdict(list)
for f in fs:
    i = f.get("ID")
    if i:
        byid[i].append(f)
    if f.start > f.end or f.start < 1:
        bad("start>end or start<1", (f.ln, f.seq, f.start, f.end, f.type))
    if f.seq not in L:
        bad("unknown seqid", (f.ln, f.seq))
    elif f.end > L[f.seq]:
        bad("end beyond sequence length", (f.ln, f.seq, f.end, L[f.seq]))
    if f.strand not in "+-":
        bad("strand not +/-", (f.ln, f.strand))
    if f.type == "CDS" and f.phase not in ("0", "1", "2"):
        bad("CDS phase missing", (f.ln,))
for i, v in byid.items():
    if len(v) > 1:
        if not (all(x.type == "CDS" for x in v) and len({tuple(x.parents()) for x in v}) == 1):
            bad("duplicate ID (not a multi-segment CDS)", (i, [x.type for x in v][:4]))
def one(i):
    v = byid.get(i)
    return v[0] if v else None
kids = collections.defaultdict(list)
for f in fs:
    for p in f.parents():
        par = one(p)
        if par is None:
            bad("Parent does not exist", (f.ln, f.type, p))
            continue
        kids[p].append(f)
        if par.seq != f.seq or par.strand != f.strand:
            bad("child on other seq/strand than parent", (f.ln, f.type, p))
        if f.start < par.start or f.end > par.end:
            bad(f"child {f.type} outside parent {par.type}", (f.get('ID') or f.ln, p, (f.start, f.end), (par.start, par.end)))
genes = [f for f in fs if f.type in GENE_T]
txs = [f for f in fs if f.type in TX_T]
stats = collections.Counter()
cls_type = {"protein_coding": "gene", "pseudogene": "pseudogene", "transposable_element": "transposable_element_gene",
            "lncRNA": "ncRNA_gene", "ncRNA": "ncRNA_gene"}
for g in genes:
    c = g.get("gene_class")
    stats[("gene type/class", g.type, c)] += 1
    exp = cls_type.get(c, "gene")
    if c and g.type != exp:
        bad("gene feature type inconsistent with gene_class", (g.get("ID"), g.type, c))
    tk = [k for k in kids[g.get("ID")] if k.type in TX_T]
    if not tk:
        bad("gene without transcript", (g.get("ID"),))
        continue
    lo, hi = min(t.start for t in tk), max(t.end for t in tk)
    if (lo, hi) != (g.start, g.end):
        bad("gene span != union of transcript spans", (g.get("ID"), (g.start, g.end), (lo, hi)))
    for t in tk:
        stats[("tx type by class", c, t.type, bool([k for k in kids[t.get('ID')] if k.type == 'CDS']))] += 1
        if c == "pseudogene" and t.type != "pseudogenic_transcript":
            bad("pseudogene with non-pseudogenic transcript", (g.get("ID"), t.type))
        if c == "lncRNA" and t.type != "lnc_RNA":
            bad("lncRNA gene with non-lnc_RNA transcript", (g.get("ID"), t.type))
        if c == "protein_coding" and not [k for k in kids[t.get('ID')] if k.type == 'CDS']:
            bad("protein_coding gene transcript without CDS", (g.get("ID"), t.get("ID"), t.type))
codon = collections.Counter()
for t in txs:
    tid = t.get("ID")
    k = kids[tid]
    ex = sorted((x.start, x.end) for x in k if x.type == "exon")
    cd = sorted((x.start, x.end, x.phase) for x in k if x.type == "CDS")
    utr5 = [(x.start, x.end) for x in k if x.type == "five_prime_UTR"]
    utr3 = [(x.start, x.end) for x in k if x.type == "three_prime_UTR"]
    if not ex:
        bad("transcript without exon", (tid, t.type))
        stats[("transcript without exon", t.type)] += 1
        ex_eff = [(t.start, t.end)]
    else:
        ex_eff = ex
        for a, b in zip(ex, ex[1:]):
            if b[0] <= a[1]:
                bad("overlapping/adjacent-overlap exons in transcript", (tid, a, b))
        if (ex[0][0], ex[-1][1]) != (t.start, t.end):
            bad("transcript span != exon span", (tid, (t.start, t.end), (ex[0][0], ex[-1][1])))
        for a, b in zip(ex, ex[1:]):
            if b[0] == a[1] + 1:
                bad("zero-length intron (abutting exons)", (tid, a, b))
    if not cd:
        if utr5 or utr3:
            bad("UTR without CDS", (tid,))
        continue
    segs = [(a, b) for a, b, _ in cd]
    for a, b in zip(segs, segs[1:]):
        if b[0] <= a[1]:
            bad("overlapping CDS segments", (tid, a, b))
    cs, ce = segs[0][0], segs[-1][1]
    # CDS == exons clipped to [cs, ce]
    clip = merge([(max(a, cs), min(b, ce)) for a, b in ex_eff if b >= cs and a <= ce])
    if clip != merge(segs):
        bad("CDS != exons clipped to CDS span (CDS outside exon or internal gap)", (tid, segs[:3], clip[:3]))
    # UTRs == exons minus CDS, with correct 5'/3' label
    rest = subtract(ex_eff, merge(segs))
    up = [(a, b) for a, b in rest if b < cs]
    dn = [(a, b) for a, b in rest if a > ce]
    exp5, exp3 = (up, dn) if t.strand == "+" else (dn, up)
    if merge(utr5) != merge(exp5) or merge(utr3) != merge(exp3):
        bad("UTRs != exons minus CDS", (tid, sorted(utr5), merge(exp5), sorted(utr3), merge(exp3)))
    # phases
    order = cd if t.strand == "+" else cd[::-1]
    acc = 0
    for a, b, ph in order:
        expph = (3 - acc % 3) % 3
        if str(expph) != ph:
            bad("CDS phase wrong", (tid, (a, b), ph, expph))
        acc += b - a + 1
    if acc % 3:
        bad("CDS length not a multiple of 3", (tid, acc, t.type))
    if t.type != "mRNA":
        bad("CDS under non-mRNA transcript", (tid, t.type))
    s = spliced(fa, t.seq, segs, t.strand)
    p = tr(s)
    st, sp = s[:3].upper(), s[-3:].upper()
    codon[("start", st == "ATG")] += 1
    codon[("stop", sp in ("TAA", "TAG", "TGA"))] += 1
    if "*" in p[:-1]:
        bad("internal stop codon", (tid, p.index("*")))
    if "X" in p:
        codon[("has X (N in CDS)",)] += 1
with open(OUT + ".json", "w") as fo:
    json.dump({k: [len(v), v[:20]] for k, v in V.items()}, fo, indent=1, default=str)
print(GFF.split("/")[-1], "features", len(fs), "genes", len(genes), "transcripts", len(txs))
for k, v in sorted(V.items()):
    print(f"  VIOLATION {k}: {len(v)}  e.g. {v[:2]}")
print("  codons:", dict(codon))
for k, v in sorted(stats.items(), key=str):
    print("  ", k, v)
