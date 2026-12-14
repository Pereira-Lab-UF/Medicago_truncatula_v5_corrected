#!/usr/bin/env python3
"""v5c step 9b (release 2): structural checks of a built bundle. Written apart from the code that makes the files
(own GFF3/GTF/FASTA parsing), so that it does not repeat their assumptions.

Checks, each reported as ok or FAILED with a count:
  genome      42 sequences, names and lengths as in chrom.sizes; masked contigs are all N; no lower-case; only ACGTN
  gff3        unique IDs; every gene has a transcript and every transcript an exon; children on the parent's sequence
              and strand and inside its span; exons of a transcript do not overlap; CDS inside exons; nothing on a
              masked contig; coordinates inside the sequence
  cds         every CDS of a protein-coding gene: length a multiple of 3 and no internal stop codon when translated from
              the genome with the phases given (models that r1.9 itself publishes as partial are counted apart)
  introns     share of introns with GT-AG, GC-AG or AT-AC ends, by origin of the transcript
  gtf         pipeline/check_gtf.py on every GTF; gene sets of the GTFs against the GFF3
  sequences   protein FASTA: no internal stop, IDs are transcripts of protein-coding genes; primary = one per gene
  tables      gene table = genes of the GFF3; every r1.9 gene in the r1.9 ID map; every release-1 gene in the release map;
              tx2gene = all transcripts (it covers the transcript FASTA)
  original    the GFF3 on published coordinates: same genes and transcripts; every transcript has an exon; every CDS it
              keeps translates on the PUBLISHED genome
  vcf         bgzip + tabix readable, sorted, records do not overlap, REF matches the published genome
  md5         md5sums.txt verifies
Usage: C9b_check_bundle.py <bundle_dir> <published v5.fa> <r1.9 gff3.gz> <release-1 gene table.tsv.gz> <out.tsv>
       (run with the python that has pysam)
"""
import collections
import csv
import gzip
import hashlib
import os
import re
import subprocess
import sys

B, V5, R19, R1T, OUT = sys.argv[1:6]
NAME = os.path.basename(os.path.normpath(B)).replace("_bundle", "")
HERE = os.path.dirname(os.path.abspath(__file__))
csv.field_size_limit(10 ** 9)
res = []


def report(group, check, bad, n, note=""):
    res.append((group, check, "ok" if not bad else "FAILED", bad, n, note))
    print(f"{'ok    ' if not bad else 'FAILED'} {group:10s} {check}: {bad} of {n} {note}")


def fasta(p):
    seqs, name, buf = {}, None, []
    op = gzip.open if p.endswith(".gz") else open
    for line in op(p, "rt"):
        if line[0] == ">":
            if name is not None:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf)
    return seqs


COMP = str.maketrans("ACGTN", "TGCAN")
CODE = {a + b + c: aa for (a, b, c), aa in zip(((a, b, c) for a in "TCAG" for b in "TCAG" for c in "TCAG"),
                                               "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def tr(s):
    return "".join(CODE.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def gff(p):
    out = []
    for line in gzip.open(p, "rt"):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        out.append((f[0], f[2], int(f[3]), int(f[4]), f[6], f[7], a))
    return out


# ---------------------------------------------------------------- genome
G = fasta(os.path.join(B, "genome", f"{NAME}.genome.fa.gz"))
sizes = dict(l.split()[:2] for l in open(os.path.join(B, "genome", f"{NAME}.genome.chrom.sizes")))
report("genome", "sequences as in chrom.sizes", sum(str(len(G.get(k, ""))) != v for k, v in sizes.items()) + abs(len(G) - len(sizes)), len(sizes))
masked = [l.split("\t") for l in open(os.path.join(B, "genome", "masked_redundant_contigs.bed"))]
report("genome", "masked contigs are all N", sum(set(G[m[0]][int(m[1]):int(m[2])]) != {"N"} for m in masked), len(masked))
report("genome", "only upper-case A, C, G, T, N", sum(bool(set(s) - set("ACGTN")) for s in G.values()), len(G))
MASK = {m[0] for m in masked}
# ---------------------------------------------------------------- gff3
feats = gff(os.path.join(B, "annotation", f"{NAME}.gff3.gz"))
GT = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
TT = {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"}
genes = {f[6]["ID"]: f for f in feats if f[1] in GT}
txs = {f[6]["ID"]: f for f in feats if f[1] in TT}
ids = [f[6]["ID"] for f in feats if "ID" in f[6] and f[1] in GT | TT]
report("gff3", "gene and transcript IDs unique", len(ids) - len(set(ids)), len(ids))
kids = collections.defaultdict(list)
for f in feats:
    if f[1] in TT:
        kids[f[6]["Parent"]].append(f)
ex, cd = collections.defaultdict(list), collections.defaultdict(list)
for f in feats:
    if f[1] == "exon":
        ex[f[6]["Parent"]].append(f)
    elif f[1] == "CDS":
        cd[f[6]["Parent"]].append(f)
report("gff3", "every gene has a transcript", sum(g not in kids for g in genes), len(genes))
report("gff3", "every transcript has an exon", sum(t not in ex for t in txs), len(txs))
bad = 0
for t, f in txs.items():
    g = genes.get(f[6]["Parent"])
    if g is None or g[0] != f[0] or g[4] != f[4] or f[2] < g[2] or f[3] > g[3]:
        bad += 1
report("gff3", "transcript inside its gene (sequence, strand, span)", bad, len(txs))
bad = ov = 0
for t, es in ex.items():
    f = txs[t]
    es = sorted(es, key=lambda x: x[2])
    if any(e[0] != f[0] or e[4] != f[4] for e in es) or es[0][2] != f[2] or es[-1][3] != f[3]:
        bad += 1
    if any(es[i][3] >= es[i + 1][2] for i in range(len(es) - 1)):
        ov += 1
report("gff3", "exons on the transcript's sequence and strand, spanning it exactly", bad, len(ex))
report("gff3", "exons of a transcript do not overlap", ov, len(ex))
bad = 0
for t, cs in cd.items():
    es = sorted((e[2], e[3]) for e in ex[t])
    for c in cs:
        if not any(a <= c[2] and c[3] <= b for a, b in es):
            bad += 1
            break
report("gff3", "CDS segments inside exons", bad, len(cd))
report("gff3", "no feature on a masked contig", sum(f[0] in MASK for f in feats), len(feats))
report("gff3", "coordinates inside the sequence", sum(f[2] < 1 or f[3] > len(G[f[0]]) or f[2] > f[3] for f in feats), len(feats))


def cds_protein(genome, t, cs, strand):
    """translate the CDS of transcript t from the genome, honouring the phase of the first segment"""
    cs = sorted(cs, key=lambda x: x[2])
    s = "".join(genome[c[0]][c[2] - 1:c[3]] for c in cs).upper()
    first = cs[0] if strand == "+" else cs[-1]
    ph = int(first[5]) if first[5] in "012" else 0
    if strand == "-":
        s = s.translate(COMP)[::-1]
    return s[ph:], ph


cls = {g: f[6].get("gene_class", "") for g, f in genes.items()}
src = {g: f[6].get("gene_source", "") for g, f in genes.items()}
n = frame = stop = nostart = nostop = 0
partial = collections.Counter()
for t, cs in cd.items():
    g = txs[t][6]["Parent"]
    if cls[g] != "protein_coding":
        continue
    n += 1
    s, ph = cds_protein(G, t, cs, txs[t][4])
    p = tr(s)
    is_r19 = src[g] == "r1.9"
    if len(s) % 3:
        if is_r19:
            partial["r1.9 model, CDS length not a multiple of 3"] += 1
        else:
            frame += 1
    if "*" in p[:-1]:
        if is_r19:
            partial["r1.9 model with an internal stop (published so)"] += 1
        else:
            stop += 1
    if not s.startswith("ATG"):
        nostart += 1
    if not p.endswith("*"):
        nostop += 1
report("cds", "protein-coding CDS: length a multiple of 3 (models changed or added here)", frame, n)
report("cds", "protein-coding CDS: no internal stop codon (models changed or added here)", stop, n)
report("cds", "r1.9 models published with a partial or read-through CDS", 0, n, "; ".join(f"{v} {k}" for k, v in partial.items()) or "none")
report("cds", "protein-coding CDS without ATG start / without stop codon (partial models; not an error)", 0, n, f"{nostart} / {nostop}")
# introns
CANON = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}
ic = collections.defaultdict(lambda: [0, 0])
for t, es in ex.items():
    f = txs[t]
    es = sorted((e[2], e[3]) for e in es)
    o = "INRAE r1.9 transcripts" if f[6].get("source_transcript", "").startswith("r1.9 ") else "transcripts from v6 or RefSeq models"
    for i in range(len(es) - 1):
        a, b = es[i][1], es[i + 1][0]
        l, r = G[f[0]][a:a + 2], G[f[0]][b - 3:b - 1]
        if f[4] == "-":
            l, r = r.translate(COMP)[::-1], l.translate(COMP)[::-1]
        ic[o][0] += 1
        ic[o][1] += (l, r) in CANON
for o, (a, b) in sorted(ic.items()):
    report("introns", f"canonical ends, {o}", 0, a, f"{b} canonical ({100 * b / a:.2f} %)")
# ---------------------------------------------------------------- gtf
A = os.path.join(B, "annotation")
gtfs = [os.path.join(A, f"{NAME}.{k}.gtf.gz") for k in ("all", "counting", "scRNA")] + \
       [os.path.join(A, "original_v5_coordinates", f"{NAME}_on_MtrunA17r5.0.{k}.gtf.gz") for k in ("counting", "scRNA")]
out = subprocess.run([sys.executable, os.path.join(HERE, "..", "check_gtf.py")] + gtfs, capture_output=True, text=True)
lines = [l for l in out.stdout.splitlines() if l.strip()]
report("gtf", "check_gtf.py on the five GTFs", sum(not l.rstrip().endswith("OK") for l in lines) + (out.returncode != 0) + (len(lines) != len(gtfs)),
       len(gtfs), " | ".join(l.strip() for l in lines)[:600])


def gtf_ids(p):
    g, t = set(), set()
    for line in gzip.open(p, "rt"):
        if line[0] != "#":
            a = line.split("\t", 9)[8]
            g.add(re.search(r'gene_id "([^"]+)"', a).group(1))
            m = re.search(r'transcript_id "([^"]+)"', a)
            if m:
                t.add(m.group(1))
    return g, t


ga, ta = gtf_ids(gtfs[0])
gc, tc = gtf_ids(gtfs[1])
gs, ts = gtf_ids(gtfs[2])
report("gtf", "all GTF = genes and transcripts of the GFF3", len(ga ^ set(genes)) + len(ta ^ set(txs)), len(genes) + len(txs))
excl = {r["gene_id"] for r in csv.DictReader(open(os.path.join(A, "counting_gtf_excluded.tsv")), delimiter="\t")}
report("gtf", "counting GTF = all GTF minus the listed exclusions", len(gc ^ (ga - excl)), len(ga))
report("gtf", "scRNA GTF is a subset of the counting GTF", len(gs - gc), len(gs))
go, to = gtf_ids(gtfs[3])
report("gtf", "counting GTF on published coordinates: genes also in the all GTF", len(go - ga), len(go))
# ---------------------------------------------------------------- sequences
SQ = os.path.join(B, "sequences")
prot = fasta(os.path.join(SQ, f"{NAME}.proteins.faa.gz"))
report("sequences", "proteins without internal stop", sum("*" in p.rstrip("*") or "." in p.rstrip(".") for p in prot.values()), len(prot))
report("sequences", "protein IDs are transcripts of protein-coding genes",
       sum(k not in txs or cls[txs[k][6]["Parent"]] != "protein_coding" for k in prot), len(prot))
prim = fasta(os.path.join(SQ, f"{NAME}.proteins.primary.faa.gz"))
pc_counting = {g for g in gc if cls.get(g) == "protein_coding"}
report("sequences", "primary proteins: one per protein-coding gene of the counting GTF", abs(len(prim) - len(pc_counting)), len(pc_counting))
txf = fasta(os.path.join(SQ, f"{NAME}.transcripts.fa.gz"))
report("sequences", "transcript FASTA = transcripts of the counting GTF", len(set(txf) ^ tc), len(tc))
# ---------------------------------------------------------------- tables
T = os.path.join(B, "tables")
tab = list(csv.DictReader(gzip.open(os.path.join(T, f"{NAME}_gene_table.tsv.gz"), "rt"), delimiter="\t"))
report("tables", "gene table = genes of the GFF3", len({r["gene_id"] for r in tab} ^ set(genes)), len(genes))
report("tables", "gene table class = GFF3 gene_class", sum(r["gene_class"] != cls[r["gene_id"]] for r in tab if r["gene_id"] in cls), len(tab))
r19 = set()
for line in gzip.open(R19, "rt"):
    f = line.split("\t")
    if len(f) > 8 and f[2] == "gene":
        m = re.search(r"locus_tag=([^;\n]+)", f[8]) or re.search(r"ID=([^;\n]+)", f[8])
        r19.add(m.group(1))
idm = list(csv.DictReader(open(os.path.join(T, f"id_map_r1.9_to_{NAME}.tsv")), delimiter="\t"))
report("tables", "every r1.9 gene has a row in the r1.9 ID map", len(r19 ^ {r["r19_gene_id"] for r in idm}), len(r19))
report("tables", "targets of the r1.9 ID map exist", sum(bool(r["v5c_gene_id"]) and r["v5c_gene_id"] not in genes for r in idm), len(idm))
r1 = {r["gene_id"] for r in csv.DictReader(gzip.open(R1T, "rt"), delimiter="\t")}
rm = list(csv.DictReader(open(os.path.join(T, f"id_map_release1_to_{NAME}.tsv")), delimiter="\t"))
report("tables", "every release-1 gene has a row in the release map", len(r1 ^ {r["release1_gene_id"] for r in rm if r["release1_gene_id"]}), len(r1))
report("tables", "every gene of this release is in the release map", len(set(genes) - {r["release2_gene_id"] for r in rm}), len(genes))
t2g = {l.split("\t")[0] for l in open(os.path.join(T, "tx2gene.tsv")) if not l.startswith(("transcript", "TXNAME", "tx"))}
report("tables", "tx2gene = transcripts of the GFF3, and covers the transcript FASTA", len(t2g ^ ta) + len(tc - t2g), len(ta))
# ---------------------------------------------------------------- original coordinates
P5 = fasta(V5)
of = gff(os.path.join(A, "original_v5_coordinates", f"{NAME}_on_MtrunA17r5.0.gff3.gz"))
og = {f[6]["ID"] for f in of if f[1] in GT}
ot = {f[6]["ID"]: f for f in of if f[1] in TT}
report("original", "same genes and transcripts as on the corrected genome", len(og ^ set(genes)) + len(set(ot) ^ set(txs)), len(genes) + len(txs))
oex, ocd = collections.defaultdict(list), collections.defaultdict(list)
for f in of:
    if f[1] == "exon":
        oex[f[6]["Parent"]].append(f)
    elif f[1] == "CDS":
        ocd[f[6]["Parent"]].append(f)
report("original", "every transcript has an exon", sum(t not in oex for t in ot), len(ot))
n = bad = noted = 0
for t, cs in ocd.items():
    g = ot[t][6]["Parent"]
    if cls.get(g) != "protein_coding" or src.get(g) == "r1.9":
        continue                                   # r1.9 CDS are the published ones
    if "v5_cds_note" in ot[t][6]:
        noted += 1                                 # kept with a note: it contains corrected bases
        continue
    n += 1
    s, ph = cds_protein(P5, t, cs, ot[t][4])
    if len(s) % 3 or "*" in tr(s)[:-1]:
        bad += 1
report("original", "CDS of models from v6 or RefSeq translate on the published genome", bad, n,
       f"{noted} more carry a note: they contain corrected single bases" if noted else "")
report("original", "coordinates inside the published sequences", sum(f[2] < 1 or f[3] > len(P5[f[0]]) for f in of), len(of))
# ---------------------------------------------------------------- vcf
import pysam  # noqa: E402

spans = []                      # the records that can be applied together: the corrections and the flagged candidates (LRC)
for fn, patch in (("corrections_v5_coordinates.vcf.gz", True), ("differences_not_applied_v5_coordinates.vcf.gz", False)):
    p = os.path.join(B, "evidence", fn)
    if not os.path.exists(p):
        continue
    v = pysam.VariantFile(p)
    last, n, unsorted, overlap, refbad = {}, 0, 0, 0, 0
    order = list(P5)
    prev = (-1, 0)
    for r in v:
        n += 1
        k = (order.index(r.chrom), r.pos)
        unsorted += k < prev
        prev = k
        if P5[r.chrom][r.pos - 1:r.pos - 1 + len(r.ref)].upper() != r.ref.upper():
            refbad += 1
        if patch:
            overlap += r.pos <= last.get(r.chrom, 0)
            last[r.chrom] = r.pos + len(r.ref) - 1
        if patch or "LRC" in r.info:
            spans.append((order.index(r.chrom), r.pos, r.pos + len(r.ref) - 1, patch))
    report("vcf", f"{fn}: sorted", unsorted, n)
    report("vcf", f"{fn}: REF matches the published genome", refbad, n)
    if patch:
        report("vcf", f"{fn}: records do not overlap", overlap, n)
    q = sum(1 for _ in v.fetch("MtrunA17Chr1", 0, 1000000))
    report("vcf", f"{fn}: tabix query MtrunA17Chr1:1-1,000,000", int(q == 0), q)
nlrc = sum(not x[3] for x in spans)
if nlrc:
    spans.sort()
    clash = sum(1 for x, y in zip(spans, spans[1:]) if x[0] == y[0] and y[1] <= x[2] and not (x[3] and y[3]))
    report("vcf", "records flagged LRC do not overlap each other or the corrections", clash, nlrc)
# ---------------------------------------------------------------- md5
bad = n = 0
for line in open(os.path.join(B, "md5sums.txt")):
    h, rel = line.rstrip("\n").split("  ", 1)
    n += 1
    m = hashlib.md5()
    with open(os.path.join(B, rel), "rb") as fi:
        for chunk in iter(lambda: fi.read(1 << 20), b""):
            m.update(chunk)
    bad += m.hexdigest() != h
report("md5", "md5sums.txt verifies", bad, n)
with open(OUT, "w") as fo:
    fo.write("group\tcheck\tresult\tfailures\tchecked\tnote\n")
    for r in res:
        fo.write("\t".join(map(str, r)) + "\n")
nf = sum(r[2] == "FAILED" for r in res)
print(f"{len(res)} checks, {nf} failed -> {OUT}")
sys.exit(1 if nf else 0)
