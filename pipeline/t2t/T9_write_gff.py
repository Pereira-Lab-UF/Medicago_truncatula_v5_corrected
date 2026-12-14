#!/usr/bin/env python3
"""Write the A17 T2T v6.0 annotation as GFF3 (+ protein FASTA) from T7's gene and transcript tables.

  <prefix>.all.gff3.gz          every gene model, with gene_class
  <prefix>.gff3.gz              protein_coding genes, EviAnn lncRNAs and lifted v5 ncRNAs only
  <prefix>.proteins.faa.gz      proteins of every transcript in <prefix>.gff3.gz (representative = .1)

Feature types: protein_coding / transposable_element / readthrough / partial_model / gene_fragment /
lncRNA_candidate / unsupported_orf -> gene (or transposable_element_gene) / mRNA / exon / CDS / UTRs;
pseudogene -> pseudogene / pseudogenic_transcript / exon; lncRNA -> ncRNA_gene / lnc_RNA / exon;
v5 ncRNAs -> ncRNA_gene / tRNA | rRNA | pre_miRNA | ncRNA / exon.

Usage: T9_write_gff.py <v6_genes.tsv> <v6_transcripts.tsv> <genome.fa> <out_prefix>
"""
import collections
import csv
import gzip
import sys

GENES, TRS, GENOME, PREFIX = sys.argv[1:5]
csv.field_size_limit(10 ** 9)
KEEP = {"protein_coding", "lncRNA", "ncRNA"}
CODON = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for a in bases:
    for b in bases:
        for c in bases:
            CODON[a + b + c] = aas[i]
            i += 1
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def esc(v):
    for a, b in (("%", "%25"), (";", "%3B"), ("=", "%3D"), ("&", "%26"), (",", "%2C"), ("\t", "%09"), ("\n", "%0A")):
        v = v.replace(a, b)
    return v


def segs(s):
    return sorted(tuple(map(int, x.split("-"))) for x in s.split(",") if x)


genome, k = {}, None
for line in open(GENOME):
    if line.startswith(">"):
        k = line[1:].split()[0]
        genome[k] = []
    else:
        genome[k].append(line.strip())
genome = {k: "".join(v) for k, v in genome.items()}

genes = list(csv.DictReader(open(GENES), delimiter="\t"))
trs = collections.defaultdict(list)
for r in csv.DictReader(open(TRS), delimiter="\t"):
    trs[r["gene_id"]].append(r)


def translate(chr_, strand, cds):
    s = "".join(genome[chr_][a - 1:b] for a, b in cds).upper()
    if strand == "-":
        s = s.translate(COMP)[::-1]
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def utrs(exons, cds, strand):
    if not cds:
        return []
    lo, hi = cds[0][0], cds[-1][1]
    out = []
    for a, b in exons:
        if a < lo:
            out.append(("five_prime_UTR" if strand == "+" else "three_prime_UTR", a, min(b, lo - 1)))
        if b > hi:
            out.append(("three_prime_UTR" if strand == "+" else "five_prime_UTR", max(a, hi + 1), b))
    return out


def phases(cds, strand):
    order = cds if strand == "+" else cds[::-1]
    out, done = {}, 0
    for a, b in order:
        out[(a, b)] = (3 - done % 3) % 3
        done += b - a + 1
    return out


GENE_ATTRS = ["description", "gene_class", "confidence", "coding_evidence", "dna_binding_tf", "tf_family", "dapseq_recommendation",
              "label_source", "model_source", "model_note", "relation_to_v5", "v5_gene_ids", "eviann_gene_id", "braker_gene_ids",
              "gene_model_flag", "curated_name", "class_reason"]
header = "##gff-version 3\n" + "".join(f"##sequence-region {c} 1 {len(s)}\n" for c, s in genome.items()) + \
    "# Medicago truncatula A17 T2T v6.0 (Shen et al. 2025, Mol Plant 18:1409) gene models: EviAnn models (figshare 29665022 v3)\n" \
    "# classified and labelled from evidence; v5 (MtrunA17r5.0-ANR r1.9) labels transferred where the model is unchanged.\n" \
    "# https://github.com/Pereira-Lab-UF/Medicago_truncatula_v5_corrected (docs/T2T_METHODS.md)\n"
fa = gzip.open(PREFIX + ".all.gff3.gz", "wt", compresslevel=9)
fk = gzip.open(PREFIX + ".gff3.gz", "wt", compresslevel=9)
fp = gzip.open(PREFIX + ".proteins.faa.gz", "wt", compresslevel=9)
for fh in (fa, fk):
    fh.write(header)
n = collections.Counter()
for g in genes:
    cls = g["gene_class"]
    gid = g["gene_id"]
    if cls == "pseudogene":
        gtype, ttype = "pseudogene", "pseudogenic_transcript"
    elif cls == "transposable_element":
        gtype, ttype = "transposable_element_gene", "mRNA"
    elif cls == "lncRNA":
        gtype, ttype = "ncRNA_gene", "lnc_RNA"
    elif cls == "ncRNA":
        gtype = "ncRNA_gene"
        ttype = {"tRNA": "tRNA", "rRNA": "rRNA", "pre_miRNA": "pre_miRNA"}.get(g["rna_type"], "ncRNA")
    else:
        gtype, ttype = "gene", "mRNA"
    ts = trs[gid]
    lo = min(a for t in ts for a, _ in segs(t["exons"]) or segs(t["cds"]))
    hi = max(b for t in ts for _, b in segs(t["exons"]) or segs(t["cds"]))
    a = [f"ID={gid}", f"Name={gid}"] + [f"{k}={esc(g[k if k != 'description' else 'corrected_description'])}" for k in GENE_ATTRS
                                       if g.get(k if k != "description" else "corrected_description")]
    lines = [f"{g['chr']}\tv6_consensus\t{gtype}\t{lo}\t{hi}\t.\t{g['strand']}\t.\t{';'.join(a)}"]
    for t in ts:
        ex, cd = segs(t["exons"]), segs(t["cds"])
        ex = ex or cd
        tid = t["transcript_id"]
        tt = t.get("type") if cls == "ncRNA" and t.get("type") in ("ncRNA", "tRNA", "rRNA", "pre_miRNA", "miRNA") else ttype
        ta = [f"ID={tid}", f"Parent={gid}", f"source_transcript={esc(t['source_transcript'])}"]
        if ttype in ("mRNA",) and cd:
            ta.append(f"product={esc(g['corrected_description'])}")
        lines.append(f"{g['chr']}\tv6_consensus\t{tt}\t{ex[0][0]}\t{ex[-1][1]}\t.\t{g['strand']}\t.\t{';'.join(ta)}")
        for i, (s, e) in enumerate(ex, 1):
            lines.append(f"{g['chr']}\tv6_consensus\texon\t{s}\t{e}\t.\t{g['strand']}\t.\tID={tid}.exon{i};Parent={tid}")
        if ttype == "mRNA" and cd:
            ph = phases(cd, g["strand"])
            for s, e in cd:
                lines.append(f"{g['chr']}\tv6_consensus\tCDS\t{s}\t{e}\t.\t{g['strand']}\t{ph[(s, e)]}\tID={tid}.cds;Parent={tid}")
            for typ, s, e in utrs(ex, cd, g["strand"]):
                lines.append(f"{g['chr']}\tv6_consensus\t{typ}\t{s}\t{e}\t.\t{g['strand']}\t.\tParent={tid}")
            if cls in KEEP:
                p = translate(g["chr"], g["strand"], cd).rstrip("*")
                fp.write(f">{tid} gene={gid} {g['corrected_description']}\n" + "\n".join(p[i:i + 60] for i in range(0, len(p), 60)) + "\n")
    block = "\n".join(lines) + "\n"
    fa.write(block)
    if cls in KEEP:
        fk.write(block)
        n["kept"] += 1
    n[gtype] += 1
for fh in (fa, fk, fp):
    fh.close()
print(dict(n))
