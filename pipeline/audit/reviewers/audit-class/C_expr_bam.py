#!/usr/bin/env python3
"""Test C (part 2): expression of v5c genes by class against a size-matched intergenic null, from the shared v5c BAMs.

Genes: every reclassified r1.9 gene (v5c gene_source r1.9, class != protein_coding) and 5,000 random retained
protein_coding r1.9 genes. Each gene's exon union (v5c GFF) is counted.
Null: for every gene, one random interval of the same total exonic length on Chr1-8, at least 2 kb from any v5c gene
(either strand), without N, on a random strand.
Counting (identical for genes and null): read1 of each pair (one record per fragment), primary, MAPQ >= 10, strand
consistent with a reverse-stranded library (read1 on the opposite strand of the feature), >= 1 aligned base in a block.
Also counted: read1 with MAPQ < 10 (multi-mapping) to measure mappability loss.
Output: out/C_bam_counts.tsv; summary printed.
"""
import collections
import gzip
import random
import sys

import pysam

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S, R, attrs, Index, merge_iv, wilson

random.seed(20261111)
GFF = R + "/results/v5c/annotation/MtrunA17r5.0c.gff3.gz"
FA = pysam.FastaFile(S + "/v5c/MtrunA17r5.0c.genome.fa")
LIBS = ["root_0h_r1", "root_48h_r1", "shoot_48h_r1"]
BAMS = {l: pysam.AlignmentFile(f"{S}/audit/shared/rnaseq_v5c.{l}.bam") for l in LIBS}

genes, tx2g, exons = {}, {}, collections.defaultdict(list)
with gzip.open(GFF, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        if f[2] in ("gene", "pseudogene", "transposable_element_gene", "ncRNA_gene"):
            a = attrs(f[8])
            genes[a["ID"]] = dict(seq=f[0], strand=f[6], start=int(f[3]), end=int(f[4]), cls=a.get("gene_class", ""),
                                  src=a.get("gene_source", ""), r19=a.get("r19_biotype", ""))
        elif f[2] == "exon":
            a = attrs(f[8])
            p = a.get("Parent", "")
            g = p.rsplit(".", 1)[0] if p not in tx2g else tx2g[p]
            exons[g].append((int(f[3]), int(f[4])))
        elif f[2] in ("mRNA", "pseudogenic_transcript", "lnc_RNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "transcript"):
            a = attrs(f[8])
            tx2g[a["ID"]] = a.get("Parent", "")
for g in genes:
    genes[g]["exons"] = merge_iv(exons.get(g, [(genes[g]["start"], genes[g]["end"])]))
print("v5c genes", len(genes))

occ = Index([(v["seq"], ".", v["start"] - 2000, v["end"] + 2000, g) for g, v in genes.items()])
chroms = [c for c in FA.references if c.startswith("MtrunA17Chr") and "Chr0" not in c]
clen = [FA.get_reference_length(c) for c in chroms]
tot = sum(clen)


def null_interval(L):
    for _ in range(1000):
        x = random.randrange(tot)
        for c, n in zip(chroms, clen):
            if x < n:
                break
            x -= n
        s, e = x + 1, x + L
        if e > n:
            continue
        if occ.query(c, ".", s, e):
            continue
        if "N" in FA.fetch(c, s - 1, e).upper():
            continue
        return c, random.choice("+-"), [(s, e)]
    return None


def count(seq, strand, blocks):
    """(MAPQ>=10 fragments, MAPQ<10 fragments) summed over libraries, plus per-library MAPQ>=10."""
    want_rev = strand == "+"
    s, e = blocks[0][0], blocks[-1][1]
    hi, lo, per = 0, 0, []
    for l in LIBS:
        n_hi = 0
        seen = set()
        for r in BAMS[l].fetch(seq, s - 1, e):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or not r.is_read1:
                continue
            if r.is_reverse != want_rev:
                continue
            if r.query_name in seen:
                continue
            ok = False
            for bs, be in r.get_blocks():  # 0-based half-open
                for a, b in blocks:
                    if bs < b and be > a - 1:
                        ok = True
                        break
                if ok:
                    break
            if not ok:
                continue
            seen.add(r.query_name)
            if r.mapping_quality >= 10:
                n_hi += 1
            else:
                lo += 1
        hi += n_hi
        per.append(n_hi)
    return hi, lo, per


sel = [g for g, v in genes.items() if v["src"] == "r1.9" and v["r19"] == "protein_coding" and v["cls"] != "protein_coding"]
pc = [g for g, v in genes.items() if v["src"] == "r1.9" and v["r19"] == "protein_coding" and v["cls"] == "protein_coding"]
sel += random.sample(pc, 5000)
print("genes to count", len(sel))
out = open(A + "/out/C_bam_counts.tsv", "w")
out.write("id\tkind\tcls\tseq\tstrand\tlen\treads_q10\treads_q0\t" + "\t".join(LIBS) + "\n")
for i, g in enumerate(sel):
    v = genes[g]
    L = sum(b - a + 1 for a, b in v["exons"])
    hi, lo, per = count(v["seq"], v["strand"], v["exons"])
    out.write(f"{g}\tgene\t{v['cls']}\t{v['seq']}\t{v['strand']}\t{L}\t{hi}\t{lo}\t" + "\t".join(map(str, per)) + "\n")
    nl = null_interval(L)
    if nl:
        c, st, bl = nl
        hi, lo, per = count(c, st, bl)
        out.write(f"null_for_{g}\tnull\t{v['cls']}\t{c}:{bl[0][0]}-{bl[0][1]}\t{st}\t{L}\t{hi}\t{lo}\t" + "\t".join(map(str, per)) + "\n")
    if i % 2000 == 0:
        print(i, flush=True)
out.close()
print("done")
