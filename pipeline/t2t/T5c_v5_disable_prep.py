#!/usr/bin/env python3
"""miniprot pseudogene test for v5 protein-coding genes that no EviAnn transcript represents (they
enter the v6 gene set as lifted v5 models). Same test as T5 'disable': the gene's best homolog
(Swiss-Prot / Arabidopsis >=40 % identity, or a RefSeq protein of another locus >=60 %) is aligned to
the lifted gene's region (CDS span +-15 kb). Genes whose own RefSeq model is identical (>=95 %
identity, >=90 % coverage both ways) are not tested: NCBI models them as intact.

Writes regions.fa, templates.faa, pairs.tsv (purpose 'v5disable') and v5_rep.tsv (gene_id, strand,
rep_cds: the lifted CDS) for T6_miniprot_parse.py.

Usage: T5c_v5_disable_prep.py <gene_evidence.tsv> <v5_lift.tsv> <v5 final table> <genome.fa> <src_dir> <v5_work> <out_dir>
"""
import collections
import csv
import gzip
import os
import sys

GE, LIFT, TABLE, GENOME, SRC, W5, OUT = sys.argv[1:8]
csv.field_size_limit(10 ** 9)
os.makedirs(OUT, exist_ok=True)
FLANK = 15000


def fasta(path, keep):
    op = gzip.open if path.endswith(".gz") else open
    out, k = {}, None
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                k = line[1:].split()[0]
                k = k if k in keep else None
                if k:
                    out[k] = []
            elif k:
                out[k].append(line.strip())
    return {k: "".join(v).rstrip("*") for k, v in out.items()}


represented = set()
for r in csv.DictReader(open(GE), delimiter="\t"):
    if r["relation"] in ("readthrough", "lncRNA"):
        continue
    for x in r["v5_overlaps_rep"].split(","):
        if x and float(x.split(":")[1]) >= 0.5:
            represented.add(x.split(":")[0])
v5 = {r["gene_id"]: r for r in csv.DictReader(open(TABLE), delimiter="\t")}
lift = {r["gene_id"]: r for r in csv.DictReader(open(LIFT), delimiter="\t")}
todo = [g for g, r in lift.items() if r["cds"] and g not in represented and g in v5 and not v5[g]["chr"].endswith(("CP", "MT"))]

hits = collections.defaultdict(list)
for kind in ("sprot", "ath", "ncbi"):
    for line in open(os.path.join(W5, f"hits_{kind}.tsv")):
        f = line.rstrip("\n").split("\t")
        if f[0] in lift:
            hits[f[0]].append((kind, f[1], float(f[2]), (int(f[7]) - int(f[6]) + 1) / int(f[12]), (int(f[9]) - int(f[8]) + 1) / int(f[13])))
pairs = []
for g in todo:
    hs = hits.get(g, [])
    if any(k == "ncbi" and pid >= 95 and q >= 0.9 and s >= 0.9 for k, _, pid, q, s in hs):
        continue
    cands = [(pid * s, k, sid) for k, sid, pid, q, s in hs if (k in ("sprot", "ath") and pid >= 40) or (k == "ncbi" and 60 <= pid < 95)]
    if not cands:
        continue
    _, k, sid = max(cands)
    cds = [tuple(map(int, x.split("-"))) for x in lift[g]["cds"].split(",")]
    pairs.append((g, k, sid, lift[g]["chr"], lift[g]["strand"], cds))

need = collections.defaultdict(set)
for p in pairs:
    need[p[1]].add(p[2])
seqs = {}
seqs.update({("sprot", k): v for k, v in fasta(os.path.join(SRC, "uniprot", "uniprot_sprot.fasta.gz"), need["sprot"]).items()})
seqs.update({("ath", k): v for k, v in fasta(os.path.join(SRC, "uniprot", "ath.fasta.gz"), need["ath"]).items()})
seqs.update({("ncbi", k): v for k, v in fasta(os.path.join(SRC, "ncbi", "GCF_003473485.1_MtrunA17r5.0-ANR_protein.faa.gz"), need["ncbi"]).items()})
genome = {}
k = None
for line in open(GENOME):
    if line.startswith(">"):
        k = line[1:].split()[0]
        genome[k] = []
    else:
        genome[k].append(line.strip())
genome = {k: "".join(v) for k, v in genome.items()}
n = 0
with open(os.path.join(OUT, "templates.faa"), "w") as fp, open(os.path.join(OUT, "regions.fa"), "w") as fr, \
        open(os.path.join(OUT, "pairs.tsv"), "w") as fo, open(os.path.join(OUT, "v5_rep.tsv"), "w") as fv:
    fo.write("gene_id\tpurpose\ttemplate_source\ttemplate\tchr\tregion_start\tregion_end\ttemplate_len\n")
    fv.write("gene_id\tstrand\trep_cds\n")
    for g, src, sid, chr_, strand, cds in pairs:
        s = seqs.get((src, sid))
        if not s:
            continue
        lo, hi = max(1, cds[0][0] - FLANK), min(len(genome[chr_]), cds[-1][1] + FLANK)
        fp.write(f">{g}|v5disable|{src}|{sid.replace('|', '~')}\n{s}\n")
        fr.write(f">{g}|v5disable|{chr_}|{lo}\n{genome[chr_][lo - 1:hi]}\n")
        fo.write(f"{g}\tv5disable\t{src}\t{sid}\t{chr_}\t{lo}\t{hi}\t{len(s)}\n")
        fv.write(f"{g}\t{strand}\t" + ",".join(f"{a}-{b}" for a, b in cds) + "\n")
        n += 1
print(f"{len(todo)} v5 genes without an EviAnn model; {n} alignment pairs -> {OUT}")
