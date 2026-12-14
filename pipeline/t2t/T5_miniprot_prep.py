#!/usr/bin/env python3
"""Prepare miniprot protein-to-genome alignments on A17 T2T v6.0 for two purposes.

  disable   Is the gene a disabled copy (pseudogene)? The best full-length homolog of the
            representative protein (Swiss-Prot / Arabidopsis >=40 % identity, or a v5 / RefSeq
            protein from another locus >=60 %) is aligned to the gene's region (CDS span +-15 kb).
            Frameshifts and in-frame stop codons in that alignment mark a disabled gene.
            Genes with transcript evidence whose protein already aligns end-to-end (>=80 % both ways)
            to a Swiss-Prot / Arabidopsis protein are skipped.
  control   The same test on 600 v5-identical genes that are intact by every criterion (transcript
            evidence, Swiss-Prot tier A/B, >=90 % coverage both ways), to measure false positives.
  repair    A v5 split / truncated model that EviAnn did not fix: the full-length NCBI RefSeq protein
            of the locus is aligned to rebuild a complete model.

Each protein is written once per gene (name gene_id|purpose|template) and each region once per gene
(name gene_id|chr|offset), so alignments to the gene's own region can be picked afterwards.

Usage: T5_miniprot_prep.py <gene_evidence.tsv> <v5 final table> <genome.fa> <src_dir> <v5_work> <out_dir>
"""
import collections
import csv
import gzip
import os
import random
import re
import sys

GE, TABLE, GENOME, SRC, W5, OUT = sys.argv[1:7]
csv.field_size_limit(10 ** 9)
os.makedirs(OUT, exist_ok=True)
FLANK = 15000


def rtsv(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def fasta(path, keep=None, key=lambda h: h.split()[0]):
    op = gzip.open if path.endswith(".gz") else open
    seqs, k = {}, None
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                k = key(line[1:].strip())
                if keep is not None and k not in keep:
                    k = None
                else:
                    seqs[k] = []
            elif k:
                seqs[k].append(line.strip())
    return {k: "".join(v).rstrip("*") for k, v in seqs.items()}


def parse_hit(txt):
    if not txt:
        return None
    f = txt.split("|")
    # UniProt IDs contain '|' (sp|ACC|NAME); pid, qcov and scov are the last three fields
    return dict(sid="|".join(f[:3]) if f[0] in ("sp", "tr") else f[0], pid=float(f[-3]), qcov=float(f[-2]), scov=float(f[-1]))


ge = list(rtsv(GE))
v5 = {r["gene_id"]: r for r in rtsv(TABLE)}
pairs = []  # (gene_id, purpose, template_source, template_id, chr, start, end)

for r in ge:
    if r["biotype"] != "protein_coding" or not r["rep_cds"]:
        continue
    cds = [tuple(map(int, x.split("-"))) for x in r["rep_cds"].split(",")]
    lo, hi = min(a for a, _ in cds), max(b for _, b in cds)
    sp, ath = parse_hit(r["sprot"]), parse_hit(r["ath"])
    full = [h for h in (sp, ath) if h and h["pid"] >= 40 and h["qcov"] >= 0.8 and h["scov"] >= 0.8]
    if r["tx_support"] == "yes" and full:
        continue
    cands = []
    for src, h, min_id in (("sprot", sp, 40), ("ath", ath, 40)):
        if h and h["pid"] >= min_id:
            cands.append((h["pid"] * h["scov"], src, h["sid"]))
    vb = parse_hit(r["v5_best"])
    if vb and vb["pid"] >= 60 and v5.get(vb["sid"], {}).get("confidence") in ("High", "Medium"):
        cands.append((vb["pid"] * vb["scov"], "v5", vb["sid"]))
    nb = parse_hit(r["ncbi"])
    if nb and nb["pid"] >= 60 and nb["scov"] < 0.95:
        cands.append((nb["pid"] * nb["scov"] * 0.9, "ncbi", nb["sid"]))
    if cands:
        _, src, sid = max(cands)
        pairs.append((r["gene_id"], "disable", src, sid, r["chr"], lo - FLANK, hi + FLANK))

# controls: intact v5-identical genes
random.seed(7)
ctrl = []
for r in ge:
    sp = parse_hit(r["sprot"])
    t = v5.get(r["rep_v5_identical"], {})
    if (r["relation"] == "same" and r["tx_support"] == "yes" and sp and sp["qcov"] >= 0.9 and sp["scov"] >= 0.9
            and t.get("swissprot_tier") in ("A", "B")):
        ctrl.append(r)
for r in random.sample(ctrl, min(600, len(ctrl))):
    cds = [tuple(map(int, x.split("-"))) for x in r["rep_cds"].split(",")]
    pairs.append((r["gene_id"], "control", "sprot", parse_hit(r["sprot"])["sid"], r["chr"],
                  min(a for a, _ in cds) - FLANK, max(b for _, b in cds) + FLANK))

# repair: v5 split / truncated models that EviAnn reproduces; template = longest RefSeq protein of the locus
ft = collections.defaultdict(list)
with gzip.open(os.path.join(SRC, "ncbi", "GCF_003473485.1_MtrunA17r5.0-ANR_feature_table.txt.gz"), "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[0] == "CDS" and len(f) > 18 and f[10]:
            ft[f[15]].append((int(f[18] or 0), f[10]))
v5_to_ev = collections.defaultdict(list)
for r in ge:
    for g in r["v5_genes"].split(";"):
        if g:
            v5_to_ev[g].append(r)
loc = {}
for g, t in v5.items():
    flag = t.get("gene_model_flag", "")
    m = re.search(r"RefSeq (LOC\d+)", flag)
    if not (m or "possible truncated model" in flag):
        continue
    evs = v5_to_ev.get(g, [])
    if not evs or any(e["relation"].startswith("merged") for e in evs):
        continue
    sym = m.group(1) if m else (t.get("ncbi_refseq", "").split(" | ")[0] if t.get("ncbi_refseq") else "")
    if not sym.startswith("LOC"):
        continue
    loc.setdefault(sym, []).extend(evs)
for sym, evs in loc.items():
    gid = sym[3:]
    if not ft.get(gid):
        continue
    _, prot = max(ft[gid])
    chr_ = evs[0]["chr"]
    lo, hi = min(int(e["start"]) for e in evs), max(int(e["end"]) for e in evs)
    pairs.append(("+".join(sorted({e["gene_id"] for e in evs})), "repair", "ncbi", prot, chr_, lo - 5000, hi + 5000))

# ---------------------------------------------------------------- sequences
need = collections.defaultdict(set)
for p in pairs:
    need[p[2]].add(p[3])
seqs = {}
seqs.update({("sprot", k): v for k, v in fasta(os.path.join(SRC, "uniprot", "uniprot_sprot.fasta.gz"), need["sprot"]).items()})
seqs.update({("ath", k): v for k, v in fasta(os.path.join(SRC, "uniprot", "ath.fasta.gz"), need["ath"]).items()})
seqs.update({("v5", k): v for k, v in fasta(os.path.join(W5, "proteins.faa"), need["v5"]).items()})
seqs.update({("ncbi", k): v for k, v in fasta(os.path.join(SRC, "ncbi", "GCF_003473485.1_MtrunA17r5.0-ANR_protein.faa.gz"), need["ncbi"]).items()})
genome = fasta(GENOME)
n = 0
with open(os.path.join(OUT, "templates.faa"), "w") as fp, open(os.path.join(OUT, "regions.fa"), "w") as fr, \
        open(os.path.join(OUT, "pairs.tsv"), "w") as fo:
    fo.write("gene_id\tpurpose\ttemplate_source\ttemplate\tchr\tregion_start\tregion_end\ttemplate_len\n")
    for gid, purpose, src, sid, chr_, lo, hi in pairs:
        s = seqs.get((src, sid))
        if not s:
            continue
        lo, hi = max(1, lo), min(len(genome[chr_]), hi)
        name = f"{gid}|{purpose}"
        fp.write(f">{name}|{src}|{sid.replace('|', '~')}\n{s}\n")
        fr.write(f">{name}|{chr_}|{lo}\n{genome[chr_][lo - 1:hi]}\n")
        fo.write(f"{gid}\t{purpose}\t{src}\t{sid}\t{chr_}\t{lo}\t{hi}\t{len(s)}\n")
        n += 1
c = collections.Counter(p[1] for p in pairs)
print(f"{n} alignment pairs written ({dict(c)}) -> {OUT}")
