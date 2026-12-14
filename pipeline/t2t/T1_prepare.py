#!/usr/bin/env python3
"""Index the EviAnn annotation of the A17 T2T v6.0 genome and pick the proteins that need evidence.

Inputs: EviAnn GFF (A17_T2T.v6.0.fa.gff), the proteins gffread translated from it, and the v5
protein set (work/proteins.faa, one protein per v5 gene).

Outputs (in <out_dir>):
  eviann_tx.tsv     one row per transcript: tx_id, gene_id, biotype, chr, strand, start, end,
                    exons, cds (start-end,...), cds_len, aa_len, evidence (complete / protein_only /
                    transcript_only), evidence_protein, evidence_transcript, class, prot_key
  proteins.faa      unique EviAnn proteins not identical to any v5 protein (IDs = prot_key)
  v5_identical.tsv  prot_key -> v5 gene IDs with an identical protein

Usage: T1_prepare.py <eviann.gff> <eviann_prot.faa> <v5_proteins.faa> <out_dir>
"""
import collections
import hashlib
import os
import sys

GFF, PROT, V5, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)


def fasta(path):
    seqs, k = {}, None
    for line in open(path):
        if line.startswith(">"):
            k = line[1:].split()[0]
            seqs[k] = []
        elif k:
            seqs[k].append(line.strip())
    return {k: "".join(v).rstrip("*.") for k, v in seqs.items()}


def attrs(col9):
    return dict(kv.split("=", 1) for kv in col9.strip().rstrip(";").split(";") if "=" in kv)


tx, exons, cds = {}, collections.defaultdict(list), collections.defaultdict(list)
for line in open(GFF):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = attrs(f[8])
    if f[2] in ("mRNA", "lnc_RNA"):
        tx[a["ID"]] = dict(tx_id=a["ID"], gene_id=a["Parent"], biotype="protein_coding" if f[2] == "mRNA" else "lncRNA",
                           chr=f[0], strand=f[6], start=int(f[3]), end=int(f[4]),
                           evidence=a.get("Evidence", "transcript_only" if f[2] == "lnc_RNA" else ""),
                           evidence_protein=a.get("EvidenceProteinID", ""), evidence_transcript=a.get("EvidenceTranscriptID", ""),
                           cls=a.get("Class", ""))
    elif f[2] == "exon":
        exons[a["Parent"]].append((int(f[3]), int(f[4])))
    elif f[2] == "CDS":
        cds[a["Parent"]].append((int(f[3]), int(f[4])))

prot = fasta(PROT)
v5 = fasta(V5)
v5_by_seq = collections.defaultdict(list)
for g, s in v5.items():
    v5_by_seq[s].append(g)

keys, ident = {}, {}
with open(os.path.join(OUT, "proteins.faa"), "w") as fo:
    for t in sorted(tx):
        s = prot.get(t, "")
        if not s:
            continue
        k = "p" + hashlib.md5(s.encode()).hexdigest()[:12]
        if k in keys:
            continue
        keys[k] = s
        if s in v5_by_seq:
            ident[k] = v5_by_seq[s]
        else:
            fo.write(f">{k}\n{s}\n")
with open(os.path.join(OUT, "v5_identical.tsv"), "w") as fo:
    fo.write("prot_key\tv5_genes\n")
    for k, gs in ident.items():
        fo.write(f"{k}\t{','.join(gs)}\n")

cols = ["tx_id", "gene_id", "biotype", "chr", "strand", "start", "end", "exons", "cds", "cds_len", "aa_len",
        "evidence", "evidence_protein", "evidence_transcript", "cls", "prot_key"]
with open(os.path.join(OUT, "eviann_tx.tsv"), "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for t, r in tx.items():
        s = prot.get(t, "")
        r["exons"] = ",".join(f"{a}-{b}" for a, b in sorted(exons[t]))
        r["cds"] = ",".join(f"{a}-{b}" for a, b in sorted(cds[t]))
        r["cds_len"] = sum(b - a + 1 for a, b in cds[t])
        r["aa_len"] = len(s)
        r["prot_key"] = "p" + hashlib.md5(s.encode()).hexdigest()[:12] if s else ""
        fo.write("\t".join(str(r[c]) for c in cols) + "\n")
print(f"{len(tx)} transcripts; {len(keys)} unique proteins, {len(ident)} identical to a v5 protein, "
      f"{len(keys) - len(ident)} need evidence -> {OUT}/proteins.faa")
