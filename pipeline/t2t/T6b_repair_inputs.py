#!/usr/bin/env python3
"""Add the proteins of rebuilt (miniprot RefSeq) models to the v6 work directory, so that 06/07 name
them like any other protein (gene_id = rp_<RefSeq protein>).

Step 1 (prepare): writes <repair_dir>/proteins.faa for the valid repairs (the rebuilt CDS translated
from the v6 genome); run 02_homology.sh and 03_pfam_scan.py on <repair_dir> next.
Step 2 (merge): replaces any earlier rp_ rows in the v6 work directory by <repair_dir>'s hits, Pfam
rows, proteins and genes.tsv rows (re-runnable).

Usage: T6b_repair_inputs.py prepare <mp_results.tsv> <genome.fa> <repair_dir>
       T6b_repair_inputs.py merge   <mp_results.tsv> <repair_dir> <v6_work> <v5_work> <v5 final table> <gene_evidence.tsv>
"""
import csv
import gzip
import os
import sys

csv.field_size_limit(10 ** 9)
MIN_ID = 0.90  # identity of the RefSeq protein to the v6 locus (same accession; v5/v6 assembly differences)
CODON = {}
_b, _aa = "TCAG", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _x in enumerate(a + b + c for a in _b for b in _b for c in _b):
    CODON[_x] = _aa[_i]


def translate(genome, chr_, strand, cds):
    s = "".join(genome[chr_][a - 1:b] for a, b in sorted(cds)).upper()
    if strand == "-":
        s = s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3)).rstrip("*")


def valid(m):
    return (m["purpose"] == "repair" and m["identity"] and float(m["identity"]) >= MIN_ID and float(m["template_cov"]) >= 0.95
            and int(m["frameshifts"]) == 0 and int(m["stops"]) == 0 and m["has_stop_codon"] == "yes" and int(m["q_from"]) == 1)


def fasta(path, keep):
    out, k = {}, None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                k = line[1:].split()[0]
                k = k if k in keep else None
                if k:
                    out[k] = []
            elif k:
                out[k].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


cmd = sys.argv[1]
if cmd == "prepare":
    MP, GENOME, RD = sys.argv[2:5]
    os.makedirs(RD, exist_ok=True)
    reps = [m for m in csv.DictReader(open(MP), delimiter="\t") if valid(m)]
    genome, k = {}, None
    for line in open(GENOME):
        if line.startswith(">"):
            k = line[1:].split()[0]
            genome[k] = []
        else:
            genome[k].append(line.strip())
    genome = {k: "".join(v) for k, v in genome.items()}
    n = 0
    with open(os.path.join(RD, "proteins.faa"), "w") as fo:
        for m in reps:
            cds = [tuple(map(int, x.split("-"))) for x in m["cds"].split(",")]
            p = translate(genome, m["chr"], m["strand"], cds)
            if "*" in p:
                continue
            fo.write(f">rp_{m['template']}\n{p}\n")
            n += 1
    print(f"{len(reps)} valid repairs, {n} proteins (translated from v6) -> {RD}/proteins.faa")
else:
    MP, RD, W6, W5, TABLE, GE = sys.argv[2:8]
    reps = [m for m in csv.DictReader(open(MP), delimiter="\t") if valid(m)]
    plen, k_ = {}, None  # lengths of the rebuilt proteins (translated from v6)
    for line in open(os.path.join(RD, "proteins.faa")):
        if line.startswith(">"):
            k_ = line[1:].strip()
            plen[k_] = 0
        else:
            plen[k_] += len(line.strip())
    reps = [m for m in reps if "rp_" + m["template"] in plen]

    def strip_rp(path, fasta=False):
        """Remove rows (or FASTA records) of earlier rp_ proteins."""
        if not os.path.exists(path):
            return
        out, keep = [], True
        for line in open(path):
            if fasta and line.startswith(">"):
                keep = not line.startswith(">rp_")
            if (fasta and keep) or (not fasta and not line.startswith("rp_")):
                out.append(line)
        open(path, "w").writelines(out)

    for f in ("hits_sprot.tsv", "hits_ath.tsv", "hits_ncbi.tsv", "hits_planttfdb.tsv", "pfam_domains.tsv", "genes.tsv"):
        strip_rp(os.path.join(W6, f))
    strip_rp(os.path.join(W6, "proteins.faa"), fasta=True)
    for f in ("hits_sprot.tsv", "hits_ath.tsv", "hits_ncbi.tsv", "hits_planttfdb.tsv", "pfam_domains.tsv"):
        src = os.path.join(RD, f)
        if not os.path.exists(src):
            continue
        lines = open(src).read().splitlines(True)
        if f == "pfam_domains.tsv":
            lines = lines[1:]
        with open(os.path.join(W6, f), "a") as fo:
            fo.writelines(lines)
    v5g = {r["gene_id"]: r for r in csv.DictReader(open(os.path.join(W5, "genes.tsv")), delimiter="\t")}
    v5t = {r["gene_id"]: r for r in csv.DictReader(gzip.open(TABLE, "rt") if TABLE.endswith(".gz") else open(TABLE), delimiter="\t")}
    ge = {r["gene_id"]: r for r in csv.DictReader(open(GE), delimiter="\t")}
    pgene = dict(line.rstrip("\n").split("\t")[:2] for line in open(os.path.join(W5, "ncbi_protein_gene.tsv")))
    cols = open(os.path.join(W6, "genes.tsv")).readline().rstrip("\n").split("\t")
    done = set()
    with open(os.path.join(W6, "genes.tsv"), "a", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
        for m in reps:
            k = "rp_" + m["template"]
            if k in done:
                continue
            done.add(k)
            parts = [p for p in m["gene_id"].split("+") if p in ge]
            v5ids = sorted({g for p in parts for g in ge[p]["v5_genes"].split(";") if g})
            o = {c: "" for c in cols}
            o.update(gene_id=k, release="v6_rebuilt", biotype="protein_coding", chr=m["chr"], start=m["start"], end=m["end"],
                     strand=m["strand"], protein_length=plen.get(k, m["template_len"]),
                     mt4_gene_ids="|".join(sorted({x for g in v5ids for x in v5g.get(g, {}).get("mt4_gene_ids", "").split("|") if x})))
            cur = [g for g in v5ids if v5g.get(g, {}).get("curated_product") and "not supported" not in v5t.get(g, {}).get("corrected_description", "")]
            if len(cur) == 1:
                for c in ("curated_name", "curated_product", "curated_pubmed"):
                    o[c] = v5g[cur[0]][c]
            gid = pgene.get(m["template"], "")
            if gid:
                hit = next((r for r in v5g.values() if r.get("ncbi_geneid") == gid), None)
                if hit:
                    o.update(ncbi_geneid=gid, ncbi_symbol=hit["ncbi_symbol"], ncbi_description=hit["ncbi_description"])
            w.writerow(o)
    with open(os.path.join(W6, "proteins.faa"), "a") as fo:
        fo.write(open(os.path.join(RD, "proteins.faa")).read())
    print(f"merged {len(done)} rebuilt proteins into {W6}")
