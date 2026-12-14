#!/usr/bin/env python3
"""NCBI comparison, step 1: is the genome sequence that NCBI distributes the published v5 sequence?

Compares every sequence of the NCBI RefSeq FASTA of the assembly (GCF_003473485.1, soft-masked) with the FASTA
published by INRAE (MtrunA17r5.0-20161119-ANR.genome.fasta): length, MD5 of the upper-cased sequence, number of
differing positions when the lengths are equal. Sequence names are matched through the NCBI assembly report.
Then checks that the corrections of this release apply to NCBI's sequence: the REF allele of every record of the
corrections VCF is read from the NCBI sequence.

Usage: N1_sequence_identity.py <ncbi genomic.fna.gz> <ncbi assembly_report.txt> <published v5.fa> <corrections.vcf.gz>
                               <out.tsv>
Output: one row per sequence, then summary lines starting with '#'.
"""
import gzip
import hashlib
import sys

NCBI, REPORT, V5, VCF, OUT = sys.argv[1:6]


def fasta(path):
    name, buf = None, []
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


# RefSeq accession -> name in the published FASTA
acc2name, role = {}, {}
for line in open(REPORT):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    name = {"MT": "MtrunA17MT", "Pltd": "MtrunA17CP"}.get(f[0], f[0])
    acc2name[f[6]] = name
    role[name] = (f[1], f[4], f[5], f[6])          # role, GenBank accession, relationship, RefSeq accession

v5 = dict(fasta(V5))
rows, ncbi = [], {}
for acc, seq in fasta(NCBI):
    name = acc2name.get(acc, acc)
    up = seq.upper()
    ncbi[name] = up
    pub = v5.get(name)
    row = {"sequence": name, "refseq_accession": acc, "genbank_accession": role.get(name, ("", "", "", ""))[1],
           "genbank_refseq_relationship": role.get(name, ("", "", "", ""))[2],
           "ncbi_length": len(seq), "published_length": len(pub) if pub is not None else "",
           "ncbi_soft_masked_bases": sum(1 for c in seq if c.islower()), "ncbi_N": up.count("N"),
           "ncbi_md5_upper": hashlib.md5(up.encode()).hexdigest(),
           "published_md5_upper": hashlib.md5(pub.upper().encode()).hexdigest() if pub is not None else ""}
    if pub is None:
        row["identical"], row["differing_positions"] = "not in the published FASTA", ""
    elif pub.upper() == up:
        row["identical"], row["differing_positions"] = "yes", 0
    elif len(pub) == len(up):
        row["identical"] = "no"
        row["differing_positions"] = sum(1 for a, b in zip(pub.upper(), up) if a != b)
    else:
        row["identical"], row["differing_positions"] = "no (different length)", ""
    rows.append(row)
missing = sorted(set(v5) - set(ncbi))

# the corrections of this release against NCBI's sequence
n_rec = n_ok = 0
for line in gzip.open(VCF, "rt"):
    if line[0] == "#":
        continue
    f = line.split("\t", 5)
    n_rec += 1
    s = ncbi.get(f[0], "")
    p = int(f[1]) - 1
    n_ok += s[p:p + len(f[3])] == f[3].upper()

cols = ["sequence", "refseq_accession", "genbank_accession", "genbank_refseq_relationship", "ncbi_length",
        "published_length", "identical", "differing_positions", "ncbi_soft_masked_bases", "ncbi_N", "ncbi_md5_upper",
        "published_md5_upper"]
nuc = [r for r in rows if r["sequence"] not in ("MtrunA17MT", "MtrunA17CP")]
org = [r for r in rows if r["sequence"] in ("MtrunA17MT", "MtrunA17CP")]
with open(OUT, "w") as fo:
    fo.write("# NCBI RefSeq FASTA of the assembly compared with the FASTA published by INRAE (upper-cased sequences)\n")
    fo.write("\t".join(cols) + "\n")
    for r in rows:
        fo.write("\t".join(str(r[c]) for c in cols) + "\n")
    fo.write(f"# nuclear sequences in the NCBI FASTA\t{len(nuc)}\n")
    fo.write(f"# nuclear sequences identical to the published FASTA\t{sum(r['identical'] == 'yes' for r in nuc)}\n")
    fo.write(f"# nuclear bases compared\t{sum(r['ncbi_length'] for r in nuc)}\n")
    fo.write(f"# organelle sequences in the NCBI FASTA\t{len(org)}\n")
    fo.write(f"# organelle sequences identical to the published FASTA\t{sum(r['identical'] == 'yes' for r in org)}\n")
    fo.write(f"# sequences of the published FASTA missing from the NCBI FASTA\t{len(missing)}\t{';'.join(missing)}\n")
    fo.write(f"# records of the corrections VCF\t{n_rec}\n")
    fo.write(f"# records whose REF allele is the NCBI sequence at that position\t{n_ok}\n")
print(open(OUT).read())
