#!/usr/bin/env python3
"""Collect MtrunA17r5.0-ANR gene models and every existing description into one table.

Sources
  * INRAE r1.9 functional annotation (summary.tsv, gene_names.tsv, GFF3, prot.fasta,
    iTAK, PlantTFcat, Blast2GO)                         -> primary gene set
  * GenBank GCA_003473485.2 (r1.6; RHN* proteins, the models shown by Ensembl Plants)
  * Ensembl Plants release 63 (gene0..geneN stable IDs)
  * NCBI RefSeq GCF_003473485.1-RS_2025_04 (independent Gnomon models, LOC* genes)
  * INRAE correspondence table to JCVI Mt4.0v2 (Medtr* IDs)

Usage: 01_prepare_inputs.py <src_dir> <work_dir>
Writes <work_dir>/genes.tsv and <work_dir>/proteins.faa (one protein per gene).
"""
import collections
import gzip
import os
import re
import sys
import urllib.parse

import pandas as pd

SRC, WORK = sys.argv[1], sys.argv[2]
INRAE = os.path.join(SRC, "inrae", "20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation")
GB = os.path.join(SRC, "genbank", "GCA_003473485.2_MtrunA17r5.0-ANR")
NCBI = os.path.join(SRC, "ncbi", "GCF_003473485.1_MtrunA17r5.0-ANR")
ENS = os.path.join(SRC, "ensembl", "Medicago_truncatula.MtrunA17r5.0_ANR")


def opn(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in opn(path):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def gff_attrs(field):
    out = {}
    for kv in field.strip().strip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = urllib.parse.unquote(v)
    return out


# ---------------------------------------------------------------- chromosome names
chrom = {}  # any name -> INRAE name
for line in open(os.path.join(SRC, "ncbi", "GCF_003473485.1_MtrunA17r5.0-ANR_assembly_report.txt")):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    for alias in (f[0], f[4], f[6]):
        chrom[alias] = f[0]

# ---------------------------------------------------------------- INRAE r1.9
prot19 = {k: v.rstrip("*") for k, v in read_fasta(os.path.join(INRAE, "fasta", "MtrunA17r5.0-ANR-EGN-r1.9.prot.fasta")).items()}

genes = {}  # locus_tag -> dict
gene_of = {}  # GFF gene ID -> locus_tag
cds19 = collections.defaultdict(list)
CHILD_BIOTYPE = {"mRNA": "protein_coding", "ncRNA": "ncRNA", "tRNA": "tRNA", "rRNA": "rRNA", "pre_miRNA": "pre_miRNA"}
for line in open(os.path.join(INRAE, "annotation", "MtrunA17r5.0-ANR-EGN-r1.9.gff3")):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = gff_attrs(f[8])
    if f[2] == "gene" and "locus_tag" in a:
        genes[a["locus_tag"]] = dict(chr=f[0], start=int(f[3]), end=int(f[4]), strand=f[6], biotype="", nc_product="")
        gene_of[a["ID"].split(":", 1)[-1]] = a["locus_tag"]
    elif f[2] in CHILD_BIOTYPE:
        lt = gene_of.get(a.get("Parent", "").split(":", 1)[-1])
        if lt and not genes[lt]["biotype"]:
            bt = CHILD_BIOTYPE[f[2]]
            if bt == "ncRNA" and a.get("product", "").startswith("tRNA"):
                bt = "tRNA"
            if bt == "ncRNA" and "rRNA" in a.get("Note", ""):
                bt = "rRNA"
            genes[lt]["biotype"] = bt
            genes[lt]["nc_product"] = a.get("product") or a.get("Note", "") if bt in ("tRNA", "rRNA") else (
                "miRNA precursor" + (" (" + a["Dbxref"] + ")" if "Dbxref" in a else "") if bt == "pre_miRNA" else "")
    elif f[2] == "CDS":
        lt = gene_of.get(a.get("Parent", "").split(":", 1)[-1])
        if lt:
            cds19[lt].append((int(f[3]), int(f[4])))

summ = pd.read_csv(os.path.join(INRAE, "annotation", "MtrunA17r5.0-ANR-EGN-r1.9.summary.tsv"), sep="\t", dtype=str).fillna("")
summ = summ.set_index("LOCUS_TAG")

names = pd.read_csv(os.path.join(INRAE, "annotation", "MtrunA17r5.0-ANR-EGN-r1.9.gene_names.tsv"), sep="\t", dtype=str).fillna("")
names = names.groupby("locus_tag").agg(lambda s: "|".join(sorted(set(x for x in s if x))))
names = names.to_dict("index")

itak = {}
for line in open(os.path.join(INRAE, "sources", "iTAK", "MtrunA17r5.0-ANR-EGN-r1.9.iTAK.tf_classification.txt")):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 3:
        itak[f[0]] = (f[1], f[2])
itak_kin = {}
for line in open(os.path.join(INRAE, "sources", "iTAK", "MtrunA17r5.0-ANR-EGN-r1.9.iTAK.shiu_classification.txt")):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2:
        itak_kin[f[0]] = f[1]
ptfc = {}
for line in open(os.path.join(INRAE, "sources", "PlantTFcat", "MtrunA17r5.0-ANR-EGN-r1.9.PlantTFcat.tf.txt")):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 4 and f[0] != "family":
        ptfc.setdefault(f[3], []).append((f[0], f[1]))

b2g = {}
b2g_df = pd.read_csv(os.path.join(INRAE, "sources", "blast2go", "MtrunA17r5.0-ANR-EGN-r1.9.b2g.tsv"), sep="\t", dtype=str).fillna("")
for r in b2g_df.itertuples(index=False):
    b2g[r[0]] = (r[1], r[6], r[7])

# ---------------------------------------------------------------- GenBank r1.6 (RHN proteins)
prot_gb = {k: v for k, v in read_fasta(GB + "_protein.faa.gz").items()}
gb = {}
for line in opn(GB + "_feature_table.txt.gz"):
    f = line.rstrip("\n").split("\t")
    if f[0] != "CDS":
        continue
    gb[f[16]] = dict(rhn=f[10], gb_product=f[13], gb_chr=chrom.get(f[6], f[6]), gb_start=int(f[7]), gb_end=int(f[8]), gb_strand=f[9])
gb_cds = collections.defaultdict(list)
for line in opn(GB + "_genomic.gff.gz"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) == 9 and f[2] == "CDS":
        a = gff_attrs(f[8])
        if "locus_tag" in a:
            gb_cds[a["locus_tag"]].append((int(f[3]), int(f[4])))

# ---------------------------------------------------------------- Ensembl Plants (gene stable IDs via RHN protein IDs)
ens = {}
for line in opn(ENS + ".pep.all.fa.gz"):
    if line.startswith(">"):
        m = re.search(r"^>(\S+) .*gene:(\S+)", line)
        ens[m.group(1)] = m.group(2)

# ---------------------------------------------------------------- Mt4.0v2 correspondence
mt4 = collections.defaultdict(list)
for line in open(os.path.join(SRC, "inrae", "20220812_CorrespondanceTables", "JCVI-Mt4.0v2-gene.tsv")):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    m = re.search(r"qcov=(\d+)%, scov=(\d+)%", f[13])
    mt4[f[0]].append((f[6], int(m.group(1)) + int(m.group(2)) if m else 0))

# ---------------------------------------------------------------- NCBI RefSeq Gnomon models
ncbi_gene, ncbi_cds = {}, collections.defaultdict(list)
ncbi_prot_name, ncbi_prot_gene = {}, {}
for line in opn(NCBI + "_genomic.gff.gz"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = gff_attrs(f[8])
    if f[2] == "gene":
        gid = a.get("Dbxref", "").split("GeneID:")[-1].split(",")[0]
        ncbi_gene[gid] = dict(symbol=a.get("gene", ""), desc=a.get("description", ""), biotype=a.get("gene_biotype", ""))
    elif f[2] == "CDS":
        gid = a.get("Dbxref", "").split("GeneID:")[-1].split(",")[0]
        pid = a.get("protein_id", "")
        ncbi_cds[(chrom.get(f[0], f[0]), f[6])].append((int(f[3]), int(f[4]), gid))
        ncbi_prot_name[pid] = a.get("product", "")
        ncbi_prot_gene[pid] = gid
for v in ncbi_cds.values():
    v.sort()


starts_cache = {}


def best_ncbi(chr_, strand, segs):
    """NCBI gene with the largest CDS overlap (bp) on the same strand."""
    lst = ncbi_cds.get((chr_, strand), [])
    if not segs or not lst:
        return "", 0.0
    import bisect
    starts = starts_cache.setdefault((chr_, strand), [x[0] for x in lst])
    pieces = collections.defaultdict(list)  # NCBI gene -> intersected intervals (isoforms overlap)
    for s, e in segs:
        i = max(0, bisect.bisect_left(starts, s - 200000))
        while i < len(lst) and lst[i][0] <= e:
            a, b, g = lst[i]
            if min(b, e) >= max(a, s):
                pieces[g].append((max(a, s), min(b, e)))
            i += 1
    if not pieces:
        return "", 0.0
    def union_len(iv):
        iv.sort()
        tot, cs, ce = 0, None, None
        for a, b in iv:
            if cs is None or a > ce + 1:
                tot += 0 if cs is None else ce - cs + 1
                cs, ce = a, b
            else:
                ce = max(ce, b)
        return tot + (ce - cs + 1)
    ov = {g: union_len(iv) for g, iv in pieces.items()}
    g = max(ov, key=ov.get)
    tot = union_len(list(segs))
    return g, round(ov[g] / tot, 3)


# ---------------------------------------------------------------- assemble
rows = []
all_ids = list(genes) + [g for g in gb if g not in genes]
summ_rows = {lt: r for lt, r in zip(summ.index, summ.itertuples(index=False))}
for lt in all_ids:
    g = genes.get(lt, {})
    s = summ_rows.get(lt)
    gbr = gb.get(lt)
    in19 = lt in genes
    biotype = g.get("biotype") or "protein_coding"
    r = dict(
        gene_id=lt,
        release=("r1.9" if in19 else "r1.6_only") + ("+r1.6" if in19 and gbr else ""),
        biotype=biotype,
        chr=g.get("chr") or (gbr or {}).get("gb_chr", ""),
        start=g.get("start") or (gbr or {}).get("gb_start", ""),
        end=g.get("end") or (gbr or {}).get("gb_end", ""),
        strand=g.get("strand") or (gbr or {}).get("gb_strand", ""),
        original_description=(s.PRODUCT if s is not None else "") or ((gbr or {}).get("gb_product", "")) or g.get("nc_product", ""),
        genbank_description=(gbr or {}).get("gb_product", ""),
        inrae_gene_name=s.GN if s is not None else "",
        curated_name=names.get(lt, {}).get("acronym", ""),
        curated_product=names.get(lt, {}).get("geneProduct", ""),
        curated_pubmed=names.get(lt, {}).get("genePublication", ""),
        inrae_regulator=s.REGULATOR if s is not None else "",
        inrae_regulator_type=s.REGULATOR_TYPE if s is not None else "",
        inrae_kinase=s.KINASE if s is not None else "",
        inrae_ipr_summary=s.IPR if s is not None else "",
        inrae_ec=s.EC if s is not None else "",
        inrae_activity=s.ACTIVITY if s is not None else "",
        inrae_pubmed=s.PUBMED if s is not None else "",
        itak_tf_family=itak.get(lt, ("", ""))[0],
        itak_tf_type=itak.get(lt, ("", ""))[1],
        itak_kinase_family=itak_kin.get(lt, ""),
        planttfcat_family="|".join(sorted(set(x[0] for x in ptfc.get(lt, [])))),
        planttfcat_type="|".join(sorted(set(x[1] for x in ptfc.get(lt, [])))),
        blast2go_description=b2g.get(lt, ("", "", ""))[0],
        blast2go_top_taxon=b2g.get(lt, ("", "", ""))[1],
        genbank_protein=(gbr or {}).get("rhn", ""),
        ensembl_gene_id=ens.get((gbr or {}).get("rhn", ""), ""),
        mt4_gene_ids="|".join(x for x, _ in sorted(mt4.get(lt, []), key=lambda t: -t[1])),
    )
    seq19 = prot19.get(lt, "")
    seqgb = prot_gb.get((gbr or {}).get("rhn", ""), "")
    r["protein_length"] = len(seq19 or seqgb) if (seq19 or seqgb) else ""
    r["r16_protein_identical"] = "" if not (seq19 and seqgb) else ("yes" if seq19 == seqgb.rstrip("*") else "no")
    if r["biotype"] == "protein_coding":
        segs = cds19.get(lt) or gb_cds.get(lt, [])
        gid, frac = best_ncbi(r["chr"], r["strand"], segs)
        r["ncbi_geneid"] = gid
        r["ncbi_symbol"] = ncbi_gene.get(gid, {}).get("symbol", "")
        r["ncbi_description"] = ncbi_gene.get(gid, {}).get("desc", "")
        r["ncbi_cds_overlap"] = frac
    rows.append(r)

df = pd.DataFrame(rows)
df.to_csv(os.path.join(WORK, "genes.tsv"), sep="\t", index=False)

with open(os.path.join(WORK, "proteins.faa"), "w") as fh:
    for r in rows:
        if r["biotype"] != "protein_coding":
            continue
        seq = prot19.get(r["gene_id"]) or prot_gb.get(r["genbank_protein"], "").rstrip("*")
        if seq:
            fh.write(f">{r['gene_id']}\n{seq}\n")

# NCBI proteins (for sequence-level comparison of the overlapping Gnomon model)
with open(os.path.join(WORK, "ncbi_protein_gene.tsv"), "w") as fh:
    for pid, gid in ncbi_prot_gene.items():
        fh.write(f"{pid}\t{gid}\t{ncbi_prot_name.get(pid, '')}\n")

print(df.biotype.value_counts().to_string())
print(df.release.value_counts().to_string())
print("NCBI mapped:", (df.ncbi_geneid.fillna("") != "").sum())
