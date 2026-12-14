#!/usr/bin/env python3
"""Write the INRAE MtrunA17r5.0-ANR r1.9 gene models as GFF3, labelled with the corrected descriptions.

Gene-model features (gene, mRNA, exon, CDS, UTRs, ncRNA, tRNA, rRNA, pre_miRNA, miRNA) are copied
unchanged in coordinates and IDs; repeat and transposon features are left out. Attributes added or
replaced:
  gene        description (corrected), annotation_confidence, annotation_verdict, dna_binding_tf,
              tf_family, dapseq_recommendation, gene_model_flag, curated_name, mt4_gene_ids,
              inrae_product (the published description)
  mRNA        product (corrected; the published one moves to inrae_product); ec_number is kept only
              when the published description is consistent with the evidence (otherwise it becomes
              inrae_ec_number); GO terms for DNA-binding TF activity are dropped from genes that are
              not DNA-binding TFs and GO:0003700 is added to genes that are
The 156 r1.6-only models (GenBank/Ensembl) are not written: r1.9 replaced 150 of them with expert
models and deleted the other 6 (see gene_model_flag in the table).

Usage: 13_export_gff.py <r1.9.gff3> <final table .tsv[.gz]> <transcription_factors.tsv> <out.gff3.gz>
"""
import csv
import gzip
import sys
from urllib.parse import unquote

GFF, TABLE, TFS, OUT = sys.argv[1:5]
csv.field_size_limit(10 ** 9)
KEEP = {"gene", "mRNA", "exon", "CDS", "five_prime_UTR", "three_prime_UTR", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "miRNA"}
TRANSCRIPT = {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "miRNA"}
TF_GO = {"GO:0003700", "GO:0000981", "GO:0001216", "GO:0001217", "GO:0001227", "GO:0001228"}
DROP = {"owner", "date_creation", "date_last_modified"}


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def esc(v):
    """Escape a value for GFF3 column 9 (spaces are allowed)."""
    for a, b in (("%", "%25"), (";", "%3B"), ("=", "%3D"), ("&", "%26"), (",", "%2C"), ("\t", "%09"), ("\n", "%0A"), ("\r", "%0D")):
        v = v.replace(a, b)
    return v


def parse(col9):
    out = []
    for kv in col9.strip().rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out.append([k, v])
    return out


tab = {r["gene_id"]: r for r in csv.DictReader(opn(TABLE), delimiter="\t")}
dap = {r["gene_id"]: r["dapseq_recommendation"] for r in csv.DictReader(open(TFS), delimiter="\t")}

header, feats = [], []
for line in open(GFF):
    if line.startswith("##"):
        if not line.startswith("##gff-version"):
            header.append(line.rstrip("\n"))
        continue
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) == 9 and f[2] in KEEP:
        feats.append(f)

# feature ID -> gene_id (locus_tag of the gene, propagated to children through Parent)
owner = {}
for f in feats:
    a = dict(parse(f[8]))
    if f[2] == "gene":
        owner[a["ID"]] = a["locus_tag"]
for _ in range(3):
    for f in feats:
        a = dict(parse(f[8]))
        if "ID" in a and a["ID"] not in owner and a.get("Parent") in owner:
            owner[a["ID"]] = owner[a["Parent"]]

missing, n_gene, n_go_drop, n_go_add, n_ec = set(), 0, 0, 0, 0
out = gzip.open(OUT, "wt", compresslevel=9)
out.write("##gff-version 3\n" + "\n".join(header) + "\n")
out.write("# MtrunA17r5.0-ANR gene models (INRAE EGN r1.9), with evidence-based descriptions from\n"
          "# https://github.com/Pereira-Lab-UF/Medicago_truncatula_v5_corrected\n"
          "# gene: description = corrected description; inrae_product = published description; see README for the other attributes\n")
for f in feats:
    a = parse(f[8])
    d = dict(a)
    gid = owner.get(d.get("ID")) or owner.get(d.get("Parent", "").split(",")[0]) or d.get("locus_tag", "")
    r = tab.get(gid)
    if r is None:
        missing.add(gid)
        out.write("\t".join(f) + "\n")
        continue
    if f[2] == "gene":
        n_gene += 1
        a = [[k, v] for k, v in a if k not in DROP | {"product", "description"}]
        add = [("description", r["corrected_description"]), ("annotation_confidence", r["confidence"]),
               ("annotation_verdict", r["verdict"]), ("dna_binding_tf", r["dna_binding_tf"]),
               ("tf_family", r["tf_family"]), ("dapseq_recommendation", dap.get(gid, "")),
               ("gene_model_flag", r["gene_model_flag"]), ("curated_name", r["curated_name"]),
               ("mt4_gene_ids", r["mt4_gene_ids"]), ("inrae_product", r["original_description"])]
        a += [[k, esc(v)] for k, v in add if v and v != "n/a (non-coding)"]
    elif f[2] in TRANSCRIPT and r["biotype"] == "protein_coding":
        a = [[k, v] for k, v in a if k not in DROP]
        old = [v for k, v in a if k == "product"]
        a = [[k, v] for k, v in a if k != "product"]
        a.append(["product", esc(r["corrected_description"])])
        if old:
            a.append(["inrae_product", esc(unquote(old[0]))])
        if not r["verdict"].startswith("Consistent"):
            for kv in a:
                if kv[0] == "ec_number":
                    kv[0] = "inrae_ec_number"
                    n_ec += 1
        go = [kv for kv in a if kv[0] == "Ontology_term"]
        terms = go[0][1].split(",") if go else []
        if r["dna_binding_tf"] == "yes" and "GO:0003700" not in terms:
            terms.append("GO:0003700")
            n_go_add += 1
        elif r["dna_binding_tf"] != "yes" and TF_GO & set(terms):
            terms = [t for t in terms if t not in TF_GO]
            n_go_drop += 1
        a = [kv for kv in a if kv[0] != "Ontology_term"]
        if terms:
            a.append(["Ontology_term", ",".join(terms)])
    f[8] = ";".join(f"{k}={v}" for k, v in a)
    out.write("\t".join(f) + "\n")
out.close()
print(f"{len(feats)} features, {n_gene} genes -> {OUT}")
print(f"TF-activity GO terms dropped from {n_go_drop} non-TF mRNAs, GO:0003700 added to {n_go_add} TF mRNAs; "
      f"{n_ec} unverified EC numbers renamed inrae_ec_number")
if missing:
    print("WARNING: features of genes missing from the table:", len(missing), sorted(missing)[:5])
