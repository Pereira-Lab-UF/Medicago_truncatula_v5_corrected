#!/usr/bin/env python3
"""Benchmarks for the re-annotation.

1. TF calls vs PlantTFDB v5 (Mt4.0v2 TF list projected to v5 through the INRAE correspondence
   table): precision/recall of the pipeline, of the published annotation (any 'transcription
   factor' in the description), of PlantTFcat and of iTAK.
2. Agreement with the independent NCBI RefSeq names (GCF_003473485.1-RS_2025_04) for genes
   whose CDS overlaps a named RefSeq gene: published vs corrected description.

Usage: 09_evaluate.py <integrated.tsv> <genes.tsv> <out.md>
"""
import csv
import importlib.util
import os
import sys

TABLE, GENES, OUT = sys.argv[1:4]
csv.field_size_limit(10 ** 9)

spec = importlib.util.spec_from_file_location("integ_utils", os.path.join(os.path.dirname(__file__), "text_utils.py"))
tu = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tu)

g = {r["gene_id"]: r for r in csv.DictReader(open(GENES), delimiter="\t")}
rows = [r for r in csv.DictReader(open(TABLE), delimiter="\t") if r["biotype"] == "protein_coding"]

lines = ["# Benchmarks", ""]
ref = {r["gene_id"]: r["planttfdb_mt4_family"] for r in rows if r["planttfdb_mt4_family"]}
mapped = {r["gene_id"] for r in rows if r["mt4_gene_ids"]}


def pr(pred):
    pred = pred & mapped
    tp = len(pred & set(ref))
    p = tp / len(pred) if pred else 0
    rc = tp / len(ref) if ref else 0
    return len(pred), tp, p, rc


sets = {
    "This re-annotation (DNA-binding TF = yes)": {r["gene_id"] for r in rows if r["dna_binding_tf"] == "yes"},
    "Published description contains 'transcription factor'": {r["gene_id"] for r in rows if "transcription factor" in r["original_description"].lower()},
    "PlantTFcat call (type 'transcription factor')": {k for k, v in g.items() if "transcription factor" in v.get("planttfcat_type", "")},
    "iTAK call (type TF)": {k for k, v in g.items() if v.get("itak_tf_type") == "TF"},
}
lines += ["## 1. Transcription-factor calls vs PlantTFDB v5 (Mt4.0v2 list projected to v5)", "",
          f"Reference: {len(ref)} v5 genes whose Mt4.0v2 counterpart is in PlantTFDB v5 (evaluated on the {len(mapped)} v5 genes with a Mt4.0v2 counterpart).", "",
          "| Call set | TF calls (mapped genes) | in PlantTFDB | precision | recall |", "|---|---:|---:|---:|---:|"]
for k, s in sets.items():
    n, tp, p, rc = pr(s)
    lines.append(f"| {k} | {n} | {tp} | {p:.1%} | {rc:.1%} |")
fam_ok = sum(1 for r in rows if r["dna_binding_tf"] == "yes" and r["gene_id"] in ref and r["tf_family"] in ref[r["gene_id"]].split("|"))
fam_n = sum(1 for r in rows if r["dna_binding_tf"] == "yes" and r["gene_id"] in ref)
lines += ["", f"Family agreement with PlantTFDB for shared TF calls: {fam_ok}/{fam_n} ({fam_ok / max(fam_n, 1):.1%}).", ""]

# NCBI agreement
both = [r for r in rows if r["ncbi_refseq"] and "uncharacterized LOC" not in r["ncbi_refseq"]]
o_ok = c_ok = 0
for r in both:
    nc = r["ncbi_refseq"].split(" | ")[1]
    if tu.overlap(nc, r["original_description"]) >= 0.5 or tu.overlap(r["original_description"], nc) >= 0.5:
        o_ok += 1
    if tu.overlap(nc, r["corrected_description"]) >= 0.5 or tu.overlap(r["corrected_description"], nc) >= 0.5:
        c_ok += 1
lines += ["## 2. Agreement with independent NCBI RefSeq names", "",
          f"Genes overlapping a named NCBI RefSeq gene: {len(both)}", "",
          "| Description | agrees with NCBI name (>=50% informative-term overlap) |", "|---|---:|",
          f"| Published (INRAE r1.9 / GenBank / Ensembl) | {o_ok} ({o_ok / len(both):.1%}) |",
          f"| Corrected (this table) | {c_ok} ({c_ok / len(both):.1%}) |", ""]
open(OUT, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
