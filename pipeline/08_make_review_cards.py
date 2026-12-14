#!/usr/bin/env python3
"""Write compact evidence cards for genes that need expert review, in batches.

Selected genes: every protein-coding gene whose published description claims a TF, every gene
called a DNA-binding TF by 06_tf_classify.py, and every gene with a 'Discrepant', 'Partially
consistent' or 'Unsupported' verdict -- except TF calls confirmed by three independent sources
(published TF label, PlantTFDB family, high-confidence evidence).

Usage: 08_make_review_cards.py <work_dir> <integrated.tsv> <out_dir> [batch_size] [gene_list]
With a gene_list file (one gene ID per line), cards are written for exactly those genes instead
(used for the quality-control sample of unflagged genes).
"""
import collections
import csv
import os
import sys

WORK, TABLE, OUTDIR = sys.argv[1:4]
BATCH = int(sys.argv[4]) if len(sys.argv) > 4 else 200
ONLY = [x.strip() for x in open(sys.argv[5]) if x.strip()] if len(sys.argv) > 5 else None
csv.field_size_limit(10 ** 9)
os.makedirs(OUTDIR, exist_ok=True)

sp = collections.defaultdict(list)
with open(os.path.join(WORK, "hits_sprot.tsv")) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(sp[f[0]]) >= 3:
            continue
        t = f[14]
        name = t.split(" ", 1)[1].split(" OS=")[0] if " OS=" in t else t
        org = t.split(" OS=")[1].split(" OX=")[0] if " OS=" in t else ""
        qcov = (int(f[7]) - int(f[6]) + 1) / int(f[12])
        scov = (int(f[9]) - int(f[8]) + 1) / int(f[13])
        sp[f[0]].append(f"{name} [{org}] {float(f[2]):.0f}%id q{qcov:.0%}/s{scov:.0%}")

rows = []
with open(TABLE) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["biotype"] != "protein_coding":
            continue
        claims_tf = "transcription factor" in r["original_description"].lower()
        flagged = claims_tf or r["dna_binding_tf"] == "yes" or r["verdict"].startswith(("Discrepant", "Partially", "Unsupported"))
        # TF calls confirmed by three independent sources need no manual review: published label,
        # PlantTFDB (Mt4.0v2 projection) family, and high-confidence evidence
        triple = (r["dna_binding_tf"] == "yes" and r["verdict"] == "Consistent" and r["confidence"] == "High"
                  and r["tf_family"] in r["planttfdb_mt4_family"].split("|"))
        if (ONLY is None and flagged and not triple) or (ONLY is not None and r["gene_id"] in ONLY):
            rows.append(r)
if ONLY is not None:
    order = {g: i for i, g in enumerate(ONLY)}
    rows.sort(key=lambda r: order[r["gene_id"]])


def card(r):
    L = [f"### {r['gene_id']} ({r['protein_length']} aa)",
         f"Published: {r['original_description']}  [source: {r['original_description_source']}]"
         + (f"  [published TF label: {r['original_tf_label']}]" if r["original_tf_label"] else ""),
         f"Pipeline: {r['corrected_description']} | confidence {r['confidence']} | {r['verdict']}",
         f"Pipeline TF call: {'DNA-binding TF, family ' + r['tf_family'] if r['dna_binding_tf'] == 'yes' else 'not a DNA-binding TF'}"
         + (f" ({r['tf_rule_notes']})" if r["tf_rule_notes"] else "")]
    if r["pfam_architecture"]:
        L.append(f"Pfam 38.2: {r['pfam_architecture'][:400]}")
    if r["interpro_family"]:
        L.append(f"InterPro family: {r['interpro_family']}")
    if r["panther"]:
        L.append(f"PANTHER: {r['panther'][:200]}")
    if sp.get(r["gene_id"]):
        L.append("Swiss-Prot top hits: " + " ; ".join(sp[r["gene_id"]]))
    if r["best_arabidopsis"]:
        L.append(f"Arabidopsis best hit: {r['best_arabidopsis']}")
    if r["ncbi_refseq"]:
        L.append(f"NCBI RefSeq (same locus): {r['ncbi_refseq']}")
    if r["planttfdb_best_hit"]:
        L.append(f"PlantTFDB best hit: {r['planttfdb_best_hit']}" + (f"; PlantTFDB Mt4.0 family: {r['planttfdb_mt4_family']}" if r["planttfdb_mt4_family"] else ""))
    elif r["planttfdb_mt4_family"]:
        L.append(f"PlantTFDB Mt4.0 family: {r['planttfdb_mt4_family']}")
    if r["curated_name"]:
        L.append(f"Curated (LeGOO): {r['curated_name']} {r['curated_pubmed']}")
    return "\n".join(L)


n = 0
for i in range(0, len(rows), BATCH):
    n += 1
    with open(os.path.join(OUTDIR, f"batch_{n:03d}.md"), "w") as fo:
        fo.write("\n\n".join(card(r) for r in rows[i:i + BATCH]) + "\n")
print(len(rows), "genes in", n, "batches")
