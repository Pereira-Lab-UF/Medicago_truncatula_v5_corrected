#!/usr/bin/env python3
"""Write the deliverables.

Usage: 11_export.py <final.tsv> <results_dir>
  <results_dir>/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz   every gene, every column
  <results_dir>/MtrunA17r5.0-ANR_gene_descriptions.xlsx     README + All genes + TFs + Discrepancies sheets
  <results_dir>/transcription_factors.tsv                    DNA-binding TFs and rejected TF claims
  <results_dir>/summary.md                                   counts
"""
import gzip
import os
import re
import shutil
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tf_vocab import is_tf_name  # noqa: E402

FINAL, RES = sys.argv[1:3]
os.makedirs(RES, exist_ok=True)
d = pd.read_csv(FINAL, sep="\t", dtype=str, keep_default_na=False)

COLUMN_DOC = [
    ("gene_id", "MtrunA17r5.0-ANR locus tag (INRAE r1.9; r1.6-only genes kept from GenBank GCA_003473485.2)"),
    ("corrected_description", "Evidence-based description of what the gene encodes (use this)"),
    ("confidence", "High / Medium / Low / No evidence: number of independent evidence lines agreeing with the description (see docs/METHODS.md)"),
    ("verdict", "Comparison of the published description with the evidence"),
    ("review_status", "Whether the gene was expert-reviewed (all flagged genes were), auto-confirmed, or automatic"),
    ("original_description", "Published description (INRAE r1.9 PRODUCT = GenBank/Ensembl/UniProt product name)"),
    ("original_description_source", "Which INRAE pipeline produced the published name (PlantTFcat/iTAK, E2P2 EC, InterPro, curated, placeholder)"),
    ("discrepancy_note", "Why the published description is wrong, partly wrong or unsupported"),
    ("review_rationale", "Reviewer's one-line justification (reviewed genes)"),
    ("published_description_ok", "Reviewer's judgement of the published name: yes / partly / no"),
    ("review_verification", "How the review decision was checked: upheld by an independent skeptic, resolved by a judge, or single review"),
    ("evidence_basis", "Rule that produced corrected_description (curated name, Swiss-Prot tier, TF rules, InterPro, PANTHER, domain)"),
    ("supporting_evidence", "Evidence lines whose names agree with corrected_description"),
    ("dna_binding_tf", "yes = sequence-specific DNA-binding transcription factor by PlantTFDB family rules (+ review)"),
    ("tf_family", "PlantTFDB family"),
    ("tf_dapseq_caveat", "Family-level caveat relevant to DAP-seq (e.g. NF-Y trimer, CCCH RNA binding)"),
    ("original_tf_label", "TF/regulator family and class in the published annotation (PlantTFcat/iTAK)"),
    ("best_swissprot", "Best informative Swiss-Prot hit: accession | name | species | % identity | query/subject coverage"),
    ("swissprot_tier", "A same gene; B ortholog-level (>=80% id); C homolog (>=50%); D weak (>=30%)"),
    ("best_arabidopsis", "Best Arabidopsis thaliana hit: AGI (symbol) | name | % identity | query coverage"),
    ("ncbi_refseq", "NCBI RefSeq (GCF_003473485.1-RS_2025_04) gene at the same locus: symbol | description | CDS overlap | protein identity"),
    ("panther", "PANTHER family / subfamily (InterProScan r87; PANTHER 19 names)"),
    ("interpro_family", "Most specific InterPro Family entry"),
    ("pfam_architecture", "Pfam 38.2 domains (gathering thresholds) with envelope coordinates"),
    ("interpro_entries", "All InterPro entries, in sequence order"),
    ("planttfdb_best_hit", "Best hit among PlantTFDB v5 TF proteins: family | protein | % identity"),
    ("planttfdb_mt4_family", "PlantTFDB v5 family of the Mt4.0v2 counterpart gene"),
    ("tf_rule_notes", "Notes from the TF family rules (forbidden domains, InterProScan-only DBD, review changes)"),
    ("gene_model_flag", "Possible gene-model problem (truncated / fused / split) from homology coverage or review"),
    ("published_ec", "EC number(s) predicted by E2P2 in the published annotation"),
    ("curated_name", "Expert-curated gene acronym (LeGOO, INRAE gene_names r1.9)"),
    ("curated_pubmed", "PubMed IDs supporting the curated name"),
    ("literature_epmc_mt4", "Europe PMC articles mentioning the gene's Mt4.0v2 ID(s) (count and first PMIDs)"),
    ("blast2go_description", "Blast2GO description from the INRAE annotation (NR top hits)"),
    ("tm_helices", "Predicted transmembrane helices (Phobius)"),
    ("signal_peptide", "Signal peptide predicted (SignalP/Phobius)"),
    ("biotype", "protein_coding or non-coding class"),
    ("protein_length", "Protein length (aa)"),
    ("chr", "Chromosome / scaffold (MtrunA17r5.0-ANR)"), ("start", "Gene start"), ("end", "Gene end"), ("strand", "Strand"),
    ("release", "Annotation release(s) containing the gene: r1.9 (INRAE), r1.6 (GenBank/Ensembl)"),
    ("r16_protein_identical", "Whether the r1.6 (GenBank/Ensembl) protein is identical to r1.9"),
    ("mt4_gene_ids", "Corresponding Mt4.0v2 gene(s) (INRAE minimap2 correspondence)"),
    ("ensembl_gene_id", "Ensembl Plants gene stable ID"),
    ("genbank_protein", "GenBank protein accession (RHN*)"),
]
cols = [c for c, _ in COLUMN_DOC if c in d.columns]
d = d[cols]

tsv = os.path.join(RES, "MtrunA17r5.0-ANR_gene_descriptions.tsv")
d.to_csv(tsv, sep="\t", index=False)
with open(tsv, "rb") as fi, gzip.open(tsv + ".gz", "wb", compresslevel=9) as fo:
    shutil.copyfileobj(fi, fo)
os.remove(tsv)

pc = d[d.biotype == "protein_coding"]
claims = pc.original_description.str.lower().str.contains("transcription factor")
tfs = pc[(pc.dna_binding_tf == "yes") | claims].copy()
tfs["published_claims_tf"] = claims[tfs.index].map({True: "yes", False: "no"})
tf_cols = ["gene_id", "corrected_description", "dna_binding_tf", "tf_family", "tf_dapseq_caveat", "verdict", "confidence",
           "review_status", "original_description", "original_tf_label", "published_claims_tf", "discrepancy_note",
           "review_rationale", "review_verification", "best_swissprot", "best_arabidopsis", "ncbi_refseq", "pfam_architecture", "planttfdb_mt4_family",
           "tf_rule_notes", "gene_model_flag", "curated_name", "curated_pubmed", "literature_epmc_mt4", "mt4_gene_ids", "ensembl_gene_id"]
MODEL_PROBLEM = r"\btruncated\b|\bincomplete\b|\bsplit\b|\bpartial\b|lacking (the )?DNA-binding|\bfragment(ary|s)?\b"


def dapseq(r):
    """Recommendation for a TF DAP-seq panel."""
    model_issue = bool(re.search(MODEL_PROBLEM, r.verdict + " " + r.review_rationale + " " + r.corrected_description + " "
                                 + r.gene_model_flag, re.I))
    alt = []
    if r.ncbi_refseq:
        alt.append("RefSeq " + r.ncbi_refseq.split(" | ")[0])
    if r.mt4_gene_ids:
        alt.append("Mt4.0 " + r.mt4_gene_ids.split("|")[0])
    if r.dna_binding_tf == "yes":
        if model_issue:
            return "include, but check the gene model (" + (r.gene_model_flag or "possible model problem") + ")"
        if r.tf_dapseq_caveat:
            return "include with caveat: " + r.tf_dapseq_caveat
        return "include"
    if model_issue and is_tf_name(r.corrected_description):
        return "TF gene with incomplete v5 model: clone from the full-length model instead" + (" (" + "; ".join(alt) + ")" if alt else "")
    return "exclude: not a sequence-specific DNA-binding TF"


tfs["dapseq_recommendation"] = [dapseq(r) for r in tfs.itertuples()]
tf_cols.insert(3, "dapseq_recommendation")
tfs = tfs.sort_values(["dna_binding_tf", "tf_family", "gene_id"], ascending=[False, True, True])[tf_cols]
tfs.to_csv(os.path.join(RES, "transcription_factors.tsv"), sep="\t", index=False)

disc = pc[pc.verdict.str.startswith(("Discrepant", "Partially", "Unsupported"))]

xlsx_cols = ["gene_id", "corrected_description", "confidence", "verdict", "review_status", "original_description",
             "original_description_source", "discrepancy_note", "review_rationale", "review_verification", "dna_binding_tf", "tf_family",
             "tf_dapseq_caveat", "gene_model_flag", "best_swissprot", "best_arabidopsis", "ncbi_refseq", "panther", "interpro_family",
             "pfam_architecture", "curated_name", "curated_pubmed", "literature_epmc_mt4", "mt4_gene_ids",
             "ensembl_gene_id", "genbank_protein", "chr", "start", "end", "strand", "protein_length", "release", "biotype"]
with pd.ExcelWriter(os.path.join(RES, "MtrunA17r5.0-ANR_gene_descriptions.xlsx"), engine="openpyxl") as xw:
    readme = pd.DataFrame(COLUMN_DOC, columns=["column", "meaning"])
    readme.to_excel(xw, sheet_name="README", index=False)
    d[xlsx_cols].to_excel(xw, sheet_name="All genes", index=False)
    tfs.to_excel(xw, sheet_name="Transcription factors", index=False)
    disc[xlsx_cols].to_excel(xw, sheet_name="Discrepancies", index=False)
    for ws in xw.book.worksheets:
        ws.freeze_panes = "B2"
        for col in ws.columns:
            letter = col[0].column_letter
            width = max(len(str(c.value or "")) for c in col[:200])
            ws.column_dimensions[letter].width = min(max(10, width + 2), 70)
        ws.auto_filter.ref = ws.dimensions

# summary
L = ["# Summary", "", f"Genes in table: {len(d)} ({len(pc)} protein-coding, {len(d) - len(pc)} non-coding)", "",
     "## Verdict (protein-coding genes)", "", "| Verdict | Genes |", "|---|---:|"]
for k, v in pc.verdict.value_counts().items():
    L.append(f"| {k} | {v} |")
L += ["", "## Confidence of corrected descriptions", "", "| Confidence | Genes |", "|---|---:|"]
for k, v in pc.confidence.value_counts().items():
    L.append(f"| {k} | {v} |")
L += ["", "## Review status", "", "| Status | Genes |", "|---|---:|"]
for k, v in pc.review_status.value_counts().items():
    L.append(f"| {k} | {v} |")
L += ["", "## Published description source vs verdict", ""]
ct = pd.crosstab(pc.original_description_source, pc.verdict)
L.append("| Source | " + " | ".join(ct.columns) + " |")
L.append("|---|" + "---:|" * len(ct.columns))
for idx, row in ct.iterrows():
    L.append(f"| {idx} | " + " | ".join(str(x) for x in row.values) + " |")
L += ["", "## Transcription factors", "",
      f"- Genes whose published description says \"transcription factor\": {int(claims.sum())}",
      f"- DNA-binding TFs in this table: {int((pc.dna_binding_tf == 'yes').sum())}",
      f"- Published TF claims confirmed: {int(((pc.dna_binding_tf == 'yes') & claims).sum())}",
      f"- Published TF claims rejected (not a DNA-binding TF): {int((pc.verdict == 'Discrepant: not a DNA-binding transcription factor').sum())}",
      f"- TF homologs with incomplete gene model (DNA-binding domain missing): {int(pc.verdict.str.startswith('Discrepant: TF homolog').sum())}",
      f"- TF family corrected: {int((pc.verdict == 'Discrepant: TF family corrected').sum())}",
      f"- DNA-binding TFs not labelled as TFs in the published description: {int(((pc.dna_binding_tf == 'yes') & ~claims).sum())}",
      "", "| TF family | Genes |", "|---|---:|"]
for k, v in pc[pc.dna_binding_tf == "yes"].tf_family.value_counts().items():
    L.append(f"| {k} | {v} |")
rej = pc[pc.verdict == "Discrepant: not a DNA-binding transcription factor"]
L += ["", "## Published TF labels that were rejected, by label", "", "| Published label | Rejected |", "|---|---:|"]
for k, v in rej.original_tf_label.replace("", "(description only)").str.split(" \\(").str[0].value_counts().head(30).items():
    L.append(f"| {k} | {v} |")
open(os.path.join(RES, "summary.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L[:40]))
