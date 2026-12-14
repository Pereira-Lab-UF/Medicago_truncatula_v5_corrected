#!/usr/bin/env python3
"""Write the A17 T2T v6.0 deliverables.

Usage: T11_export.py <v6_genes_reviewed.tsv> <review_dir> <v5 final table> <liftoff unmapped.txt> <results_dir>
  MtA17_T2T_v6.0_gene_descriptions.tsv.gz / .xlsx   every gene (README, All genes, High-confidence
                                                     protein-coding, Transcription factors, v5 -> v6 sheets)
  transcription_factors.tsv                          DNA-binding TFs, TF-named genes and v5 TFs, with DAP-seq advice
  v5_to_v6.tsv                                       where every v5 gene went
  summary.md          (quality_control.md is written by T12_qa_report.py)
"""
import collections
import gzip
import os
import shutil
import sys

import pandas as pd


GENES, RD, TABLE, UNMAPPED, RES = sys.argv[1:6]
os.makedirs(RES, exist_ok=True)
d = pd.read_csv(GENES, sep="\t", dtype=str, keep_default_na=False)
v5 = pd.read_csv(TABLE, sep="\t", dtype=str, keep_default_na=False)

DOC = [
    ("gene_id", "A17 T2T v6.0 gene ID assigned here (chromosome order, steps of 10); transcripts are .1, .2 ... (.1 = representative)"),
    ("corrected_description", "Evidence-based description of what the gene encodes (use this)"),
    ("gene_class", "protein_coding / pseudogene / gene_fragment / transposable_element / readthrough / partial_model / lncRNA_candidate / unsupported_orf / lncRNA / ncRNA (docs/T2T_METHODS.md)"),
    ("rna_type", "For non-coding RNA genes: lncRNA, tRNA, rRNA, pre_miRNA, ncRNA"),
    ("class_reason", "Why the gene got its class"),
    ("coding_evidence", "Lines of evidence that the gene encodes a protein: transcript, homology, domain, RefSeq, curated, v5 paralog, annotation (InterPro/PANTHER-based name)"),
    ("confidence", "Confidence of the description (High / Medium / Low / No evidence), as in the v5 table"),
    ("dna_binding_tf", "yes = sequence-specific DNA-binding transcription factor (PlantTFDB rules + review)"),
    ("tf_family", "PlantTFDB family"),
    ("dapseq_recommendation", "Recommendation for a TF DAP-seq panel"),
    ("tf_dapseq_caveat", "Family-level DAP-seq caveat"),
    ("label_source", "Where the description comes from: v5 label transferred (identical / near-identical protein, lifted v5 model) or recomputed from v6 evidence"),
    ("model_source", "EviAnn (figshare 29665022 v3), miniprot model rebuilt from a RefSeq protein, or v5 r1.9 model lifted by Liftoff"),
    ("model_note", "Notes on the model: v5 genes it joins (split fixed), rebuilt model, lifted v5 model"),
    ("relation_to_v5", "same (identical protein) / modified / merged (v5 split fixed) / readthrough / new / v5 model (lifted) / rebuilt"),
    ("v5_gene_ids", "Overlapping MtrunA17r5.0-ANR (v5) genes"),
    ("v5_description", "Corrected v5 description of those genes (this project's v5 table)"),
    ("v5_inrae_description", "Published (INRAE) v5 description of those genes"),
    ("eviann_gene_id", "Gene ID in the authors' EviAnn GFF (A17_T2T.v6.0.fa.gff)"),
    ("braker_gene_ids", "Overlapping genes in the authors' BRAKER3 GFF (A17_T2T.v6.0.gff3; IDs of the published protein file)"),
    ("transcript_evidence", "EviAnn evidence of the gene's transcripts: complete (transcript + protein), protein_only, transcript_only"),
    ("n_transcripts", "Number of transcripts"), ("representative_transcript", "Representative transcript"),
    ("protein_length", "Representative protein length (aa)"),
    ("best_swissprot", "Best informative Swiss-Prot hit"), ("swissprot_tier", "A same gene; B ortholog-level; C homolog; D weak"),
    ("best_arabidopsis", "Best Arabidopsis hit"), ("ncbi_refseq", "NCBI RefSeq gene / protein match"),
    ("panther", "PANTHER (v5 InterProScan; transferred or copied for near-identical proteins)"),
    ("interpro_family", "InterPro family (as for panther)"), ("pfam_architecture", "Pfam 38.2 domains"),
    ("miniprot_disablement_test", "Best homolog aligned to the locus: coverage, identity, frameshifts, in-frame stops"),
    ("gene_model_flag", "Possible gene-model problem"), ("curated_name", "Expert-curated gene name (LeGOO; via v5)"),
    ("curated_pubmed", "PubMed IDs for the curated name"), ("literature_epmc_mt4", "Europe PMC articles mentioning the Mt4.0 ID(s)"),
    ("mt4_gene_ids", "Mt4.0v2 gene(s)"), ("evidence_basis", "Naming rule that produced the description"),
    ("review_status", "Expert review status (v5 review for transferred labels; v6 review for recomputed / sampled genes)"),
    ("review_rationale", "Reviewer's justification"), ("review_verification", "How the v6 review decision was checked"),
    ("pipeline_gene_class", "Class before the v6 review"), ("pipeline_description", "Description before the v6 review"),
    ("chr", "Chromosome (A17 T2T v6.0)"), ("start", "Gene start"), ("end", "Gene end"), ("strand", "Strand"),
]
cols = [c for c, _ in DOC if c in d.columns]
d = d[cols]
tsv = os.path.join(RES, "MtA17_T2T_v6.0_gene_descriptions.tsv")
d.to_csv(tsv, sep="\t", index=False)
with open(tsv, "rb") as fi, gzip.open(tsv + ".gz", "wb", compresslevel=9) as fo:
    shutil.copyfileobj(fi, fo)
os.remove(tsv)

# ---------------------------------------------------------------- TFs
v5tf = set(v5[v5.dna_binding_tf == "yes"].gene_id)
d["_v5tf"] = d.v5_gene_ids.apply(lambda s: any(g in v5tf for g in s.split(";") if g))
tfs = d[(d.dna_binding_tf == "yes") | (d.dapseq_recommendation != "") | d._v5tf].copy()
tf_cols = ["gene_id", "corrected_description", "gene_class", "dna_binding_tf", "tf_family", "dapseq_recommendation", "tf_dapseq_caveat",
           "label_source", "model_source", "model_note", "relation_to_v5", "v5_gene_ids", "v5_description", "v5_inrae_description",
           "review_status", "review_rationale", "best_swissprot", "best_arabidopsis", "ncbi_refseq", "pfam_architecture",
           "gene_model_flag", "curated_name", "eviann_gene_id", "braker_gene_ids", "transcript_evidence", "chr", "start", "end", "strand"]
tfs = tfs.sort_values(["dna_binding_tf", "tf_family", "gene_id"], ascending=[False, True, True])[tf_cols]
tfs.to_csv(os.path.join(RES, "transcription_factors.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------- v5 -> v6
unmapped = {x.strip().replace("gene:", "").replace("MtrunA17", "MtrunA17_", 1) for x in open(UNMAPPED) if x.strip()}
where = collections.defaultdict(list)
for r in d.itertuples():
    for g in r.v5_gene_ids.split(";"):
        if g:
            where[g].append(r)
m = []
for r in v5.itertuples():
    hits = where.get(r.gene_id, [])
    if not hits:
        status = ("organelle gene (v6 has no organelle sequences)" if r.chr.endswith(("CP", "MT")) else
                  "not placed on v6 (Liftoff)" if r.gene_id in unmapped else
                  "no v6 model (r1.6-only, replaced in r1.9)" if r.release == "r1.6_only" else "no v6 model")
    else:
        best = sorted(hits, key=lambda x: (x.gene_class != "protein_coding", x.relation_to_v5 != "same"))[0]
        status = f"{best.relation_to_v5}; {best.gene_class}"
    m.append(dict(v5_gene_id=r.gene_id, v5_description=r.corrected_description, v5_biotype=r.biotype,
                  v6_gene_ids=";".join(x.gene_id for x in hits), v6_classes=";".join(x.gene_class for x in hits), status=status))
m = pd.DataFrame(m)
m.to_csv(os.path.join(RES, "v5_to_v6.tsv"), sep="\t", index=False)

KEEP = ["protein_coding", "lncRNA", "ncRNA"]
xcols = ["gene_id", "corrected_description", "gene_class", "class_reason", "coding_evidence", "confidence", "dna_binding_tf", "tf_family",
         "dapseq_recommendation", "label_source", "model_source", "model_note", "relation_to_v5", "v5_gene_ids", "v5_description",
         "v5_inrae_description", "eviann_gene_id", "braker_gene_ids", "transcript_evidence", "protein_length", "best_swissprot",
         "best_arabidopsis", "ncbi_refseq", "pfam_architecture", "miniprot_disablement_test", "gene_model_flag", "curated_name",
         "review_status", "review_rationale", "chr", "start", "end", "strand"]
xcols = [c for c in xcols if c in d.columns]
with pd.ExcelWriter(os.path.join(RES, "MtA17_T2T_v6.0_gene_descriptions.xlsx"), engine="openpyxl") as xw:
    pd.DataFrame(DOC, columns=["column", "meaning"]).to_excel(xw, sheet_name="README", index=False)
    d[xcols].to_excel(xw, sheet_name="All genes", index=False)
    d[d.gene_class == "protein_coding"][xcols].to_excel(xw, sheet_name="Protein-coding", index=False)
    tfs.to_excel(xw, sheet_name="Transcription factors", index=False)
    m.to_excel(xw, sheet_name="v5 to v6", index=False)
    for ws in xw.book.worksheets:
        ws.freeze_panes = "B2"
        for col in ws.columns:
            width = max(len(str(c.value or "")) for c in col[:200])
            ws.column_dimensions[col[0].column_letter].width = min(max(10, width + 2), 70)
        ws.auto_filter.ref = ws.dimensions

# ---------------------------------------------------------------- summary
pc = d[d.gene_class == "protein_coding"]
L = ["# A17 T2T v6.0 gene set: summary", "", f"Genes: {len(d)}; kept in the filtered GFF (protein-coding, lncRNA, ncRNA): "
     f"{int(d.gene_class.isin(KEEP).sum())}", "", "## Gene class", "", "| Class | Genes | of which EviAnn models |", "|---|---:|---:|"]
for k, v in d.gene_class.value_counts().items():
    L.append(f"| {k} | {v} | {int(((d.gene_class == k) & (d.model_source == 'EviAnn')).sum())} |")
ev = d[d.model_source == "EviAnn"]
L += ["", "## EviAnn genes by transcript evidence and class", ""]
ev_ = ev.assign(tx=ev.transcript_evidence.apply(lambda s: "with transcript evidence" if ("complete" in s or "transcript_only" in s or s == "") else "protein-only"))
ct = pd.crosstab(ev_.gene_class, ev_.tx)
L.append("| Class | " + " | ".join(ct.columns) + " |")
L.append("|---|" + "---:|" * len(ct.columns))
for idx, row in ct.iterrows():
    L.append(f"| {idx} | " + " | ".join(str(x) for x in row.values) + " |")
L += ["", "## Relation to v5 (protein-coding genes)", "", "| Relation | Genes |", "|---|---:|"]
for k, v in pc.relation_to_v5.value_counts().items():
    L.append(f"| {k} | {v} |")
L += ["", "## Label source (protein-coding genes)", "", "| Source | Genes |", "|---|---:|"]
for k, v in pc.label_source.str.replace(r" \(.*", "", regex=True).value_counts().items():
    L.append(f"| {k} | {v} |")
L += ["", "## Confidence (protein-coding genes)", "", "| Confidence | Genes |", "|---|---:|"]
for k, v in pc.confidence.value_counts().items():
    L.append(f"| {k} | {v} |")
L += ["", "## v5 genes on v6", "", "| Status | v5 genes |", "|---|---:|"]
for k, v in m[m.v5_biotype == "protein_coding"].status.value_counts().head(25).items():
    L.append(f"| {k} | {v} |")
L += ["", "## Transcription factors", "", f"- DNA-binding TFs (protein-coding): {int((pc.dna_binding_tf == 'yes').sum())}", "",
      "| DAP-seq recommendation | Genes |", "|---|---:|"]
for k, v in tfs.dapseq_recommendation.replace("", "(not a TF; overlaps a v5 TF)").str.replace(r"include with caveat: .*", "include with caveat", regex=True).value_counts().items():
    L.append(f"| {k} | {v} |")
open(os.path.join(RES, "summary.md"), "w").write("\n".join(L) + "\n")


print("\n".join(L[:30]))
