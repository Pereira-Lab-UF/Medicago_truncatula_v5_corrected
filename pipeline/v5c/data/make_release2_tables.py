#!/usr/bin/env python3
"""Evidence tables used by release 2 of the v5c build, made from the outputs of the audit (pipeline/audit/).

  r19_independent_evidence.tsv.gz  one row per r1.9 protein-coding gene: the NCBI RefSeq model at the locus (frame-aware),
                                   full-length homologs in soybean, chickpea and common bean, INRAE transcript evidence
                                   (UTRs in the r1.9 GFF3), expression in the stranded libraries of the MtExpress V3 atlas,
                                   and whether the gene lies antisense to an NCBI coding gene
                                   (reviewer audit-class: B_ncbi.py, D_legumes.py, F_utr.py, C_atlas.py, C_antisense.py)
  merge_review.tsv                 every split-gene merge of release 1 with the audit's evidence tier and verdict
                                   (reviewer audit-merge: merge_evidence_final.tsv, false_merges.tsv)
  refseq_split_candidates.tsv      groups of r1.9 genes that one RefSeq mRNA spans and that Mt4.0 has as one gene
                                   (reviewer audit-merge: d1_missed.tsv)
  inrae_curator_models.tsv         the gene models created by the INRAE curator in r1.8 and r1.9 (release notes)
  release1_new_gene_ids.tsv        v6 gene -> ID given to the new gene in release 1 (IDs are kept in release 2)
  label_fixes.tsv                  label corrections: NF-YC subunits missed by the histone-fold rule and TF genes with
                                   truncated models (reviewer audit-tf); descriptions revised in the expert review of the
                                   v6 gene set for genes whose v5 and v6 proteins are the same (backport candidates)
  manual_models.tsv                coding models entered by hand (the NCR ORF at the MtNCR211 locus; see docs/AUDIT_REPORT.md 4.10)
Usage: make_release2_tables.py <audit_dir> <release-1 gene table .tsv.gz> <out_dir> [<v5_backport_candidates.tsv>]
"""
import csv
import gzip
import sys

A, GT1, OUT = sys.argv[1:4]
BACK = sys.argv[4] if len(sys.argv) > 4 else None
csv.field_size_limit(10 ** 9)


def rd(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


b = {r["gene_id"]: r for r in rd(f"{A}/audit-class/out/B_ncbi_per_gene.tsv")}
d = {r["gene_id"]: r for r in rd(f"{A}/audit-class/out/D_legume_per_gene.tsv")}
u = {r["gene_id"]: r for r in rd(f"{A}/audit-class/out/F_utr_per_gene.tsv")}
a = {r["gene_id"]: r for r in rd(f"{A}/audit-class/out/C_atlas_per_gene.tsv")}
with gzip.open(f"{OUT}/r19_independent_evidence.tsv.gz", "wt") as fo:
    fo.write("gene_id\tr19_protein_aa\tncbi_category\tncbi_cds_in_frame_fraction\tncbi_low_quality\tncbi_protein\tncbi_product\t"
             "ncbi_protein_aa\tlegumes_with_full_length_homolog\tlegume_best_hit\tlegume_best_hit_is_transposon\t"
             "inrae_utr\tatlas_stranded_libraries_expressed\tatlas_expressed_own_strand\tantisense_to_ncbi_gene\n")
    for g in sorted(b):
        x, y, z, w = b[g], d[g], u[g], a[g]
        aa = (int(x["ncbi_cds_len"] or 0) // 3 - 1) if x["ncbi_cds_len"] not in ("", "0") else ""
        fo.write("\t".join(map(str, [g, x["aa"], x["ncbi_cat"], x["ncbi_inframe"], x["ncbi_lowq"], x["ncbi_prot"], x["ncbi_product"], aa,
                                    y["n_species_full"], y["best_sid"], y["te_named_hit"], z["utr"], w["n_expr_st"], w["expr_st"],
                                    w["antisense"]])) + "\n")
false = {r["merge_id"]: r for r in rd(f"{A}/audit-merge/out/false_merges.tsv")}
with open(f"{OUT}/merge_review.tsv", "w") as fo:
    fo.write("pieces\trelease1_gene_id\taudit_verdict\tmanual_verdict\tevidence_tier\tindependent_supports\treason\n")
    for r in rd(f"{A}/audit-merge/out/merge_evidence_final.tsv"):
        f = false.get(r["merge_id"], {})
        fo.write("\t".join([";".join(sorted(r["pieces"].split(";"))), r["merge_id"], f.get("verdict", ""), r["manual_verdict"],
                            r["category"], r["n_independent_support"], f.get("reason", "") or r["manual_reason"]]) + "\n")
with open(f"{OUT}/refseq_split_candidates.tsv", "w") as fo:
    fo.write("r19_genes\trefseq_proteins\trefseq_product\tmt4_gene\n")
    for r in rd(f"{A}/audit-merge/out/d1_missed.tsv"):
        if r["mt4_common"] == "True":       # one RefSeq mRNA spans the r1.9 genes and Mt4.0 has them as one gene too
            fo.write("\t".join([r["r19_genes"], r["refseq"], r["refseq_product"], r["mt4"].split(" | ")[0]]) + "\n")
with open(f"{OUT}/inrae_curator_models.tsv", "w") as fo:
    fo.write("gene_id\trelease\tcurator_product\tcurator_note\treplaced_models\n")
    for r in rd(f"{A}/audit-class/out/E3_curator_created.tsv"):
        if r["in_r19"] == "True":
            fo.write("\t".join([r["gene_id"], r["release"], r["product"], r["note"], r["replaced"]]) + "\n")
with open(f"{OUT}/release1_new_gene_ids.tsv", "w") as fo:
    fo.write("v6_gene_id\trelease1_gene_id\n")
    for r in csv.DictReader(gzip.open(GT1, "rt"), delimiter="\t"):
        if r["gene_source"] == "new_from_v6":
            fo.write(f"{r['v6_gene_ids']}\t{r['gene_id']}\n")

NFY = "binds CCAAT only as NF-YA/NF-YB/NF-YC heterotrimer; unlikely to work alone in DAP-seq"
with open(f"{OUT}/label_fixes.tsv", "w") as fo:
    fo.write("gene_id\tfield\tvalue\treason\n")
    why = "audit: NF-YC subunit (the histone-fold rule had rejected it at a margin of 0-3 bits)"
    for g in ("MtrunA17_Chr1g0191681", "MtrunA17_Chr7g0272991", "MtrunA17_Chr3g0132191", "MtrunA17_Chr2g0310741"):
        for f, v in (("dna_binding_tf", "yes"), ("tf_family", "NF-YC"), ("dapseq_recommendation", "include with caveat: " + NFY),
                     ("tf_dapseq_caveat", NFY)):
            fo.write(f"{g}\t{f}\t{v}\t{why}\n")
    why = "audit: truncated model of a TF gene"
    for g in ("MtrunA17_Chr1g0205001", "MtrunA17_Chr4g0010001", "MtrunA17_Chr6g0472261", "MtrunA17_Chr6g0488421",
              "MtrunA17_Chr7g0260281", "MtrunA17_Chr7g0262671", "MtrunA17_Chr7g0262681", "MtrunA17_Chr8g0376351"):
        fo.write(f"{g}\tdapseq_recommendation\tTF gene with incomplete v5 model: clone from the full-length model instead\t{why}\n")
    if BACK:
        why = "description revised in the expert review of the v6 gene set (same protein)"
        for r in rd(BACK):
            if r["decision"] == "revise" and r["v6_class"] == "protein_coding" and r["v5_tf"] == r["v6_tf"] \
                    and r["v6_reviewed_description"] and r["v6_reviewed_description"] != r["v5_description"]:
                fo.write(f"{r['v5_gene_id']}\tdescription\t{r['v6_reviewed_description']}\t{why}\n")
with open(f"{OUT}/manual_models.tsv", "w") as fo:
    fo.write("gene_id\tcds_v5\tprotein\tdescription\tchange\tflag\tnote\n")
    fo.write("\t".join([
        "MtrunA17_Chr4g0018031", "13134372-13134447,13134534-13134634",
        "MAEILKFVYNAILFVSLYLLVIYGDRECDTDTECQKKFPGVNAHHLWCDNGNCVSYPK",
        "Nodule-specific cysteine-rich peptide (MtNCR211)",
        "v5 ncRNA re-annotated as protein-coding (CDS added in this work)",
        "CDS added in this work: 58-aa NCR ORF (signal peptide, four cysteines) in exons 1-2 of the transcript-supported "
        "INRAE model; to be confirmed against the published NCR211 peptide (Kim et al. 2015, doi:10.1073/pnas.1500123112)",
        "The locus is named MtNCR211 by INRAE and annotated as ncRNA in r1.9, in RefSeq and in release 1. The ORF was found "
        "by the audit (reviewer audit-class) and verified on the v5 sequence."]) + "\n")
