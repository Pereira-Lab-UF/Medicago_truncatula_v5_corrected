#!/usr/bin/env python3
"""One table of the gene-level problems the audit found in MtrunA17r5.0c release 1 (2026-10-22).

It joins the reviewers' per-gene outputs; nothing is recomputed here. One row per gene and flag.
Usage: build_gene_flags.py <audit_dir> <v5c gene table .tsv.gz> <out.tsv>
  <audit_dir> holds the reviewers' directories (audit-merge/out, audit-class/out, audit-code/out).
"""
import collections, csv, gzip, re, sys
A, GT, OUT = sys.argv[1:4]
def rd(p): return list(csv.DictReader(open(p), delimiter="\t"))
gt = {r["gene_id"]: r for r in csv.DictReader(gzip.open(GT, "rt"), delimiter="\t")}
rows = []
def add(g, flag, detail, src): rows.append((g, flag, detail, src))
# ---- merges
fm = rd(f"{A}/audit-merge/out/false_merges.tsv")
for r in fm:
    flag = "merge_false" if r["verdict"] == "FALSE" else "merge_not_a_split"
    add(r["merge_id"], flag, f"pieces {r['pieces']} ({r['piece_aa']} aa) -> {r['merged_aa']} aa; {r['reason']}", "audit-merge")
bad = {r["merge_id"] for r in fm}
for r in rd(f"{A}/audit-merge/out/merge_evidence_final.tsv"):
    if r["merge_id"] in bad: continue
    add(r["merge_id"], "merge_evidence_tier", f"{r['category']}; pieces {r['pieces']}", "audit-merge")
for r in rd(f"{A}/audit-merge/out/f2_name_crossover.tsv"):
    add(r["gene_id"], "merge_name_crossover", f"published name of this ID: {r['r19_own_curated_name'] or '(none)'}; v5c name: {r['v5c_curated_name']} (from {r['name_from_piece']})", "audit-merge")
for r in rd(f"{A}/audit-merge/out/f1_curated_merged_away.tsv"):
    if r["curated_name"]:
        add(r["merged_away"], "curated_gene_merged_away", f"{r['curated_name']} merged into {r['merged_into']} ({r['audit_category']})", "audit-merge")
# ---- classes
b = {r["gene_id"]: r for r in rd(f"{A}/audit-class/out/B_ncbi_per_gene.tsv")}
d = {r["gene_id"]: r for r in rd(f"{A}/audit-class/out/D_legume_per_gene.tsv")}
RECL = ("unsupported_orf", "pseudogene", "gene_fragment", "transposable_element", "lncRNA_candidate", "lncRNA")
TEWORD = re.compile(r"transpos|retro|gag|polyprotein|reverse transcriptase|integrase|ribonuclease h\b|helitron|mutator|harbinger", re.I)
for g, r in b.items():
    if r["fate"] not in RECL: continue
    ev = []
    if float(r["ncbi_inframe"] or 0) >= 0.5 and r["ncbi_lowq"] != "True":
        ev.append(f"NCBI RefSeq models an intact protein in the same frame ({r['ncbi_prot']}, {r['ncbi_product']})")
    if int(d[g]["n_species_full"] or 0) >= 2:
        ev.append(f"full-length homolog in {d[g]['n_species_full']} of 3 other legumes (best {d[g]['best_sid']}, {d[g]['best_pid']} % identity)")
    if ev: add(g, "class_has_independent_coding_evidence", f"v5c class {r['fate']}; " + "; ".join(ev), "audit-class")
    if r["fate"] == "transposable_element" and r["ncbi_cat"] in ("NCBI coding (identical, named)", "NCBI coding (same-frame, named)") and not TEWORD.search(re.sub(r"polyprotein of EF-Ts|telomerase reverse transcriptase", "", r["ncbi_product"])):
        add(g, "te_class_but_non_transposon_refseq_name", r["ncbi_product"], "audit-class")
for r in rd(f"{A}/audit-class/out/F_utr_rule_simulation.tsv"):
    if r["would_be"] != r["cls"]:
        add(r["gene_id"], "class_changes_if_inrae_transcript_evidence_counts", f"{r['cls']} -> {r['would_be']} ({r['why']})", "audit-class")
for r in rd(f"{A}/audit-class/out/E3_curator_created.tsv"):
    if r["in_r19"] == "True" and r["v5c_class"] not in ("protein_coding", ""):
        add(r["gene_id"], "inrae_curator_created_model_reclassified", f"{r['v5c_class']}; curator note: {r['note'] or '-'}; product: {r['product'] or '-'}", "audit-class, audit-facts")
for r in rd(f"{A}/audit-class/out/E1_ath_only_in_reclassified.tsv"):
    add(r["best_r19"], "only_medicago_hit_of_an_arabidopsis_gene_reclassified", f"{r['ath_gene']} {r['ath_desc']} ({r['pid']} % identity); v5c class {r['r19_class']}", "audit-class")
for g in ("MtrunA17_CPg0492751", "MtrunA17_CPg0492861", "MtrunA17_MTg0490531", "MtrunA17_MTg0491411", "MtrunA17_MTg0491441", "MtrunA17_MTg0491811", "MtrunA17_MTg0491871", "MtrunA17_MTg0491961"):
    add(g, "organelle_gene_classified_through_a_nuclear_copy", f"v5c class {gt[g]['gene_class']}", "audit-class")
for g in ("MtrunA17_Chr4g0054661", "MtrunA17_Chr1g0206521", "MtrunA17_Chr1g0196571", "MtrunA17_Chr1g0204141", "MtrunA17_Chr4g0068681", "MtrunA17_Chr5g0429211"):
    add(g, "pseudogene_call_used_the_gene_itself_as_template", "ORF intact on v5c", "audit-class")
for g, why in (("MtrunA17_Chr5g0410461", "template is NCBI's intact model of the same locus"), ("MtrunA17_Chr8g0354561", "tested against a diverged paralogue (CYP72A63); NCBI models an intact protein"), ("MtrunA17_Chr5g0412921", "NCBI models a longer intact ABCC protein")):
    add(g, "pseudogene_call_doubtful", why, "audit-class")
# ---- models broken by the corrections and made pseudogenes although evidence says the gene is intact
for g, why in (("MtrunA17_Chr3g0108441", "rpoC1-like chloroplast-derived copy; v6 counterpart protein-coding"), ("MtrunA17_Chr4g0017131", "uL14c chloroplast-derived copy; v6 counterpart protein-coding"),
               ("MtrunA17_Chr7g0222011", "RuBisCO fragment; v6 counterpart protein-coding"), ("MtrunA17_Chr4g0065621", "HIPP; v6 counterpart protein-coding"),
               ("MtrunA17_Chr7g0237071", "terpene synthase; v6 counterpart protein-coding"), ("MtrunA17_Chr7g0237061", "second terpene-synthase piece; RefSeq inserts the base at the same site"),
               ("MtrunA17_Chr4g0077051", "DExH7-like helicase (with Chr4g0077061); expressed; RefSeq models one intact gene with the base inserted"), ("MtrunA17_Chr4g0077061", "DExH7-like helicase (with Chr4g0077051)"),
               ("MtrunA17_Chr3g0118751", "UGT85K5-like; expressed; homolog coverage 0.99; RefSeq inserts the base"), ("MtrunA17_Chr4g0069231", "PPR protein; homolog coverage 0.93; expressed"),
               ("MtrunA17_Chr7g0243991", "curated MtNCR327"), ("MtrunA17_Chr8g0369351", "curated MtCMT2 (N-terminal piece; the full gene is the neighbour Chr8g0369361)")):
    add(g, "broken_by_correction_made_pseudogene_but_gene_probably_intact", why, "audit-merge, report section 4.6")
# ---- splice sites
for r in rd(f"{A}/audit-code/out/c03_splice_changed.tsv"):
    g = r["transcript"].replace("mRNA:", "").replace("MtrunA17", "MtrunA17_", 1)
    add(g, "splice_site_broken_by_placement_of_a_correction", f"intron {r['seq']}:{r['intron_start_v5c']}-{r['intron_end_v5c']} {r['v5_donor_acceptor']} -> {r['v5c_donor_acceptor']}; v5c class {gt.get(g, {}).get('gene_class', '?')}", "audit-code")
# ---- transcription factors
for g, n in (("MtrunA17_Chr1g0191681", "MtNF-YC1"), ("MtrunA17_Chr7g0272991", "MtNF-YC2"), ("MtrunA17_Chr3g0132191", "MtNF-YC3"), ("MtrunA17_Chr2g0310741", "MtNF-YC4")):
    add(g, "tf_false_negative", f"{n} called non-TF by the histone-versus-CBF/NF-Y rule at a margin of 0-3 bits", "audit-tf")
for g in ("MtrunA17_Chr1g0205001", "MtrunA17_Chr4g0010001", "MtrunA17_Chr6g0472261", "MtrunA17_Chr6g0488421", "MtrunA17_Chr7g0260281", "MtrunA17_Chr7g0262671", "MtrunA17_Chr7g0262681", "MtrunA17_Chr8g0376351"):
    add(g, "tf_gene_with_truncated_model_wrong_dapseq_advice", "truncated model of a TF gene: should read 'clone from the full-length model', not 'exclude'", "audit-tf")
# ---- missing CDS
add("MtrunA17_Chr4g0018031", "locus_named_MtNCR211_has_no_cds", "exons 1-2 of the transcript-supported model hold an intact 58-aa NCR ORF (signal peptide + 4 cysteines; v5 Chr4:13,134,372-13,134,634, one 86-nt intron); annotated ncRNA in r1.9 and v5c; to confirm against the published NCR211/DNF4 peptide", "audit-class, coordinator")
add("MtrunA17_Chr4g0018034", "inrae_curator_created_model_reclassified", "86-aa ORF created by the curator at the MtNCR211 locus, called unsupported_orf in v5c", "audit-class")
seen = set(); uniq = []
for x in rows:
    if x not in seen: seen.add(x); uniq.append(x)
with open(OUT, "w") as fo:
    fo.write("gene_id\tflag\tdetail\tfound_by\tv5c_gene_class\tv5c_change\tcurated_name\n")
    for g, f, det, src in sorted(uniq, key=lambda x: (x[1], x[0])):
        t = gt.get(g, {})
        fo.write("\t".join([g, f, det, src, t.get("gene_class", "not a v5c gene ID (merged away or removed)"), t.get("change", ""), t.get("curated_name", "")]) + "\n")
c = collections.Counter(x[1] for x in uniq)
for k, v in sorted(c.items()): print(f"{v:6d}  {k}")
print("genes with at least one flag other than merge_evidence_tier:", len({x[0] for x in uniq if x[1] != "merge_evidence_tier"}))
