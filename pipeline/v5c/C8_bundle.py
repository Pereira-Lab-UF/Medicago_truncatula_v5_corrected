#!/usr/bin/env python3
"""v5c step 8 (release 2): assemble the bundle (<name>_bundle).

Usage: C8_bundle.py <config.tsv>   (key<TAB>path lines; see run_v5c.sh)

genome/      corrected genome, chromosome sizes, chain files (published v5 <-> corrected, release 1 -> release 2), masked contigs
annotation/  GFF3 + all / counting / scRNA GTFs on the corrected genome; original_v5_coordinates/ the same annotation on
             the published genome
sequences/   transcripts (counting GTF), CDS and proteins (protein-coding genes), one protein per gene
tables/      per-gene annotation, full gene table (tsv + xlsx), tx2gene, gene-to-GO, TFs, ID maps (r1.9 and release 1), v5 -> v6 map
evidence/    the full record behind every change: all v5/v6 differences with their evidence and decision, the corrections
             VCF (v5 coordinates; bgzip + tabix), the read test, one table per issue type, every assembly decision
             (accepted and rejected), validation results
"""
import collections
import csv
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys

import pandas as pd

csv.field_size_limit(10 ** 9)
CFG = dict(l.rstrip("\n").split("\t", 1) for l in open(sys.argv[1]) if l.strip() and not l.startswith("#"))
HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.join(HERE, "..")
PREFIX = CFG.get("name", "MtrunA17r5.0c2")
NAME = PREFIX + "_bundle"
V5N = "MtrunA17r5.0"
B = os.path.join(CFG["out_dir"], NAME)
TMP = os.path.join(CFG["out_dir"], "tmp_v5c")
for d in ("genome", "annotation/original_v5_coordinates", "sequences", "tables", "evidence"):
    os.makedirs(os.path.join(B, d), exist_ok=True)
os.makedirs(TMP, exist_ok=True)
SC = {"protein_coding", "ncRNA", "lncRNA", "lncRNA_candidate", "pseudogene", "gene_fragment", "unsupported_orf",
      "transposable_element"}  # everything but tRNA / rRNA / miRNA precursors


def run(*cmd):
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def gz(src, dst, level=6):
    with open(src, "rb") as fi, gzip.open(dst, "wb", compresslevel=level) as fo:
        shutil.copyfileobj(fi, fo)


def attr(col9, key):
    m = re.search(key + r' "([^"]*)"', col9)
    return m.group(1) if m else ""


# ---------------------------------------------------------------- genome
G = os.path.join(B, "genome")
if not os.path.exists(os.path.join(G, f"{PREFIX}.genome.fa.gz")):
    gz(CFG["genome"], os.path.join(G, f"{PREFIX}.genome.fa.gz"))
sizes = []
name = None
for line in open(CFG["genome"]):
    if line.startswith(">"):
        name = line[1:].split()[0]
        sizes.append([name, 0])
    else:
        sizes[-1][1] += len(line.strip())
with open(os.path.join(G, f"{PREFIX}.genome.chrom.sizes"), "w") as fo:
    fo.writelines(f"{n}\t{l}\n" for n, l in sizes)
gz(CFG["chain_fw"], os.path.join(G, f"{V5N}_to_{PREFIX}.chain.gz"))
gz(CFG["chain_bw"], os.path.join(G, f"{PREFIX}_to_{V5N}.chain.gz"))
if CFG.get("chain_r1") and os.path.exists(CFG["chain_r1"]):
    gz(CFG["chain_r1"], os.path.join(G, f"MtrunA17r5.0c_release1_to_{PREFIX}.chain.gz"))
shutil.copyfile(CFG["masked_bed"], os.path.join(G, "masked_redundant_contigs.bed"))
if CFG.get("genome_summary"):
    shutil.copyfile(CFG["genome_summary"], os.path.join(G, "per_sequence_lengths.tsv"))


# ---------------------------------------------------------------- annotation
def gtfs(gff, prefix, outdir):
    """all / counting / scRNA GTFs from a GFF3; returns (gene->biotype, tx->gene, counting genes, scRNA genes)."""
    g_all, g_cnt, g_sc = (os.path.join(outdir, f"{prefix}.{k}.gtf.gz") for k in ("all", "counting", "scRNA"))
    excl = os.path.join(outdir, "counting_gtf_excluded.tsv")
    run(sys.executable, os.path.join(PIPE, "gff_to_gtf.py"), gff, g_all)
    run(sys.executable, os.path.join(PIPE, "gtf_resolve_overlaps.py"), g_all, g_cnt, excl)
    bt, txg, cnt, scg = {}, {}, set(), set()
    for line in gzip.open(g_all, "rt"):
        if not line.startswith("#") and "\ttranscript\t" in line:
            g = attr(line, "gene_id")
            txg[attr(line, "transcript_id")] = g
            bt[g] = attr(line, "gene_biotype")
    with gzip.open(g_sc, "wt", compresslevel=9) as fs:
        for line in gzip.open(g_cnt, "rt"):
            if line.startswith("#"):
                fs.write(line.replace("overlaps resolved", "overlaps resolved, tRNA/rRNA/miRNA precursors removed,"))
                continue
            g = attr(line, "gene_id")
            cnt.add(g)
            if attr(line, "gene_biotype") in SC:
                fs.write(line)
                scg.add(g)
    return bt, txg, cnt, scg, g_all, g_cnt, excl


A = os.path.join(B, "annotation")
gz(CFG["gff"], os.path.join(A, f"{PREFIX}.gff3.gz"))
bt, tx_gene, in_cnt, in_sc, gtf_all, gtf_cnt, excl = gtfs(CFG["gff"], PREFIX, A)
AO = os.path.join(A, "original_v5_coordinates")
gz(CFG["gff_orig"], os.path.join(AO, f"{PREFIX}_on_{V5N}.gff3.gz"))
gtfs(CFG["gff_orig"], f"{PREFIX}_on_{V5N}", AO)
os.remove(os.path.join(AO, f"{PREFIX}_on_{V5N}.all.gtf.gz"))

# ---------------------------------------------------------------- sequences
with open(os.path.join(TMP, "counting.gtf"), "w") as fc, open(os.path.join(TMP, "coding.gtf"), "w") as fp:
    for line in gzip.open(gtf_cnt, "rt"):
        if line.startswith("#"):
            continue
        fc.write(line)
        if attr(line, "gene_biotype") == "protein_coding":
            fp.write(line)
run(CFG["gffread"], os.path.join(TMP, "counting.gtf"), "-g", CFG["genome"], "-w", os.path.join(TMP, "tx.fa"))
run(CFG["gffread"], os.path.join(TMP, "coding.gtf"), "-g", CFG["genome"], "-x", os.path.join(TMP, "cds.fa"), "-y", os.path.join(TMP, "prot.fa"))


def read_fa(path):
    seqs, nm = {}, None
    for line in open(path):
        if line.startswith(">"):
            nm = line[1:].split()[0]
            seqs[nm] = []
        else:
            seqs[nm].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def write_fa(path, seqs):
    with gzip.open(path, "wt", compresslevel=9) as fo:
        for k, s in seqs.items():
            fo.write(f">{k} gene={tx_gene.get(k, '')}\n")
            for i in range(0, len(s), 60):
                fo.write(s[i:i + 60] + "\n")


tx, cds, prot = (read_fa(os.path.join(TMP, x)) for x in ("tx.fa", "cds.fa", "prot.fa"))
prot = {k: re.sub(r"[.*]$", "", v) for k, v in prot.items()}
internal = [k for k, v in prot.items() if "." in v or "*" in v]
genes = pd.read_csv(CFG["genes"], sep="\t", dtype=str, keep_default_na=False)
primary = {r.gene_id: r.representative_transcript for r in genes.itertuples() if r.representative_transcript in prot}
Q = os.path.join(B, "sequences")
write_fa(os.path.join(Q, f"{PREFIX}.transcripts.fa.gz"), tx)
write_fa(os.path.join(Q, f"{PREFIX}.cds.fa.gz"), cds)
write_fa(os.path.join(Q, f"{PREFIX}.proteins.faa.gz"), prot)
write_fa(os.path.join(Q, f"{PREFIX}.proteins.primary.faa.gz"), {t: prot[t] for t in sorted(primary.values())})

# ---------------------------------------------------------------- tables
T = os.path.join(B, "tables")
with open(os.path.join(T, "tx2gene.tsv"), "w") as fo:
    fo.write("transcript_id\tgene_id\n")
    fo.writelines(f"{t}\t{g}\n" for t, g in tx_gene.items())
go = {r.gene_id: r.go_ids.split(",") for r in genes.itertuples() if r.go_ids}
with open(os.path.join(T, "gene2go.tsv"), "w") as fo, open(os.path.join(T, "gene2go.topgo.txt"), "w") as ft:
    fo.write("gene_id\tgo_id\n")
    for g in sorted(go):
        fo.writelines(f"{g}\t{t}\n" for t in sorted(go[g]))
        ft.write(f"{g}\t{', '.join(sorted(go[g]))}\n")
excl_reason = {r["gene_id"]: r["reason"] + (f" ({r['kept_overlapping_gene']})" if r["kept_overlapping_gene"] else "")
               for r in csv.DictReader(open(excl), delimiter="\t")}


def ath(s):
    m = re.match(r"(AT[1-5CM]G\d{5})(?: \(([^)]*)\))?", s or "")
    return (m.group(1), m.group(2) or "") if m else ("", "")


simple = []
for r in genes.itertuples():
    a, sym = ath(r.best_arabidopsis)
    simple.append(dict(gene_id=r.gene_id, gene_name=r.gene_name, gene_biotype=bt.get(r.gene_id, r.gene_class), gene_class=r.gene_class,
                       change=r.change, description=r.description, confidence=r.confidence, chr=r.chr, start=r.start, end=r.end,
                       strand=r.strand, n_transcripts=r.n_transcripts, primary_transcript=primary.get(r.gene_id, ""),
                       protein_length=len(prot[primary[r.gene_id]]) if r.gene_id in primary else "",
                       dna_binding_tf=r.dna_binding_tf, tf_family=r.tf_family,
                       in_counting_gtf="yes" if r.gene_id in in_cnt else "no: " + excl_reason.get(r.gene_id, "not in GTF"),
                       in_scRNA_gtf="yes" if r.gene_id in in_sc else "no", arabidopsis_best_hit=a, arabidopsis_symbol=sym,
                       n_go_terms=len(go.get(r.gene_id, [])), merged_from=r.merged_from, v6_gene_ids=r.v6_gene_ids,
                       mt4_gene_ids=r.mt4_gene_ids, ensembl_gene_id=r.ensembl_gene_id, genbank_protein=r.genbank_protein))
pd.DataFrame(simple).to_csv(os.path.join(T, "gene_annotation.tsv.gz"), sep="\t", index=False)
genes.to_csv(os.path.join(T, f"{PREFIX}_gene_table.tsv.gz"), sep="\t", index=False)
with pd.ExcelWriter(os.path.join(T, f"{PREFIX}_gene_table.xlsx")) as xw:
    genes.to_excel(xw, sheet_name="All genes", index=False)
    genes[genes.change != "unchanged"].to_excel(xw, sheet_name="Changed genes", index=False)
    genes[(genes.dna_binding_tf == "yes") | (genes.dapseq_recommendation != "")].to_excel(xw, sheet_name="Transcription factors", index=False)
tf = genes[(genes.dna_binding_tf == "yes") | (genes.dapseq_recommendation != "")]
tf[["gene_id", "gene_name", "description", "gene_class", "dna_binding_tf", "tf_family", "dapseq_recommendation", "tf_dapseq_caveat",
    "change", "merged_from", "curated_name", "best_arabidopsis", "pfam_architecture", "gene_model_flag", "v6_gene_ids",
    "chr", "start", "end", "strand"]].to_csv(os.path.join(T, "transcription_factors.tsv"), sep="\t", index=False)
shutil.copyfile(CFG["id_map"], os.path.join(T, f"id_map_r1.9_to_{PREFIX}.tsv"))
shutil.copyfile(CFG["v5_to_v6"], os.path.join(T, "v5_to_v6.tsv"))
if CFG.get("release1_genes") and os.path.exists(CFG["release1_genes"]):
    # what became of every gene of release 1 (MtrunA17r5.0c of 2026-10-22)
    r1 = pd.read_csv(CFG["release1_genes"], sep="\t", dtype=str, keep_default_na=False)
    now = genes.set_index("gene_id")
    idm0 = pd.read_csv(CFG["id_map"], sep="\t", dtype=str, keep_default_na=False)
    into = dict(zip(idm0.r19_gene_id, idm0.v5c_gene_id))
    rows = []
    for r in r1.itertuples():
        if r.gene_id in now.index:
            n = now.loc[r.gene_id]
            diff = []
            if n.gene_class != r.gene_class:
                diff.append(f"class {r.gene_class} -> {n.gene_class}")
            if n.merged_from != r.merged_from:
                diff.append("merge undone" if r.merged_from and not n.merged_from else "merged in release 2" if n.merged_from and not r.merged_from else "merged pieces changed")
            if n.gene_source != r.gene_source and not any("merge" in x for x in diff):
                diff.append(f"model source {r.gene_source} -> {n.gene_source}")
            if n.description != r.description:
                diff.append("description changed")
            rows.append((r.gene_id, r.gene_id, "; ".join(diff) or "same gene, class and description"))
        else:
            tgt = into.get(r.gene_id, "")
            rows.append((r.gene_id, tgt, f"merged into {tgt}" if tgt else "not in release 2"))
    back = set(now.index) - set(r1.gene_id)
    with open(os.path.join(T, f"id_map_release1_to_{PREFIX}.tsv"), "w") as fo:
        fo.write("release1_gene_id\trelease2_gene_id\tchange\n")
        fo.writelines("\t".join(x) + "\n" for x in rows)
        for g in sorted(back):
            fo.write(f"\t{g}\tnot in release 1 ({now.loc[g].change or now.loc[g].gene_source})\n")

# ---------------------------------------------------------------- evidence (the record for every change)
E = os.path.join(B, "evidence")
gz(CFG["differences"], os.path.join(E, "v5_v6_differences_with_evidence_and_decisions.tsv.gz"))
shutil.copyfile(CFG["corrections_vcf_gz"], os.path.join(E, "corrections_v5_coordinates.vcf.gz"))      # bgzip (C3b)
shutil.copyfile(CFG["corrections_vcf_gz"] + ".tbi", os.path.join(E, "corrections_v5_coordinates.vcf.gz.tbi"))
if CFG.get("not_applied_vcf_gz") and os.path.exists(CFG["not_applied_vcf_gz"]):                       # C3d
    shutil.copyfile(CFG["not_applied_vcf_gz"], os.path.join(E, "differences_not_applied_v5_coordinates.vcf.gz"))
    shutil.copyfile(CFG["not_applied_vcf_gz"] + ".tbi", os.path.join(E, "differences_not_applied_v5_coordinates.vcf.gz.tbi"))
gz(CFG["edits"], os.path.join(E, "coordinate_changing_edits.tsv.gz"))
for k, dst in (("class_rule_support", "class_rule_support.tsv"), ("context_like_for_like", "insertion_deletion_direction_by_context.tsv"),
               ("read_evidence_summary", "read_test_summary.txt"), ("read_sets", "read_test_read_sets.tsv"),
               ("junction_counts", "read_test_chr4_chr8_junctions.tsv"), ("splice_check", "r1.9_introns_at_corrections.tsv"),
               ("validation_mapcheck", "validation_coordinate_map.tsv"), ("validation_probes", "validation_corrected_haplotypes.tsv"),
               ("realignment_veto", "corrections_withdrawn_by_realignment_check.tsv"),
               ("realignment_by_rule", "realignment_check_by_rule.tsv"), ("validation_structure", "validation_structure.tsv"),
               ("merge_review", "audit_of_release1_merges.tsv"), ("curator_models", "inrae_curator_models.tsv"),
               ("label_fixes", "label_corrections.tsv"), ("direction_by_copy", "direction_by_probe_copy_number.tsv"),
               ("long_read_rule_support", "long_read_rule_support.tsv"), ("hifi_controls", "long_read_test_control_repeats.tsv"),
               ("hifi_summary", "long_read_test_summary.txt"), ("hifi_files", "long_read_test_read_file.tsv"),
               ("hifi_genotype", "long_read_test_genotype_check.tsv"),
               ("hifi_genotype_junctions", "long_read_test_genotype_check_junction_probes.tsv"),
               ("merge_exclusions", "merges_excluded_by_the_review_of_release2.tsv"),
               ("ncbi_identity", "ncbi_sequence_identity.tsv"), ("ncbi_repairs", "ncbi_model_repairs.tsv"),
               ("ncbi_models", "ncbi_models_on_corrected_genome.tsv"), ("ncbi_split", "ncbi_split_genes.tsv"),
               ("ncbi_new", "ncbi_new_genes.tsv"), ("ncbi_classes", "ncbi_classes.tsv")):
    if CFG.get(k) and os.path.exists(CFG[k]):
        shutil.copyfile(CFG[k], os.path.join(E, dst))
for k, dst in (("read_evidence_clusters", "read_test_per_probe_cluster.tsv.gz"), ("independent_evidence", "r1.9_independent_evidence_per_gene.tsv.gz"),
               ("hifi_clusters", "long_read_test_per_probe_cluster.tsv.gz"), ("hifi_alleles", "long_read_test_alleles.tsv.gz"),
               ("mt4_alleles", "mt4_alleles_of_the_placed_copies.tsv.gz"),
               ("hifi_targets", "long_read_test_targets.tsv.gz")):
    if CFG.get(k) and os.path.exists(CFG[k]):
        if CFG[k].endswith(".gz"):
            shutil.copyfile(CFG[k], os.path.join(E, dst))
        else:
            gz(CFG[k], os.path.join(E, dst))
shutil.copyfile(CFG["corrections_summary"], os.path.join(E, "corrections_summary.tsv"))
shutil.copyfile(CFG["redundant_contigs"], os.path.join(E, "unplaced_contig_redundancy.tsv"))
gz(CFG["assembly_log"], os.path.join(E, "annotation_decisions.tsv.gz"))
chk = pd.read_csv(CFG["cds_check"], sep="\t", dtype=str, keep_default_na=False)
idm = pd.read_csv(CFG["id_map"], sep="\t", dtype=str, keep_default_na=False)
fate = dict(zip(idm.r19_gene_id, idm.fate))
v5id = dict(zip(idm.r19_gene_id, idm.v5c_gene_id))
c = chk[chk.status != "identical"].copy()
c["gene_id_now"] = c.gene_id.map(v5id)
c["fate"] = c.gene_id.map(fate)
c.rename(columns={"status": "cds_status_on_corrected_sequence"}).to_csv(os.path.join(E, "r1.9_cds_changed_by_corrections.tsv"), sep="\t", index=False)
mg = genes[genes.merged_from != ""]
mg[["gene_id", "merged_from", "merge_support", "change", "description", "merged_curated_names", "v6_gene_ids", "ncbi_refseq", "chr", "start",
    "end", "strand", "n_transcripts", "protein_length"]] \
    .to_csv(os.path.join(E, "split_genes_merged.tsv"), sep="\t", index=False)
rp = genes[genes.change.str.contains("model replaced")]
rp[["gene_id", "change", "gene_source", "description", "v6_gene_ids", "ncbi_refseq", "chr", "start", "end", "strand", "protein_length"]] \
    .to_csv(os.path.join(E, "models_replaced.tsv"), sep="\t", index=False)
rf = genes[genes.gene_source == "r1.9_cds_refit"]
rf[["gene_id", "gene_class", "change", "description", "gene_model_flag", "corrections_in_cds", "v6_gene_ids", "chr", "start", "end", "strand",
    "protein_length"]].to_csv(os.path.join(E, "models_cds_refitted.tsv"), sep="\t", index=False)
if CFG.get("refit_candidates") and os.path.exists(CFG["refit_candidates"]):
    shutil.copyfile(CFG["refit_candidates"], os.path.join(E, "models_cds_refit_candidates.tsv"))
orig_pos = {}
for line in gzip.open(os.path.join(AO, f"{PREFIX}_on_{V5N}.gff3.gz"), "rt"):
    f = line.split("\t")
    if len(f) > 8 and f[2] in ("gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"):
        gid = re.search(r"ID=([^;\n]+)", f[8]).group(1)
        orig_pos[gid] = (f[3], f[4])
ng = genes[genes.gene_source == "new_from_v6"].copy()
ng["start_original_v5"] = ng.gene_id.map(lambda g: orig_pos.get(g, ("", ""))[0])
ng["end_original_v5"] = ng.gene_id.map(lambda g: orig_pos.get(g, ("", ""))[1])
ng[["gene_id", "gene_class", "description", "v6_gene_ids", "confidence", "dna_binding_tf", "tf_family", "best_arabidopsis",
    "ncbi_refseq", "pfam_architecture", "chr", "start", "end", "strand", "start_original_v5", "end_original_v5", "n_transcripts",
    "protein_length"]].to_csv(os.path.join(E, "new_genes.tsv"), sep="\t", index=False)
ra = genes[genes.change.str.contains("ncRNA re-annotated")]
ra[["gene_id", "description", "v6_gene_ids", "chr", "start", "end", "strand", "protein_length"]] \
    .to_csv(os.path.join(E, "ncrna_reannotated_as_coding.tsv"), sep="\t", index=False)
rc_ = genes[(genes.r19_biotype == "protein_coding") & (genes.gene_class != "protein_coding")]
rc_[["gene_id", "gene_class", "description", "gene_model_flag", "transcript_evidence", "v6_gene_ids", "v6_classes", "confidence",
     "curated_name", "chr", "start", "end", "strand"]].to_csv(os.path.join(E, "r1.9_coding_genes_reclassified.tsv"), sep="\t", index=False)
kp = genes[(genes.r19_biotype == "protein_coding") & (genes.gene_class == "protein_coding") & (genes.gene_source == "r1.9")
           & genes.gene_model_flag.str.contains("v6 assessment|this project's assessment")]
kp[["gene_id", "description", "gene_model_flag", "independent_coding_evidence", "transcript_evidence", "inrae_curator_model", "v6_classes",
    "chr", "start", "end", "strand"]].to_csv(os.path.join(E, "r1.9_coding_genes_kept_against_the_v6_assessment.tsv"), sep="\t", index=False)
idm[~idm.fate.str.startswith(("unchanged",)) & (idm.v5c_gene_id != idm.r19_gene_id)] \
    .to_csv(os.path.join(E, "r1.9_genes_removed_or_merged.tsv"), sep="\t", index=False)
iso = genes[genes.change.str.contains("isoform")]
iso[["gene_id", "change", "n_transcripts", "chr", "start", "end", "strand"]].to_csv(os.path.join(E, "isoforms_added.tsv"), sep="\t", index=False)
for k, dst in (("validation_realignment", ""), ("validation_realignment_all_blocks", ""), ("validation_rnaseq", ""), ("validation_rnaseq_genes", ""), ("validation_backmap", ""), ("validation_rebuild", ""),
               ("rna_votes_nm0", "rnaseq_votes_exact_reads.tsv"), ("rna_votes_unique_probes", "rnaseq_votes_unique_probes.tsv")):
    if CFG.get(k) and os.path.exists(CFG[k]):
        shutil.copyfile(CFG[k], os.path.join(E, dst or os.path.basename(CFG[k])))
for k, dst in (("readme", "README.md"), ("issues_report", "ISSUES_REPORT.md"), ("audit_report", "AUDIT_REPORT.md"),
               ("ncbi_report", "NCBI_COMPARISON.md"), ("review_seq", "review/review_of_the_sequence_corrections.md"),
               ("review_annot", "review/review_of_the_annotation.md"), ("review_readme", "review/README.md")):
    if CFG.get(k) and os.path.exists(CFG[k]):
        os.makedirs(os.path.dirname(os.path.join(B, dst)), exist_ok=True)
        shutil.copyfile(CFG[k], os.path.join(B, dst))

# ---------------------------------------------------------------- checksums
shutil.rmtree(TMP)
with open(os.path.join(B, "md5sums.txt"), "w") as fo:
    for root, _, files in sorted(os.walk(B)):
        for fn in sorted(files):
            p = os.path.join(root, fn)
            if fn != "md5sums.txt":
                h = hashlib.md5()
                with open(p, "rb") as fi:
                    for chunk in iter(lambda: fi.read(1 << 20), b""):
                        h.update(chunk)
                fo.write(f"{h.hexdigest()}  {os.path.relpath(p, B)}\n")
cb = collections.Counter(bt[g] for g in in_cnt)
print(f"{NAME}: {len(bt)} genes in .all.gtf, {len(in_cnt)} in .counting.gtf {dict(cb)}, {len(in_sc)} in .scRNA.gtf; "
      f"{len(tx)} transcripts, {len(prot)} proteins ({len(primary)} primary, {len(internal)} with internal stops {internal[:5]}); "
      f"{len(go)} genes with GO")
