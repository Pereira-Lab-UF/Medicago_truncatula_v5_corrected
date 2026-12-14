"""Gene tables vs GFF3 attributes; unchanged genes vs the v5 description table; gene_annotation.tsv.gz vs gene table/GTFs."""
import sys, collections, csv, gzip, re
sys.path.insert(0, "lib")
from agff import read_gff
csv.field_size_limit(10**9)
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
R = "/home/user/Medicago_truncatula_v5_fix_gene_description"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
gt = {r["gene_id"]: r for r in csv.DictReader(gzip.open(B + "/tables/MtrunA17r5.0c_gene_table.tsv.gz", "rt"), delimiter="\t")}
ga = {r["gene_id"]: r for r in csv.DictReader(gzip.open(B + "/tables/gene_annotation.tsv.gz", "rt"), delimiter="\t")}
v5 = {r["gene_id"]: r for r in csv.DictReader(gzip.open(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz", "rt"), delimiter="\t")}
fs = read_gff(B + "/annotation/MtrunA17r5.0c.gff3.gz")
G = {f.get("ID"): f for f in fs if f.type in ("gene", "ncRNA_gene", "pseudogene", "transposable_element_gene")}
ntx = collections.Counter(f.get("Parent") for f in fs if f.type in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"))
first_tx = {}
for f in fs:
    if f.type in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript") and f.get("Parent") not in first_tx:
        first_tx[f.get("Parent")] = f.get("ID")
print("gene table rows", len(gt), "gene_annotation rows", len(ga), "GFF3 genes", len(G), "same ID sets:", set(gt) == set(ga) == set(G))
# gene table vs GFF3 attributes
pairs = {"gene_name": "Name", "gene_class": "gene_class", "r19_biotype": "r19_biotype", "gene_source": "gene_source",
         "description": "description", "confidence": "confidence", "dna_binding_tf": "dna_binding_tf", "tf_family": "tf_family",
         "dapseq_recommendation": "dapseq_recommendation", "curated_name": "curated_name", "gene_model_flag": "gene_model_flag",
         "merged_from": "merged_from", "v6_gene_ids": "v6_gene_ids", "mt4_gene_ids": "mt4_gene_ids"}
mm = collections.Counter(); ex = collections.defaultdict(list)
for g, r in gt.items():
    f = G[g]
    for col, at in pairs.items():
        if r[col] != f.get(at):
            mm[col] += 1
            if len(ex[col]) < 2: ex[col].append((g, r[col][:60], f.get(at)[:60]))
    if (r["change"] if r["change"] != "unchanged" else "") != f.get("change"): mm["change"] += 1
    if (r["chr"], r["start"], r["end"], r["strand"]) != (f.seq, str(f.start), str(f.end), f.strand): mm["coords"] += 1
    if int(r["n_transcripts"]) != ntx[g]: mm["n_transcripts"] += 1
    if r["representative_transcript"] != first_tx[g]: mm["representative_transcript"] += 1
print("gene table vs GFF3 gene attributes, mismatching rows per column:", dict(mm), dict(ex))
# gene_annotation.tsv.gz vs gene table
cols = ["gene_name", "gene_class", "change", "description", "confidence", "chr", "start", "end", "strand", "n_transcripts",
        "dna_binding_tf", "tf_family", "merged_from", "v6_gene_ids", "mt4_gene_ids", "ensembl_gene_id", "genbank_protein"]
mm2 = collections.Counter(c for g, r in ga.items() for c in cols if r[c] != gt[g][c])
print("gene_annotation vs gene table:", dict(mm2))
gtf_bt = {}
for l in gzip.open(B + "/annotation/MtrunA17r5.0c.all.gtf.gz", "rt"):
    if "\tgene\t" in l: gtf_bt[l.split('gene_id "')[1].split('"')[0]] = l.split('gene_biotype "')[1].split('"')[0]
print("gene_annotation gene_biotype == all.gtf gene_biotype:", all(ga[g]["gene_biotype"] == gtf_bt[g] for g in ga))
print("in_counting_gtf values:", dict(collections.Counter(r["in_counting_gtf"].split(":")[0] for r in ga.values())),
      "in_scRNA:", dict(collections.Counter(r["in_scRNA_gtf"] for r in ga.values())))
pl = collections.Counter((gt[g]["gene_class"] == "protein_coding", ga[g]["protein_length"] == "", gt[g]["protein_length"] in ("", "0")) for g in ga)
print("(is pc, protein_length empty in gene_annotation, protein_length 0/empty in gene table):", dict(pl))
# unchanged genes: description / TF fields vs the v5 table
F = {"description": "corrected_description", "confidence": "confidence", "dna_binding_tf": "dna_binding_tf", "tf_family": "tf_family",
     "tf_dapseq_caveat": "tf_dapseq_caveat", "curated_name": "curated_name", "gene_model_flag": "gene_model_flag",
     "best_swissprot": "best_swissprot", "best_arabidopsis": "best_arabidopsis", "ncbi_refseq": "ncbi_refseq", "panther": "panther",
     "interpro_family": "interpro_family", "pfam_architecture": "pfam_architecture", "mt4_gene_ids": "mt4_gene_ids",
     "review_status": "review_status", "review_rationale": "review_rationale"}
unch = [g for g, r in gt.items() if r["change"] == "unchanged"]
mm3 = collections.Counter(); ex3 = collections.defaultdict(list)
for g in unch:
    for c, vc in F.items():
        a, b = gt[g][c], v5.get(g, {}).get(vc, "<missing>")
        if c == "gene_model_flag":
            if not a.startswith(b): mm3[c] += 1
            continue
        if a != b:
            mm3[c] += 1
            if len(ex3[c]) < 2: ex3[c].append((g, a[:50], b[:50]))
print("unchanged genes", len(unch), "fields differing from the v5 table:", dict(mm3), dict(ex3))
# DAP-seq column of unchanged genes vs v5 GFF3 attribute (C6 takes it from the GFF3)
