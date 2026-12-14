"""Test F: PlantTFDB TFs the table calls non-TF (FN) and project TF calls absent from PlantTFDB (FP), with raw domain evidence
and the table's own flags. Usage: f1_fn_fp.py <scripts> <S> <R>"""
import sys, collections
sys.path.insert(0, sys.argv[1])
import pandas as pd, ipr_lib
S, R = sys.argv[2:4]; A = S + "/audit/audit-tf"
tf = pd.read_csv(R + "/results/transcription_factors.tsv", sep="\t", dtype=str).fillna("").set_index("gene_id")
cols = ["gene_id", "biotype", "dna_binding_tf", "tf_family", "verdict", "original_description", "gene_model_flag", "protein_length", "mt4_gene_ids"]
fin = pd.read_csv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz", sep="\t", dtype=str, usecols=cols).fillna("").set_index("gene_id")
ptdb = ipr_lib.load_planttfdb_mtr(S + "/src/planttfdb/Mtr_TF_list.txt.gz")
mt4 = ipr_lib.load_mt4(S + "/src/inrae/20220812_CorrespondanceTables/JCVI-Mt4.0v2-gene.tsv")
fn = [l.strip() for l in open(A + "/out/fn_planttfdb_not_project.txt") if l.strip()]
fp = [l.strip() for l in open(A + "/out/fp_project_not_planttfdb.txt") if l.strip()]
ipr = ipr_lib.load_ipr(A + "/out/ipr87_compact.tsv.gz", set(fn) | set(fp))
print("transcription_factors.tsv rows:", len(tf)); print(tf.dapseq_recommendation.str.replace(r"\s*\(.*$|:.*$", "", regex=True).value_counts().to_string())
print("\n=== FN: PlantTFDB-listed, project dna_binding_tf=no:", len(fn))
c = collections.Counter(); rows = []
for g in fn:
    r = fin.loc[g]; pf = [h for h in sorted(ipr.get(g, []), key=lambda x: x["start"]) if h["db"] == "Pfam"]
    fam = sorted({ptdb[m] for m, _, _ in mt4.get(g, []) if m in ptdb})
    rec = tf.loc[g, "dapseq_recommendation"] if g in tf.index else "(not in TF table)"
    rows.append((g, "|".join(fam), r.protein_length, r.verdict[:45], rec[:55], "-".join(h["desc"][:25] for h in pf)[:90], r.gene_model_flag[:60], r.original_description[:50]))
    c[("in TF table" if g in tf.index else "NOT in TF table", "model flag" if r.gene_model_flag else "no model flag")] += 1
open(A + "/out/fn_table.tsv", "w").write("\n".join("\t".join(str(y) for y in x) for x in sorted(rows, key=lambda x: x[1])) + "\n")
print("FN by TF-table presence / gene_model_flag:", dict(c))
print("\n=== FP: project TF, not PlantTFDB (mapped):", len(fp))
c2 = collections.Counter(fin.loc[fp, "tf_family"]); print(c2.most_common())
