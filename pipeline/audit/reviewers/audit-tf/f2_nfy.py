"""NF-Y subunits: project calls vs PlantTFDB (Mt4 map) vs curated LeGOO names. Usage: f2_nfy.py <scripts> <S> <R>"""
import sys, collections
sys.path.insert(0, sys.argv[1])
import pandas as pd, ipr_lib
S, R = sys.argv[2:4]
cols = ["gene_id", "biotype", "dna_binding_tf", "tf_family", "curated_name", "tf_rule_notes", "verdict", "original_description", "corrected_description"]
fin = pd.read_csv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz", sep="\t", dtype=str, usecols=cols).fillna("")
fin = fin[fin.biotype == "protein_coding"].set_index("gene_id")
tf = pd.read_csv(R + "/results/transcription_factors.tsv", sep="\t", dtype=str).fillna("").set_index("gene_id")
ptdb = ipr_lib.load_planttfdb_mtr(S + "/src/planttfdb/Mtr_TF_list.txt.gz")
mt4 = ipr_lib.load_mt4(S + "/src/inrae/20220812_CorrespondanceTables/JCVI-Mt4.0v2-gene.tsv")
for sub in ["NF-YA", "NF-YB", "NF-YC"]:
    ptd = {g for g in fin.index if any(ptdb.get(m) == sub for m, _, _ in mt4.get(g, []))}
    proj = set(fin.index[fin.tf_family == sub])
    cur = set(fin.index[fin.curated_name.str.contains(sub.replace("-", "-"), regex=False)])
    print(f"{sub}: PlantTFDB-mapped {len(ptd)}; project calls {len(proj)}; both {len(ptd & proj)}; curated name '{sub}' {len(cur)}; curated & project-TF {len(cur & proj)}")
    for g in sorted(cur - proj):
        r = fin.loc[g]
        print(f"     curated {r.curated_name:12s} {g} TF={r.dna_binding_tf} in_TF_table={g in tf.index} PlantTFDB={sorted({ptdb[m] for m, _, _ in mt4.get(g, []) if m in ptdb})} | {r.tf_rule_notes[:90]} | {r.corrected_description[:60]}")
