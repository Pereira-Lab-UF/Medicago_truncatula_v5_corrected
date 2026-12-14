"""Test E (TF part): precision/recall vs PlantTFDB Mtr list, recomputed with own code; pre- vs post-review; strict comparators.
Usage: e1_tf_benchmark.py <scripts> <S> <R>"""
import sys, re, collections
sys.path.insert(0, sys.argv[1])
import pandas as pd, ipr_lib
S, R = sys.argv[2], sys.argv[3]
F = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation"
fin = pd.read_csv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz", sep="\t", dtype=str,
                  usecols=["gene_id", "biotype", "dna_binding_tf", "tf_family", "original_description", "review_status", "verdict"]).fillna("")
fin = fin[fin.biotype == "protein_coding"].set_index("gene_id")
pre = pd.read_csv(S + "/work/integrated.tsv", sep="\t", dtype=str, usecols=["gene_id", "biotype", "dna_binding_tf", "tf_family"]).fillna("")
pre = pre[pre.biotype == "protein_coding"].set_index("gene_id")
mt4 = ipr_lib.load_mt4(S + "/src/inrae/20220812_CorrespondanceTables/JCVI-Mt4.0v2-gene.tsv")
ptdb = ipr_lib.load_planttfdb_mtr(S + "/src/planttfdb/Mtr_TF_list.txt.gz")
itak = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2] for l in open(F + "/sources/iTAK/MtrunA17r5.0-ANR-EGN-r1.9.iTAK.tf_classification.txt")}
ptfc = collections.defaultdict(set)
for l in open(F + "/sources/PlantTFcat/MtrunA17r5.0-ANR-EGN-r1.9.PlantTFcat.tf.txt"):
    f = l.rstrip("\n").split("\t")
    if f[0] != "family": ptfc[f[3]].add(f[1])
genes = set(fin.index)
mapped = {g for g in genes if mt4.get(g)}
ref_any = {g for g in mapped if any(m in ptdb for m, _, _ in mt4[g])}
best = {g: max(mt4[g], key=lambda x: x[1] + x[2])[0] for g in mapped}
ref_best = {g for g in mapped if best[g] in ptdb}
print(f"protein-coding genes {len(genes)}; with a Mt4.0v2 counterpart {len(mapped)}; PlantTFDB ref (any counterpart) {len(ref_any)}; (best counterpart) {len(ref_best)}")
pub = fin.original_description.str.lower()
sets = {
 "project final (dna_binding_tf=yes)": set(fin.index[fin.dna_binding_tf == "yes"]),
 "project pre-review (rules only)": set(pre.index[pre.dna_binding_tf == "yes"]),
 "published contains 'transcription factor' (project def.)": set(fin.index[pub.str.contains("transcription factor")]),
 "published 'transcription factor' excl. 'interactor and regulator'": set(fin.index[pub.str.contains("transcription factor") & ~pub.str.contains("interactor and regulator")]),
 "published plain TF, excl. interactor/chromatin/response-regulator/and-or": set(fin.index[pub.str.contains("transcription factor") & ~pub.str.contains("interactor and regulator|chromatin|response regulator|and/or")]),
 "PlantTFcat type contains 'transcription factor' (project def.)": {g for g in genes if any("transcription factor" in t for t in ptfc.get(g, ()))},
 "PlantTFcat type == 'transcription factor' exactly": {g for g in genes if "transcription factor" in ptfc.get(g, ())},
 "iTAK type TF": {g for g in genes if itak.get(g) == "TF"},
 "iTAK TF or TR": {g for g in genes if itak.get(g) in ("TF", "TR")},
}
def pr(s, ref):
    s = s & mapped; tp = len(s & ref)
    return len(s), tp, tp / len(s) if s else 0, tp / len(ref)
print(f"\n{'call set':75s} {'n':>5s} {'TP':>5s} {'prec':>6s} {'rec':>6s} | best-map: {'prec':>6s} {'rec':>6s}")
for k, s in sets.items():
    n, tp, p, r = pr(s, ref_any); n2, tp2, p2, r2 = pr(s, ref_best)
    print(f"{k:75s} {n:5d} {tp:5d} {p:6.1%} {r:6.1%} | {p2:6.1%} {r2:6.1%}")
# review effect
f, p0 = sets["project final (dna_binding_tf=yes)"], sets["project pre-review (rules only)"]
gained, lost = (f - p0) & mapped, (p0 - f) & mapped
print(f"\nreview changes among mapped genes: TF calls added {len(gained)} (in PlantTFDB: {len(gained & ref_any)}), removed {len(lost)} (in PlantTFDB: {len(lost & ref_any)})")
# Family agreement
fam_ok = sum(1 for g in (f & ref_any) if fin.loc[g, "tf_family"] in {ptdb[m] for m, _, _ in mt4[g] if m in ptdb})
print(f"family agreement final: {fam_ok}/{len(f & ref_any)}")
# reviewed vs auto-confirmed vs automatic among final TF calls
rs = fin.loc[list(f & mapped), "review_status"].str.replace(r":.*", "", regex=True)
print("\nreview status of final TF calls (mapped):", rs.value_counts().to_dict())
for st in sorted(set(rs)):
    sub = set(rs.index[rs == st])
    print(f"   {st:45s} n={len(sub):5d} precision={len(sub & ref_any)/len(sub):.1%}")
# FN breakdown: PlantTFDB TFs called non-TF by the project
fn = (ref_any - f) & mapped
fin2 = fin.loc[list(fn)]
print(f"\nPlantTFDB-listed (any map) but project non-TF: {len(fn)}; verdicts:", fin2.verdict.value_counts().to_dict())
pd.Series(sorted(fn)).to_csv(S + "/audit/audit-tf/out/fn_planttfdb_not_project.txt", index=False, header=False)
fp = (f - ref_any) & mapped
pd.Series(sorted(fp)).to_csv(S + "/audit/audit-tf/out/fp_project_not_planttfdb.txt", index=False, header=False)
print(f"project TF but not in PlantTFDB (mapped): {len(fp)}; unmapped project TF calls: {len(f - mapped)}")
