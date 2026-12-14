"""Compare blind judgements with the project's calls; Wilson 95% CIs; list disagreements.
Usage: c4_compare.py <A> <R>"""
import sys, math
import pandas as pd
A, R = sys.argv[1:3]
cols = ["gene_id", "dna_binding_tf", "tf_family", "verdict", "published_description_ok", "corrected_description", "review_rationale", "gene_model_flag", "tf_rule_notes"]
t = pd.read_csv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz", sep="\t", dtype=str, usecols=cols).fillna("").set_index("gene_id")
def wilson(k, n, z=1.96):
    if n == 0: return (0, 0)
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)
def report(name, k, n):
    lo, hi = wilson(k, n); print(f"{name}: agreement {k}/{n} = {k/n:.1%} (95% CI {lo:.1%}-{hi:.1%})")
out = []
# S1
s1 = pd.read_csv(A + "/judgements/S1_my_calls.tsv", sep="\t", dtype=str).set_index("gene_id")
ag = sum(1 for g, r in s1.iterrows() if (r.my_tf == "no") == (t.loc[g, "dna_binding_tf"] == "no"))
report("S1 (60 of the 1,383) 'not a DNA-binding TF'", ag, len(s1))
print("   my categories:", s1.my_category.value_counts().to_dict())
tr = (s1.my_category == "transcription-related").sum(); lo, hi = wilson(tr, len(s1)); print(f"   transcription-related (broad) {tr}/60 = {tr/60:.0%} (95% CI {lo:.0%}-{hi:.0%})")
bio = pd.read_csv(A + "/out/the_1383_biocat.tsv", sep="\t", dtype=str).set_index("gene_id")
s1b = s1.join(bio.biocat)
print(pd.crosstab(s1b.my_category, s1b.biocat).to_string())
# S2
s2 = pd.read_csv(A + "/judgements/S2_my_calls.tsv", sep="\t", dtype=str).set_index("gene_id")
ag = sum(1 for g, r in s2.iterrows() if r.my_tf == "yes" and t.loc[g, "dna_binding_tf"] == "yes")
report("S2 (40 TF-labelled, project TF) TF status", ag, len(s2))
fam_ag = [(g, r.my_family, t.loc[g, "tf_family"]) for g, r in s2.iterrows() if r.my_tf == "yes"]
fa = sum(1 for g, m, p in fam_ag if p in m.split("/"))
report("S2 family", fa, len(fam_ag)); [print("   family differs:", x) for x in fam_ag if x[2] not in x[1].split("/")]
for g, r in s2.iterrows():
    if not (r.my_tf == "yes" and t.loc[g, "dna_binding_tf"] == "yes"): out.append(("S2", g, r.my_tf, t.loc[g, "dna_binding_tf"], t.loc[g, "tf_family"], r.note))
# S3
s3 = pd.read_csv(A + "/judgements/S3_my_calls.tsv", sep="\t", dtype=str).set_index("gene_id")
ag = sum(1 for g, r in s3.iterrows() if r.my_tf == "yes" and t.loc[g, "dna_binding_tf"] == "yes")
report("S3 (40 project TF, not published as TF) TF status", ag, len(s3))
fam_ag = [(g, r.my_family, t.loc[g, "tf_family"]) for g, r in s3.iterrows() if r.my_tf == "yes"]
fa = sum(1 for g, m, p in fam_ag if p in m.split("/")); report("S3 family", fa, len(fam_ag))
[print("   family differs:", x) for x in fam_ag if x[2] not in x[1].split("/")]
for g, r in s3.iterrows():
    if not (r.my_tf == "yes" and t.loc[g, "dna_binding_tf"] == "yes"): out.append(("S3", g, r.my_tf, t.loc[g, "dna_binding_tf"], t.loc[g, "tf_family"], r.note))
# S4
s4 = pd.read_csv(A + "/judgements/S4_my_calls.tsv", sep="\t", dtype=str).set_index("gene_id")
s4 = s4.join(t[["verdict", "published_description_ok"]])
ag = (s4.my_support != "yes").sum(); report("S4 (40 E2P2 'partly or not supported')", ag, len(s4))
print(pd.crosstab(s4.my_support, s4.verdict).to_string())
for g, r in s4.iterrows():
    if r.my_support == "yes": out.append(("S4", g, r.my_support, r.verdict, r.published_description_ok, r.note))
# S5
s5 = pd.read_csv(A + "/judgements/S5_my_calls.tsv", sep="\t", dtype=str).set_index("gene_id")
ag = (s5.contradicted == "yes").sum(); report("S5 (42 curated contradictions)", ag, len(s5))
for g, r in s5.iterrows():
    if r.contradicted != "yes": out.append(("S5", g, r.contradicted, t.loc[g, "verdict"], t.loc[g, "corrected_description"][:80], r.protein_is))
print("\nDISAGREEMENTS (project rationale shown only now):")
for o in out:
    g = o[1]
    print(" ", o[0], g, "| mine:", o[2], "| project:", o[3], o[4], "|", o[5][:90])
    print("      project rationale:", t.loc[g, "review_rationale"][:250], "| flag:", t.loc[g, "gene_model_flag"][:120], "| notes:", t.loc[g, "tf_rule_notes"][:120])
