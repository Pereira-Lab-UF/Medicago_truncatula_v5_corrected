import pandas as pd, numpy as np, sys
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 300)
m = pd.read_pickle("merged.pkl")
SETS = ["HM101", "EMS", "IBRC", "JCVI"]
m["tot"] = m.reads_v5 + m.reads_v6
C = m[m.level == "C"].copy()
print("class-rule corrections (differences):", len(C), "| clusters:", C.probe_cluster.nunique())
print("\nB1. why the reads did not decide (differences; clusters in brackets)")
C["why"] = np.where(C.usable != "yes", "no probe (" + C.usable + ")", C.read_verdict + " / uniq=" + C.uniq)
t = C.groupby(["rule", "why"]).agg(differences=("key", "size"), clusters=("probe_cluster", "nunique"))
print(t.to_string())
print("\nB2. presence of the two haplotypes in the reads at class-rule corrections where a probe is unique")
print(C[C.usable == "yes"].groupby(["uniq", "v6_presence", "v5_presence"]).agg(differences=("key", "size"), clusters=("probe_cluster", "nunique")).to_string())
cl = C.drop_duplicates("probe_cluster")
B = cl[(cl.uniq == "both")]
print("\nB3. class-rule clusters with both probes unique (", len(B), "): reads at the site")
print("  no read at all:", (B.tot == 0).sum(), "| 1-3 reads:", ((B.tot > 0) & (B.tot < 4)).sum(), "| >= 4 reads:", (B.tot >= 4).sum())
print("  reads only for v5 (>=1 v5, 0 v6):", ((B.reads_v5 > 0) & (B.reads_v6 == 0)).sum(), "| only v6:", ((B.reads_v6 > 0) & (B.reads_v5 == 0)).sum(), "| both:", ((B.reads_v6 > 0) & (B.reads_v5 > 0)).sum())
print("  pooled LLR (1-bp indels with an LLR):")
print(pd.cut(B.llr_sum, [-1e9, -6, -3, -1, 0, 1, 3, 6, 1e9]).value_counts(dropna=False).sort_index().to_string())
print("  read verdict 'mixed':", (B.read_verdict == "mixed").sum())
cols = ["probe_cluster", "v5_seq", "v5_pos_1based", "type", "len", "context_shorter_allele", "run5", "run6"] + [f"{s}_{a}" for s in SETS for a in ("v5", "v6", "call", "llr")] + ["reads_v5", "reads_v6", "llr_sum", "read_verdict", "v6_presence", "v5_presence", "mt4_allele", "w20"]
print("\n  class-rule corrections with pooled LLR <= -3 (the reads at the site lean to the v5 length):", (B.llr_sum <= -3).sum())
print(B[B.llr_sum <= -3].sort_values("llr_sum")[cols].head(60).to_string())
print("\n  class-rule corrections with read verdict 'mixed':")
print(B[B.read_verdict == "mixed"].sort_values("reads_v5", ascending=False)[cols].head(60).to_string())
print("\n  class-rule corrections, both probes unique, no LLR (not a single 1-bp indel), with reads:")
x = B[B.llr_sum.isna() & (B.tot > 0)]
print(len(x)); print(x.sort_values("reads_v5", ascending=False)[cols].head(40).to_string())
print("\nB4. class-rule corrections where the v6 haplotype is ABSENT from the reads (unique v6 probe, >= 8 reads expected, 0 seen):")
x = cl[cl.v6_presence == "absent"]
print(len(x), "clusters;", C[C.v6_presence == "absent"].shape[0], "differences")
print(x[cols + ["uniq", "v6_expected", "v5probe_in_v5", "v6probe_in_v6"]].head(40).to_string())
print("\nB5. class-rule corrections where Mt4.0 carries the v5 allele (class 12-19 only, by rule):", (cl.mt4_allele == "v5").sum())
x = cl[cl.mt4_allele == "v5"]
print("   pooled LLR there:"); print(pd.cut(x.llr_sum, [-1e9, -6, -3, 0, 3, 6, 1e9]).value_counts(dropna=False).sort_index().to_string())
print("   summed LLR", x.llr_sum.sum(), "reads", x.tot.sum())
