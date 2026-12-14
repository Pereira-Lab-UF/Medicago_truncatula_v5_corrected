import pandas as pd, numpy as np
pd.set_option("display.width", 320); pd.set_option("display.max_columns", 50); pd.set_option("display.max_rows", 300)
m = pd.read_pickle("merged.pkl")
SETS = ["HM101", "EMS", "IBRC", "JCVI"]
m["tot"] = m.reads_v5 + m.reads_v6
cols = ["probe_cluster", "v5_seq", "v5_pos_1based", "type", "len", "context_shorter_allele", "n_events", "uniq"] + [f"{s}_{a}" for s in SETS for a in ("v5", "v6")] + ["reads_v5", "reads_v6", "llr_sum", "read_verdict", "v6_expected", "v6_presence", "v5_expected", "v5_presence", "mt4_allele", "v5probe_in_v5", "v5probe_in_v6", "v6probe_in_v5", "v6probe_in_v6", "new_v5probe", "new_v6probe", "covered", "w3", "w20"]
# ---------------- M
M = m[m.level.eq("M") & m.decision.eq("corrected")]
cl = M.drop_duplicates("probe_cluster")
print("C1. corrected on Mt4.0:", len(M), "differences,", len(cl), "clusters")
print(cl.groupby(["read_verdict", "v6_presence", "v5_presence"]).size().to_string())
print("  pooled LLR:"); print(pd.cut(cl.llr_sum, [-1e9, -6, -3, -1, 0, 1, 3, 6, 1e9]).value_counts(dropna=False).sort_index().to_string())
print("  summed LLR", cl.llr_sum.sum(), "| reads v5", cl.reads_v5.sum(), "v6", cl.reads_v6.sum())
x = cl[(cl.read_verdict == "mixed") | (cl.llr_sum <= -3) | ((cl.v6_presence == "absent") & (cl.v5_presence != "absent"))]
print("  Mt4.0 corrections where the reads are mixed, or lean to v5 (LLR <= -3), or the v6 haplotype is absent while v5 is seen:", len(x))
print(x.sort_values("reads_v5", ascending=False)[cols].head(70).to_string())
# ---------------- R3
R3 = m[m.rule.eq("v5 absent")]
cl = R3.drop_duplicates("probe_cluster").copy()
print("\nC2. R3 (v5 haplotype absent, v6 probe not unique):", len(R3), "differences,", len(cl), "clusters")
print("  v5 expected reads:"); print(pd.cut(cl.v5_expected, [0, 8, 10, 15, 20, 30, 1e9], right=False).value_counts().sort_index().to_string())
print("  why the v6 probe is not unique: in v5 too:", (cl.v6probe_in_v5 > 0).sum(), "| more than once in v6:", (cl.v6probe_in_v6 > 1).sum(), "| not found in v6:", (cl.v6probe_in_v6 == 0).sum())
print("  copies of the v6 probe in v6:"); print(pd.cut(cl.v6probe_in_v6, [0, 1, 2, 3, 6, 21, 101, 1001, 1e9], right=False).value_counts().sort_index().to_string())
cl["v6_per_copy"] = cl.reads_v6 / cl.v6probe_in_v6.clip(lower=1)
print("  pooled reads of the v6 haplotype == 0:", (cl.reads_v6 == 0).sum(), "| < 3:", (cl.reads_v6 < 3).sum(), "| < 8:", (cl.reads_v6 < 8).sum())
print("  class of R3 clusters:"); print(cl["class"].value_counts().head(12).to_string())
print("  organelle-like SNV among R3 differences:", (R3.organelle_like == "True").sum(), "| on which sequences:"); print(R3.v5_seq.value_counts().head(12).to_string())
x = cl[cl.reads_v6 < 3]
print("  R3 clusters with < 3 reads of the v6 haplotype (neither haplotype is in the reads):"); print(x[cols].head(40).to_string())
print("  R3 with remaining difference within 3 bp:", int(cl.w3.sum()), "| covered by >= 2 alignments:", (cl.covered >= 2).sum(), "| not covered:", (cl.covered == 0).sum())
print("  R3 & new genome: copies of the v6 probe in the corrected genome vs in v6:")
cl["cmp"] = np.where(cl.new_v6probe > cl.v6probe_in_v6, "corrected genome has MORE copies than v6", np.where(cl.new_v6probe == cl.v6probe_in_v6, "same", "fewer"))
print(cl["cmp"].value_counts().to_string())
print(cl[cl.new_v6probe > cl.v6probe_in_v6][cols].head(30).to_string())
# ---------------- R2
R2 = m[m.rule.eq("v6 present")]
cl = R2.drop_duplicates("probe_cluster").copy()
print("\nC3. R2 (v6 haplotype present, v5 probe not unique):", len(R2), "differences,", len(cl), "clusters")
print("  copies of the v5 probe in v5:"); print(cl.v5probe_in_v5.value_counts().sort_index().to_string())
print("  v5 probe also in v6 (copies):"); print(pd.cut(cl.v5probe_in_v6, [0, 1, 2, 3, 6, 21, 1e9], right=False).value_counts().sort_index().to_string())
cl["exp1"] = cl.v6_expected                      # expected reads of one copy (same probe length +-)
cl["v5_copies_from_reads"] = cl.reads_v5 / cl.exp1
cl["v6_ratio"] = cl.reads_v6 / cl.exp1
print("  v6 haplotype reads / expected:"); print(pd.cut(cl.v6_ratio, [0, .3, .5, .8, 1.25, 2, 1e9], right=False).value_counts().sort_index().to_string())
# does the read depth of the v5 haplotype fit the number of copies v5 has (correction wrong) or one fewer (correction right)?
cl["after"] = cl.v5probe_in_v5 - 1
cl["closer_to"] = np.where((cl.v5_copies_from_reads - cl.after).abs() <= (cl.v5_copies_from_reads - cl.v5probe_in_v5).abs(), "copies-1 (correction fits)", "copies as in v5 (correction does not fit)")
for k in (1, 2, 3):
    s = cl[cl.v5probe_in_v5 == k]
    print(f"  v5 probe {k}x in v5 ({len(s)} clusters): v5-haplotype reads / expected single-copy depth: median {s.v5_copies_from_reads.median():.2f}; quartiles {s.v5_copies_from_reads.quantile(.25):.2f}-{s.v5_copies_from_reads.quantile(.75):.2f}")
    print("     ", s.closer_to.value_counts().to_dict(), "| v5 probe copies in v6:", s.v5probe_in_v6.value_counts().sort_index().to_dict(), "| in corrected genome:", s.new_v5probe.value_counts().sort_index().to_dict())
s = cl[cl.v5probe_in_v5 == 2]
print("  2 copies in v5, by copies of the v5 haplotype in v6:")
print(s.groupby("v5probe_in_v6").v5_copies_from_reads.describe().to_string())
cl["cmp5"] = np.where(cl.new_v5probe < cl.v5probe_in_v6, "corrected genome has FEWER copies of the v5 haplotype than v6", np.where(cl.new_v5probe == cl.v5probe_in_v6, "same as v6", "more than v6"))
print(cl.cmp5.value_counts().to_string())
bad = cl[(cl.new_v5probe < cl.v5probe_in_v6)]
print(bad[cols + ["v5_copies_from_reads"]].head(60).to_string())
print("  R2: remaining difference within 20 bp:", int(cl.w20.sum()), "| within 50:", int(cl.w50.sum()), "| not covered:", (cl.covered == 0).sum(), "| covered >= 2:", (cl.covered >= 2).sum())
cl.to_pickle("r2_clusters.pkl")
