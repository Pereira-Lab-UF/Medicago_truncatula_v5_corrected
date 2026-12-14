import pandas as pd, numpy as np
pd.set_option("display.width", 320); pd.set_option("display.max_columns", 50); pd.set_option("display.max_rows", 300)
m = pd.read_pickle("merged.pkl")
org = {}
for l in open("my_organelle.counts.tsv"):
    a, b = l.rstrip("\n").split("\t"); org[a] = int(b)
m["org_v5probe"] = [org.get(str(c) + ".v5", 0) for c in m.probe_cluster]
m["org_v6probe"] = [org.get(str(c) + ".v6", 0) for c in m.probe_cluster]
cl = m[(m.decision == "corrected") & (m.usable == "yes")].drop_duplicates("probe_cluster").copy()
cl["lvl"] = cl.level
# nuclear copies
cl["v5n_k5"] = cl.v5probe_in_v5 - cl.org_v5probe          # v5 haplotype in nuclear v5
cl["v5n_k6"] = cl.v6probe_in_v5 - cl.org_v6probe
cl["newn_k5"] = cl.new_v5probe - cl.org_v5probe
cl["newn_k6"] = cl.new_v6probe - cl.org_v6probe
cl["k5_state"] = np.where(cl.newn_k5 < cl.v5probe_in_v6, "fewer than v6", np.where(cl.newn_k5 == cl.v5probe_in_v6, "as v6", "more than v6"))
cl["k6_state"] = np.where(cl.newn_k6 > cl.v6probe_in_v6, "MORE than v6", np.where(cl.newn_k6 == cl.v6probe_in_v6, "as v6", "fewer than v6"))
print("copies in the corrected NUCLEAR genome compared with v6, per corrected cluster with a probe pair")
print("v5 haplotype:"); print(cl.groupby(["lvl", "k5_state"]).size().unstack(fill_value=0).to_string())
print("v6 haplotype:"); print(cl.groupby(["lvl", "k6_state"]).size().unstack(fill_value=0).to_string())
cl["both_as_v6"] = (cl.k5_state == "as v6") & (cl.k6_state == "as v6")
print("both haplotypes in the same number as in v6:"); print(cl.groupby("lvl").both_as_v6.agg(["sum", "size"]).to_string())
print("\norganelle: clusters whose v5 probe occurs in the v5 organelle genomes:"); print(cl.groupby("lvl").apply(lambda d: pd.Series({"v5 probe in CP/MT": (d.org_v5probe > 0).sum(), "v6 probe in CP/MT": (d.org_v6probe > 0).sum()}), include_groups=False).to_string())
R2 = cl[cl.lvl == "R2"].copy()
print("\nR2 clusters:", len(R2))
R2["kind"] = np.where(R2.org_v5probe > 0, "v5 haplotype = organelle genome sequence", np.where(R2.v5n_k5 - 1 == R2.v5probe_in_v6, "one-to-one: v5 has exactly one copy of the v5 haplotype more than v6",
              np.where(R2.v5n_k5 <= R2.v5probe_in_v6, "v6 has at least as many copies of the v5 haplotype as v5", "v5 has two or more copies more than v6")))
print(R2.groupby("kind").agg(clusters=("probe_cluster", "size"), w20=("w20", "sum"), w50=("w50", "sum")).to_string())
d = m[m.rule.eq("v6 present")].merge(R2[["probe_cluster", "kind"]], on="probe_cluster")
print(d.groupby("kind").size().to_string())
print(d.groupby(["kind", "type"]).size().unstack(fill_value=0).to_string())
x = R2[R2.kind.str.startswith("v6 has at least")].copy()
x["v5ratio"] = x.reads_v5 / x.v6_expected; x["v6ratio"] = x.reads_v6 / x.v6_expected
print("  'v6 has at least as many': v5 nuclear copies:", x.v5n_k5.value_counts().sort_index().to_dict())
print("  with exactly 1 nuclear copy of the v5 haplotype in v5 (it is removed by the correction):", (x.v5n_k5 == 1).sum(), "| reads of the v5 haplotype / single-copy expectation: median %.2f, quartiles %.2f-%.2f" % (x[x.v5n_k5 == 1].v5ratio.median(), x[x.v5n_k5 == 1].v5ratio.quantile(.25), x[x.v5n_k5 == 1].v5ratio.quantile(.75)))
y = x[x.v5n_k5 == 1]
print("     v5-haplotype reads >= 0.5x single-copy depth:", (y.v5ratio >= 0.5).sum(), "of", len(y), "| copies of v5 haplotype in v6:", y.v5probe_in_v6.clip(upper=6).value_counts().sort_index().to_dict())
cols = ["probe_cluster", "v5_seq", "v5_pos_1based", "type", "len", "n_events", "reads_v5", "reads_v6", "v6_expected", "v5probe_in_v5", "org_v5probe", "v5probe_in_v6", "v6probe_in_v6", "new_v5probe", "new_v6probe", "covered", "w20", "w50"]
print(y[cols].head(40).to_string())
# density
R2d = m[m.rule.eq("v6 present")].sort_values(["v5_seq", "v5_pos_1based"])
gap = R2d.groupby("v5_seq").v5_pos_1based.diff()
print("\nR2 differences whose nearest other R2 difference is within 1 kb:", ((gap < 1000) | (gap.shift(-1) < 1000)).sum(), "of", len(R2d), "| within 10 kb:", ((gap < 10000) | (gap.shift(-1) < 10000)).sum())
print(R2d.v5_seq.value_counts().head(15).to_string())
R2.to_pickle("r2_kinds.pkl")
# class-rule corrections with non-unique probes
C = cl[cl.lvl == "C"].copy()
print("\nclass-rule clusters with a probe pair:", len(C))
print(C.groupby(["uniq", "k5_state", "k6_state"]).size().to_string())
z = C[(C.k6_state == "MORE than v6")]
print("class-rule: corrected genome has MORE copies of the v6 haplotype than v6:", len(z))
print(z[cols + ["uniq", "context_shorter_allele", "v6probe_in_v5"]].head(40).to_string())
