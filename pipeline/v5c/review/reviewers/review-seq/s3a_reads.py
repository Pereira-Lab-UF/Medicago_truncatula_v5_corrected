import pandas as pd, numpy as np, sys
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 200)
m = pd.read_pickle("merged.pkl")
SETS = ["HM101", "EMS", "IBRC", "JCVI"]
cl = m.drop_duplicates("probe_cluster").copy()        # one row per cluster (decisions are per cluster)
cl["hp1"] = cl["hp1"] == "1"
cl["tot"] = cl.reads_v5 + cl.reads_v6
cl["f6"] = cl.reads_v6 / cl.tot.replace(0, np.nan)
R = cl[cl.rule.isin(["two-probe v6", "conflict, EMS v6"])]
print("clusters corrected on a two-probe read verdict:", len(R), "| differences:", m.rule.isin(["two-probe v6", "conflict, EMS v6"]).sum())
print("  hp1 (single 1-bp indel, LLR path):", R.hp1.sum(), "| other:", (~R.hp1).sum())
# --- A1 non-homopolymer path: pooled share of v5 reads
N = R[~R.hp1]
print("\nA1. not a single 1-bp indel: pooled v6 share")
print(pd.cut(N.f6, [0, .5, .8, .9, .95, .99, 1.0001], right=False).value_counts().sort_index())
for s in SETS:
    N = N.assign(**{s + "_n": N[s + "_v5"] + N[s + "_v6"]})
anyset_v5 = np.zeros(len(N), bool); anymixed = np.zeros(len(N), bool)
for s in SETS:
    anyset_v5 |= ((N[s + "_v5"] >= 3) & (N[s + "_v5"] >= 0.2 * N[s + "_n"])).values
    anymixed |= (N[s + "_call"] == "mixed").values
print("  clusters where some read set has >= 3 v5 reads and >= 20 % v5:", anyset_v5.sum(), "| some read set 'mixed':", anymixed.sum())
print("  clusters with pooled v5 reads >= 5:", (N.reads_v5 >= 5).sum(), "| >= 10:", (N.reads_v5 >= 10).sum())
x = N[(N.reads_v5 >= 5)].sort_values("f6")
print(x[["probe_cluster", "v5_seq", "v5_pos_1based", "class", "rule"] + [f"{s}_{a}" for s in SETS for a in ("v5", "v6", "call")] + ["reads_v5", "reads_v6", "mt4_allele", "w3", "covered"]].head(40).to_string())
# --- A2 homopolymer path
H = R[R.hp1].copy()
H["run5"] = pd.to_numeric(H.run5); H["run6"] = pd.to_numeric(H.run6)
H["shorter"] = H[["run5", "run6"]].min(axis=1)
print("\nA2. single 1-bp indels corrected on reads:", len(H))
print("  called by LLR in >= 1 set:", (H.n_set_calls_by_llr > 0).sum(), "| only by the 80 % fallback (no set with |LLR| >= 3):", ((H.n_set_calls_by_llr == 0) & (H.n_set_calls_by_fraction > 0)).sum(),
      "| no set call, pooled LLR >= 6:", ((H.n_set_calls_by_llr == 0) & (H.n_set_calls_by_fraction == 0)).sum())
print("  run (shorter allele) < 4, i.e. the LLR uses the n=4 control profile for both lengths:", (H.shorter < 3).sum(), "(runs 0-2);", (H.shorter == 3).sum(), "(run 3)")
S = H[H.shorter < 4]
print("    of these with pooled v6 share < 0.8:", (S.f6 < 0.8).sum(), "| < 0.9:", (S.f6 < 0.9).sum(), "| v5 reads >= 5:", (S.reads_v5 >= 5).sum())
print(S[S.f6 < 0.9].sort_values("f6")[["probe_cluster", "v5_seq", "v5_pos_1based", "class", "run5", "run6"] + [f"{s}_{a}" for s in SETS for a in ("v5", "v6", "call", "llr")] + ["reads_v5", "reads_v6", "llr_sum", "mt4_allele", "w3"]].head(30).to_string())
M_ = H[(H.shorter >= 4) & (H.shorter < 8)]
print("  runs 4-7:", len(M_), "| pooled v6 share < 0.8:", (M_.f6 < 0.8).sum(), "| v5 reads >= 5 and share v5 >= 20 %:", ((M_.reads_v5 >= 5) & (M_.f6 <= 0.8)).sum())
print(M_[(M_.f6 < 0.8)][["probe_cluster", "v5_seq", "v5_pos_1based", "class", "run5", "run6"] + [f"{s}_{a}" for s in SETS for a in ("v5", "v6", "call", "llr")] + ["reads_v5", "reads_v6", "llr_sum", "mt4_allele", "w3"]].head(20).to_string())
L = H[H.shorter >= 8]
print("  runs >= 8:", len(L), "| llr_sum < 6:", (L.llr_sum < 6).sum(), "| llr_sum < 3:", (L.llr_sum < 3).sum(), "| llr_sum < 0:", (L.llr_sum < 0).sum())
print("  fallback-only calls by type:")
F = H[(H.n_set_calls_by_llr == 0) & (H.n_set_calls_by_fraction > 0)]
print(F.groupby(["type", pd.cut(F.shorter, [-1, 3, 7, 11, 19, 24, 99])]).size().unstack(fill_value=0))
print(F[["probe_cluster", "v5_seq", "v5_pos_1based", "type", "run5", "run6"] + [f"{s}_{a}" for s in SETS for a in ("v5", "v6", "call", "llr")] + ["reads_v5", "reads_v6", "llr_sum", "mt4_allele", "w3"]].sort_values("llr_sum").head(25).to_string())
print("  LLR-sum distribution of read-corrected 1-bp indels:")
print(pd.cut(H.llr_sum, [-1e9, 0, 3, 6, 10, 20, 1e9]).value_counts().sort_index())
print("  negative or small pooled LLR though 'v6':")
print(H[H.llr_sum < 3][["probe_cluster", "v5_seq", "v5_pos_1based", "type", "run5", "run6"] + [f"{s}_{a}" for s in SETS for a in ("v5", "v6", "call", "llr")] + ["reads_v5", "reads_v6", "llr_sum", "mt4_allele", "w3"]].sort_values("llr_sum").head(25).to_string())
# conflicts
C = cl[cl.read_verdict == "conflict"]
print("\nA3. conflicts:", len(C))
print(C[["probe_cluster", "v5_seq", "v5_pos_1based", "class", "decision", "rule"] + [f"{s}_{a}" for s in SETS for a in ("v5", "v6", "call", "llr")] + ["mt4_allele"]].to_string())
