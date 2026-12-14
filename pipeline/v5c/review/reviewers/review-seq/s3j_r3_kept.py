import pandas as pd, numpy as np
pd.set_option("display.width", 320); pd.set_option("display.max_columns", 50); pd.set_option("display.max_rows", 400)
m = pd.read_pickle("merged.pkl")
cl = m[m.usable.eq("yes")].drop_duplicates("probe_cluster").copy()
cl["tot"] = cl.reads_v5 + cl.reads_v6
# ---- E1: how often is a haplotype that two assemblies share 'absent' from the reads? (false-absence rate of the presence test)
b = cl[(cl.uniq == "both") & cl.mt4_allele.eq("v6") & (cl.v6_presence != "untestable")]
print("E1. clusters with both probes unique where Mt4.0 and v6 share the v6 haplotype, v6 probe testable (>= 8 reads expected):", len(b))
print("    v6 haplotype 'absent' (0 reads):", (b.v6_presence == "absent").sum(), "= %.1f %%" % (100 * (b.v6_presence == "absent").mean()), "| 'low':", (b.v6_presence == "low").sum(), "| present:", (b.v6_presence == "present").sum())
print("    by class:")
t = pd.crosstab(b["class"], b.v6_presence); t["absent_%"] = (100 * t.get("absent", 0) / t.sum(axis=1)).round(1); print(t[t.sum(axis=1) >= 30].to_string())
both_abs = cl[(cl.uniq == "both") & (cl.v6_presence == "absent") & (cl.v5_presence == "absent")]
print("    clusters (both probes unique) where BOTH haplotypes are 'absent' (0 reads, >= 8 expected for each):", len(both_abs), "| by class:", both_abs["class"].value_counts().head(8).to_dict())
# ---- E2: R3 corrected: the v6 haplotype in the reads
r3 = cl[cl.rule.eq("v5 absent")].copy()
r3["v6_per_copy"] = r3.reads_v6 / r3.v6probe_in_v6.clip(lower=1)
print("\nE2. R3-corrected clusters:", len(r3), "| differences:", m.rule.eq("v5 absent").sum())
print("    reads of the v6 haplotype: 0:", (r3.reads_v6 == 0).sum(), "| 1-2:", r3.reads_v6.between(1, 2).sum(), "| 3-7:", r3.reads_v6.between(3, 7).sum(), "| >= 8:", (r3.reads_v6 >= 8).sum())
z = r3[r3.reads_v6 < 3]
print("    clusters with fewer than 3 reads of either haplotype:", len(z), "| differences:", m[m.probe_cluster.isin(z.probe_cluster)].shape[0], "| classes:", z["class"].value_counts().to_dict())
print("    their v5 expected reads: median %.1f, range %.1f-%.1f" % (z.v5_expected.median(), z.v5_expected.min(), z.v5_expected.max()))
dz = m[m.probe_cluster.isin(z.probe_cluster)]
print("    contexts of the differences:", dz.context_shorter_allele.value_counts().head(8).to_dict())
print("    remaining difference within 3 bp among them:", int(z.w3.sum()), "| Mt4.0 probes there (mt4_v5 / mt4_v6 > 0):", (z.mt4_v5 > 0).sum(), "/", (z.mt4_v6 > 0).sum())
# probe low complexity
# ---- E3: kept as v5 although the evidence for v6 is strong
k = cl[cl.decision.ne("corrected")].copy()
print("\nE3. kept clusters:", len(k))
k["f6"] = k.reads_v6 / k.tot.replace(0, np.nan)
a = k[(k.uniq == "both") & (k.tot >= 6) & (k.f6 >= 0.9)]
print("  both probes unique, >= 6 pooled reads, >= 90 % v6:", len(a)); print(a.rule.value_counts().to_string())
SETS = ["HM101", "EMS", "IBRC", "JCVI"]
cols = ["probe_cluster", "v5_seq", "v5_pos_1based", "class", "rule"] + [f"{s}_{x}" for s in SETS for x in ("v5", "v6", "call")] + ["reads_v5", "reads_v6", "llr_sum", "read_verdict", "mt4_allele"]
print(a[cols].head(25).to_string())
b2 = k[(k.uniq == "v6 only") & (k.v6_presence == "present")]
print("  v6 probe unique and present in the reads, v5 probe not unique, yet kept:", len(b2)); print(b2.rule.value_counts().to_string())
print("     of these: v5 probe > 20 copies in v5:", (b2.v5probe_in_v5 > 20).sum(), "| 1-bp indel in a run >= 8:", (b2.max_hp.astype(float) >= 8).sum())
c2 = k[(k.uniq == "v5 only") & (k.v5_presence == "absent")]
print("  v5 probe unique and absent from the reads, yet kept:", len(c2)); print(c2.rule.value_counts().to_string())
print(c2[cols + ["v5_expected"]].head(10).to_string())
big = m[(m.len >= 50) & m.usable.eq("yes")]
print("  differences of >= 50 bp with a usable probe pair and a read verdict:"); print(big[["probe_cluster", "v5_seq", "v5_pos_1based", "type", "len", "read_verdict", "reads_v5", "reads_v6", "mt4_allele"]][big.read_verdict.isin(["v6", "v5", "conflict", "mixed"])].to_string())
nx = cl[cl.rule.eq("next to structural")]
print("  small differences kept because their cluster holds a >= 50-bp difference:", m.rule.eq("next to structural").sum(), "differences in", len(nx), "clusters; read verdicts:", nx.read_verdict.value_counts().to_dict())
# kept by Mt4.0 v5 while reads lean v6
kv = k[k.rule.eq("Mt4.0 v5")]
print("  kept on Mt4.0 = v5:", len(kv), "| read verdict:", kv.read_verdict.value_counts().to_dict(), "| pooled v6 share >= 0.8 with >= 4 reads:", ((kv.f6 >= 0.8) & (kv.tot >= 4)).sum(), "| llr_sum >= 3:", (kv.llr_sum >= 3).sum())
# kept on reads: strength
kr = k[k.rule.eq("two-probe v5")]
print("  kept on a two-probe v5 verdict:", len(kr), "| 1-bp indels:", (kr.hp1 == "1").sum(), "| of these called only by the 80 % fallback (no set |LLR|>=3):", ((kr.hp1 == "1") & (kr.n_set_calls_by_llr == 0) & (kr.n_set_calls_by_fraction > 0)).sum(), "| pooled LLR > -3:", ((kr.hp1 == "1") & (kr.llr_sum > -3)).sum())
print(kr[(kr.hp1 == "1") & (kr.llr_sum > -3)][cols].head(12).to_string())
# Mt4.0 = v5 agreement with reads outside the exception
