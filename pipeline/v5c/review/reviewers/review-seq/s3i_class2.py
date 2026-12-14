import pandas as pd, numpy as np
pd.set_option("display.width", 320); pd.set_option("display.max_columns", 50); pd.set_option("display.max_rows", 400)
m = pd.read_pickle("merged.pkl")
first = m.found_in.eq("first alignment")
m["rna"] = m.release1_reason.str.contains("RNA-seq supports")
# ---- support of the active classes among read-decided single differences (first alignment, eligible), stratified
one = m[(m.n_events == 1) & first & ~m.rna & (m.len < 50)].copy()
one["rd"] = np.where(one.level.isin(["R", "R2", "R3"]), np.where(one.decision.eq("corrected"), "v5 error", "v6-specific"), "")
dec = one[one.rd.ne("")]
act = {"insertion in v6: 1 bp, run of 0", "insertion in v6: 1 bp, run of 1", "insertion in v6: 1 bp, run of 2-3", "insertion in v6: 1 bp, run of 4-7", "insertion in v6: 1 bp, run of 8-11",
       "insertion in v6: 1 bp, run of 12-19", "insertion in v6: 1 bp, run of 20-21", "insertion in v6: 2-49 bp, 2-bp unit, no copy present", "insertion in v6: 2-49 bp, 3-6-bp unit, >= 3 copies", "SNV in a nuclear organelle-derived copy"}
da = dec[dec.label.isin(act)]
print("D1. read-decided members of the active classes, by the rule that decided them (all Mt4.0 states)")
print(pd.crosstab([da.label, da.level], da.rd).to_string())
print("\nD2. same, Mt4.0-undecided group only (the group the rule uses), two-probe verdicts (R) vs presence rules (R2/R3)")
du = da[~da.mt4_allele.isin(["v5", "v6"])]
t = pd.crosstab([du.label, du.level.replace({"R2": "R2/R3", "R3": "R2/R3"})], du.rd)
print(t.to_string())
print("\nD3. to which sites are the active class rules applied? (single differences corrected by class rule)")
ap = m[m.rule.eq("class rule single")].copy()
ap["site"] = np.where(ap.usable.ne("yes"), "no probe", np.where(ap.uniq.eq("both"), "both probes unique (too few reads / mixed)", "probe(s) not unique: " + ap.uniq))
print(pd.crosstab(ap.label, ap.site).to_string())
print("\nD4. copies of the probes at class-rule corrections (clusters): v5 probe in v5 / v6 probe in v6")
cl = m[m.level.eq("C") & m.usable.eq("yes")].drop_duplicates("probe_cluster")
b = [0, 2, 3, 6, 21, 101, 1001, 1e9]
print(pd.crosstab(pd.cut(cl.v5probe_in_v5, b, right=False), pd.cut(cl.v6probe_in_v6, b, right=False)).to_string())
hi = cl[(cl.v5probe_in_v5 > 20) | (cl.v6probe_in_v6 > 20)]
print("class-rule clusters with a probe that occurs more than 20 times in its assembly:", len(hi), "| differences:", m[m.level.eq("C") & m.probe_cluster.isin(hi.probe_cluster)].shape[0],
      "| more than 1000 times:", ((cl.v5probe_in_v5 > 1000) | (cl.v6probe_in_v6 > 1000)).sum())
print(hi.sort_values("v6probe_in_v6", ascending=False)[["probe_cluster", "v5_seq", "v5_pos_1based", "type", "len", "context_shorter_allele", "reads_v5", "reads_v6", "v5probe_in_v5", "v5probe_in_v6", "v6probe_in_v5", "v6probe_in_v6", "new_v5probe", "new_v6probe", "w50"]].head(25).to_string())
# ---- class rule cluster
cc = m[m.rule.eq("class rule cluster")]
print("\nD5. clusters of several differences corrected by class rule:", cc.probe_cluster.nunique(), "clusters,", len(cc), "differences")
g = cc.groupby("probe_cluster").agg(n=("key", "size"), usable=("usable", "first"), uniq=("uniq", "first"), seq=("v5_seq", "first"), start=("v5_pos_1based", "min"), end=("v5_pos_1based", "max"),
                                   types=("type", lambda s: "".join(sorted(s.str[0]))), bp=("len", "sum"), w20=("w20", "max"), w50=("w50", "max"))
print(pd.crosstab(g.n.clip(upper=10), g.usable.str[:12]).to_string())
print("largest:"); print(g.sort_values("n", ascending=False).head(15).to_string())
sup = m[(m.n_events > 1) & first & ~m.rna].drop_duplicates("probe_cluster")
# support among read-decided multi clusters by cluster size
multi = m[(m.n_events > 1) & m.level.isin(["R", "R2", "R3"])].drop_duplicates("probe_cluster")
ok = multi.groupby("probe_cluster").size()
print("read-decided clusters of several differences (any eligibility), by size and decision:")
print(pd.crosstab(multi.n_events.clip(upper=8), [multi.level, multi.decision]).to_string())
