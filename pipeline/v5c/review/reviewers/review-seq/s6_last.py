import pandas as pd, numpy as np
m = pd.read_pickle("merged.pkl")
cl = m[m.usable.eq("yes")].drop_duplicates("probe_cluster").copy()
cl["tot"] = cl.reads_v5 + cl.reads_v6; cl["f6"] = cl.reads_v6 / cl.tot.replace(0, np.nan)
# Mt4.0 = v5 vs two-probe verdict, outside the homopolymer exception
x = cl[cl.mt4_allele.eq("v5") & cl.read_verdict.isin(["v5", "v6"])]
exc = (x.n_events == 1) & x.type.eq("INS") & (((x.len == 1) & (x.homopolymer_run >= 8)) | ((x.len > 1) & x.context_shorter_allele.str.contains("added to a homopolymer") & (x.tandem_copies >= 8)))
print("Mt4.0=v5, two-probe verdict: exception sites v6/v5:", (x[exc].read_verdict == "v6").sum(), (x[exc].read_verdict == "v5").sum(), "| other sites v6/v5:", (x[~exc].read_verdict == "v6").sum(), (x[~exc].read_verdict == "v5").sum())
print(pd.crosstab(x[~exc]["class"], x[~exc].read_verdict).to_string())
# class 20-21 aggregate
first = m.found_in.eq("first alignment")
a = m[(m.n_events == 1) & first & m.label.eq("insertion in v6: 1 bp, run of 20-21") & ~m.level.isin(["R", "R2", "R3"]) & m.llr_sum.notna() & ~m.mt4_allele.eq("v5") & ~m.release1_reason.str.contains("RNA-seq supports")]
print("run 20-21 undecided sites with an LLR:", len(a), "| sum LLR %.0f" % a.llr_sum.sum(), "| reads", int((a.reads_v5 + a.reads_v6).sum()), "| sites with reads:", ((a.reads_v5 + a.reads_v6) > 0).sum(),
      "| LLR<0:", (a.llr_sum < 0).sum(), "| LLR<=-1:", (a.llr_sum <= -1).sum(), "| LLR>0:", (a.llr_sum > 0).sum(), "| LLR>=1:", (a.llr_sum >= 1).sum())
print("   corrected by class rule in this class:", (m.label.eq("insertion in v6: 1 bp, run of 20-21") & m.rule.eq("class rule single")).sum())
# R corrections with mixed evidence
R = cl[cl.rule.isin(["two-probe v6", "conflict, EMS v6"])]
SETS = ["HM101", "EMS", "IBRC", "JCVI"]
mixed = (R[[s + "_call" for s in SETS]] == "mixed").any(axis=1)
nh = R.hp1.ne("1")
ids = R[nh & (R.f6 < 0.8)].probe_cluster
print("R-corrected clusters, not a single 1-bp indel:", nh.sum(), "| pooled v6 share < 0.8:", len(ids), "clusters =", m[m.probe_cluster.isin(ids)].shape[0], "differences | some set 'mixed':", (nh & mixed).sum(), "clusters =", m[m.probe_cluster.isin(R[nh & mixed].probe_cluster)].shape[0], "differences")
print("R-corrected single 1-bp indels with some set 'mixed':", (~nh & mixed).sum(), "| with runs < 8 and pooled v6 share < 0.8:", ((~nh) & (pd.to_numeric(R.run5, errors='coerce').clip(upper=pd.to_numeric(R.run6, errors='coerce')) < 8) & (R.f6 < 0.8)).sum())
r2 = pd.read_pickle("r2_kinds.pkl")
k = r2[r2.kind.str.startswith("v6 has at least")]
one = k[k.v5n_k5 == 1]
print("R2 'v6 has at least as many': clusters", len(k), "differences", m[m.probe_cluster.isin(k.probe_cluster)].shape[0], "| single nuclear v5 copy: clusters", len(one), "differences", m[m.probe_cluster.isin(one.probe_cluster)].shape[0])
d = pd.read_pickle("r2_dup.pkl")
print("   of", len(d), "such clusters with <= 20 copies in v6: nearest v6 copy of the v5 haplotype within 200 kb of the v6-haplotype copy:", (d.dist_same_chr < 200000).sum(), "| within 60 kb:", (d.dist_same_chr < 60000).sum())
cs = pd.read_pickle("corr_struct.pkl")
r2s = cs[cs.level == "R2"]
print("R2 corrections closer to a >=50-bp difference than its length:", r2s.within_unit.sum(), "| of the 'v6 has at least as many' differences:", (r2s.probe_cluster.isin(k.probe_cluster) & r2s.within_unit).sum(), "of", r2s.probe_cluster.isin(k.probe_cluster).sum(), "| within 100 kb:", (r2s.probe_cluster.isin(k.probe_cluster) & (r2s.d_big <= 100000)).sum())
