import pandas as pd, numpy as np, sys
from collections import Counter
pd.set_option("display.width", 320); pd.set_option("display.max_columns", 50); pd.set_option("display.max_rows", 400)
O = sys.argv[1]
m = pd.read_pickle("merged.pkl")
N = {}
T = {"INS": "Insertions in v6", "DEL": "Deletions in v6", "SNV": "Single-base"}
first = m.found_in.eq("first alignment")
N["n_diff"] = len(m); N["n_first"] = int(first.sum()); N["n_ext"] = int((~first).sum())
for t in T:
    N[f"n_first_{t.lower()}"] = int((first & m.type.eq(t)).sum()); N[f"n_ext_{t.lower()}"] = int((~first & m.type.eq(t)).sum())
N["n_clusters"] = m.probe_cluster.nunique()
m["cat"] = np.where(m.decision.eq("corrected"), "corrected | " + m.evidence,
            np.where(m.evidence.ne(""), "kept as v5 | " + m.evidence, np.where(m.len >= 50, "kept as v5 | 50 bp or more", "kept as v5 | unresolved")))
tab = pd.crosstab(m.cat, m.type).reindex(columns=["INS", "DEL", "SNV"]).fillna(0).astype(int); tab["All"] = tab.sum(axis=1)
tab.loc["TOTAL"] = tab.sum()
print("== Result table (section 2.1)"); print(tab.to_string())
c = m[m.decision.eq("corrected")]
N["n_corr"] = len(c); N["n_corr_reads"] = int(c.evidence.eq("reads").sum()); N["n_corr_mt4"] = int(c.evidence.eq("Mt4.0").sum()); N["n_corr_rule"] = int(c.evidence.eq("class rule").sum())
N["n_unresolved"] = int(m.cat.eq("kept as v5 | unresolved").sum()); N["n_kept_reads"] = int(m.cat.eq("kept as v5 | reads").sum()); N["n_kept_mt4"] = int(m.cat.eq("kept as v5 | Mt4.0").sum())
N["n_structural"] = int(m.cat.eq("kept as v5 | 50 bp or more").sum())
# genome numbers
ed = pd.read_csv(O + "/edits.tsv", sep="\t"); sn = pd.read_csv(O + "/snvs.tsv", sep="\t")
N["n_ins(edits)"] = int((ed.kind == "I").sum()); N["ins_bp"] = int(ed[ed.kind == "I"]["len"].sum()); N["n_del(edits)"] = int((ed.kind == "D").sum()); N["del_bp"] = int(ed[ed.kind == "D"]["len"].sum()); N["n_snv"] = len(sn)
N["n_ins(differences corrected)"] = int((c.type == "INS").sum()); N["n_del(differences corrected)"] = int((c.type == "DEL").sum())
N["ins_bp(differences)"] = int(c[c.type == "INS"]["len"].sum()); N["del_bp(differences)"] = int(c[c.type == "DEL"]["len"].sum())
gs = pd.read_csv(O + "/genome_summary.tsv", sep="\t"); N["v5_bp"] = int(gs.v5_length.sum()); N["new_bp"] = int(gs.iloc[:, 2].sum())
# release 1 -> 2
r1c = m.release1_decision.eq("corrected")
N["n_r1_corrections"] = int(r1c.sum()); N["n_r1_confirmed"] = int((r1c & m.decision.eq("corrected")).sum())
wd = m[r1c & m.decision.ne("corrected")]
N["n_withdrawn"] = len(wd); N["n_withdrawn_evid"] = int(wd.evidence.ne("").sum()); N["n_withdrawn_unres"] = int(wd.evidence.eq("").sum())
nw = m[~r1c & m.decision.eq("corrected")]
N["n_newly"] = len(nw); N["n_newly_first"] = int(nw.found_in.eq("first alignment").sum()); N["n_newly_ext"] = int(nw.found_in.ne("first alignment").sum())
N["n_veto_final"] = int(m.rule.eq("veto").sum()); N["n_veto_clusters"] = m[m.rule.eq("veto")].probe_cluster.nunique()
# read sets agreement
cl = m[m.usable.eq("yes")].drop_duplicates("probe_cluster")
SETS = ["HM101", "EMS", "IBRC", "JCVI"]
calls = cl[[s + "_call" for s in SETS]]
n6 = (calls == "v6").sum(axis=1); n5 = (calls == "v5").sum(axis=1)
multi = (n6 + n5) >= 2
N["rs_multi"] = int(multi.sum()); N["rs_agree"] = int((multi & ((n6 == 0) | (n5 == 0))).sum()); N["rs_disagree"] = int((multi & (n6 > 0) & (n5 > 0)).sum())
# Mt4.0 vs two-probe read verdict
rv = cl[cl.read_verdict.isin(["v6", "v5"])]
ag = pd.crosstab(rv.mt4_allele, rv.read_verdict)
print("\n== Mt4.0 allele x two-probe read verdict (clusters)"); print(ag.to_string())
N["mt6_agree"] = int(ag.loc["v6", "v6"]); N["mt6_n"] = int(ag.loc["v6"].sum())
# single 1-bp insertions, run >= 8, Mt4.0 = v5
one = m[(m.n_events == 1) & m.usable.eq("yes")]
x = one[(one.type == "INS") & (one.len == 1) & one.mt4_allele.eq("v5") & one.read_verdict.isin(["v6", "v5"])]
runb = pd.cut(x.homopolymer_run, [-1, 7, 11, 19, 99], labels=["<8", "8-11", "12-19", ">=20"])
print("\n== single 1-bp insertions where Mt4.0 has the v5 length, by two-probe read verdict and run:"); print(pd.crosstab(runb, x.read_verdict).to_string())
allmt5 = cl[cl.mt4_allele.eq("v5") & cl.read_verdict.isin(["v6", "v5"])]
print("   all clusters with Mt4.0 = v5 and a two-probe verdict:", allmt5.read_verdict.value_counts().to_dict())
# EMS alone on release-1 corrections
e = cl[cl.release1_decision.eq("corrected") & cl.EMS_call.isin(["v6", "v5"])]
N["ems_v6"] = int((e.EMS_call == "v6").sum()); N["ems_n"] = len(e)
# direction table
f = m[first & m.type.ne("SNV")]
d = pd.crosstab(f.context_shorter_allele, f.type).reindex(columns=["INS", "DEL"]).fillna(0).astype(int)
mine = {k: (int(r.INS), int(r.DEL)) for k, r in d.iterrows()}
theirs = {}
for l in list(open(O + "/context_like_for_like.tsv"))[1:]:
    a = l.rstrip("\n").split("\t"); theirs[a[0]] = (int(a[1]), int(a[2]))
print("\n== direction table identical to context_like_for_like.tsv:", mine == theirs, "| rows:", len(mine))
# evidence tables by context (first alignment)
def evtab(df):
    cat = np.where(df.decision.eq("corrected") & df.evidence.eq("reads"), "Reads: v6", np.where(df.decision.ne("corrected") & df.evidence.eq("reads"), "Reads: v5",
          np.where(df.decision.eq("corrected") & df.evidence.eq("Mt4.0"), "Mt4.0: v6", np.where(df.decision.ne("corrected") & df.evidence.eq("Mt4.0"), "Mt4.0: v5",
          np.where(df.evidence.eq("class rule"), "Class rule", "Unresolved")))))
    t = pd.crosstab(df.context_shorter_allele, cat).reindex(columns=["Reads: v6", "Reads: v5", "Mt4.0: v6", "Mt4.0: v5", "Class rule", "Unresolved"]).fillna(0).astype(int)
    t.insert(0, "Differences", t.sum(axis=1)); t.loc["ALL"] = t.sum(); return t
ins1 = m[first & m.type.eq("INS") & (m.len < 50)]
print("\n== insertions of 1-49 bp, first alignment, by context (section 2.2, Evidence 2)"); print(evtab(ins1).to_string())
ins2 = m[~first & m.type.eq("INS") & (m.len < 50)]
print("\n== insertions of 1-49 bp, second alignment"); print(evtab(ins2).loc[["ALL"]].to_string())
dl = m[m.type.eq("DEL") & (m.len < 50)]
print("\n== deletions of 1-49 bp (section 2.3): all, first, second"); print(evtab(dl).loc[["ALL"]].to_string()); print(evtab(dl[dl.found_in.eq("first alignment")]).to_string()); print(evtab(dl[dl.found_in.ne("first alignment")]).loc[["ALL"]].to_string())
sv = m[m.type.eq("SNV")]
org = sv[sv.organelle_like.eq("True")]; els = sv[sv.organelle_like.ne("True")]
def sv_tab(df):
    return Counter(np.where(df.decision.eq("corrected"), "corrected: " + df.evidence, np.where(df.evidence.ne(""), "kept: " + df.evidence, "unresolved")))
print("\n== single-base differences (section 2.4)")
print("organelle-derived:", len(org), dict(sv_tab(org)))
print("elsewhere:", len(els), "first", int(els.found_in.eq("first alignment").sum()), "second", int(els.found_in.ne("first alignment").sum()), dict(sv_tab(els)))
u = els[els.decision.ne("corrected") & els.evidence.eq("")]
print("   unresolved elsewhere:", len(u), "| one or both probes not unique:", int(u.uniq.isin(["neither", "v5 only", "v6 only"]).sum()), "| no probe:", int(u.usable.ne("yes").sum()), "| both unique:", int(u.uniq.eq("both").sum()))
# unresolved by why
un = m[m.cat.eq("kept as v5 | unresolved")].copy()
un["why"] = un.rule
t = pd.crosstab(un.why, un.type).reindex(columns=["INS", "DEL", "SNV"]).fillna(0).astype(int); t["All"] = t.sum(axis=1); t.loc["TOTAL"] = t.sum()
print("\n== unresolved differences by my rule label (section 4.3)"); print(t.to_string())
big = m[m.len >= 50]; print("\n>= 50 bp:", len(big), big.type.value_counts().to_dict())
print("\n== numbers"); 
old = dict(l.rstrip("\n").split("\t")[:2] for l in open(O + "/numbers.tsv") if "\t" in l)
for k, v in N.items():
    k0 = k.split("(")[0]
    o = old.get(k0, old.get({"n_ins": "n_ins", "n_del": "n_del"}.get(k0, ""), ""))
    print(f"{k}\t{v}\tnumbers.tsv: {o}\t{'' if o == '' else ('same' if str(v) == o else 'DIFFERENT')}")
# corrections_summary.tsv
cs = pd.read_csv(O + "/corrections_summary.tsv", sep="\t")
mine = Counter()
for r in m.itertuples():
    t = "SNV" if r.type == "SNV" else ("insertion in v6" if r.type == "INS" else "deletion in v6")
    mine[(r.decision, r.evidence or "-", t)] += 1
    mine[("release 1 -> release 2", (r.release1_decision or "candidate") + " -> " + r.decision, t)] += 1
theirs = {(r.decision, r.evidence, r.type): int(r.differences) for r in cs.itertuples()}
print("\ncorrections_summary.tsv identical to my grouping:", dict(mine) == theirs)
