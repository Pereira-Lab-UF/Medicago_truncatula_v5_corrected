#!/usr/bin/env python3
"""Compare the same RNA-seq reads processed on v5 (r1.9 counting GTF) and v6 (+ organelle add-on, counting GTF).

Inputs: counts/<sample>_{v5,v6org}.txt[.summary], counts/<sample>_*.assign.gz (featureCounts -R CORE), stats/*.contigs.tsv.
Outputs (out/): mapping.tsv, components.tsv (v5<->v6 gene groups with counts), concordance.txt, de_v5.tsv, de_v6.tsv,
de_compare.txt, readflow.txt. Run with the venv python (pydeseq2).
"""
import collections
import csv
import gzip
import os
import sys

import numpy as np
import pandas as pd

R = os.path.dirname(os.path.abspath(__file__))
S = os.path.abspath(os.path.join(R, "..", ".."))
REPO = "/home/user/Medicago_truncatula_v5_fix_gene_description"
OUT = os.path.join(R, "out")
os.makedirs(OUT, exist_ok=True)
SAMPLES = ["root_0h_r1", "root_0h_r2", "root_0h_r3", "root_48h_r1", "root_48h_r2", "root_48h_r3", "shoot_48h_r1"]
ROOT = SAMPLES[:6]
csv.field_size_limit(10 ** 9)
log = open(os.path.join(OUT, "report.txt"), "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.write(s + "\n")


# ---------------- 1. mapping and assignment
rows = []
for smp in SAMPLES:
    for g in ("v5", "v6org"):
        summ = dict(l.split("\t") for l in open(f"{R}/counts/{smp}_{g}.txt.summary").read().splitlines()[1:])
        summ = {k: int(v) for k, v in summ.items()}
        cont = pd.read_csv(f"{R}/stats/{smp}_{g}.contigs.tsv", sep="\t")
        tot = int(cont["total_pairs"].iloc[0])
        unm = int(cont.loc[cont.contig == "*unmapped", "pairs_primary_R1"].sum())
        org = int(cont.loc[cont.contig.isin(["MtrunA17CP", "MtrunA17MT"]), "pairs_primary_R1"].sum())
        chr0 = int(cont.loc[cont.contig.str.startswith("MtrunA17Chr0"), "pairs_primary_R1"].sum())
        q10 = int(cont["mapq10"].sum())
        rows.append(dict(sample=smp, genome=g, pairs=tot, mapped=tot - unm, mapq10=q10, organelle=org, unplaced_contigs=chr0,
                         assigned=summ["Assigned"], no_feature=summ["Unassigned_NoFeatures"], ambiguous=summ["Unassigned_Ambiguity"],
                         low_mapq=summ["Unassigned_MappingQuality"]))
mp = pd.DataFrame(rows)
for c in ("mapped", "mapq10", "organelle", "assigned", "no_feature", "ambiguous", "low_mapq"):
    mp[c + "_pct"] = (100 * mp[c] / mp["pairs"]).round(2)
mp.to_csv(f"{OUT}/mapping.tsv", sep="\t", index=False)
say("== mapping / assignment (% of 3M pairs)")
say(mp[["sample", "genome", "mapped_pct", "mapq10_pct", "organelle_pct", "assigned_pct", "no_feature_pct", "ambiguous_pct",
        "low_mapq_pct"]].to_string(index=False))
m = mp.groupby("genome")[["mapped_pct", "mapq10_pct", "assigned_pct", "no_feature_pct", "ambiguous_pct", "low_mapq_pct"]].mean().round(2)
say(m.to_string())


# ---------------- 2. count matrices
def counts(g):
    d = {}
    for smp in SAMPLES:
        t = pd.read_csv(f"{R}/counts/{smp}_{g}.txt", sep="\t", comment="#", usecols=[0, 6], index_col=0)
        d[smp] = t.iloc[:, 0]
    return pd.DataFrame(d)


c5, c6 = counts("v5"), counts("v6org")
c5.to_csv(f"{OUT}/counts_v5.tsv", sep="\t")
c6.to_csv(f"{OUT}/counts_v6.tsv", sep="\t")

# ---------------- 3. v5 <-> v6 gene components (union-find over v5_to_v6 and v6 v5_gene_ids)
par = {}


def find(x):
    par.setdefault(x, x)
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


def union(a, b):
    par[find(a)] = find(b)


m5 = pd.read_csv(f"{REPO}/results/t2t/v5_to_v6.tsv", sep="\t", dtype=str).fillna("")
v6t = pd.read_csv(f"{S}/t2t/out/v6_genes_reviewed.tsv", sep="\t", dtype=str, usecols=["gene_id", "gene_class", "relation_to_v5", "v5_gene_ids",
                                                                                         "corrected_description", "transcript_evidence"]).fillna("")
for g in c5.index:
    find("5:" + g)
for g in c6.index:
    find("6:" + g)
for _, r in m5.iterrows():
    for x in filter(None, r.v6_gene_ids.split(";")):
        union("5:" + r.v5_gene_id, "6:" + x)
for _, r in v6t.iterrows():
    for x in filter(None, r.v5_gene_ids.split(";")):
        union("6:" + r.gene_id, "5:" + x)
comp = collections.defaultdict(lambda: {"v5": [], "v6": []})
for node in list(par):
    k = find(node)
    comp[k]["v5" if node.startswith("5:") else "v6"].append(node[2:])
v6rel = dict(zip(v6t.gene_id, v6t.relation_to_v5))
v6cls = dict(zip(v6t.gene_id, v6t.gene_class))
v5s = dict(zip(m5.v5_gene_id, m5.status))
lib5 = c5[ROOT].sum(); lib6 = c6[ROOT].sum()
rows = []
for k, d in comp.items():
    a5 = [g for g in d["v5"] if g in c5.index]
    a6 = [g for g in d["v6"] if g in c6.index]
    n5, n6 = len(d["v5"]), len(d["v6"])
    if n5 and n6:
        rels = {v6rel.get(g, "") for g in d["v6"]}
        typ = ("1:1 " + "/".join(sorted(rels))) if n5 == 1 and n6 == 1 else f"{'1' if n5 == 1 else 'n'}:{'1' if n6 == 1 else 'n'}"
    elif n6:
        typ = "v6 only (" + "/".join(sorted({v6rel.get(g, "") for g in d["v6"]})) + ")"
    else:
        typ = "v5 only (" + "/".join(sorted({v5s.get(g, "?").split(";")[0] for g in d["v5"]})) + ")"
    s5 = c5.loc[a5, ROOT].sum() if a5 else pd.Series(0, index=ROOT)
    s6 = c6.loc[a6, ROOT].sum() if a6 else pd.Series(0, index=ROOT)
    rows.append(dict(component=k, type=typ, v5_genes=";".join(sorted(d["v5"])), v6_genes=";".join(sorted(d["v6"])),
                     v6_classes=";".join(sorted({v6cls.get(g, "") for g in d["v6"]})),
                     v5_cpm=float((s5 / lib5 * 1e6).mean()), v6_cpm=float((s6 / lib6 * 1e6).mean()),
                     v5_reads=int(s5.sum()), v6_reads=int(s6.sum())))
cp = pd.DataFrame(rows)
cp["log2_v6_v5"] = np.log2((cp.v6_cpm + 1) / (cp.v5_cpm + 1))
cp.to_csv(f"{OUT}/components.tsv", sep="\t", index=False)
say("\n== v5<->v6 gene groups (root samples, mean CPM)")
cp["typ2"] = cp.type.str.replace(r" \(.*", "", regex=True).where(~cp.type.str.startswith("1:1"), cp.type)
expressed = cp[(cp.v5_cpm >= 1) | (cp.v6_cpm >= 1)]
tab = expressed.groupby("type").agg(groups=("type", "size"), v5_reads=("v5_reads", "sum"), v6_reads=("v6_reads", "sum"),
                                    median_abs_log2=("log2_v6_v5", lambda x: float(np.median(np.abs(x)))),
                                    frac_change_gt_1_5x=("log2_v6_v5", lambda x: float(np.mean(np.abs(x) > np.log2(1.5)))))
tab["v5_read_pct"] = (100 * tab.v5_reads / cp.v5_reads.sum()).round(2)
tab["v6_read_pct"] = (100 * tab.v6_reads / cp.v6_reads.sum()).round(2)
say(tab.sort_values("v6_reads", ascending=False).to_string())
one = expressed[expressed.type.str.startswith("1:1")]
say(f"\n1:1 expressed groups: {len(one)}; Pearson r of log2(CPM+1) = {np.corrcoef(np.log2(one.v5_cpm + 1), np.log2(one.v6_cpm + 1))[0, 1]:.4f}; "
    f">1.5x different: {int((np.abs(one.log2_v6_v5) > np.log2(1.5)).sum())} ({100 * np.mean(np.abs(one.log2_v6_v5) > np.log2(1.5)):.1f}%); "
    f">2x: {int((np.abs(one.log2_v6_v5) > 1).sum())}")
for t in sorted(one.type.unique()):
    o = one[one.type == t]
    say(f"  {t}: {len(o)} groups, >1.5x different {100 * np.mean(np.abs(o.log2_v6_v5) > np.log2(1.5)):.1f}%, >2x {100 * np.mean(np.abs(o.log2_v6_v5) > 1):.1f}%")
newg = cp[cp.type.str.startswith("v6 only")]
say(f"\nv6-only gene groups: {len(newg)}; expressed (mean CPM >= 1): {int((newg.v6_cpm >= 1).sum())}; reads {100 * newg.v6_reads.sum() / cp.v6_reads.sum():.2f}% of v6 assigned")
say(newg[newg.v6_cpm >= 1].groupby("v6_classes").size().sort_values(ascending=False).head(12).to_string())

# ---------------- 4. differential expression, root 48 h vs 0 h, on each genome
from pydeseq2.dds import DeseqDataSet  # noqa: E402
from pydeseq2.ds import DeseqStats  # noqa: E402

meta = pd.DataFrame({"condition": ["h0"] * 3 + ["h48"] * 3}, index=ROOT)


def de(cnt, tag):
    x = cnt[ROOT]
    x = x[x.sum(axis=1) >= 10].T.astype(int)
    dds = DeseqDataSet(counts=x, metadata=meta, design="~condition", quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", "h48", "h0"], quiet=True)
    st.summary()
    res = st.results_df
    res.to_csv(f"{OUT}/de_{tag}.tsv", sep="\t")
    return res


r5, r6 = de(c5, "v5"), de(c6, "v6")


def sig(r):
    return set(r.index[(r.padj < 0.05) & (r.log2FoldChange.abs() >= 1)])


s5, s6 = sig(r5), sig(r6)
say(f"\n== DE root 48h vs 0h (padj<0.05, |log2FC|>=1): v5 {len(s5)} genes, v6 {len(s6)} genes")
g2c5 = {g: k for k, d in comp.items() for g in d["v5"]}
g2c6 = {g: k for k, d in comp.items() for g in d["v6"]}
c_s5 = {g2c5[g] for g in s5}
c_s6 = {g2c6[g] for g in s6}
both = c_s5 & c_s6
say(f"as gene groups: v5 {len(c_s5)}, v6 {len(c_s6)}, shared {len(both)} (Jaccard {len(both) / len(c_s5 | c_s6):.3f}); "
    f"v5-only {len(c_s5 - c_s6)}, v6-only {len(c_s6 - c_s5)}")
cpi = cp.set_index("component")


def why(k, side):
    t = cpi.loc[k, "type"]
    return t


say("v6-only DE groups by group type: " + str(collections.Counter(why(k, 6) for k in c_s6 - c_s5).most_common(10)))
say("v5-only DE groups by group type: " + str(collections.Counter(why(k, 5) for k in c_s5 - c_s6).most_common(10)))
# near-threshold check: among discordant groups, how many are borderline in the other genome (padj < 0.2 and |lfc|>=0.8)
def borderline(r, genes):
    rr = r.reindex([g for g in genes if g in r.index])
    return bool(((rr.padj < 0.2) & (rr.log2FoldChange.abs() >= 0.8)).any())


bl6 = sum(borderline(r5, comp[k]["v5"]) for k in c_s6 - c_s5)
bl5 = sum(borderline(r6, comp[k]["v6"]) for k in c_s5 - c_s6)
say(f"of the v6-only DE groups, {bl6} are borderline in v5 (padj<0.2 & |lfc|>=0.8); of the v5-only, {bl5} are borderline in v6")
lfc = []
for k in both:
    g5 = [g for g in comp[k]["v5"] if g in s5]
    g6 = [g for g in comp[k]["v6"] if g in s6]
    lfc.append((r5.loc[g5, "log2FoldChange"].mean(), r6.loc[g6, "log2FoldChange"].mean()))
lfc = np.array(lfc)
say(f"shared DE groups: log2FC correlation {np.corrcoef(lfc[:, 0], lfc[:, 1])[0, 1]:.4f}; sign agreement {np.mean(np.sign(lfc[:, 0]) == np.sign(lfc[:, 1])):.4f}")
# top v6-only DE genes with description
v6desc = dict(zip(v6t.gene_id, v6t.corrected_description))
rows = []
for k in c_s6 - c_s5:
    for g in comp[k]["v6"]:
        if g in s6:
            rows.append((g, cpi.loc[k, "type"], round(r6.loc[g, "log2FoldChange"], 2), f"{r6.loc[g, 'padj']:.2e}", round(r6.loc[g, "baseMean"], 1),
                         v6desc.get(g, "")[:70], cpi.loc[k, "v5_genes"][:60]))
rows.sort(key=lambda x: -x[4])
pd.DataFrame(rows, columns=["v6_gene", "group_type", "log2FC", "padj", "baseMean", "description", "v5_genes"]).to_csv(f"{OUT}/de_v6_only.tsv", sep="\t", index=False)
say("top v6-only DE genes:")
for r in rows[:25]:
    say("  ", *r)

# ---------------- 5. read flow for one sample (v5 assignment -> v6 assignment of the same read pair)
def core(path):
    d = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d[f[0]] = f[3] if f[1] == "Assigned" else f[1]
    return d


a5 = core(f"{R}/counts/root_0h_r1_v5.assign.gz")
a6 = core(f"{R}/counts/root_0h_r1_v6org.assign.gz")
flow = collections.Counter()
for rd, x5 in a5.items():
    x6 = a6.get(rd, "missing")
    k5 = "assigned" if not x5.startswith("Unassigned") else x5
    k6 = "assigned" if not x6.startswith("Unassigned") and x6 != "missing" else x6
    if k5 == "assigned" and k6 == "assigned":
        flow["assigned in both: same gene group" if g2c5.get(x5) == g2c6.get(x6) else "assigned in both: DIFFERENT gene group"] += 1
    else:
        flow[f"v5 {k5} -> v6 {k6}"] += 1
tot = sum(flow.values())
say("\n== read flow, root_0h_r1 (read pairs)")
for k, v in flow.most_common(14):
    say(f"  {v:9d} {100 * v / tot:6.2f}%  {k}")
log.close()
