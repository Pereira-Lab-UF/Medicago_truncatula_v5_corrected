#!/usr/bin/env python3
"""v5c step 8b (release 2): fill the numbers of the bundle README, of the issue report and of the audit's closing
section from the build, so that the text cannot drift from the files.

Every {{token}} of a template must be known (the script stops otherwise). All scalar numbers are also written to a
table. Statements about named genes are asserted against the build before they are written.

Usage: C8b_readme.py <bundle_dir> <build_dir> <out numbers.tsv> <short> <template> <out> [<template> <out> ...]
  <bundle_dir>  the bundle of the first C8 pass (GTFs, sequences, tables)
  <build_dir>   <data_dir>/v5c2 (decisions, read test, genome summary, assembly, validation)
"""
import ast
import collections
import csv
import datetime
import gzip
import os
import re
import sys

B, O, NUM, SHORT = sys.argv[1:5]
PAIRS = list(zip(sys.argv[5::2], sys.argv[6::2]))
NAME = os.path.basename(os.path.normpath(B)).replace("_bundle", "")
csv.field_size_limit(10 ** 9)
N = collections.OrderedDict()
T3 = ("INS", "DEL", "SNV")


def tsv(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def fmt(x):
    return f"{x:,}" if isinstance(x, int) else str(x)


def pct(a, b, d=1):
    return f"{100 * a / b:.{d}f}" if b else "–"


def row(*cells):
    return "| " + " | ".join(fmt(c) if not isinstance(c, str) else c for c in cells) + " |"


N["name"], N["short"], N["build_date"] = NAME, SHORT, datetime.date.today().isoformat()
if os.path.exists(os.path.join(O, "build_date.txt")):                 # written by run_v5c.sh when the bundle is built
    N["build_date"] = open(os.path.join(O, "build_date.txt")).read().strip()
# ================================================================ genome
gs = tsv(os.path.join(O, "genome_summary.tsv"))
lcol = [c for c in gs[0] if c.endswith("_length") and c != "v5_length"][0]
N["v5_bp"] = sum(int(r["v5_length"]) for r in gs)
N["new_bp"] = sum(int(r[lcol]) for r in gs)
chrom = [int(r["net_change_bp"]) for r in gs if re.fullmatch(r"MtrunA17Chr[1-8]", r["sequence"])]
N["chr_min_kb"], N["chr_max_kb"] = f"{min(chrom) / 1000:.1f}", f"{max(chrom) / 1000:.1f}"
corr = tsv(os.path.join(O, "corrections.tsv"))
N["n_ins"] = sum(r["type"] == "INS" for r in corr)
N["ins_bp"] = sum(int(r["len"]) for r in corr if r["type"] == "INS")
N["n_del"] = sum(r["type"] == "DEL" for r in corr)
N["del_bp"] = sum(int(r["len"]) for r in corr if r["type"] == "DEL")
N["n_snv"] = sum(r["type"] == "SNV" for r in corr)
N["n_corr"] = len(corr)
dd = tsv(os.path.join(O, "differences_decisions.tsv"))
ev = {r["cluster"]: r for r in tsv(os.path.join(O, "reads", "evidence.clusters.tsv"))}
N["n_diff"] = len(dd)
N["n_clusters"] = len(ev)
for r in dd:
    r["first"] = r["found_in"].startswith("first")
    r["n"] = int(r["len"])
    if r["decision"] == "corrected":
        r["g"] = {"reads": "c_reads", "Mt4.0": "c_mt4", "class rule": "c_rule", "long reads": "c_hifi"}[r["evidence"]]
    elif r["evidence"] == "reads":
        r["g"] = "k_reads"
    elif r["evidence"] == "Mt4.0":
        r["g"] = "k_mt4"
    elif r["evidence"] == "long reads":
        r["g"] = "k_hifi"
    elif r["reason"].startswith("difference of 50 bp"):
        r["g"] = "k_big"
    elif r["reason"].startswith("organelle genome"):
        r["g"] = "k_org"
    else:
        r["g"] = "k_unres"
    c = r["context_shorter_allele"]
    if r["type"] == "SNV":
        r["ctx"] = "S1" if r["organelle_like"] == "True" else "S2"
    elif c == ">= 50 bp":
        r["ctx"] = "Z"
    elif c.startswith("1 bp"):
        r["ctx"] = {"0": "A", "1": "A", "2-3": "A", "4-7": "B", "8-11": "C", "12-19": "D", "20-21": "E", "22-29": "F", ">=30": "G"}[c.split("run of ")[1]]
    elif "2-bp unit, >= 3" in c:
        r["ctx"] = "H"
    elif "3-6-bp unit, >= 3" in c:
        r["ctx"] = "I"
    elif "added to a homopolymer" in c:
        r["ctx"] = "J"
    elif "no copy present" in c:
        r["ctx"] = "K"
    else:
        r["ctx"] = "L"
assert not any(r["g"] == "k_org" for r in dd)
CTX = collections.OrderedDict([("A", "1 bp, run of 0–3"), ("B", "1 bp, run of 4–7"), ("C", "1 bp, run of 8–11"), ("D", "1 bp, run of 12–19"),
                               ("E", "1 bp, run of 20–21"), ("F", "1 bp, run of 22–29"), ("G", "1 bp, run of 30 or more"),
                               ("H", "Dinucleotide repeat of ≥ 3 copies"), ("I", "3–6-bp unit, ≥ 3 copies"),
                               ("J", "2–49 bp added to a homopolymer"), ("K", "2–49 bp, no copy of the unit present"), ("L", "2–49 bp, other")])
GR = ("c_reads", "c_mt4", "c_rule", "c_hifi", "k_reads", "k_mt4", "k_hifi", "k_unres", "k_big")
CORR = ("c_reads", "c_mt4", "c_rule", "c_hifi")


def count(**kw):
    """number of differences matching all conditions (type, first, g, ctx; a value may be a tuple of alternatives)"""
    n = 0
    for r in dd:
        ok = True
        for k, v in kw.items():
            x = r[k]
            if isinstance(v, tuple):
                if x not in v:
                    ok = False
                    break
            elif x != v:
                ok = False
                break
        n += ok
    return n


N["n_first"], N["n_ext"] = count(first=True), count(first=False)
for t in T3:
    N[f"n_first_{t.lower()}"], N[f"n_ext_{t.lower()}"] = count(first=True, type=t), count(first=False, type=t)
# ---- overall decision table
LAB = [("Corrected", "Independent reads carry the v6 haplotype", "c_reads"), ("Corrected", "Mt4.0 carries the v6 haplotype", "c_mt4"),
       ("Corrected", "Class rule", "c_rule"),
       ("Corrected", "Long-read rule: the long reads of the v6 plant carry the v6 haplotype, in a class of v5 errors", "c_hifi"), None,
       ("Kept as v5", "Independent reads carry the v5 haplotype (difference specific to v6)", "k_reads"),
       ("Kept as v5", "Mt4.0 carries the v5 haplotype", "k_mt4"),
       ("Kept as v5", "The long reads of the v6 plant carry the v5 haplotype (error of the v6 assembly)", "k_hifi"),
       ("Kept as v5", "Unresolved: the evidence does not decide", "k_unres"),
       ("Kept as v5", "Difference of 50 bp or more", "k_big")]
rows = []
for x in LAB:
    if x is None:
        rows.append("| **Corrected** | | **" + "** | **".join(fmt(count(type=t, g=CORR)) for t in T3) + f"** | **{fmt(len(corr))}** |")
        continue
    v = [count(type=t, g=x[2]) for t in T3]
    rows.append(row(x[0], x[1], *[n if (n or x[2] != "k_big") else "–" for n in v], sum(v)))
N["table_decisions_all"] = "\n".join(rows)
N["table_decisions"] = "\n".join(r.rsplit(" | ", 1)[0] + " |" for r in rows)            # README: without the 'All' column
for g in GR:
    N[f"n_{g}"] = count(g=g)
    for t in T3:
        N[f"n_{t.lower()}_{g}"] = count(type=t, g=g)
N["n_corr_reads"], N["n_corr_mt4"], N["n_corr_rule"], N["n_corr_hifi"] = N["n_c_reads"], N["n_c_mt4"], N["n_c_rule"], N["n_c_hifi"]
N["pct_corr_rule"] = pct(N["n_c_rule"], len(corr), 0)
N["pct_corr_hifi"] = pct(N["n_c_hifi"], len(corr), 0)
N["pct_corr_direct"] = pct(N["n_c_reads"] + N["n_c_mt4"], len(corr), 0)
N["n_unresolved"], N["n_structural"] = N["n_k_unres"], N["n_k_big"]
N["n_kept_reads"], N["n_kept_mt4"], N["n_kept_hifi"] = N["n_k_reads"], N["n_k_mt4"], N["n_k_hifi"]
N["n_read_decided"] = N["n_c_reads"] + N["n_k_reads"]
N["n_struct_ins"], N["n_struct_del"] = N["n_ins_k_big"], N["n_del_k_big"]
for t in ("ins", "del"):
    N[f"n_{t}_kept_ev"] = N[f"n_{t}_k_reads"] + N[f"n_{t}_k_mt4"] + N[f"n_{t}_k_hifi"]
    N[f"n_{t}_unres"] = N[f"n_{t}_k_unres"]
    N[f"n_{t}_small"] = count(type=t.upper()) - N[f"n_{t}_k_big"]
# ---- insertions and deletions of the first alignment by context
tot = collections.Counter()
for k, lab in CTX.items():
    v = {g: count(type="INS", first=True, ctx=k, g=g) for g in GR[:-1]}
    tot.update(v)
    N[f"ins1_{k}_n"], N[f"ins1_{k}_reads_v6"], N[f"ins1_{k}_reads_v5"], N[f"ins1_{k}_unres"] = sum(v.values()), v["c_reads"], v["k_reads"], v["k_unres"]
    N[f"ins1_{k}_mt4_v6"], N[f"ins1_{k}_mt4_v5"], N[f"ins1_{k}_rule"] = v["c_mt4"], v["k_mt4"], v["c_rule"]
    N[f"ins1_{k}_hifi"], N[f"ins1_{k}_hifi_v5"] = v["c_hifi"], v["k_hifi"]
    N[f"ins1_{k}_corr"] = sum(v[g] for g in CORR)
    N[f"ins1_{k}_reads_pct"] = pct(v["c_reads"], v["c_reads"] + v["k_reads"])
# the columns of the table are: differences, reads v6, reads v5, Mt4.0 v6, Mt4.0 v5, class rule, long-read rule,
# long reads v5, unresolved
rows = []
for k, lab in CTX.items():
    hp8 = k in "CDEFG"
    rows.append(row(lab, N[f"ins1_{k}_n"], N[f"ins1_{k}_reads_v6"], N[f"ins1_{k}_reads_v5"], N[f"ins1_{k}_mt4_v6"],
                    "–" if hp8 and not N[f"ins1_{k}_mt4_v5"] else N[f"ins1_{k}_mt4_v5"], N[f"ins1_{k}_rule"], N[f"ins1_{k}_hifi"],
                    N[f"ins1_{k}_hifi_v5"], N[f"ins1_{k}_unres"]))
rows.append("| **All** | **" + "** | **".join(fmt(x) for x in (sum(tot.values()), tot["c_reads"], tot["k_reads"], tot["c_mt4"], tot["k_mt4"],
                                                              tot["c_rule"], tot["c_hifi"], tot["k_hifi"], tot["k_unres"])) + "** |")
N["table_ins_evidence"] = "\n".join(rows)
N["ins1_n"], N["ins1_reads_v6"], N["ins1_reads_v5"] = sum(tot.values()), tot["c_reads"], tot["k_reads"]
N["ins1_reads_n"] = tot["c_reads"] + tot["k_reads"]
N["ins1_reads_pct"] = pct(tot["c_reads"], N["ins1_reads_n"])
N["ins1_unres"], N["ins1_hifi"] = tot["k_unres"], tot["c_hifi"]
hp = [float(N[f"ins1_{k}_reads_pct"]) for k in "ABCDI"]
N["ins_pct_hp_min"], N["ins_pct_hp_max"] = f"{min(hp):.1f}", f"{max(hp):.1f}"
N["ins_pct_dinuc"], N["ins_pct_hpmulti"] = pct(N["ins1_H_reads_v6"], N["ins1_H_reads_v6"] + N["ins1_H_reads_v5"], 0), \
    pct(N["ins1_J_reads_v6"], N["ins1_J_reads_v6"] + N["ins1_J_reads_v5"], 0)
N["dinuc_mt4_pct"] = pct(N["ins1_H_mt4_v6"], N["ins1_H_mt4_v6"] + N["ins1_H_mt4_v5"], 0)
N["dinuc_kept_ev"] = N["ins1_H_reads_v5"] + N["ins1_H_mt4_v5"]
N["unres_hp20"] = N["ins1_E_unres"] + N["ins1_F_unres"] + N["ins1_G_unres"]
N["hp20_hifi"] = N["ins1_E_hifi"] + N["ins1_F_hifi"] + N["ins1_G_hifi"]
N["hp22_hifi"] = N["ins1_F_hifi"] + N["ins1_G_hifi"]
N["dinuc_hifi"], N["hpmulti_hifi"], N["dinuc_unres"] = N["ins1_H_hifi"], N["ins1_J_hifi"], N["ins1_H_unres"]
N["hp22_mt4"] = N["ins1_F_mt4_v6"] + N["ins1_G_mt4_v6"]
N["hp20_mt4"] = N["ins1_E_mt4_v6"] + N["ins1_F_mt4_v6"] + N["ins1_G_mt4_v6"]
N["hp20_reads"] = N["ins1_E_reads_v6"] + N["ins1_F_reads_v6"] + N["ins1_G_reads_v6"]
for a in ("ins", "del"):
    t = a.upper()
    v = {g: count(type=t, first=False, g=g) for g in GR}
    N[f"{a}2_n"], N[f"{a}2_reads_v6"], N[f"{a}2_mt4_v6"], N[f"{a}2_rule"] = sum(v.values()) - v["k_big"], v["c_reads"], v["c_mt4"], v["c_rule"]
    N[f"{a}2_reads_v5"], N[f"{a}2_mt4_v5"], N[f"{a}2_unres"] = v["k_reads"], v["k_mt4"], v["k_unres"]
    N[f"{a}2_hifi"], N[f"{a}2_hifi_v5"] = v["c_hifi"], v["k_hifi"]
    N[f"{a}2_kept_ev"] = v["k_reads"] + v["k_mt4"] + v["k_hifi"]
    N[f"{a}2_corr"] = sum(v[g] for g in CORR)
    assert v["c_rule"] == 0, "no class rule in the second alignment"
v = {g: count(type="DEL", first=True, g=g) for g in GR}
N["del1_n"] = sum(v.values()) - v["k_big"]
N["table_del_evidence"] = "\n".join([row("First alignment", N["del1_n"], v["c_reads"], v["k_reads"], v["c_mt4"], v["k_mt4"], v["c_rule"],
                                         v["c_hifi"], v["k_hifi"], v["k_unres"]),
                                     row("Second alignment", N["del2_n"], N["del2_reads_v6"], N["del2_reads_v5"], N["del2_mt4_v6"],
                                         N["del2_mt4_v5"], N["del2_rule"], N["del2_hifi"], N["del2_hifi_v5"], N["del2_unres"])])
N["del1_reads_v6"], N["del1_reads_v5"], N["del1_hifi"], N["del1_unres"] = v["c_reads"], v["k_reads"], v["c_hifi"], v["k_unres"]
N["del_reads_pct"] = pct(N["n_del_c_reads"], N["n_del_c_reads"] + N["n_del_k_reads"], 0)
d36 = [r for r in dd if r["type"] == "DEL" and r["first"] and r["context_shorter_allele"] == "2-49 bp, 3-6-bp unit, 1-2 copies" and r["evidence"] == "reads"]
N["del36_v6"], N["del36_n"] = sum(r["decision"] == "corrected" for r in d36), len(d36)
# ---- single-base differences
for k, lab in (("S1", "org"), ("S2", "else")):
    v = {g: count(type="SNV", ctx=k, g=g) for g in GR}
    N[f"n_{lab}"] = sum(v.values())
    N[f"{lab}_reads_v6"], N[f"{lab}_reads_n"] = v["c_reads"], v["c_reads"] + v["k_reads"]
    N[f"{lab}_reads_v5"] = v["k_reads"]
    N[f"{lab}_c_mt4"], N[f"{lab}_c_rule"], N[f"{lab}_k_mt4"], N[f"{lab}_unres"] = v["c_mt4"], v["c_rule"], v["k_mt4"], v["k_unres"]
    N[f"{lab}_c_hifi"], N[f"{lab}_k_hifi"] = v["c_hifi"], v["k_hifi"]
    N[f"n_{lab}_corr"] = sum(v[g] for g in CORR)
    N[f"n_{lab}_kept_ev"] = v["k_reads"] + v["k_mt4"] + v["k_hifi"]
N["else_mt4_n"] = N["else_c_mt4"] + N["else_k_mt4"]
N["n_else_first"], N["n_else_ext"] = count(type="SNV", ctx="S2", first=True), count(type="SNV", ctx="S2", first=False)
assert N["else_c_rule"] == 0
# ---- unresolved by reason
cat = collections.Counter()
for r in dd:
    if r["g"] == "k_unres":
        u = ev.get(r["probe_cluster"], {}).get("uniq", "none")
        k = "unique" if u == "both" else "noprobe" if u in ("not usable", "none") else "multi"
        cat[(k, r["type"])] += 1
        if r["type"] == "SNV" and r["ctx"] == "S2":
            cat[("else", k)] += 1
URL = [("unique", ""), ("multi", ""), ("noprobe", "")]
for k, _ in URL:
    N[f"unres_{k}"] = sum(cat[(k, t)] for t in T3)
# the reason that C2 wrote for each unresolved difference, grouped
UR = [("veto", "withdrawn by the re-alignment check", "The re-alignment check did not confirm a correction by a presence test, a class rule or the long-read rule"),
      ("hifi", ("long reads of the v6 plant carry the v5 haplotype", "long reads of the v6 plant carry both haplotypes",
                "long reads of the v6 plant carry a third haplotype"),
       "A rule would correct, but the long reads of the v6 plant do not carry the v6 haplotype at the locus (they carry the v5 haplotype, both, or a third one)"),
      ("reads", ("read sets disagree", "carry both haplotypes", "and not the v6 haplotype", "lean to the v5 allele", "and none carries the v6 haplotype"),
       "The independent reads speak against a change, without deciding: both haplotypes in the reads, read sets that disagree, or the v5 haplotype in the few reads there are"),
      ("copies", ("v6 carries the v5 haplotype", "possibly a difference between copies"),
       "Possibly a difference between copies: v6 itself carries the v5 haplotype elsewhere, as often as v5 or more"),
      ("big", ("difference of 50 bp or more", "bp from a difference of"), "In one cluster with a difference of 50 bp or more, or closer to it than it is long"),
      ("highcopy", "sequence with more than", "High-copy sequence (more than 20 copies), where the class rules and the long-read rule are not applied"),
      ("depth", "more than twice the number at control windows",
       "A rule would correct, but more than twice the expected number of long reads is placed at the locus: copies of the sequence that the assemblies hold once"),
      ("second", "found only in the second alignment", "Found only in the second alignment; independent reads and Mt4.0 do not decide and the long-read rule does not apply"),
      ("class", ("its class is not corrected by rule", "Mt4.0 has the v5 length", "RNA-seq supported"),
       "Independent reads and Mt4.0 do not decide, and no rule applies to the class: single-base differences outside organelle-derived copies, single deletions, repeats of 2-bp units, the longest homopolymers, and differences without a clear verdict of the long reads"),
      ("cluster", ("unresolved cluster of differences", "no probe could be built"), "Cluster of several differences that nothing decides")]
urc = collections.Counter()
for r in dd:
    if r["g"] == "k_unres":
        # the note on an excess of placed long reads, where it only comments on the verdict, is not the reason
        why = re.sub(r" \(\d+ long reads of the v6 plant are placed at this locus[^)]*\)", "", r["reason"])
        k = next((k for k, pat, _ in UR if any(x in why for x in ((pat,) if isinstance(pat, str) else pat))), None)
        assert k, r["reason"]
        urc[(k, r["type"])] += 1
N["table_unresolved"] = "\n".join(row(lab, *[urc[(k, t)] for t in T3], sum(urc[(k, t)] for t in T3)) for k, _, lab in UR)
for k, _, _ in UR:
    N[f"ur_{k}"] = sum(urc[(k, t)] for t in T3)
# the unresolved differences by what the long reads of the v6 plant carry at the locus
lrv = collections.Counter((r.get("long_read_verdict") or "not tested") for r in dd if r["g"] == "k_unres")
N["ur_lr_v6"], N["ur_lr_none"] = lrv["v6"], sum(v for k, v in lrv.items() if k not in ("v6", "v5", "both", "neither"))
N["ur_lr_against"] = lrv["v5"] + lrv["both"] + lrv["neither"]
N["ur_class_lr_v6"] = sum(r["g"] == "k_unres" and r.get("long_read_verdict") == "v6" and
                          any(x in r["reason"] for x in ("its class is not corrected by rule", "Mt4.0 has the v5 length", "RNA-seq supported"))
                          and not any(x in r["reason"] for x in ("v6 carries the v5 haplotype", "possibly a difference between copies")) for r in dd)
N["ur_snv_lr_v6"] = sum(r["g"] == "k_unres" and r.get("long_read_verdict") == "v6" and r["type"] == "SNV" for r in dd)
N["ur_del_lr_v6"] = sum(r["g"] == "k_unres" and r.get("long_read_verdict") == "v6" and r["type"] == "DEL" for r in dd)
N["ur_ins_lr_v6"] = sum(r["g"] == "k_unres" and r.get("long_read_verdict") == "v6" and r["type"] == "INS" for r in dd)
N["org_unres_copies"] = sum(r["type"] == "SNV" and r["organelle_like"] == "True" and r["g"] == "k_unres"
                            and "v6 carries the v5 haplotype" in r["reason"] for r in dd)
lv = collections.Counter(("R2" if r["reason"].startswith("v6 haplotype present") else "R3" if r["reason"].startswith("v5 haplotype absent") else "R")
                         for r in dd if r["decision"] == "corrected" and r["evidence"] == "reads")
N["n_c_R"], N["n_c_R2"], N["n_c_R3"] = lv["R"], lv["R2"], lv["R3"]
# Mt4.0 evidence from the copy placed at the locus (rule M2), and how that allele compares with independent reads
N["n_c_M2"] = sum(r["g"] == "c_mt4" and r["reason"].startswith("the Mt4.0 copy placed at the locus") for r in dd)
N["n_k_M2"] = sum(r["g"] == "k_mt4" and "the Mt4.0 copy that unique sequence places at the locus" in r["reason"] for r in dd)
N["n_c_M"] = N["n_c_mt4"] - N["n_c_M2"]
mxa = {r["cluster"]: r["mt4_allele"] for r in tsv(os.path.join(O, "hifi", "mt4_alleles.tsv"))}
N["mx_clusters"] = len(mxa)
N["mx_v6"], N["mx_v5"] = sum(v == "v6 allele" for v in mxa.values()), sum(v == "v5 allele" for v in mxa.values())
N["mx_none"] = sum(v == "no single placed copy" for v in mxa.values())
N["mx_other"] = N["mx_clusters"] - N["mx_v6"] - N["mx_v5"] - N["mx_none"]
x, seen_c = collections.Counter(), set()
for r in dd:
    c = r["probe_cluster"]
    if not c or c in seen_c or r["evidence"] != "reads" or mxa.get(c) not in ("v6 allele", "v5 allele"):
        continue
    seen_c.add(c)
    multi_ = ev.get(c, {}).get("uniq") != "both"
    k = (mxa[c][:2], "v6" if r["decision"] == "corrected" else "v5")
    x[k] += 1
    if multi_:
        x[("m",) + k] += 1
N["mx6_r6"], N["mx6_n"] = x[("v6", "v6")], x[("v6", "v6")] + x[("v6", "v5")]
N["mx6_pct"] = pct(N["mx6_r6"], N["mx6_n"], 2)
N["mx6m_r6"], N["mx6m_n"] = x[("m", "v6", "v6")], x[("m", "v6", "v6")] + x[("m", "v6", "v5")]
N["mx6m_pct"] = pct(N["mx6m_r6"], N["mx6m_n"], 1)
N["mx5_r5"], N["mx5_n"] = x[("v5", "v5")], x[("v5", "v5")] + x[("v5", "v6")]
# direction of the 1-bp differences in high-copy sequence (C2 writes the table)
dcp = collections.Counter()
for r in tsv(os.path.join(O, "direction_by_probe_copy_number.tsv")):
    run = int(re.search(r"run of (>=)?(\d+)", r["context_on_the_shorter_allele"]).group(2))
    grp = "hp" if 4 <= run < 20 else "lo" if 1 <= run < 4 else "x"
    cp = "u" if r["probe_copies"].startswith("both") else "m" if r["probe_copies"].startswith("2-") else "h"
    dcp[(cp, grp, "i")] += int(r["v6_longer"])
    dcp[(cp, grp, "d")] += int(r["v6_shorter"])
N["dcp_hp_ins"], N["dcp_hp_del"] = dcp[("h", "hp", "i")], dcp[("h", "hp", "d")]
N["dcp_lo_ins"], N["dcp_lo_del"] = dcp[("h", "lo", "i")], dcp[("h", "lo", "d")]
N["dcp_u_hp_ins"], N["dcp_u_hp_del"] = dcp[("u", "hp", "i")], dcp[("u", "hp", "d")]
N["else_unres_multi"] = cat[("else", "multi")]
# ---- class rules
sup = tsv(os.path.join(O, "class_rule_support.tsv"))
rows = []
for r in sup:
    a, b = int(r["read_decided_v5_errors"]), int(r["read_decided_v6_specific"])
    if r["Mt4.0_at_the_site"] != "undecided" or r["class"].startswith("cluster of several"):
        continue
    act = r["class_rule_active"].startswith("yes")
    if a + b >= 20 or act:
        lb = float(r["lower_95pct_bound"] or 0)
        how = "yes" if act else "no (never by rule: the tested sites are in unique sequence, the untested ones are not)" \
            if r["class"].startswith("SNV outside") else "no (the lower bound is under 80 %)" if a / (a + b) >= 0.9 and a + b >= 20 else \
            "no (fewer than 20 tested members)" if a + b < 20 else "no"
        c = r["class"]
        m = re.search(r"run of (>=)?(\d+)", c)
        rank = 0 if c.startswith("SNV in") else 1 if c.startswith("insertion in v6: 1 bp") else 2 if c.startswith("insertion") else 3 if c.startswith("deletion") else 4
        lab = re.sub(r"run of 0$", "not in a repeat", re.sub(r"run of 1$", "next to one identical base", c))
        lab = re.sub(r"(?<=\d)-(?=\d)", "–", lab).replace(">=", "≥")
        rows.append((not act, rank, int(m.group(2)) if m else 0, c, "   " + row(lab[0].upper() + lab[1:], a, b, pct(a, a + b) + " %",
                                                                             f"{100 * lb:.1f} %", how)))
N["table_class_rules"] = "\n".join(x[4] for x in sorted(rows))
S = {(r["class"], r["Mt4.0_at_the_site"]): (int(r["read_decided_v5_errors"]), int(r["read_decided_v6_specific"])) for r in sup}
N["multi_v6"], N["multi_n"] = S[("cluster of several differences", "undecided")][0], sum(S[("cluster of several differences", "undecided")])
dn = [S.get((f"insertion in v6: 2-49 bp, 2-bp unit, {c}", "undecided"), (0, 0)) for c in ("3-19 copies", "20-29 copies", "30 copies or more")]
N["dinuc_cls_pct"] = pct(sum(a for a, _ in dn), sum(a + b for a, b in dn), 0)      # the three classes by copy number together
for c, (a, b) in zip(("3", "20", "30"), dn):
    N[f"dinuc{c}_cls_a"], N[f"dinuc{c}_cls_n"], N[f"dinuc{c}_cls_pct"] = a, a + b, pct(a, a + b, 0) if a + b else "–"
N["hpmulti_cls_pct"] = pct(*[(a, a + b) for a, b in [S[("insertion in v6: 2-49 bp, added to a homopolymer, >= 3 copies", "undecided")]]][0], 0)
x8, x12 = S.get(("insertion in v6: 1 bp, run of 8-11", "v5"), (0, 0)), S.get(("insertion in v6: 1 bp, run of 12-19", "v5"), (0, 0))
x20 = S.get(("insertion in v6: 1 bp, run of 20-21", "v5"), (0, 0))
N["mt5x_n"], N["mt5x_err"] = sum(x8) + sum(x12) + sum(x20), x8[0] + x12[0] + x20[0]
N["mt5x_pct_8"], N["mt5x_pct_12"] = pct(x8[0], sum(x8), 0), pct(x12[0], sum(x12), 0)
N["mt5_1219_err"], N["mt5_1219_n"] = x12[0], sum(x12)
rest = [(k, v) for k, v in S.items() if k[1] == "v5" and not k[0].startswith("cluster")
        and k[0] not in ("insertion in v6: 1 bp, run of 8-11", "insertion in v6: 1 bp, run of 12-19", "insertion in v6: 1 bp, run of 20-21",
                         "insertion in v6: 1 bp, run of 22-29", "insertion in v6: 1 bp, run of >=30")]
N["mt5_agree"], N["mt5_n"] = sum(v[1] for _, v in rest), sum(sum(v) for _, v in rest)
N["mt5_pct"] = pct(N["mt5_agree"], N["mt5_n"], 0)
ag = collections.Counter()
for e in ev.values():
    if e["read_verdict"] in ("v5", "v6") and e["mt4_allele"] in ("v5", "v6"):
        ag[(e["read_verdict"], e["mt4_allele"])] += 1
N["mt6_agree"], N["mt6_n"] = ag[("v6", "v6")], ag[("v6", "v6")] + ag[("v5", "v6")]
N["mt6_pct"] = pct(N["mt6_agree"], N["mt6_n"])
# ---- long-read test (hifi/) and the long-read rule
hf = {r["cluster"]: r for r in tsv(os.path.join(O, "hifi", "hifi.clusters.tsv"))}
hv = collections.Counter(r["hifi_verdict"] if r["hifi_target"] == "yes" else "not a target" for r in hf.values())
N["lr_targets"] = sum(r["hifi_target"] == "yes" for r in hf.values())
N["lr_v6"], N["lr_v5"], N["lr_both"], N["lr_neither"] = hv["v6"], hv["v5"], hv["both"], hv["neither"]
N["lr_undecided"], N["lr_few"], N["lr_not_target"] = hv["undecided"], hv["too few reads"], hv["not a target"]
N["lr_verdict_n"] = hv["v6"] + hv["v5"] + hv["both"] + hv["neither"]
N["lr_v6_pct"] = pct(hv["v6"], N["lr_targets"])
hs = open(os.path.join(O, "hifi", "hifi.summary.txt")).read()
m = re.search(r"reads scanned: (\d+); bases: (\d+)", hs)
N["lr_reads"], N["lr_gb"], N["lr_cov"] = int(m.group(1)), f"{int(m.group(2)) / 1e9:.1f}", f"{int(m.group(2)) / N['v5_bp']:.0f}"
m = re.search(r"(\d+) windows\): reads per window with the exact v6 sequence: median (\d+), 5th percentile (\d+), 95th (\d+); exact among all "
              r"reads between the anchors: ([0-9.]+)", hs)
N["lr_ctl_n"], N["lr_ctl_median"], N["lr_ctl_p5"], N["lr_ctl_p95"], N["lr_ctl_exact"] = int(m.group(1)), int(m.group(2)), int(m.group(3)), \
    int(m.group(4)), f"{100 * float(m.group(5)):.1f}"
m = re.search(r"clusters flagged 'too many reads' \(more than (\d+) placed reads; median of the random control windows: (\d+)\): (\d+)", hs)
N["lr_over_min"], N["lr_ctl_all_median"], N["lr_over"] = int(m.group(1)), int(m.group(2)), int(m.group(3))
N["lr_fit_withheld"] = int(re.search(r"withheld because the allele is in too few of the placed reads: (\d+)", hs).group(1))
hc = {(r["repeat"], r["unit"], int(r["length_bp"])): r for r in tsv(os.path.join(O, "hifi", "hifi.controls.tsv"))}
for L in (8, 12, 16, 20, 24, 30):
    N[f"lr_hp{L}_exact"] = f"{100 * float(hc[('homopolymer', 'AT', L)]['share_exact']):.0f}"
    N[f"lr_hp{L}_minus"] = f"{100 * float(hc[('homopolymer', 'AT', L)]['minus1_unit']):.0f}"
    N[f"lr_hp{L}_plus"] = f"{100 * float(hc[('homopolymer', 'AT', L)]['plus1_unit']):.0f}"
for L in (20, 40, 60):
    N[f"lr_di{L}_exact"] = f"{100 * float(hc[('dinucleotide', 'AT', L)]['share_exact']):.0f}"
N["lr_ctl_hp"] = sum(int(r["controls"]) for k, r in hc.items() if k[0] == "homopolymer")
N["lr_ctl_di"] = sum(int(r["controls"]) for k, r in hc.items() if k[0] == "dinucleotide")
rows = []
for L in (8, 12, 16, 20, 24, 28, 32, 36):
    r = hc[("homopolymer", "AT", L)]
    rows.append("   " + row(f"{L} bp", int(r["controls"]), int(r["reads"]), *[f"{100 * float(r[k]):.1f} %" for k in ("share_exact", "minus1_unit", "plus1_unit")]))
N["table_lr_controls_hp"] = "\n".join(rows)
rows = []
for L in (20, 30, 40, 50, 60, 80):
    r = hc[("dinucleotide", "AT", L)]
    rows.append("   " + row(f"{L // 2} copies", int(r["controls"]), int(r["reads"]), *[f"{100 * float(r[k]):.1f} %" for k in ("share_exact", "minus1_unit", "plus1_unit")]))
N["table_lr_controls_di"] = "\n".join(rows)
# the long reads against the independent reads (clusters with a two-probe read verdict)
x = collections.Counter()
for c, e in ev.items():
    if e["read_verdict"] in ("v5", "v6") and c in hf and hf[c]["hifi_target"] == "yes":
        x[(e["read_verdict"], hf[c]["hifi_verdict"])] += 1
N["lr_r6_v6"], N["lr_r6_v5"] = x[("v6", "v6")], x[("v6", "v5")]
N["lr_r6_n"] = sum(v for (a, b), v in x.items() if a == "v6" and b in ("v6", "v5", "both", "neither"))
N["lr_r6_other"] = N["lr_r6_n"] - N["lr_r6_v6"] - N["lr_r6_v5"]
N["lr_r6_pct"] = pct(N["lr_r6_v6"], N["lr_r6_n"], 2)
N["lr_r5_v6"], N["lr_r5_v5"] = x[("v5", "v6")], x[("v5", "v5")]
N["lr_r5_n"] = sum(v for (a, b), v in x.items() if a == "v5" and b in ("v6", "v5", "both", "neither"))
N["lr_r5_other"] = N["lr_r5_n"] - N["lr_r5_v6"] - N["lr_r5_v5"]
# support of the long-read rule (C2 writes the table)
ls = tsv(os.path.join(O, "long_read_rule_support.tsv"))
LS = {(r["class"], r["Mt4.0_at_the_site"]): (int(r["v5_errors"]), int(r["differences_between_the_plants"]), r["active"]) for r in ls}
def lr_level(c):
    """0 class, 1 family (the levels of C2_select.py: labelh, family)"""
    return 1 if re.search(r"homopolymer of 4-19 bp$|run of 0-3$|3 copies or more$|fewer than 3 copies$", c) else 0


rows, seen_ab = [], set()
for r in sorted(ls, key=lambda r: lr_level(r["class"])):
    a, b = int(r["v5_errors"]), int(r["differences_between_the_plants"])
    if r["Mt4.0_at_the_site"] != "undecided" or a + b < 20:
        continue
    c = r["class"]
    lv = lr_level(c)
    kind = (c.startswith("second"), "SNV" in c, "cluster" in c, "insertion" in c, re.sub(r"(>= 3 copies|3 copies or more)$", "", c), a, b)
    if lv == 1 and kind in seen_ab:                 # the wider class has the same members as a class already listed
        continue
    seen_ab.add(kind)
    rank = (1 if c.startswith("second") else 0, lv, 0 if "SNV" in c else 1 if "cluster" in c else 2 if "insertion" in c else 3)
    m = re.search(r"run of (>=)?(\d+)", c)
    lab = re.sub(r"(?<=\d)-(?=\d)", "–", c).replace(">=", "≥")
    lab = re.sub(r"run of 0$", "not in a repeat", re.sub(r"run of 1$", "next to one identical base", lab))
    rows.append((rank, int(m.group(2)) if m else 99, c, "   " + row(lab[0].upper() + lab[1:], ("class", "family")[lv], a, b,
                                                                    pct(a, a + b) + " %", f"{100 * float(r['lower_95pct_bound']):.1f} %", r["active"])))
N["table_long_read_rule"] = "\n".join(x[3] for x in sorted(rows))


def lrs(c, grp="undecided"):
    a, b, _ = LS.get((c, grp), (0, 0, ""))
    return a, a + b, pct(a, a + b)


N["lrs_dinuc_a"], N["lrs_dinuc_n"], N["lrs_dinuc_pct"] = lrs("insertion in v6: 2-49 bp, 2-bp unit, 3-19 copies")
N["lrs_dinuc_b"] = N["lrs_dinuc_n"] - N["lrs_dinuc_a"]
N["lrs_hp_a"], N["lrs_hp_n"], N["lrs_hp_pct"] = lrs("insertion in v6: 1 bp, homopolymer of 4-19 bp")
N["lrs_hpv5_a"], N["lrs_hpv5_n"], N["lrs_hpv5_pct"] = lrs("insertion in v6: 1 bp, homopolymer of 4-19 bp", "v5")
N["lrs_hpmulti_a"], N["lrs_hpmulti_n"], N["lrs_hpmulti_pct"] = lrs("insertion in v6: 2-49 bp, added to a homopolymer, 3 copies or more")
N["lrs_snv_a"], N["lrs_snv_n"], N["lrs_snv_pct"] = lrs("SNV outside organelle-derived copies")
N["lrs_snvv5_a"], N["lrs_snvv5_n"], _ = lrs("SNV outside organelle-derived copies", "v5")
N["lrs_cl_a"], N["lrs_cl_n"], N["lrs_cl_pct"] = lrs("cluster of several differences with an insertion or a deletion")
N["lrs_clsnv_a"], N["lrs_clsnv_n"], N["lrs_clsnv_pct"] = lrs("cluster of single-base differences")
# corrections by the long-read rule: sites (clusters), and how many are expected to be differences between the plants,
# from the share of the class that decided each of them
hs_, exp_, bycls = set(), 0.0, collections.Counter()
for r in dd:
    if r["g"] == "c_hifi" and r["probe_cluster"] not in hs_:
        hs_.add(r["probe_cluster"])
        m = re.search(r"; (\d+) of (\d+) read-decided differences of the class '([^']+)'", r["reason"])
        assert m, r["reason"]
        exp_ += 1 - int(m.group(1)) / int(m.group(2))
        bycls[m.group(3)] += 1
N["lr_corr_sites"] = len(hs_)
N["lr_expected_wrong"] = f"{exp_:.0f}"
N["lr_expected_wrong_pct"] = pct(exp_, len(hs_), 0)
N["lr_corr_dinuc"] = sum(r["g"] == "c_hifi" and r["ctx"] == "H" and "cluster of differences" not in r["reason"] for r in dd)
# Repeats by length: single differences of the first alignment at which v6 is longer and the long reads carry the v6
# allele clearly enough for the rule (log-likelihood ratio of 20 or more, no excess of placed reads). What do the
# independent reads and Mt4.0 say, and what does the rule do? Length on the shorter allele, as in C2_select.py.
csize = collections.Counter(r["probe_cluster"] for r in dd)
LRT = collections.OrderedDict()
for key, lab in (("hp08", "Homopolymer, 1 bp more in v6: 8–11 bp"), ("hp12", "… 12–19 bp"), ("hp20", "… 20–21 bp"), ("hp22", "… 22–29 bp"),
                 ("hp30", "… 30 bp or more"), ("hpm", "Several bases more in a homopolymer"),
                 ("di03", "2-bp unit, more copies in v6: 3–9 copies"), ("di10", "… 10–19 copies"), ("di20", "… 20–24 copies"),
                 ("di25", "… 25–29 copies"), ("di30", "… 30 copies or more")):
    LRT[key] = [lab, collections.Counter()]
for r in dd:
    h = hf.get(r["probe_cluster"])
    if not (r["first"] and r["type"] == "INS" and csize[r["probe_cluster"]] == 1 and h and h["hifi_target"] == "yes"
            and h["hifi_verdict"] == "v6" and float(h["hifi_llr"]) >= 20 and not h.get("hifi_flag")):
        continue
    if r["ctx"] in "CDEFG":
        key = {"C": "hp08", "D": "hp12", "E": "hp20", "F": "hp22", "G": "hp30"}[r["ctx"]]
    elif r["ctx"] == "J" and ">= 3 copies" in r["context_shorter_allele"]:
        key = "hpm"
    elif r["ctx"] == "H":
        cp = int(r["tandem_copies"])
        key = "di03" if cp < 10 else "di10" if cp < 20 else "di20" if cp < 25 else "di25" if cp < 30 else "di30"
    else:
        continue
    c = LRT[key][1]
    c["n"] += 1
    m4 = ev.get(r["probe_cluster"], {}).get("mt4_allele", "")
    if r["evidence"] == "reads":
        c["reads_v6" if r["decision"] == "corrected" else "reads_v5"] += 1
    elif m4 in ("v6", "v5"):
        c["mt4_" + m4] += 1
    c["hifi"] += r["g"] == "c_hifi"
    c["unres"] += r["g"] == "k_unres"
rows = []
for key, (lab, c) in LRT.items():
    N[f"lrt_{key}_n"], N[f"lrt_{key}_hifi"], N[f"lrt_{key}_unres"] = c["n"], c["hifi"], c["unres"]
    N[f"lrt_{key}_mt4_pct"] = pct(c["mt4_v6"], c["mt4_v6"] + c["mt4_v5"], 0)
    rows.append("   " + row(lab, c["n"], c["reads_v6"], c["reads_v5"], c["mt4_v6"], c["mt4_v5"],
                            pct(c["mt4_v6"], c["mt4_v6"] + c["mt4_v5"], 0) + " %" if c["mt4_v6"] + c["mt4_v5"] >= 10 else "–",
                            c["hifi"], c["unres"]))
N["table_lr_by_length"] = "\n".join(rows)
N["lrt_long_unres"] = sum(LRT[k][1]["unres"] for k in ("hp20", "hp22", "hp30", "hpm", "di20", "di25", "di30"))
N["lrt_long_hp_unres"] = sum(LRT[k][1]["unres"] for k in ("hp20", "hp22", "hp30"))
N["lrt_long_di_unres"] = sum(LRT[k][1]["unres"] for k in ("di20", "di25", "di30"))
N["lrt_long_hifi"] = sum(LRT[k][1]["hifi"] for k in ("hp20", "hp22", "hp30", "hpm", "di20", "di25", "di30"))
# the candidates of the long-read rule (flag LRC in the VCF of the differences not applied), and the share of v5 errors
# expected among them: the Mt4.0 share of each class of the table, weighted by its candidates
N["n_lrc"] = sum(r.get("long_read_candidate") == "yes" for r in dd)
N["n_lrc_di"] = sum(r.get("long_read_candidate") == "yes" and r["ctx"] == "H" for r in dd)
N["n_lrc_hp"] = sum(r.get("long_read_candidate") == "yes" and r["ctx"] in "EFG" for r in dd)
N["n_lrc_hpm"] = sum(r.get("long_read_candidate") == "yes" and r["ctx"] == "J" for r in dd)
N["n_lrc_di3"] = sum(r.get("long_read_candidate") == "yes" and r["ctx"] == "H" and int(r["tandem_copies"]) < 20 for r in dd)
N["n_lrc_di20"] = sum(r.get("long_read_candidate") == "yes" and r["ctx"] == "H" and 20 <= int(r["tandem_copies"]) < 30 for r in dd)
N["n_lrc_di30"] = N["n_lrc_di"] - N["n_lrc_di3"] - N["n_lrc_di20"]
N["n_lrc_other"] = N["n_lrc"] - N["n_lrc_di"] - N["n_lrc_hp"] - N["n_lrc_hpm"]
N["lrc_other_text"] = "" if not N["n_lrc_other"] else f", and {N['n_lrc_other']} other" + ("s" if N["n_lrc_other"] > 1 else "")
lrc_k = collections.Counter()
for r in dd:
    if r.get("long_read_candidate") == "yes" and r["first"]:
        if r["ctx"] in "EFG":
            lrc_k[{"E": "hp20", "F": "hp22", "G": "hp30"}[r["ctx"]]] += 1
        elif r["ctx"] == "J":
            lrc_k["hpm"] += 1
        elif r["ctx"] == "H":
            cp = int(r["tandem_copies"])
            lrc_k["di20" if cp < 25 else "di25" if cp < 30 else "di30"] += 1
# share of v5 errors expected among the candidates: per class, the share among its read-decided members whose v6
# haplotype the long reads confirm (20 or more tested), else the share of the sites that Mt4.0 decides
LRC_CLS = (("di3", "repeats of 2-bp units, 3–19 copies", "insertion in v6: 2-49 bp, 2-bp unit, 3-19 copies", ("di03", "di10")),
           ("di20", "repeats of 2-bp units, 20–29 copies", "insertion in v6: 2-49 bp, 2-bp unit, 20-29 copies", ("di20", "di25")),
           ("di30", "repeats of 2-bp units, 30 copies or more", "insertion in v6: 2-49 bp, 2-bp unit, 30 copies or more", ("di30",)),
           ("hpm", "several bases added to a homopolymer", "insertion in v6: 2-49 bp, added to a homopolymer, >= 3 copies", ("hpm",)),
           ("hp30", "homopolymers of 30 bp or more", "insertion in v6: 1 bp, run of >=30", ("hp30",)))
lrc_n = collections.Counter()
for r in dd:
    if r.get("long_read_candidate") == "yes":
        cp = int(r["tandem_copies"] or 0)
        lrc_n["di3" if r["ctx"] == "H" and cp < 20 else "di20" if r["ctx"] == "H" and cp < 30 else "di30" if r["ctx"] == "H"
              else "hpm" if r["ctx"] == "J" else "hp30" if r["ctx"] == "G" else "other"] += 1
num = den = 0.0
rows = []
for key, lab, cls, lrt_keys in LRC_CLS:
    a, b, _ = LS.get((cls, "undecided"), (0, 0, ""))
    m6 = sum(LRT[k][1]["mt4_v6"] for k in lrt_keys)
    m5 = sum(LRT[k][1]["mt4_v5"] for k in lrt_keys)
    share, how = (a / (a + b), f"{a} of {a + b} that the reads decide") if a + b >= 20 else \
                 (m6 / (m6 + m5), f"{m6} of {m6 + m5} that Mt4.0 decides (the reads decide {a + b})") if m6 + m5 >= 10 else (None, "not measured")
    N[f"lrc_{key}_n"], N[f"lrc_{key}_pct"] = lrc_n[key], f"{100 * share:.0f}" if share is not None else "–"
    if share is not None:
        num += lrc_n[key] * share
        den += lrc_n[key]
    rows.append("   " + row(lab[0].upper() + lab[1:], lrc_n[key], how, f"{100 * share:.0f} %" if share is not None else "–"))
N["table_lrc"] = "\n".join(rows)
assert sum(lrc_n[k] for k, *_ in LRC_CLS) + lrc_n["other"] == N["n_lrc"], lrc_n
N["lrc_expected_pct"] = f"{100 * num / den:.0f}" if den else "–"
N["lrc_expected_wrong"] = f"{N['n_lrc'] * (1 - num / den):.0f}" if den else "–"
# the classes of long repeats in the two support tables (class rules: all read-decided sites that Mt4.0 does not
# decide; long-read rule: those whose v6 haplotype the long reads confirm)
for key, cls in (("hp20", "insertion in v6: 1 bp, run of 20-21"), ("hp22", "insertion in v6: 1 bp, run of 22-29"),
                 ("hp30", "insertion in v6: 1 bp, run of >=30"), ("dinuc20", "insertion in v6: 2-49 bp, 2-bp unit, 20-29 copies"),
                 ("dinuc30", "insertion in v6: 2-49 bp, 2-bp unit, 30 copies or more")):
    N[f"lrs_{key}_a"], N[f"lrs_{key}_n"], N[f"lrs_{key}_pct"] = lrs(cls)
    a, b = S.get((cls, "undecided"), (0, 0))
    N[f"cls_{key}_a"], N[f"cls_{key}_n"], N[f"cls_{key}_pct"] = a, a + b, pct(a, a + b) if a + b else "–"
    a, b = S.get((cls, "v5"), (0, 0))
    N[f"cls_{key}_v5_a"], N[f"cls_{key}_v5_n"] = a, a + b
N["cls_hp2029_rule"] = sum(r["g"] == "c_rule" and r["ctx"] in "EF" for r in dd)
N["cls_hp2029_reads"] = sum(r["g"] == "c_reads" and r["ctx"] in "EF" and r["type"] == "INS" for r in dd)
# ---- the second build of release 2: what became of its decisions (data/second_build_decisions.tsv.gz)
N["table_builds"], N["sb_text"] = "", ""
p2 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "second_build_decisions.tsv.gz")
if os.path.exists(p2):
    def cat2(dec, evid, cand):
        if dec == "corrected":
            return "c_" + {"reads": "reads", "Mt4.0": "mt4", "class rule": "rule", "long reads": "hifi"}[evid]
        return "k_cand" if cand == "yes" else "k_" + {"reads": "reads", "Mt4.0": "mt4", "long reads": "hifi"}.get(evid, "unres")
    sb = {}
    for l in gzip.open(p2, "rt"):
        if l.startswith("#") or l.startswith("v5_seq"):
            continue
        f = l.rstrip("\n").split("\t")
        sb[tuple(f[:4])] = (cat2(f[5], f[6], f[7]), f[4])
    now = {(r["v5_seq"], r["v5_pos_1based"], r["type"], r["len"]): r for r in dd}
    assert set(sb) == set(now), "the differences of the second build are not those of this build"
    CATS = (("c_reads", "Corrected: reads"), ("c_mt4", "Corrected: Mt4.0"), ("c_rule", "Corrected: class rule"),
            ("c_hifi", "Corrected: long-read rule"), ("k_reads", "Kept: reads"), ("k_mt4", "Kept: Mt4.0"), ("k_hifi", "Kept: long reads"),
            ("k_cand", "Unresolved: candidate"), ("k_unres", "Unresolved: other"))
    tr = collections.Counter()
    for k, (c0, _) in sb.items():
        r = now[k]
        c1 = cat2(r["decision"], r["evidence"], r.get("long_read_candidate", ""))
        tr[(c0, c1)] += 1
    N["table_builds"] = "\n".join(
        row(lab, fmt(sum(tr[(c0, c1)] for c1, _ in CATS)), *[fmt(tr[(c0, c1)]) if tr[(c0, c1)] else "–" for c1, _ in CATS])
        for c0, lab in CATS) + "\n" + row("**This build**", fmt(len(now)), *[f"**{fmt(sum(tr[(c0, c1)] for c0, _ in CATS))}**" for c1, _ in CATS])
    N["sb_corr_kept"] = sum(v for (a, b), v in tr.items() if a.startswith("c_") and b.startswith("k_"))
    N["sb_kept_corr"] = sum(v for (a, b), v in tr.items() if a.startswith("k_") and b.startswith("c_"))
    N["sb_n_corr"] = sum(v for (a, b), v in tr.items() if a.startswith("c_"))
    for a in ("c_mt4", "c_rule", "c_hifi", "k_cand", "k_unres", "k_mt4"):
        N[f"sb_{a}_n"] = sum(v for (x, b), v in tr.items() if x == a)
        for b, _ in CATS:
            N[f"sb_{a}_{b}"] = tr[(a, b)]
        N[f"sb_{a}_site"] = N[f"sb_{a}_c_reads"] + N[f"sb_{a}_k_reads"]
    # by site (cluster) for the long-read rule and the candidates of the second build
    for a in ("c_hifi", "k_cand"):
        st = collections.defaultdict(set)
        for k, (c0, cl) in sb.items():
            if c0 == a:
                r = now[k]
                st[cl].add(cat2(r["decision"], r["evidence"], r.get("long_read_candidate", "")))
        N[f"sb_{a}_sites"] = len(st)
        for b, _ in CATS:
            N[f"sb_{a}_sites_{b}"] = sum(v == {b} for v in st.values())
        N[f"sb_{a}_sites_unres"] = sum(v <= {"k_cand", "k_unres"} for v in st.values())
        N[f"sb_{a}_sites_rule"] = sum(v <= {"c_rule", "c_hifi", "c_mt4"} for v in st.values())
        N[f"sb_{a}_sites_readpct"] = pct(N[f"sb_{a}_sites_k_reads"], N[f"sb_{a}_sites_c_reads"] + N[f"sb_{a}_sites_k_reads"])
        N[f"sb_{a}_sites_read"] = N[f"sb_{a}_sites_c_reads"] + N[f"sb_{a}_sites_k_reads"]
        N[f"sb_{a}_sites_other"] = (len(st) - N[f"sb_{a}_sites_read"] - N[f"sb_{a}_sites_unres"] - N[f"sb_{a}_sites_rule"]
                                    - N[f"sb_{a}_sites_k_mt4"] - N[f"sb_{a}_sites_k_hifi"])
    for a in ("c_mt4", "c_rule"):
        N[f"sb_{a}_readpct"] = pct(N[f"sb_{a}_k_reads"], N[f"sb_{a}_site"], 1)
    # the dinucleotide repeats that the second build corrected by the long-read rule (single differences)
    dn = collections.Counter()
    for k, (c0, cl) in sb.items():
        r = now[k]
        if c0 == "c_hifi" and r["ctx"] == "H" and csize[cl] == 1:
            dn[cat2(r["decision"], r["evidence"], r.get("long_read_candidate", ""))] += 1
    N["sb_dinuc_n"], N["sb_dinuc_reads_v6"], N["sb_dinuc_reads_v5"] = sum(dn.values()), dn["c_reads"], dn["k_reads"]
    N["sb_dinuc_unres"] = dn["k_cand"] + dn["k_unres"]
    N["sb_dinuc_other"] = N["sb_dinuc_n"] - dn["c_reads"] - dn["k_reads"] - N["sb_dinuc_unres"]
    N["sb_dinuc_reads_v5_pct"] = pct(dn["k_reads"], dn["c_reads"] + dn["k_reads"])
    o = N["sb_c_hifi_sites_other"] + N["sb_c_hifi_sites_k_mt4"] + N["sb_c_hifi_sites_k_hifi"]
    N["sb_hifi_other_text"] = "" if not o else f" The other {o} are clusters of which a part is decided, or are kept on other evidence."
# two estimates of the share of real differences among the dinucleotide corrections (repeats of 3-19 copies): from the
# read-decided members of the class (few), and from the sites of the class that Mt4.0 decides (many)
dn_reads = 1 - N["lrs_dinuc_a"] / max(1, N["lrs_dinuc_n"])
dshort = LRT["di03"][1] + LRT["di10"][1]
dn_mt4 = dshort["mt4_v5"] / max(1, dshort["mt4_v6"] + dshort["mt4_v5"])
N["dinuc_short_mt4_v6"], N["dinuc_short_mt4_n"] = dshort["mt4_v6"], dshort["mt4_v6"] + dshort["mt4_v5"]
N["lr_corr_dinuc_wrong"] = f"{N['lr_corr_dinuc'] * dn_reads:.0f}"
N["lr_corr_dinuc_wrong_mt4"] = f"{N['lr_corr_dinuc'] * dn_mt4:.0f}"
N["dinuc_mt4_real_pct"] = f"{100 * dn_mt4:.0f}"
N["lr_expected_wrong_hi"] = f"{exp_ + N['lr_corr_dinuc'] * max(0.0, dn_mt4 - dn_reads):.0f}"
N["lr_expected_wrong_hi_pct"] = pct(exp_ + N["lr_corr_dinuc"] * max(0.0, dn_mt4 - dn_reads), len(hs_), 0)
# corrections of the rule at which Mt4.0 has the v5 haplotype (possible only where that is not evidence: homopolymers)
N["lr_corr_mt4v5"] = sum(r["g"] == "c_hifi" and ev.get(r["probe_cluster"], {}).get("mt4_allele") == "v5" for r in dd)
N["lr_corr_cluster_diffs"] = sum(r["g"] == "c_hifi" and "cluster of differences" in r["reason"] for r in dd)
N["lr_corr_clusters"] = len({r["probe_cluster"] for r in dd if r["g"] == "c_hifi" and "cluster of differences" in r["reason"]})
N["lr_corr_other"] = N["lr_corr_sites"] - N["lr_corr_clusters"] - N["lr_corr_dinuc"]
N["lr_corr_first"], N["lr_corr_second"] = sum(r["g"] == "c_hifi" and r["first"] for r in dd), sum(r["g"] == "c_hifi" and not r["first"] for r in dd)
N["lr_kept_sites"] = len({r["probe_cluster"] for r in dd if r["g"] == "k_hifi"})
m = None
p = os.path.join(O, "hifi", "targets", "targets.log")
if os.path.exists(p):
    m = re.search(r"tags \(unique in v6, absent from the organelle genomes\): (\d+)", open(p).read())
N["lr_tags_m"] = f"{int(m.group(1)) / 1e6:.1f}" if m else "3.1"
# single deletions and the long-read rule: what the support table says, in words
nsd = sum(r["g"] == "c_hifi" and r["type"] == "DEL" and "cluster of differences" not in r["reason"] for r in dd)
txt = []
for lab, c in (("in homopolymers of 4–19 bp", "deletion in v6: 1 bp, homopolymer of 4-19 bp"),
               ("in dinucleotide repeats of 3–19 copies", "deletion in v6: 2-49 bp, 2-bp unit, 3-19 copies"),
               ("outside repeats (1 bp)", "deletion in v6: 1 bp, run of 0-3")):
    a, b, act = LS.get((c, "undecided"), (0, 0, ""))
    if a + b < 20:
        txt.append(f"{lab}, {a} of only {a + b} read-decided deletions are v5 errors (20 are required)")
    elif a / (a + b) < 0.9:
        txt.append(f"{lab}, {a} of {a + b} read-decided deletions are v5 errors ({pct(a, a + b, 0)} %, under the 90 % required)")
    else:
        txt.append(f"{lab}, {a} of {a + b} read-decided deletions are v5 errors, and the rule is applied")
dm = collections.Counter(ev.get(r["probe_cluster"], {}).get("mt4_allele", "") for r in dd
                         if r["type"] == "DEL" and r["ctx"] == "H" and r["first"] and r.get("long_read_verdict") == "v6")
N["del_dinuc_mt4_v6"], N["del_dinuc_mt4_v5"] = dm["v6"], dm["v5"]
N["del_rule_text"] = ("A class of single deletions is corrected by the long-read rule on the same terms as a class of insertions, "
                      "and none reaches them: " + "; ".join(txt) + ". "
                      "Deletions are also not alike: of the deletions in dinucleotide repeats "
                      f"that the long reads confirm and Mt4.0 decides, Mt4.0 carries the shorter v6 sequence at {dm['v6']} and the longer v5 "
                      f"sequence at {dm['v5']}."
                      + (f" {nsd} single deletions were corrected by the rule." if nsd else " No single deletion was corrected by the rule."))
N["n_del_hifi_single"] = nsd
N["del_hifi_note"] = "all of them in clusters" if nsd == 0 else f"{nsd} single deletions, the others in clusters"
# which plant the long reads come from: the v6 project sequenced A17 and R108 (hifi/H4_genotype_check.py; hifi/genotype/)
N["genotype_text"], N["genotype_short"], junction_r108 = "", "", ""
p = os.path.join(O, "hifi", "genotype", "genotype_check.control_windows.tsv")
if os.path.exists(p):
    gc = {(r["reads"].split(" ")[0], r["windows_class"]): r for r in tsv(p)}
    runs = list(dict.fromkeys(k[0] for k in gc))
    used, other = runs[0], runs[1]
    us, ud, os_, od = (gc[(used, "identical in R108")], gc[(used, "different in R108")],
                       gc[(other, "identical in R108")], gc[(other, "different in R108")])
    N["gt_n_same"], N["gt_n_diff"] = int(us["windows"]), int(ud["windows"])
    N["gt_used_empty"] = int(us["windows_without_such_a_read"]) + int(ud["windows_without_such_a_read"])
    assert used == "CRR1954560" and N["gt_used_empty"] == 0 and float(ud["mean_reads_with_the_A17_sequence"]) > 20, gc
    assert int(od["windows_without_such_a_read"]) > 0.9 * int(od["windows"]), gc
    N["genotype_text"] = (
        "   - **Which plant: A17, not R108.** The v6 project sequenced two accessions, A17 and R108, and deposited the reads of "
        f"both under one accession (GSA CRA027262). The run used here is {used}. That it is the A17 run was tested with an R108 "
        "assembly that is independent of the v6 project (R108 v1.0, GCA_002024945.1): R108 differs from the A17 sequence in "
        f"{fmt(N['gt_n_diff'])} of the {fmt(N['gt_n_same'] + N['gt_n_diff'])} random control windows. The reads used here hold the exact "
        f"A17 sequence at every window, {float(ud['mean_reads_with_the_A17_sequence']):.0f} reads on average where R108 differs and "
        f"{float(us['mean_reads_with_the_A17_sequence']):.0f} where it does not, and {us['reads_with_90pct_of_A17_tags']} of them hold "
        f"90 % or more of the unique A17 31-mers of their locus. As a control, the first 2 GB of the other HiFi run of the project "
        f"({other}, {os_['fold_coverage']}-fold) were scanned in the same way: its reads hold the A17 sequence at "
        f"{float(os_['mean_reads_with_the_A17_sequence']):.0f} reads per window where R108 is identical and at none of "
        f"{fmt(int(od['windows_without_such_a_read']))} of the {fmt(int(od['windows']))} windows where R108 differs, and "
        f"{os_['reads_with_under_50pct_of_A17_tags']} of them hold under half of the A17 31-mers. That run is R108. No R108 data "
        "were used anywhere in this work (`evidence/long_read_test_genotype_check.tsv`; `pipeline/v5c/hifi/H4_genotype_check.py`).")
    N["genotype_short"] = (f" The v6 project also sequenced R108 and deposited both sets of reads together; the run used ({used}) is the "
                           f"A17 run, as a test against an independent R108 assembly shows (it holds the A17 sequence at all "
                           f"{fmt(N['gt_n_diff'])} control windows at which R108 differs; the project's other HiFi run holds it at "
                           f"{fmt(int(od['windows']) - int(od['windows_without_such_a_read']))}).")
    p = os.path.join(O, "hifi", "genotype", "genotype_check.junction_probes.tsv")
    if os.path.exists(p):
        gj = {r["probes"]: r for r in tsv(p)}
        # differences between v5 and v6 next to the two v5 junctions (500 kb on each side) and on the two chromosomes
        JP = {"MtrunA17Chr4": 46925617, "MtrunA17Chr8": 37031548}
        clen = {r["sequence"]: int(r["v5_length"]) for r in gs}
        near = sum(1 for r in dd if r["v5_seq"] in JP and abs(int(r["v5_pos_1based"]) - JP[r["v5_seq"]]) <= 500000)
        allc = sum(1 for r in dd if r["v5_seq"] in JP)
        N["junc_near_permb"], N["junc_chr_permb"] = f"{near / 2.0:.0f}", f"{allc / (sum(clen[c] for c in JP) / 1e6):.0f}"
        junction_r108 = (
            " R108, which the same project sequenced, has the arrangement without the translocation as well, so it was checked that "
            f"these are not R108 reads: {'none' if gj['v6_chr4']['in_the_R108_assembly'] == '0' else gj['v6_chr4']['in_the_R108_assembly']} "
            f"of the {gj['v6_chr4']['number']} probes across the v6 chr4 junction occurs in an independent R108 assembly or in the R108 "
            f"reads of the project ({gj['v6_chr8']['in_the_R108_assembly']} of the {gj['v6_chr8']['number']} across the chr8 junction "
            "do), while the reads used here match every one of them; and v5 and v6 differ no more often next to the junctions "
            f"({N['junc_near_permb']} differences per Mb within 500 kb) than on the two chromosomes as a whole "
            f"({N['junc_chr_permb']} per Mb), so no foreign segment lies there "
            "(`evidence/long_read_test_genotype_check_junction_probes.tsv`).")
# chr4/chr8 junctions in the long reads of the v6 plant (a part of the file; hifi/junctions/)
p = os.path.join(O, "hifi", "junctions", "part1.counts.tsv")
N["junction_lr_text"] = "The raw reads of v6 would tell."
N["jlr_v5"], N["jlr_v6"], N["jlr_cov"] = "", "", ""
if os.path.exists(p):
    jp, meta, ctlj = collections.defaultdict(list), {}, []
    for l in open(p):
        k, v = l.rstrip("\n").split("\t")
        if k.startswith("#"):
            meta[k[1:]] = int(v)
        elif k.startswith("junc."):
            jp[k.split(".")[1]].append(int(v))
        elif k.startswith("ctlR."):
            ctlj.append(int(v))
    covj = meta.get("bases", 0) / N["v5_bp"]
    ctlj.sort()
    n5, n6 = sum(jp["v5_Chr4"]) + sum(jp["v5_Chr8"]), sum(jp["v6_chr4"]) + sum(jp["v6_chr8"])
    N["jlr_v5"], N["jlr_v6"], N["jlr_cov"] = n5, n6, f"{covj:.0f}"
    base = (f"The long reads of the v6 plant decide between the two. In the first third of the HiFi reads ({covj:.0f}-fold coverage) every probe "
            f"across the v6 chr4 junction is matched by {min(jp['v6_chr4'])}–{max(jp['v6_chr4'])} reads and every probe across the v6 chr8 "
            f"junction by {min(jp['v6_chr8'])}–{max(jp['v6_chr8'])} reads (control windows of the same lengths: {ctlj[len(ctlj) // 2]} reads, "
            f"median), and {'no read matches' if n5 == 0 else str(n5) + ' reads match'} a probe across a v5 junction "
            "(`results/v5c2/long_read_test/chr4_chr8_junction_probe_counts.tsv` in the repository). ")
    if n6 >= 20 and n5 == 0:
        N["junction_lr_text"] = base + ("So v6 is not mis-joined: the plant that was sequenced for v6 has the arrangement without the "
                                        "translocation. In this it differs from the plant of v5, from Mt4.0 and from all the Illumina read "
                                        "sets, although its sequence is otherwise that of A17.") + junction_r108
    elif n5 >= 20 and n6 == 0:
        N["junction_lr_text"] = base + "So the v6 plant carries the translocation as v5 does, and v6 is mis-joined at both points."
    else:
        N["junction_lr_text"] = base + "Both arrangements are seen in the reads; this was not resolved further."
# ---- read sets
ALLSETS = ["HM101", "EMS", "EPISYM", "IBRC", "JCVI", "LZU"]
DESC = {"HM101": ("HapMap \"Jemalong A17\" (HM101), USA; 2 × 151 bp", "SRR1028837", "HapMap HM101"),
        "EMS": ("A17 EMS mutant line, INRA Toulouse (the institute that built v5); 2 × 100 bp", "SRR8468999", "INRA Toulouse (EMS line)"),
        "EPISYM": ("A17, input DNA of ChIP-seq experiments on nodules and roots, INRA-CNRS Toulouse, in the BioProject of the v5 "
                   "assembly (PRJNA431767); 1 × 76 bp", "SRR6687522, SRR6687532, SRR6687534, SRR6687523", "INRA Toulouse (ChIP input)"),
        "IBRC": ("Mt-A17, Japan; 2 × 100 bp", "DRR030129", "Japan"),
        "JCVI": ("A17, JCVI (the institute that built Mt4.0); 2 × 101 bp", "SRR965430", "JCVI"),
        "LZU": ("A17, reads of a Hi-C library, Lanzhou University, China (PRJNA771923); 2 × 150 bp; duplicate read pairs counted once",
                "SRR20307482", "Lanzhou (Hi-C library)")}
cov, reads = {}, {}
for line in open(os.path.join(O, "reads", "evidence.summary.txt")):
    m = re.match(r"(\w+): (.*)total ([0-9.]+)x", line)
    if m:
        cov[m.group(1)] = m.group(3)
        reads[m.group(1)] = sum(float(x) for x in re.findall(r"([0-9.]+) M reads", m.group(2)))
SETS = [s for s in ALLSETS if s in cov]
assert set(cov) == set(SETS), cov
N["n_read_sets"] = {4: "four", 5: "five", 6: "six"}[len(SETS)]
N["n_labs"] = "five" if "LZU" in SETS else "four"
# the Hi-C read set: how it compares with the other sets, and what rests on it alone
N["hic_text"], N["hic_short"], N["sixth_set_text"] = "", "", ""
if "LZU" in SETS:
    oth = [s for s in SETS if s != "LZU"]
    hc = collections.Counter()
    for e in ev.values():
        lz = e.get("LZU_call")
        oc = {e.get(s + "_call") for s in oth} & {"v5", "v6"}
        if lz in ("v5", "v6"):
            hc["calls"] += 1
            if len(oc) == 1:
                hc["both"] += 1
                hc["agree"] += lz == next(iter(oc))
            elif not oc and e["read_verdict"] in ("v5", "v6"):
                hc["alone_" + e["read_verdict"]] += 1
    N["hic_calls"], N["hic_both"], N["hic_agree"] = hc["calls"], hc["both"], hc["agree"]
    N["hic_agree_pct"] = pct(hc["agree"], hc["both"], 2)
    N["hic_alone_v6"], N["hic_alone_v5"] = hc["alone_v6"], hc["alone_v5"]
    # share of duplicates among the probe matches: from the counts with and without duplicate removal, of the test
    # probes when that file exists, else of the control tandem repeats
    N["hic_dup_pct"], dup_of = "–", "probe matches"
    for stem, what in (("LZU_HiC.counts", "probe matches"), ("LZU_HiC.tandem.counts", "matches to the control repeats")):
        dupfile = os.path.join(O, "reads", "counts", stem + "_with_duplicates.tsv")
        if os.path.exists(dupfile):
            rawc = dict(l.rstrip("\n").split("\t") for l in open(dupfile) if not l.startswith("#"))
            unic = dict(l.rstrip("\n").split("\t") for l in open(os.path.join(O, "reads", "counts", stem + ".tsv")) if not l.startswith("#"))
            ks = [k for k in rawc if 0 < int(rawc[k]) < 2000]
            N["hic_dup_pct"], dup_of = pct(sum(int(rawc[k]) - int(unic[k]) for k in ks), sum(int(rawc[k]) for k in ks), 0), what
            break
    assert N["hic_dup_pct"] != "–"
    # which plant: the control and junction probes of the long-read control, counted in these reads (hifi/H4_genotype_check.py)
    hic_plant = ""
    pj = os.path.join(O, "hifi", "genotype", "genotype_check.junction_probes.tsv")
    if os.path.exists(pj):
        gjr = {r["probes"]: r for r in tsv(pj)}
        col = [k for k in next(iter(gjr.values())) if k.startswith("matches_SRR20307482")]
        if col:
            g = {k: r[col[0]] for k, r in gjr.items()}
            assert g["v6_chr4"] == "0-0" and g["v6_chr8"] == "0-0" and all(int(g[k].split("-")[0]) > 0 for k in ("v5_Chr4", "v5_Chr8")), g
            nj = int(gjr["v5_Chr4"]["number"]) + int(gjr["v5_Chr8"]["number"])
            hic_plant = (
                " That the plant is A17 of the usual kind was checked as for the long reads (`evidence/long_read_test_genotype_check_"
                f"junction_probes.tsv`): its reads match the control probes that an R108 assembly lacks (a median of "
                f"{float(g['control probes of 41 bp, not in R108']):.0f} matches per 41-bp probe; "
                f"{float(g['control probes of 41 bp, in R108']):.0f} for the probes that R108 shares), every one of the {nj} probes "
                "across the two junctions of the v5 arrangement of chromosomes 4 and 8, and none of the probes across the junctions "
                "of the v6 arrangement. The plant carries the A17 translocation, as v5 does.")
    N["hic_plant"] = hic_plant
    N["hic_text"] = (
        f"   - **The sixth set is of another kind.** It holds the reads of a Hi-C library of A17 ({float(cov['LZU']):.0f}-fold before duplicates are removed), which are ordinary "
        "genomic sequence except where two fragments were ligated; such a read simply matches no probe. Two properties are allowed "
        f"for. The library was amplified, so duplicate read pairs are counted once ({N['hic_dup_pct']} % of its {dup_of} were "
        "duplicates). Its coverage is uneven, so no absence of a haplotype is concluded from it: the presence tests take their "
        "expected depth from the five whole-genome sets, and the Hi-C reads only add that a haplotype was seen (from 3 reads "
        "and a tenth of their own expected number: a few reads among several hundred are read errors). "
        f"Where this set and another set both call a cluster, they agree at {fmt(hc['agree'])} of {fmt(hc['both'])} clusters "
        f"({N['hic_agree_pct']} %). {fmt(hc['alone_v6'] + hc['alone_v5'])} clusters are decided by this set alone "
        f"({fmt(hc['alone_v6'])} for v6, {fmt(hc['alone_v5'])} for v5)." + hic_plant)
    N["hic_short"] = (f" The sixth set, the reads of a Hi-C library of A17 from Lanzhou University ({cov['LZU']}-fold), was added to decide "
                      "sites one by one that had been left to the rules.")
    N["sixth_set_text"] = (
        f"\n- **A sixth read set** (third build): the reads of a Hi-C library of A17 from Lanzhou University (SRR20307482, "
        f"{reads['LZU']:.0f} M reads of 150 bp, {cov['LZU']}-fold; duplicate pairs counted once). It agrees with the other sets at "
        f"{fmt(hc['agree'])} of {fmt(hc['both'])} clusters that both call, and decides {fmt(hc['alone_v6'] + hc['alone_v5'])} clusters "
        "on its own.")
# slippage of the reads in tandem repeats (reads/read_evidence.py: profiles from control repeats)
N["slip_text"] = ""
slip, in_t = {}, False
for l in open(os.path.join(O, "reads", "evidence.summary.txt")):
    if l.startswith("# control tandem repeats"):
        in_t = True
    elif l.startswith("# tandem-repeat differences decided with the slippage model"):
        m = re.search(r"model: (\d+) clusters; (\d+) without", l)
        N["n_tandem_model"], N["n_tandem_noprofile"] = int(m.group(1)), int(m.group(2))
    elif in_t and l.startswith("#"):
        in_t = False
    elif in_t and " | " in l:
        f = l.rstrip("\n").split(" | ")
        for m in re.finditer(r"n=(\d+): ([\d./]+) \(", f[2] if len(f) > 2 else ""):
            slip[(f[0], f[1], int(m.group(1)))] = [float(x) for x in m.group(2).split("/")]
if slip:
    def off(s, u, n):
        return f"{100 - slip[(s, u, n)][2]:.0f}"
    big = "LZU" if "LZU" in SETS else SETS[0]
    N["slip_at10"], N["slip_at20"], N["slip_at20_short"] = off(big, "AT repeats", 10), off(big, "AT repeats", 20), f"{slip[(big, 'AT repeats', 20)][1]:.0f}"
    N["slip_hm_at10"] = off("HM101", "AT repeats", 10)
    N["slip_text"] = (
        " For single differences of one or two units in tandem repeats (units of 2 to 6 bp) the call is the same likelihood "
        "ratio, with rates measured on control repeats of the same kind of unit and the same number of copies on which v5 and v6 "
        "agree. Reads of such a repeat come out a unit short or long when the library was amplified, the more so the longer the "
        f"repeat: in the {'Hi-C library' if big == 'LZU' else 'read set ' + big}, {N['slip_at10']} % of the reads of an AT repeat "
        f"of 10 copies and {N['slip_at20']} % at 20 copies do not have the true length. A fixed share of the reads is therefore "
        f"not a valid threshold there ({fmt(N['n_tandem_model'])} clusters are tested with these rates). The depth expected for "
        "a probe across a repeat, which the presence tests below use, is taken from the same control repeats.")
rvc = collections.Counter(e["read_verdict"] for e in ev.values())
N["rv_v6"], N["rv_v5"], N["rv_mixed"], N["rv_n"] = rvc["v6"], rvc["v5"], rvc["mixed"], rvc["v6"] + rvc["v5"]
N["n_c_M_mixed"] = sum(r["decision"] == "corrected" and "the independent reads carry both haplotypes" in r["reason"] for r in dd)
N["corr_reads_pct"] = pct(N["n_corr_reads"], N["n_corr"], 0)
N["cov_LZU_r"] = f"{float(cov['LZU']):.0f}" if "LZU" in cov else ""
N["hic_dup_of"] = dup_of if "LZU" in SETS else ""
N["hic_alone"] = fmt(N.get("hic_alone_v6", 0) + N.get("hic_alone_v5", 0))
N["hic_agree"], N["hic_both"] = fmt(N.get("hic_agree", 0)), fmt(N.get("hic_both", 0))
N["n_read_files"] = sum(1 for l in open(os.path.join(O, "reads", "read_sets.tsv")) if l.strip() and not l.startswith("read_set"))
N["v5_lab_sets"] = " and ".join(s for s in ("EMS", "EPISYM") if s in SETS)
N["table_read_sets"] = "\n".join("   " + row(DESC[s][0], DESC[s][1], f"{reads[s]:.1f} M", cov[s] + "×") for s in SETS)
N["read_sets_text"] = "; ".join(f"{DESC[s][2]} {cov[s]}-fold" for s in SETS)
N["reads_total_m"] = f"{sum(reads.values()):.0f}"
N["cov_total"] = f"{sum(float(x) for x in cov.values()):.0f}"
for s in SETS:
    N["cov_" + s] = cov[s]
a = d = pa = pd = 0
for e in ev.values():
    calls = [e[s + "_call"] for s in SETS if e.get(s + "_call") in ("v5", "v6")]
    if len(calls) >= 2:
        a += len(set(calls)) == 1
        d += len(set(calls)) > 1
N["rs_multi"], N["rs_agree"], N["rs_disagree"] = a + d, a, d
ems = collections.Counter(e["EMS_call"] for e in ev.values() if e["decision_r1"] == "corrected")
N["ems_v6"], N["ems_n"] = ems["v6"], ems["v6"] + ems["v5"]
# the read sets of the laboratory that built v5 (EMS line and ChIP input): calls at the corrected clusters
v5l = collections.Counter()
for e in ev.values():
    calls = {e.get(s + "_call") for s in ("EMS", "EPISYM")} & {"v5", "v6"}
    if len(calls) == 1:
        v5l[calls.pop()] += 1
    elif len(calls) == 2:
        v5l["conflict"] += 1
N["v5lab_v6"], N["v5lab_v5"], N["v5lab_n"] = v5l["v6"], v5l["v5"], v5l["v6"] + v5l["v5"]
N["v5lab_pct"] = pct(v5l["v6"], v5l["v6"] + v5l["v5"])
if "EPISYM" in SETS:
    N["v5_lab_text"] = ("Two of them come from the laboratory that built v5: an EMS mutant line, and the input DNA of ChIP-seq "
                        "experiments that is deposited in the BioProject of the v5 assembly.")
    N["v5_lab_calls_text"] = (f"The two read sets of that laboratory together call the v6 sequence at {v5l['v6']:,} of the "
                              f"{v5l['v6'] + v5l['v5']:,} clusters of any kind that they decide ({N['v5lab_pct']} %).")
else:
    N["v5_lab_text"] = "One of them comes from the institute that built v5 (an EMS mutant line)."
    N["v5_lab_calls_text"] = ""
N["read_accessions"] = ", ".join(DESC[s][1] for s in SETS)
if "EPISYM" in SETS:
    N["fifth_set_short"] = ", and a fifth read set from the laboratory that built v5"
    N["fifth_set_text"] = (f"\n- **A fifth Illumina read set**: input DNA of ChIP-seq experiments on A17 from the laboratory that built v5, "
                           f"deposited in the BioProject of the v5 assembly ({reads['EPISYM']:.0f} M reads of 76 bp, {cov['EPISYM']}-fold). "
                           "It is the closest public short-read data to the plant of v5.")
else:
    N["fifth_set_short"], N["fifth_set_text"] = "", ""
N["two_probe_v6"] = sum(e["read_verdict"] == "v6" for e in ev.values())
N["two_probe_v5"] = sum(e["read_verdict"] == "v5" for e in ev.values())
# ---- examples (asserted)
D = {(r["v5_seq"], int(r["v5_pos_1based"])): r for r in dd}
for key, tag in ((("MtrunA17Chr1", 8442447), "ex1"), (("MtrunA17Chr1", 33498213), "ex2"), (("MtrunA17Chr4", 61269812), "ex3")):
    r = D[key]
    assert r["decision"] == "corrected" and r["evidence"] == "reads", (key, r["decision"], r["evidence"])
    N[tag + "_v6"], N[tag + "_v5"] = int(r["reads_v6"]), int(r["reads_v5"])
# ---- chromosome copy of contig 12
c12 = [r for r in dd if r["v5_seq"] == "MtrunA17Chr4" and 64639676 <= int(r["v5_pos_1based"]) <= 64682834]
N["c12_n"], N["c12_corr"] = len(c12), sum(r["decision"] == "corrected" for r in c12)
N["c12_reads"], N["c12_kept"] = sum(r["g"] == "c_reads" for r in c12), sum(r["decision"] != "corrected" for r in c12)
# ---- release 1 -> release 2
r1c = [r for r in dd if r["release1_decision"] == "corrected"]
N["n_r1_corrections"] = len(r1c)
N["n_r1_ins"], N["n_r1_snv"] = sum(r["type"] == "INS" for r in r1c), sum(r["type"] == "SNV" for r in r1c)
N["n_r1_confirmed"] = sum(r["decision"] == "corrected" for r in r1c)
N["wd_reads"], N["wd_mt4"], N["wd_unres"], N["wd_hifi"] = (sum(r["g"] == g for r in r1c) for g in ("k_reads", "k_mt4", "k_unres", "k_hifi"))
N["n_withdrawn"] = N["wd_reads"] + N["wd_mt4"] + N["wd_unres"] + N["wd_hifi"]
N["n_withdrawn_evid"], N["n_withdrawn_unres"] = N["wd_reads"] + N["wd_mt4"] + N["wd_hifi"], N["wd_unres"]
N["wd_hp22"] = sum(r["ctx"] in "FG" and r["decision"] != "corrected" for r in r1c)
nw = [r for r in dd if r["decision"] == "corrected" and r["release1_decision"] != "corrected"]
N["n_newly"] = len(nw)
for lab, sel in (("first", True), ("ext", False)):
    x = [r for r in nw if r["first"] == sel]
    N[f"n_newly_{lab}"] = len(x)
    N[f"newly_{lab}_by_type"] = ", ".join(f"{fmt(n)} {w}" for n, w in sorted(((sum(r['type'] == t for r in x), w) for t, w in
                                          (("SNV", "single-base"), ("INS", "insertions"), ("DEL", "deletions"))), reverse=True) if n)
    N[f"newly_{lab}_by_evid"] = ", ".join(f"{fmt(n)} {w}" for n, w in ((sum(r["g"] == g for r in x), w) for g, w in
                                          (("c_reads", "on reads"), ("c_mt4", "on Mt4.0"), ("c_rule", "by a class rule"),
                                           ("c_hifi", "by the long-read rule"))) if n)
N["n_veto"], N["n_veto_final"], N["n_veto_clusters"] = 0, 0, 0
N["table_recheck"] = ""
p = os.path.join(O, "realignment_veto_by_rule.tsv")
if os.path.exists(p):
    NAMES = {"R:": "Reads, both probes unique", "R2": "Reads: v6 haplotype present, v5 probe not unique", "R3": "Reads: v5 haplotype absent, v6 probe not unique",
             "M:": "Mt4.0, exact probes", "M2": "Mt4.0, copy placed at the locus", "C:": "Class rule", "H:": "Long-read rule"}
    rr = tsv(p)
    N["table_recheck"] = "\n".join("   " + row(NAMES[r["rule"][:2]], int(r["corrections_first_pass"]),
                                                   f"{int(r['with_remaining_difference']):,} ({r['percent']} %)", int(r["not_covered"]),
                                                   int(r["covered_more_than_once"]), int(r["withdrawn"]))
                                   for r in sorted(rr, key=lambda r: ["R:", "M:", "M2", "R3", "R2", "C:", "H:"].index(r["rule"][:2])))
    for r in rr:
        N["veto_" + r["rule"][:2].rstrip(":")] = int(r["withdrawn"])
        N["recheck_pct_" + r["rule"][:2].rstrip(":")] = r["percent"]
    N["n_veto"] = sum(int(r["withdrawn"]) for r in rr)
    N["n_veto_final"] = sum("withdrawn by the re-alignment check" in r["reason"] for r in dd)
    N["n_veto_clusters"] = len({r["probe_cluster"] or (r["v5_seq"], r["v5_pos_1based"]) for r in dd if "withdrawn by the re-alignment check" in r["reason"]})
# ---- direction table (first alignment, context on the shorter allele)
lf = {r["context_on_the_shorter_allele"]: (int(r["v6_longer"]), int(r["v6_shorter"])) for r in tsv(os.path.join(O, "context_like_for_like.tsv"))}


def lsum(pred):
    a = sum(v[0] for k, v in lf.items() if pred(k))
    b = sum(v[1] for k, v in lf.items() if pred(k))
    return row_dir(a, b)


def row_dir(a, b):
    r = a / b if b else 0
    return f"{a:,} | {b:,} | {r:.0f} : 1" if r >= 10 else f"{a:,} | {b:,} | {r:.1f} : 1"


DIR = [("1 bp, no repeat", lambda k: k == "1 bp, run of 0"), ("1 bp, next to one identical base", lambda k: k == "1 bp, run of 1"),
       ("1 bp, run of 2–3", lambda k: k == "1 bp, run of 2-3"), ("1 bp, run of 4–7", lambda k: k == "1 bp, run of 4-7"),
       ("1 bp, run of 8–11", lambda k: k == "1 bp, run of 8-11"), ("1 bp, run of 12–19", lambda k: k == "1 bp, run of 12-19"),
       ("1 bp, run of 20–21", lambda k: k == "1 bp, run of 20-21"), ("1 bp, run of 22–29", lambda k: k == "1 bp, run of 22-29"),
       ("1 bp, run of 30 or more", lambda k: k == "1 bp, run of >=30"),
       ("2–49 bp, dinucleotide repeat of ≥ 3 copies", lambda k: k == "2-49 bp, 2-bp unit, >= 3 copies"),
       ("2–49 bp, 3–6-bp unit, ≥ 3 copies", lambda k: k == "2-49 bp, 3-6-bp unit, >= 3 copies"),
       ("2–49 bp added to a homopolymer", lambda k: "added to a homopolymer" in k),
       ("2–49 bp, no copy of the unit present", lambda k: k.endswith("no copy present") and "homopolymer" not in k),
       ("2–49 bp, other (unit next to 1–2 copies; long units)", lambda k: k.startswith("2-49") and "homopolymer" not in k and not k.endswith("no copy present")
        and k not in ("2-49 bp, 2-bp unit, >= 3 copies", "2-49 bp, 3-6-bp unit, >= 3 copies")),
       ("≥ 50 bp", lambda k: k == ">= 50 bp")]
N["table_direction"] = "\n".join(f"| {lab} | {lsum(f)} |" for lab, f in DIR)
for k in lf:
    assert sum(bool(f(k)) for _, f in DIR) == 1, k
# ---- junctions
jr = tsv(os.path.join(O, "read_test_junctions.tsv"))
J = collections.defaultdict(dict)
for r in jr:
    J[r["read_set"]][r["junction"][:8].strip()] = int(r["matches_41bp_probes"]) + int(r["matches_61bp_probes"])
N["table_junctions"] = "\n".join(row(f"{DESC[s][2]} ({cov[s]}×)", J[s]["v5 Chr4:"], J[s]["v5 Chr8:"], J[s]["v6 chr4:"], J[s]["v6 chr8:"]) for s in SETS)
assert all(J[s]["v6 chr4:"] == 0 and J[s]["v6 chr8:"] == 0 and J[s]["v5 Chr4:"] > 0 and J[s]["v5 Chr8:"] > 0 for s in SETS), J
# ================================================================ annotation
genes = tsv(os.path.join(O, "assembly", "genes.tsv"))
G = {r["gene_id"]: r for r in genes}
N["n_genes"] = len(genes)
N["n_tx"] = sum(int(r["n_transcripts"]) for r in genes)
N["n_isoforms"] = N["n_tx"] - N["n_genes"]
N["n_iso_genes"] = sum(int(r["n_transcripts"]) > 1 for r in genes)
summ = {}
for line in open(os.path.join(O, "assembly", "summary.txt")):
    k, v = line.rstrip("\n").split(": ", 1)
    summ[k] = ast.literal_eval(v)
N["n_iso_added"] = summ["isoforms"]["new intron chain"] + summ["isoforms"].get("3' extension", 0)
N["n_iso_r19_genes"] = summ["isoforms"]["genes with added isoforms"]
mgs = summ["merges"]
# the merges that the audit found false or not split genes, and that are not made here: counted from the audit table
# and the gene table (a group counts as made when one merged gene holds two or more of its pieces)
made = [set(r["merged_from"].split(";")) for r in genes if r["merged_from"]]
aud = collections.Counter()
for r in tsv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "merge_review.tsv")):
    if r["audit_verdict"] in ("FALSE", "NOT_A_SPLIT"):
        grp = set(r["pieces"].split(";"))
        aud[(r["audit_verdict"], any(len(grp & m) >= 2 for m in made))] += 1
N["n_rej_false"], N["n_rej_notsplit"] = aud[("FALSE", False)], aud[("NOT_A_SPLIT", False)]
N["n_audit_false_made"] = aud[("FALSE", True)] + aud[("NOT_A_SPLIT", True)]
assert N["n_audit_false_made"] == 0, aud
N["n_rej_contra"] = mgs.get("rejected: audit: contradicted by independent evidence and not confirmed", 0)
N["n_rej_tandem"] = mgs.get("rejected: the pieces look like copies of one gene, not parts of it", 0)
N["n_iso_frame"] = summ["isoforms"].get("rejected: CDS not in the reading frame of the gene", 0)
# merge candidates rejected by the rules added after the review of release 2 (from the log of the assembly step)
rj = collections.defaultdict(set)
for r in tsv(os.path.join(O, "assembly", "assembly_log.tsv")):
    if r["step"] in ("merge", "merge_refseq") and r["outcome"] == "rejected":
        for key, pat in (("review", "review of release 2:"), ("shared", "two or more of the pieces belong"),
                         ("shorter", "is shorter than one of its pieces")):
            if pat in r["detail"]:
                rj[key].add(r["id"])
    if r["step"] == "read_through":
        rj["rt_" + r["outcome"]].add(r["id"])
N["n_rej_review"], N["n_rej_shared"], N["n_rej_shorter"] = len(rj["review"]), len(rj["shared"]), len(rj["shorter"])
N["n_rt_flagged"] = len(rj["rt_rejected"])
cls = collections.Counter(r["gene_class"] for r in genes)
corder = ["protein_coding", "lncRNA_candidate", "unsupported_orf", "pseudogene", "gene_fragment", "transposable_element", "lncRNA", "ncRNA"]
assert set(cls) <= set(corder), cls
for c in corder:
    N["n_cls_" + c] = cls[c]
N["classes_inline"] = ", ".join((f"**{cls[c]:,} {c}**" if c == "protein_coding" else f"{cls[c]:,} {c}") for c in corder[:-1]) \
    + f", {cls['ncRNA']:,} ncRNA (tRNA, rRNA, miRNA precursors, other)"
mg = [r for r in genes if r["merged_from"]]
N["n_merged_genes"] = len(mg)
N["n_merged_pieces"] = sum(len(r["merged_from"].split(";")) for r in mg)
N["n_merge_v6"] = sum(r["gene_source"] == "r1.9_merged_v6model" for r in mg)
N["n_merge_refseq"] = sum(r["gene_source"] == "r1.9_merged_refseqmodel" for r in mg)
N["n_merge_rt"] = sum(r["gene_source"] == "r1.9_merged_readthrough" for r in mg)
N["merge_rt_genes"] = ", ".join(f"`{r['gene_id']}`" + (f" ({r['curated_name']})" if r["curated_name"] else "")
                                for r in mg if r["gene_source"] == "r1.9_merged_readthrough") or "none"
TIER = [("A2", "Two or more supports, nothing against"), ("A1", "One support, nothing against"),
        ("RefSeq and Mt4.0", "RefSeq and Mt4.0 both have one gene (merged with the RefSeq model)"),
        ("the pieces re-fit", "The pieces re-fit to one protein on the corrected sequence"),
        ("the pieces form one open reading frame", "The pieces form one reading frame on the corrected sequence (a correction joins them)"),
        ("the pieces share one v6 model", "Every piece loses its reading frame on the corrected sequence, and one intact v6 model covers them"),
        ("A0", "No support, nothing against"),
        ("B1", "One line against"), (("B2", "C:", "D:"), "More against, kept after manual review"),
        ("not assessed", "Not a merge of release 1, so not assessed in the audit")]
tc = collections.Counter()
for r in mg:
    k = next((lab for pre, lab in TIER if r["merge_support"].startswith(pre)), None)
    assert k, r["merge_support"]
    tc[k] += 1
N["table_merge_tiers"] = "\n".join(row(lab, tc[lab]) for _, lab in TIER if tc[lab]) + \
    f"\n| **All** | **{len(mg):,}** (from {N['n_merged_pieces']:,} r1.9 genes) |"
N["n_merge_a"] = sum(tc[lab] for pre, lab in TIER[:6])
N["n_merge_a2"], N["n_merge_a1"] = tc[TIER[0][1]], tc[TIER[1][1]]
N["n_merge_a0"], N["n_merge_against"], N["n_merge_new"] = tc[TIER[6][1]], tc[TIER[7][1]] + tc[TIER[8][1]], tc[TIER[9][1]]
N["n_merge_pieces_v6"] = tc[TIER[5][1]]
N["merge_pieces_v6_genes"] = "; ".join(f"`{r['gene_id']}` ({r['description']}; from {', '.join(r['merged_from'].split(';'))})"
                                       for r in mg if r["merge_support"].startswith("the pieces share one v6 model")) or "none"
chk = tsv(os.path.join(O, "r19_cds_check.tsv"))
idm = {r["r19_gene_id"]: r for r in tsv(os.path.join(O, "assembly", "id_map.tsv"))}
st = collections.Counter(r["status"] for r in chk)
N["chk_identical"], N["chk_changed"], N["chk_masked"], N["chk_invalid"] = st["identical"], st["changed_ok"], st["masked"], st["invalid_both"]
dis = [r for r in chk if r["status"] == "disrupted"]
N["n_disrupted"] = len(dis)
fate, ps, lv = collections.Counter(), collections.Counter(), collections.Counter()
for r in dis:
    g = r["gene_id"]
    det = sorted({d.rsplit(":", 1)[1] for d in r.get("corrections_in_cds_detail", "").split("; ") if d})
    lv["reads" if det == ["reads"] else "reads_mt4" if det and set(det) <= {"reads", "Mt4.0"} else
       "rule_only" if det and set(det) <= {"class rule", "long reads"} else "rule_mixed" if set(det) & {"class rule", "long reads"} else "none"] += 1
    if g not in G:
        fate["merged"] += 1
        continue
    k = {"r1.9_v6model": "v6", "r1.9_refseqmodel": "refseq", "r1.9_cds_refit": "refit", "r1.9_merged_v6model": "merged",
         "r1.9_merged_refseqmodel": "merged", "r1.9_merged_readthrough": "merged"}.get(G[g]["gene_source"], "pseudo")
    fate[k] += 1
    if k == "pseudo":
        assert G[g]["gene_class"] == "pseudogene", g
        v6pc = "v6 assessment: protein coding" in G[g]["gene_model_flag"]
        cev = bool(G[g]["independent_coding_evidence"])
        ps["both" if v6pc and cev else "v6pc" if v6pc else "cev" if cev else "neither"] += 1
for k in ("v6", "refseq", "refit", "merged", "pseudo"):
    N["n_dis_" + k] = fate[k]
N["dis_reads_only"], N["dis_reads_mt4"] = lv["reads"], lv["reads_mt4"]
N["dis_rule_any"], N["dis_rule_only"], N["dis_no_detail"] = lv["rule_only"] + lv["rule_mixed"], lv["rule_only"], lv["none"]
N["dis_ps_neither"], N["dis_ps_cev"], N["dis_ps_v6pc"], N["dis_ps_both"] = ps["neither"], ps["cev"] + ps["both"], ps["v6pc"] + ps["both"], ps["both"]
N["dis_ps_any"] = ps["cev"] + ps["v6pc"] + ps["both"]
sp = open(os.path.join(O, "r19_splice_check.tsv")).readline()
N["n_introns_canon"] = int(re.search(r"canonical on v5: (\d+)", sp).group(1))
N["n_splice_fixed"] = int(re.search(r"repaired by placing the edit in the exon: (\d+)", sp).group(1))
assert int(re.search(r"still non-canonical: (\d+)", sp).group(1)) == 0
new = [r for r in genes if r["gene_source"] == "new_from_v6"]
N["n_new"] = len(new)
N["n_new_pc"] = sum(r["gene_class"] == "protein_coding" for r in new)
N["n_new_lnc"] = sum(r["gene_class"] == "lncRNA" for r in new)
N["n_new_lncc"] = sum(r["gene_class"] == "lncRNA_candidate" for r in new)
N["n_new_lnc_all"] = N["n_new_lnc"] + N["n_new_lncc"]
N["n_reannot"] = sum("re-annotated" in r["change"] for r in genes)
N["n_reannot_v6"] = sum("re-annotated as protein-coding (v6 model)" in r["change"] for r in genes)
assert N["n_reannot"] == N["n_reannot_v6"] + 1, (N["n_reannot"], N["n_reannot_v6"])        # + the hand-entered NCR211 CDS
N["n_unchanged"] = sum(r["fate"] == "unchanged" for r in idm.values())
N["n_masked_twin"] = sum("chromosomal copy:" in r["fate"] for r in idm.values())
N["n_masked_genes"] = sum(r["fate"].startswith("removed: on a masked") for r in idm.values())
MEAN = {"protein_coding": "Kept as protein-coding (own model, merged gene, or replaced model)",
        "lncRNA_candidate": "Transcribed on its own strand, ORF under 100 aa, no evidence of coding",
        "unsupported_orf": "ORF without coding evidence: no transcript evidence on its own strand, or 100 aa and longer",
        "pseudogene": "Reading frame disabled relative to a homolog, or not intact on the corrected sequence",
        "gene_fragment": "Piece of a gene: covers less than 30 % of the closest protein",
        "transposable_element": "Transposon protein (domains and homologs), not a host gene",
        "lncRNA": "Re-annotated as lncRNA", "ncRNA": "Non-coding RNA",
        "removed": "On a masked duplicate contig (the chromosome copy remains)"}
r19c, own = collections.Counter(), collections.Counter()
for r in chk:
    g = r["gene_id"]
    t = g if g in G else idm.get(g, {}).get("v5c_gene_id", "")
    c = G[t]["gene_class"] if t in G else "removed"
    r19c[c] += 1
    if c == "protein_coding":
        own["merged" if (g not in G or G[g]["merged_from"]) else G[g]["gene_source"]] += 1
N["n_r19_pc"] = sum(r19c.values())
N["table_r19_classes"] = "\n".join(f"| {c} | {r19c[c]:,} | {MEAN[c]} |" for c in corder + ["removed"] if r19c[c])
for c in corder + ["removed"]:
    N["n_r19_" + c] = r19c[c]
N["n_r19_noncoding"] = N["n_r19_pc"] - r19c["protein_coding"] - r19c["removed"]
N["r19_pc_own"], N["r19_pc_merged"], N["r19_pc_v6"] = own["r1.9"], own["merged"], own["r1.9_v6model"]
N["r19_pc_refseq"], N["r19_pc_refit"] = own["r1.9_refseqmodel"], own["r1.9_cds_refit"]
assert own["r1.9"] + own["merged"] + own["r1.9_v6model"] + own["r1.9_refseqmodel"] + own["r1.9_cds_refit"] == r19c["protein_coding"], own
ue = collections.Counter(r["transcript_evidence"] for r in genes if r["gene_class"] == "unsupported_orf" and r["r19_biotype"] == "protein_coding")
N["uo_none"], N["uo_anti"], N["uo_own"] = ue["none"], ue["antisense only"], ue["own strand"]
N["n_ps_test"] = r19c["pseudogene"] - fate["pseudo"]
N["table_r19_classes_detail"] = "\n".join([
    row("protein_coding", r19c["protein_coding"], f"{own['r1.9']:,} with their r1.9 model, {own['merged']:,} in merged genes, {own['r1.9_v6model']:,} with "
        f"the v6 model, {own['r1.9_refseqmodel']:,} with the RefSeq model, {own['r1.9_cds_refit']:,} with a re-fitted CDS"),
    row("lncRNA_candidate", r19c["lncRNA_candidate"], "Transcribed on its own strand, ORF under 100 aa, no evidence of coding"),
    row("unsupported_orf", r19c["unsupported_orf"], f"ORF without evidence of coding: {ue['none']:,} without any transcript evidence, {ue['antisense only']:,} "
        f"antisense to an NCBI gene, {ue['own strand']:,} transcribed with an ORF of 100 aa or more"),
    row("pseudogene", r19c["pseudogene"], f"{r19c['pseudogene'] - fate['pseudo']:,} by the disablement test, {fate['pseudo']:,} from section 3.1"),
    row("gene_fragment", r19c["gene_fragment"], "Covers less than 30 % of the closest protein"),
    row("transposable_element", r19c["transposable_element"], "Transposon domains and homologs, and not a host gene"),
    row("removed", r19c["removed"], "On the masked contigs")])
SRCTXT = {"r1.9": "The INRAE model, lifted to the corrected sequence",
          "r1.9_merged_v6model": "Merged split gene; model from the v6 annotation", "r1.9_merged_refseqmodel": "Merged split gene; model from NCBI RefSeq",
          "r1.9_v6model": "v5 gene ID; model replaced by the v6 model", "r1.9_refseqmodel": "v5 gene ID; model replaced by the RefSeq model",
          "r1.9_merged_readthrough": "Merged split gene; two INRAE models whose reading frames a sequence correction joins",
          "r1.9_cds_refit": "INRAE transcript; CDS re-fitted on the corrected sequence", "new_from_v6": "New gene, projected from the v6 annotation"}
src = collections.Counter(r["gene_source"] for r in genes)
assert set(src) <= set(SRCTXT), src
N["table_sources"] = "\n".join(f"| `{k}` | {src[k]:,} | {v} |" for k, v in SRCTXT.items() if src[k])
N["n_rule_cev"] = sum("kept protein_coding:" in r["gene_model_flag"] and r["gene_class"] == "protein_coding" for r in genes)
N["n_rule_lncc"] = sum("transcribed locus with an ORF of" in r["gene_model_flag"] for r in genes)
cur = [r for r in genes if r["inrae_curator_model"]]
N["n_curator"], N["n_curator_pc"] = len(cur), sum(r["gene_class"] == "protein_coding" for r in cur)
N["n_tf"] = sum(r["dna_binding_tf"] == "yes" for r in genes)
# statements about named genes
rf = [r for r in genes if r["gene_source"] == "r1.9_cds_refit" and r["gene_class"] == "protein_coding"]
N["refit_examples"] = "; ".join(f"`{r['gene_id']}` ({r['description']})" for r in sorted(rf, key=lambda r: -int(r["protein_length"] or 0))[:2]) or "none"
rm = [r for r in genes if r["merge_support"].startswith("the pieces re-fit")]
N["n_merge_refit"] = len(rm)
N["refit_merge_genes"] = "; ".join(" and ".join(f"`{x}`" for x in r["merged_from"].split(";")) + f" ({r['description']})" for r in rm) or "none"
assert G["MtrunA17_Chr4g0018031"]["gene_class"] == "protein_coding" and G["MtrunA17_Chr4g0018031"]["protein_length"] == "58"
for nm in ("MtEF1", "MtLOX3", "MtFLOT4", "MtFLOT2", "MtSYP132"):
    assert any(r["curated_name"] == nm and not r["merged_from"] for r in genes), nm
assert sum(r["tf_family"] == "NF-YC" and r["dna_binding_tf"] == "yes" for r in genes) >= 4
# ================================================================ bundle files
A = os.path.join(B, "annotation")


def gtf_genes(p):
    d = {}
    for line in gzip.open(p, "rt"):
        if line[0] == "#":
            continue
        a = line.split("\t", 9)[8]
        g = re.search(r'gene_id "([^"]+)"', a).group(1)
        if g not in d:
            d[g] = re.search(r'gene_biotype "([^"]+)"', a).group(1)
    return d


ga, gc, gsc = (gtf_genes(os.path.join(A, f"{NAME}.{k}.gtf.gz")) for k in ("all", "counting", "scRNA"))
N["n_counting"], N["n_scrna"] = len(gc), len(gsc)
N["n_excluded"] = len(tsv(os.path.join(A, "counting_gtf_excluded.tsv")))
BT = [("protein_coding", "protein_coding"), ("lncRNA_candidate", "lncRNA_candidate"), ("unsupported_orf", "unsupported_orf"),
      ("pseudogene", "pseudogene"), ("gene_fragment", "gene_fragment"), ("transposable_element", "transposable_element"),
      ("lncRNA", "lncRNA"), ("ncRNA", "ncRNA (r1.9 EuGene non-coding RNA)"), ("miRNA", "miRNA (precursor)"), ("tRNA", "tRNA"), ("rRNA", "rRNA")]
ca, cc, cs = (collections.Counter(d.values()) for d in (ga, gc, gsc))
assert set(ca) <= {k for k, _ in BT}, ca
N["table_gtf"] = "\n".join(f"| {lab} | {ca[k]:,} | {cc[k]:,} | {cs[k]:,} |".replace("| 0 |", "| – |") for k, lab in BT if ca[k])


def nseq(p):
    return sum(1 for l in gzip.open(p, "rt") if l[0] == ">")


SQ = os.path.join(B, "sequences")
N["n_seq_tx"] = nseq(os.path.join(SQ, f"{NAME}.transcripts.fa.gz"))
N["n_seq_cds"] = nseq(os.path.join(SQ, f"{NAME}.cds.fa.gz"))
N["n_seq_primary"] = nseq(os.path.join(SQ, f"{NAME}.proteins.primary.faa.gz"))
N["n_go"] = sum(1 for l in open(os.path.join(B, "tables", "gene2go.topgo.txt")) if l.strip())
p = os.path.join(B, "tables", f"id_map_release1_to_{NAME}.tsv")
rm = tsv(p)
r1 = [r for r in rm if r["release1_gene_id"]]
N["r1_genes"] = len(r1)
N["r1_same"] = sum(r["change"] == "same gene, class and description" for r in r1)
N["r1_class"] = sum(bool(re.search(r"\bclass \S+ -> ", r["change"])) for r in r1)
N["r1_unmerged"] = sum("merge undone" in r["change"] for r in r1)
N["r1_gone"] = sum(r["release2_gene_id"] != r["release1_gene_id"] for r in r1)
N["r1_new_in_r2"] = len(rm) - len(r1)
tr = collections.Counter()
for r in r1:
    for m in re.finditer(r"\bclass (\S+) -> (\S+?)(;|$)", r["change"]):
        tr[(m.group(1), m.group(2))] += 1
N["r1_uo_to_lncc"] = tr[("unsupported_orf", "lncRNA_candidate")]
N["r1_to_pc"] = sum(v for (a, b), v in tr.items() if b == "protein_coding")
N["r1_pc_to_other"] = sum(v for (a, b), v in tr.items() if a == "protein_coding")
# ================================================================ validation
c7 = open(os.path.join(O, "C7.log")).read()
m = re.search(r"(\d+) v6- or RefSeq-derived transcript, mapped back \(CDS left out\)", c7)
N["n_backlift_nocds"] = int(m.group(1)) if m else 0
m = re.search(r"(\d+) r1.9 transcript without exon lines", c7)
N["n_backlift_exon"] = int(m.group(1)) if m else 0
vp = {r["outcome"]: int(r["clusters"]) for r in tsv(os.path.join(O, "validation_corrected_haplotypes.tsv"))}
assert not any(k.startswith("ERROR") for k in vp), vp
N["n_probe_corr"] = sum(v for k, v in vp.items() if k.startswith("all differences corrected"))
N["n_probe_kept"] = sum(v for k, v in vp.items() if k.startswith("all differences kept"))
vm = dict(l.rstrip("\n").split("\t") for l in open(os.path.join(O, "validation_coordinate_map.tsv")) if "\t" in l)
assert not any(k.startswith("ERROR") for k in vm), vm
N["n_mapcheck"] = int(vm["positions_tested"])
vb = dict(l.rstrip("\n").split("\t") for l in open(os.path.join(O, "validation_rebuild.tsv")) if "\t" in l)
assert vb["identical_to_corrected_genome"] == vb["sequences"], vb
N["n_rebuild"] = int(vb["sequences"])
N["vcf_records"] = sum(1 for l in gzip.open(os.path.join(O, "corrections.vcf.gz"), "rt") if l[0] != "#")
p = os.path.join(O, "differences_not_applied.vcf.gz")
N["vcf_not_applied"] = sum(1 for l in gzip.open(p, "rt") if l[0] != "#") if os.path.exists(p) else 0
# re-alignment
ra = [l.rstrip("\n").split("\t") for l in open(os.path.join(O, "validation_realignment_all_blocks.tsv")) if not l.startswith("#")]
RA = {r[0]: (r[1], r[2]) for r in ra[1:] if len(r) == 3}


def ri(k, i):
    return int(RA[k][i])


LOO = [("Insertions in v6, 1 bp", ["insertion in v6, 1 bp"]), ("Insertions in v6, 2–49 bp", ["insertion in v6, 2-49 bp"]),
       ("Deletions in v6, 1 bp", ["deletion in v6, 1 bp"]), ("Deletions in v6, 2–49 bp", ["deletion in v6, 2-49 bp"]),
       ("Single-base", ["single-base"]), ("50 bp or more", ["insertion in v6, >= 50 bp", "deletion in v6, >= 50 bp"])]
N["table_realign_all"] = "\n".join(row(lab, sum(ri(k, 0) for k in ks), sum(ri(k, 1) for k in ks)) for lab, ks in LOO) + \
    f"\n| **Total** | **{ri('total', 0):,}** | **{ri('total', 1):,}** |\n| Per Mb of aligned sequence | {RA['differences per Mb'][0]} | {RA['differences per Mb'][1]} |"
N["re_all_before"], N["re_all_after"] = ri("total", 0), ri("total", 1)
N["re_all_mb_before"], N["re_all_mb_after"] = RA["differences per Mb"]
txt = open(os.path.join(O, "validation_realignment.tsv")).read()
part1, part2 = txt.split("\n\n", 1)
RS = {r[0]: (int(r[1]), int(r[2])) for r in (l.split("\t") for l in part1.splitlines() if not l.startswith("#") and not l.startswith("difference_class"))}
STR = [("Insertions in v6, 1–49 bp", ["insertion in v6, 1-49 bp"]), ("Deletions in v6, 1–49 bp", ["deletion in v6, 1-49 bp"]),
       ("Single-base, organelle-derived copies", ["SNV in organelle-derived copy"]), ("Single-base, elsewhere", ["SNV elsewhere"]),
       ("50 bp or more", ["insertion in v6, >= 50 bp", "deletion in v6, >= 50 bp"])]
N["table_realign_strict"] = "\n".join(row(lab, sum(RS[k][0] for k in ks), sum(RS[k][1] for k in ks)) for lab, ks in STR) + \
    f"\n| **Total** | **{RS['total'][0]:,}** | **{RS['total'][1]:,}** |"
N["re_strict_before"], N["re_strict_after"] = RS["total"]
mm = [l.split("\t") for l in part2.splitlines() if l and not l.startswith("#") and not l.startswith("type")]
N["re_matched"], N["re_outside"], N["re_inside"] = (sum(int(r[i]) for r in mm) for i in (1, 2, 3))
assert N["re_matched"] + N["re_outside"] + N["re_inside"] == N["re_strict_after"]
bm = [l.rstrip("\n").split("\t") for l in open(os.path.join(O, "validation_backmap.tsv")) if not l.startswith("#") and not l.startswith("feature")]
N["bm_exact"] = sum(int(r[2]) for r in bm if r[1] == "exact")
N["bm_shift"] = sum(int(r[2]) for r in bm if r[1].startswith("start"))
N["bm_own"] = sum(int(r[2]) for r in bm if r[1].startswith("not compared"))
N["bm_total"] = N["bm_exact"] + N["bm_shift"]
# structure
p = os.path.join(O, "validation_structure.tsv")
N["n_struct_checks"], N["n_struct_failed"], N["n_proteins"] = 0, 0, 0
N["intron_r19"], N["intron_other"], N["partial_models"] = "", "", ""
if os.path.exists(p):
    vs = tsv(p)
    N["n_struct_checks"], N["n_struct_failed"] = len(vs), sum(r["result"] != "ok" for r in vs)
    assert N["n_struct_failed"] == 0, [r for r in vs if r["result"] != "ok"]
    for r in vs:
        if r["check"].startswith("canonical ends, INRAE"):
            N["intron_r19"] = r["note"]
        elif r["check"].startswith("canonical ends, transcripts from"):
            N["intron_other"] = r["note"]
        elif r["check"].startswith("protein-coding CDS without ATG"):
            N["partial_models"] = r["note"]
        elif r["check"] == "proteins without internal stop":
            N["n_proteins"] = int(r["checked"])
# RNA-seq
vr = os.path.join(O, "validation_rnaseq.tsv")
for k in ("rna_mapped_new", "rna_mapped_v5", "rna_assigned_new", "rna_assigned_v5", "rna_unchanged_2x", "rna_jaccard", "rna_lfc_r", "rna_de_v5",
          "rna_de_new", "rna_de_shared", "rna_new_expressed", "rna_pearson", "rna_new_share", "table_rna_map", "table_rna_genes"):
    N[k] = "(not run)"
if os.path.exists(vr):
    txt = open(vr).read()
    blk = txt.split("# mean over samples")[1].split("\n\n")[0].strip().split("\n")
    hd = blk[0].split("\t")
    M = {}
    for l in blk[1:]:
        f = dict(zip(hd, l.split("\t")))
        M["v5" if f["genome"] == "v5" else "new"] = f
    N["rna_mapped_v5"], N["rna_assigned_v5"] = M["v5"]["mapped_pct"], M["v5"]["assigned_pct"]
    N["rna_mapped_new"], N["rna_assigned_new"] = M["new"]["mapped_pct"], M["new"]["assigned_pct"]
    RM = [("Read pairs mapped", "mapped_pct", " %"), ("Mapped with MAPQ ≥ 10", "mapq10_pct", " %"), ("**Assigned to a gene**", "assigned_pct", " %"),
          ("In no gene", "no_feature_pct", " %"), ("Ambiguous (exons of two genes)", "ambiguous_pct", " %"),
          ("Mitochondrial pairs with MAPQ ≥ 10", "mito_mapq10", "")]
    N["table_rna_map"] = "\n".join(row(lab, (M["v5"][k] if u else f"{float(M['v5'][k]):.0f}") + u, (M["new"][k] if u else f"{float(M['new'][k]):.0f}") + u)
                                   for lab, k, u in RM)
    gb = txt.split("# per-gene counts")[1].split("\n\n")[0].strip().split("\n")[2:]
    GL = {"unchanged gene model": "Model unchanged", "isoforms added": "Isoforms added", "merged split gene": "Merged split gene",
          "model replaced": "Model replaced", "other change": "Other change (reclassified, re-fitted and others)"}
    rows = {}
    for l in gb:
        f = l.split("\t")
        rows[f[0]] = row(GL[f[0]], int(f[1]), f"{float(f[2]):+.3f}", f"{100 * float(f[3]):.2f} %", f"{100 * float(f[4]):.2f} %")
        if f[0] == "unchanged gene model":
            N["rna_unchanged_2x"] = f"{100 * float(f[4]):.2f}"
    N["table_rna_genes"] = "\n".join(rows[k] for k in GL if k in rows)
    m = re.search(r"v5 \(r1\.9 collapsed\) (\d+), corrected (\d+), shared (\d+), Jaccard ([0-9.]+), log2FC r \(shared\) ([0-9.]+)", txt)
    N["rna_de_v5"], N["rna_de_new"], N["rna_de_shared"], N["rna_jaccard"], N["rna_lfc_r"] = (int(m.group(1)), int(m.group(2)), int(m.group(3)),
                                                                                           m.group(4), m.group(5))
    m = re.search(r"new genes \(from v6\): (\d+); expressed \(mean CPM >= 1\) (\d+); share of assigned root reads ([0-9.]+)%", txt)
    N["rna_new_expressed"], N["rna_new_share"] = int(m.group(2)), m.group(3)
    N["rna_pearson"] = re.search(r"pearson r of log2\(CPM\+1\), expressed genes\t([0-9.]+)", txt).group(1)
z = os.path.join(os.path.dirname(os.path.normpath(B)), f"{NAME}_bundle.zip")
N["zip_mb"] = f"{os.path.getsize(z) / 1e6:.0f}" if os.path.exists(z) else "300"
# ---- comparison with the NCBI release (written by ncbi/N1_sequence_identity.py and ncbi/N2_annotation_overlap.py)
p = os.path.join(O, "ncbi", "ncbi_numbers.tsv")
if os.path.exists(p):
    for l in list(open(p))[1:]:
        k, v = l.rstrip("\n").split("\t", 1)
        N[k] = int(v) if re.fullmatch(r"-?\d+", v) else v.replace("\\n", "\n")
p = os.path.join(O, "ncbi", "ncbi_sequence_identity.tsv")
if os.path.exists(p):
    for l in open(p):
        if l.startswith("# ") and "\t" in l:
            k, v = l[2:].rstrip("\n").split("\t")[:2]
            key = {"nuclear sequences in the NCBI FASTA": "ncbi_seq_nuc", "nuclear sequences identical to the published FASTA": "ncbi_seq_nuc_same",
                   "nuclear bases compared": "ncbi_seq_bp", "organelle sequences identical to the published FASTA": "ncbi_seq_org_same",
                   "records of the corrections VCF": "ncbi_vcf_n",
                   "records whose REF allele is the NCBI sequence at that position": "ncbi_vcf_ref_ok"}.get(k)
            if key:
                N[key] = int(v)
# ================================================================ fill
for template, out in PAIRS:
    text = open(template).read()
    missing = sorted(set(re.findall(r"\{\{(\w+)\}\}", text)) - set(N))
    assert not missing, f"{template}: unknown tokens: {missing}"
    n = len(re.findall(r"\{\{(\w+)\}\}", text))
    text = re.sub(r"\{\{(\w+)\}\}", lambda m: fmt(N[m.group(1)]), text)
    with open(out, "w") as fo:
        fo.write(text)
    print(f"{out}: {n} numbers filled")
with open(NUM, "w") as fo:
    fo.write("key\tvalue\n")
    for k, v in N.items():
        if not k.startswith("table_"):
            fo.write(f"{k}\t{v}\n")
print(f"{len(N)} numbers -> {NUM}")
