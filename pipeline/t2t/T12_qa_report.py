#!/usr/bin/env python3
"""Quality-control report for the A17 T2T v6.0 gene set.

1. QA sample (stratified by class; used to tune the classification rules): for each stratum, how often
   the verified review call disagrees with the pipeline before tuning (the class shown on the card)
   and after tuning (the current pipeline class). The residual is optimistic: the rules were tuned
   on this sample.
2. Validation sample (fresh genes whose class changed with the tuned rules, reviewed after tuning):
   agreement of the verified call with the tuned class, per type of change, extrapolated to every
   gene with that change.
3. TF review: outcome of the review of recomputed TF calls (tf) and of TF genes moved out of
   protein_coding (tfx).

coding-status error = the call moves the gene between protein_coding and any other class (what decides
whether it is in the filtered GFF). description error = for genes protein-coding after review, the
description changed materially (<50 % informative-term overlap).

Usage: T12_qa_report.py <review_dir> <v6_genes_reviewed.tsv> <out.md>
"""
import collections
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from text_utils import informative, overlap  # noqa: E402

RD, GENES, OUT = sys.argv[1:4]
csv.field_size_limit(10 ** 9)


def rtsv(p):
    return list(csv.DictReader(open(p), delimiter="\t")) if os.path.exists(p) else []


def wilson(k, n, z=1.96):
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def fmt(k, n):
    if not n:
        return "-"
    lo, hi = wilson(k, n)
    return f"{k} ({k / n:.0%}; {lo:.0%}–{hi:.0%})"


cur = {r["gene_id"]: r for r in rtsv(GENES)}
audit = [r for r in rtsv(os.path.join(RD, "final_decisions.tsv")) if r.get("verification") != "not reviewed"]
snap = {s: {r["gene_id"]: r for r in rtsv(os.path.join(RD, f"{s}_cards_genes.tsv") if os.path.exists(os.path.join(RD, f"{s}_cards_genes.tsv"))
                                            else os.path.join(RD, "cards_genes.tsv"))} for s in ("tf", "qa", "tfx", "tfx2", "tfx3", "val")}
dec = collections.defaultdict(dict)
for r in audit:
    dec[r["review_set"]][r["card_gene_id"]] = r
coding = "protein_coding".__eq__

L = ["# Quality control of the A17 T2T v6.0 gene set", "",
     "All reviews used the same three steps as the v5 table: reviewer, independent skeptic (re-checks every row), judge for "
     "disagreements (`docs/review/T2T_GUIDELINES.md`). Rates are given with Wilson 95 % intervals.", "",
     "- **coding-status error**: the verified call moves the gene between `protein_coding` and any other class, i.e. into or "
     "out of the filtered GFF;", "- **class error**: any difference in `gene_class`;",
     "- **description error**: for genes that are protein-coding after review, the description changed materially "
     "(<50 % informative-term overlap).", ""]

# ---------------------------------------------------------------- 1. QA sample
samp = {r["gene_id"]: r["stratum"] for r in rtsv(os.path.join(RD, "qa_sample.tsv"))}
frame = {r["stratum"]: int(r["n"]) for r in rtsv(os.path.join(RD, "qa_frame.tsv"))}
L += ["## 1. Stratified QA sample (used to tune the rules)", "",
      "| Stratum (genes) | Reviewed | Coding-status errors before tuning | after tuning | Class errors before | after | Description errors |",
      "|---|---:|---:|---:|---:|---:|---:|"]
tot = collections.Counter()
by = collections.defaultdict(list)
for g, st in samp.items():
    d = dec["qa"].get(g)
    if d and d["gene_id"] in cur:
        by[st].append((g, d))
for st in sorted(by):
    rows = by[st]
    n = len(rows)
    pre_c = sum(coding(snap["qa"][g]["gene_class"]) != coding(d["gene_class"]) for g, d in rows)
    post_c = sum(coding(cur[d["gene_id"]]["pipeline_gene_class"]) != coding(d["gene_class"]) for g, d in rows)
    pre_k = sum(snap["qa"][g]["gene_class"] != d["gene_class"] for g, d in rows)
    post_k = sum(cur[d["gene_id"]]["pipeline_gene_class"] != d["gene_class"] for g, d in rows)
    de = 0
    for g, d in rows:
        if d["gene_class"] == "protein_coding" and snap["qa"][g]["gene_class"] == "protein_coding":
            a, b = snap["qa"][g]["corrected_description"], d["final_description"]
            if (informative(a) or informative(b)) and max(overlap(a, b), overlap(b, a)) < 0.5:
                de += 1
    pop = frame.get(st, 0)
    L.append(f"| {st} ({pop}) | {n} | {fmt(pre_c, n)} | {fmt(post_c, n)} | {fmt(pre_k, n)} | {fmt(post_k, n)} | {fmt(de, n)} |")
    tot["pop"] += pop
    tot["pre"] += pre_c / n * pop
    tot["post"] += post_c / n * pop
    tot["de"] += de / n * pop
if tot["pop"]:
    L += ["", f"Weighted over the {tot['pop']} classified genes of the sampling frame: coding-status error "
          f"~{tot['pre'] / tot['pop']:.1%} before tuning, ~{tot['post'] / tot['pop']:.1%} after tuning (optimistic: tuned on this "
          f"sample); description error ~{tot['de'] / tot['pop']:.1%}.", ""]

# ---------------------------------------------------------------- 2. validation sample
vs = {r["gene_id"]: r["change"] for r in rtsv(os.path.join(RD, "val_sample.tsv"))}
vframe = {r["change"]: int(r["n"]) for r in rtsv(os.path.join(RD, "val_frame.tsv"))}
if vs:
    L += ["## 2. Validation of the tuned rules (fresh sample, reviewed after tuning)", "",
          "Genes whose class changed when the rules were tuned, sampled at random by type of change and reviewed blind "
          "(the card shows only the tuned call).", "",
          "| Change (genes) | Reviewed | Tuned call confirmed (coding status) | Tuned class confirmed | Expected wrong coding status | Confirmed after the post-validation fixes |",
          "|---|---:|---:|---:|---:|---:|"]
    vb = collections.defaultdict(list)
    for g, ch in vs.items():
        d = dec["val"].get(g)
        if d:
            vb[ch].append((g, d))
    exp_wrong = 0.0
    for ch in sorted(vb):
        rows = vb[ch]
        n = len(rows)
        ok_c = sum(coding(snap["val"][g]["gene_class"]) == coding(d["gene_class"]) for g, d in rows)
        ok_k = sum(snap["val"][g]["gene_class"] == d["gene_class"] for g, d in rows)
        ok_now = sum(coding(cur[d["gene_id"]]["pipeline_gene_class"]) == coding(d["gene_class"]) for g, d in rows if d["gene_id"] in cur)
        w = (n - ok_c) / n * vframe.get(ch, 0) if n else 0
        exp_wrong += w
        L.append(f"| {ch} ({vframe.get(ch, 0)}) | {n} | {fmt(ok_c, n)} | {fmt(ok_k, n)} | ~{w:.0f} | {fmt(ok_now, n)} |")
    L += ["", f"About {exp_wrong:.0f} of the {sum(vframe.values())} genes whose class the tuning changed are expected to have the "
          "wrong coding status (unbiased estimate, from the calls as reviewed). Two rule defects found in this sample were then "
          "fixed (fragment identity threshold back to 35 %; the lncRNA-candidate paralog exception now requires a v5 gene at "
          "another locus); the last column is therefore optimistic.", ""]

# ---------------------------------------------------------------- 3. TF reviews
for i, (s, title) in enumerate((("tf", "Recomputed TF calls (changed, merged, rebuilt or new models)"),
                                 ("tfx", "TF genes moved out of protein_coding (DAP-seq exclusions)"),
                                 ("tfx2", "TF genes moved out of protein_coding by the tuned rules (DAP-seq exclusions)"),
                                 ("tfx3", "TF genes moved out of protein_coding by the post-validation fixes (DAP-seq exclusions)"))):
    rows = [(g, d) for g, d in dec[s].items()]
    if not rows:
        continue
    n = len(rows)
    acc = sum(d["decision"].lower() == "accept" for _, d in rows)
    kc = sum(snap[s][g]["gene_class"] != d["gene_class"] for g, d in rows if g in snap[s])
    tc = sum((snap[s][g]["dna_binding_tf"] == "yes") != (d["dna_binding_tf"].lower() == "yes") for g, d in rows if g in snap[s])
    fc = sum(snap[s][g]["tf_family"] != d["tf_family"] for g, d in rows if g in snap[s] and d["dna_binding_tf"].lower() == "yes"
             and snap[s][g]["dna_binding_tf"] == "yes")
    ver = collections.Counter(d["verification"] for _, d in rows)
    L += [f"## 3{'abcd'[i]}. {title}", "", f"- Genes reviewed: {n}; pipeline call accepted: {acc} ({acc / n:.0%})",
          f"- Class changed: {kc}; TF call changed: {tc}; TF family changed: {fc}",
          "- Verification: " + "; ".join(f"{k} {v}" for k, v in ver.most_common()), ""]
open(OUT, "w").write("\n".join(L) + "\n")
print("\n".join(L))
