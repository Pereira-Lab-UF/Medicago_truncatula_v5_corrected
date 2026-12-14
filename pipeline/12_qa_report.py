#!/usr/bin/env python3
"""Estimate the error rate of descriptions that were not flagged for review, from the blind
stratified QA sample (reviewer A, checked by an independent skeptic and a judge).

A sampled gene counts as an error when the final (verified) decision is 'revise' and either the
TF call changed or the description changed materially (informative-term overlap < 50 %).

Two rates are reported per stratum: the error rate of the descriptions the reviewers saw (taken
from the QA cards), and the residual rate after the naming rules were tuned on this sample (errors
whose current description still disagrees with the verified one).

Usage: 12_qa_report.py <integrated.tsv> <qa_sample.tsv> <qa_final_dir> <qa_cards_dir> <qa_frame.tsv> <out.md>
qa_frame.tsv gives the number of unflagged genes per stratum at sampling time.
"""
import csv
import glob
import math
import os
import sys

import pandas as pd

TABLE, SAMPLE, FINAL_DIR, CARDS_DIR, FRAME, OUT = sys.argv[1:7]
frame = {r["stratum"]: int(r["n"]) for r in csv.DictReader(open(FRAME), delimiter="\t")}
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from text_utils import informative, overlap  # noqa: E402
import re  # noqa: E402

csv.field_size_limit(10 ** 9)
d = pd.read_csv(TABLE, sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
samp = pd.read_csv(SAMPLE, sep="\t", dtype=str)
dec = {}
for p in sorted(glob.glob(os.path.join(FINAL_DIR, "*.tsv"))):
    for r in csv.DictReader(open(p), delimiter="\t"):
        dec[r["gene_id"]] = r


seen = {}  # description and TF call shown to the reviewers
for p in glob.glob(os.path.join(CARDS_DIR, "*.md")):
    for block in re.split(r"(?m)^(?=### )", open(p).read()):
        m = re.match(r"### (\S+)", block)
        if m:
            dm = re.search(r"^Pipeline: (.*?) \| confidence", block, re.M)
            tf = "yes" if re.search(r"^Pipeline TF call: DNA-binding TF", block, re.M) else "no"
            seen[m.group(1)] = (dm.group(1) if dm else "", tf)


def same(a, b):
    if not informative(a) and not informative(b):
        return True
    return max(overlap(a, b), overlap(b, a)) >= 0.5


def wilson(k, n, z=1.96):
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


strata = {}
for r in samp.itertuples():
    strata.setdefault(r.stratum, []).append(r.gene_id)

L = ["# Quality control of unflagged genes", "",
     "A stratified random sample of genes that the pipeline did **not** flag was reviewed blind, then checked "
     "by an independent skeptic, with contested genes settled by a judge. An *error* is a verified revision "
     "that changes the TF call or materially changes the description (<50 % informative-term overlap).", "",
     "| Evidence basis (stratum) | Sampled | Reviewed | Errors | Error rate (95 % CI) | Residual after rule tuning |", "|---|---:|---:|---:|---:|---:|"]
tot_err_est, tot_res_est, tot_pop = 0.0, 0.0, 0
examples = []
for st, genes in sorted(strata.items()):
    rev = [g for g in genes if g in dec]
    err, resid = [], []
    for g in rev:
        x = dec[g]
        if x.get("decision", "").lower() != "revise":
            continue
        old_desc, old_tf = seen.get(g, (d.loc[g, "corrected_description"], d.loc[g, "dna_binding_tf"]))
        new_desc, new_tf = x.get("final_description", ""), x.get("dna_binding_tf", "").lower()
        if new_tf != old_tf or not same(old_desc, new_desc):
            err.append(g)
            examples.append((st, g, old_desc, new_desc, x.get("rationale", "")))
            cur_desc, cur_tf = d.loc[g, "corrected_description"], d.loc[g, "dna_binding_tf"]
            if cur_tf != new_tf or not same(cur_desc, new_desc):
                resid.append(g)
    lo, hi = wilson(len(err), len(rev))
    rate = len(err) / len(rev) if rev else 0
    npop = frame.get(st, 0)
    rrate = len(resid) / len(rev) if rev else 0
    tot_err_est += rate * npop
    tot_res_est += rrate * npop
    tot_pop += npop
    L.append(f"| {st} (n={npop} unflagged) | {len(genes)} | {len(rev)} | {len(err)} | {rate:.1%} ({lo:.1%}–{hi:.1%}) | {rrate:.1%} |")
L += ["", f"Estimated errors among the {tot_pop} unflagged genes before rule tuning: ~{tot_err_est:.0f} "
      f"({tot_err_est / max(tot_pop, 1):.1%}); after tuning (residual, optimistic because the rules were tuned on "
      f"this sample): ~{tot_res_est:.0f} ({tot_res_est / max(tot_pop, 1):.1%}). "
      "QA-sampled genes themselves carry the verified review decision in the final table.", "",
      "## Examples of errors found", "", "| Stratum | Gene | Pipeline description | Verified description | Reason |", "|---|---|---|---|---|"]
for st, g, a, b, why in examples[:40]:
    L.append(f"| {st} | {g} | {a} | {b} | {why} |")
open(OUT, "w").write("\n".join(L) + "\n")
print("\n".join(L[:20]))
