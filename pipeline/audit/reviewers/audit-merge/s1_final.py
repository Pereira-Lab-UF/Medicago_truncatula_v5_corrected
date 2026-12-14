#!/usr/bin/env python3
"""Final tallies for the report: support counts, calibration of the automated categories against the manual verdicts,
census-calibrated estimate of false merges, and the list of high-confidence false merges.
Writes out/s1_final.txt, out/false_merges.tsv, out/merge_evidence_final.tsv"""
import collections, math, os, pickle, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *

OUT = A + "/out"
E = tsv(OUT + "/merge_evidence.tsv")
M = {r["merge_id"]: r for r in tsv(OUT + "/merges.tsv")}
V = {}
RANDOM = set()
for f in ("manual_D_census.tsv", "manual_other_verdicts.tsv", "manual_sample_verdicts.tsv"):   # later files take precedence
    for r in tsv(OUT + "/" + f):
        V[r["merge_id"]] = (r["verdict"], r["reason"])
        if f == "manual_sample_verdicts.tsv" or r.get("set") in ("calib_B", "calib_C", "D_census"):
            RANDOM.add(r["merge_id"])
CO = pickle.load(open(OUT + "/m1_per_merge.pkl", "rb"))
out = []


def say(*a):
    s = " ".join(map(str, a))
    print(s)
    out.append(s)


def wilson(k, n, z=1.96):
    if n == 0:
        return (0, 1)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0, c - h), min(1, c + h)


for r in E:
    m = r["merge_id"]
    co = min(CO[m]) if m in CO else None
    r["mtexpress_min_spearman"] = "" if co is None else round(co, 2)
    r["mtexpress"] = "uninformative" if co is None else ("support" if co >= 0.6 else "contra" if co < 0.3 else "uninformative")
    r["manual_verdict"], r["manual_reason"] = V.get(m, ("", ""))
    strong = r["homology_class"] == "tandem_dup" or r["paralogous_pieces"] == "contra" or r["rnaseq"] == "contra"
    weak = any(r[k] == "contra" for k in ("refseq", "mt4", "braker")) or r["homology_class"] == "complete_plus"
    r["contradiction"] = "strong" if strong else ("weak" if weak else "none")
write_tsv(OUT + "/merge_evidence_final.tsv", E)

for kind in ("eviann", "rebuilt"):
    sub = [r for r in E if r["kind"] == kind]
    say(f"== {kind} merges: {len(sub)}")
    ind = collections.Counter(min(int(r["n_independent_support"]), 2) for r in sub)
    say("  independent supports (Mt4.0, BRAKER3, RNA-seq; RefSeq structure and homology only where not used to accept):",
        {"0": ind[0], "1": ind[1], ">=2": ind[2]})
    con = collections.Counter(r["contradiction"] for r in sub)
    say("  contradicting evidence:", dict(con))
    tab = collections.Counter((min(int(r["n_independent_support"]), 2), r["contradiction"]) for r in sub)
    say("  support x contradiction:", {f"{k[0]}|{k[1]}": v for k, v in sorted(tab.items())})
    say("  MtExpress co-expression line:", dict(collections.Counter(r["mtexpress"] for r in sub)))

say("\n== calibration: automated category x manual verdict (random sample, random B sample, census of C and D)")
cal = collections.defaultdict(collections.Counter)
for r in E:
    if r["manual_verdict"] and r["merge_id"] in RANDOM:   # random samples and complete censuses only
        cal[r["category"][:2]][r["manual_verdict"]] += 1
cats = sorted({r["category"][:2] for r in E})
size = collections.Counter(r["category"][:2] for r in E)
est_false = est_bad = 0.0
lo_f = hi_f = 0.0
for c in cats:
    n = sum(cal[c].values())
    f = cal[c]["FALSE"]
    b = cal[c]["FALSE"] + cal[c]["NOT_A_SPLIT"]
    say(f"  {c}: merges {size[c]}, inspected {n}: {dict(cal[c])}")
    if n:
        est_false += f / n * size[c]
        est_bad += b / n * size[c]
        l, h = wilson(f, n)
        lo_f += l * size[c]
        hi_f += h * size[c]
say(f"census-calibrated estimate of FALSE merges: {est_false:.0f} of {len(E)} ({100 * est_false / len(E):.1f} %), "
    f"per-category Wilson bounds summed {lo_f:.0f}-{hi_f:.0f}; FALSE + NOT_A_SPLIT: {est_bad:.0f}")

# high-confidence false merges: manual FALSE, plus automated D (tandem duplicates with independent contradiction)
fl = []
for r in E:
    if r["manual_verdict"] in ("FALSE", "NOT_A_SPLIT"):
        m = M[r["merge_id"]]
        fl.append(dict(merge_id=r["merge_id"], kind=r["kind"], verdict=r["manual_verdict"],
                       pieces=r["pieces"], piece_aa=m["piece_aa"], merged_aa=m["merged_aa"], piece_cov=m["piece_cov_by_merged"],
                       curated_names=r["names"], merged_desc=r["merged_desc"], rules=r["rules"], eviann_tx=r["eviann_tx"],
                       homology=r["homology_class"], selfsim=r["selfsim"], refseq=r["refseq"], mt4=r["mt4"], braker=r["braker"],
                       rnaseq=r["rnaseq"], rnaseq_detail=r["rnaseq_detail"], reason=r["manual_reason"]))
write_tsv(OUT + "/false_merges.tsv", fl)
ff = [x for x in fl if x["verdict"] == "FALSE"]
say(f"\nconfirmed by inspection: FALSE {len(ff)}, NOT_A_SPLIT {len(fl) - len(ff)}")
say("  FALSE accepted by rule R3 (RefSeq identity) alone:", sum(1 for x in ff if x["rules"] == "R3"), "of", sum(1 for r in E if r["rules"] == "R3"), "R3-only merges",
    "; FALSE with an EviAnn 'complete' (transcript-supported) joining model:", sum(1 for x in ff if x["eviann_tx"] == "complete"), "of",
    sum(1 for r in E if r["eviann_tx"] == "complete"))
say("  FALSE by kind:", dict(collections.Counter(x["kind"] for x in ff)), "| by rules:", dict(collections.Counter(x["rules"] for x in ff)))
say("  FALSE with >=2 curated gene names among the pieces:", sum(1 for x in ff if sum(1 for y in x["curated_names"].split(";") if y.strip()) >= 2),
    "; with >=1 curated name:", sum(1 for x in ff if any(y.strip() for y in x["curated_names"].split(";"))))
# MtExpress discrimination among inspected merges
for v in ("TRUE", "PLAUSIBLE", "UNCERTAIN", "NOT_A_SPLIT", "FALSE"):
    xs = [CO[r["merge_id"]] for r in E if r["manual_verdict"] == v and r["merge_id"] in CO]
    xs = [min(x) for x in xs]
    if xs:
        say(f"  MtExpress min Spearman, manual {v}: n={len(xs)}, <0.3: {sum(1 for x in xs if x < 0.3)}, >=0.6: {sum(1 for x in xs if x >= 0.6)}")
open(OUT + "/s1_final.txt", "w").write("\n".join(out) + "\n")
