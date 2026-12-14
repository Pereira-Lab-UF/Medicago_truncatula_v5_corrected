#!/usr/bin/env python3
"""Integrate the evidence lines per merge; support / contra call per line; count independent supports.
Writes out/merge_evidence.tsv and out/b8_summary.txt"""
import collections, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *

OUT = A + "/out"
M = {r["merge_id"]: r for r in tsv(OUT + "/merges.tsv")}
b1 = {r["merge_id"]: r for r in tsv(OUT + "/b1_refseq.tsv")}
b2 = {r["merge_id"]: r for r in tsv(OUT + "/b2_selfsim.tsv")}
b3 = {r["merge_id"]: r for r in tsv(OUT + "/b3_mt4_refseqprot.tsv")}
b4 = {r["merge_id"]: r for r in tsv(OUT + "/b4_homology.tsv")}
b5 = {r["merge_id"]: r for r in tsv(OUT + "/b5_braker.tsv")}
b6 = {r["merge_id"]: r for r in tsv(OUT + "/b6_rules.tsv")}
pairs = collections.defaultdict(list)
for p in tsv(OUT + "/b7_rnaseq_pairs.tsv"):
    pairs[p["merge_id"]].append(p)
T = lambda x: x == "True"


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def rna_call(ps):
    """unique (MAPQ >= 10) evidence only: near-identical tandem copies produce cross-copy multi-mapped mates and junctions"""
    if not ps:
        return "no data", ""
    calls = []
    for p in ps:
        b, lk = int(p["bridge_q10"]), int(p["link_model_q10"])
        rl, rr = int(p["reads_left_q10"]), int(p["reads_right_q10"])
        mi, ni = f(p["internal_median_q10"]), int(p["n_internal"])
        if b >= 2 or lk >= 2:
            calls.append("support")
        elif b == 0 and lk == 0 and rl >= 20 and rr >= 20 and ((mi is not None and mi >= 5) or (ni == 0 and min(rl, rr) >= 50)):
            calls.append("contra")
        else:
            calls.append("uninformative")
    if "contra" in calls:
        c = "contra"
    elif all(x == "support" for x in calls):
        c = "support"
    elif "support" in calls:
        c = "partial support"
    else:
        c = "uninformative"
    return c, ",".join(calls)


rows = []
for mid, m in M.items():
    if m["kind"] == "single-piece replacement":
        continue
    r1, r2, r3, r4, r5, r6 = b1[mid], b2[mid], b3[mid], b4[mid], b5[mid], b6.get(mid, {})
    rules = r6.get("rules", "rebuilt (RefSeq template)" if m["kind"] == "rebuilt" else "")
    # --- per-line calls
    refseq = "support" if T(r1["refseq_span30"]) else ("contra" if T(r1["refseq_separate"]) or T(r3["refseq_prot_separate"]) else "uninformative")
    mt4_sup = T(r3["mt4_prot_same_here"]) or r3["mt4_corr"] == "support"
    mt4_con = (r3["mt4_corr"] == "separate" and not T(r3["mt4_prot_same_here"])) or (T(r3["mt4_prot_separate"]) and not mt4_sup)
    mt4 = "support" if mt4_sup else ("contra" if mt4_con else "uninformative")
    braker = "support" if r5["braker"] in ("support50", "support30") else ("contra" if r5["braker"] == "separate" else "uninformative")
    h = r4["homology"]
    hom = ("support" if h in ("e2e_complementary", "e2e_partial") else
           "weak support" if h in ("e2e_small_gain", "partial_gain") else
           "contra" if h in ("tandem_dup", "complete_plus") else "uninformative")
    selfp = "contra" if T(r2["strong_paralog_pair"]) else "none"
    rna, rna_pairs = rna_call(pairs.get(mid, []))
    eviann_tx = "complete" if m["eviann_evidence"] == "complete" else ("protein_only" if m["kind"] == "eviann" else "rebuilt")
    # --- which lines were used to accept the merge
    if m["kind"] == "eviann":
        used_refseq = T(r6["r3"]) or T(r6["r2_only_refseq_subjects"]) and r6["rules"] == "R2" or T(r6["r1_via_refseq_paralog"]) and r6["rules"] == "R1"
        used_hom = T(r6["r1"]) or (T(r6["r2"]) and not T(r6["r2_only_refseq_subjects"]))
    else:
        used_refseq, used_hom = True, True   # rebuilt from the RefSeq protein, accepted on homology
    lines = dict(refseq=refseq, mt4=mt4, braker=braker, homology=hom, rnaseq=rna)
    indep = {k: v for k, v in lines.items() if not ((k == "refseq" and used_refseq) or (k == "homology" and used_hom))}
    n_ind_sup = sum(1 for v in indep.values() if v == "support")
    n_all_sup = sum(1 for v in lines.values() if v == "support")
    contra = [k for k, v in lines.items() if v == "contra"] + (["paralogous pieces"] if selfp == "contra" else [])
    rows.append(dict(merge_id=mid, kind=m["kind"], n_pieces=m["n_pieces"], pieces=m["pieces"], names=m["names"], merged_desc=m["merged_desc"],
                     piece_aa=m["piece_aa"], merged_aa=m["merged_aa"], piece_cov=m["piece_cov_by_merged"], gaps=m["gaps_bp"],
                     eviann_tx=eviann_tx, eviann_evprot=m["eviann_evprot"], rules=rules,
                     refseq=refseq, refseq_detail=f"{r1['best_protein']} minfrac={r1['best_min_piece_frac']} genes/piece={r1['piece_refseq_genes']}",
                     mt4=mt4, mt4_detail=f"corr={r3['mt4_corr']} [{r3['mt4_genes_per_piece']}] prot_here={r3['mt4_prot_same_here']} best={r3['mt4_best']}",
                     braker=braker, braker_detail=f"{r5.get('braker', '')} {r5.get('braker_min_piece_frac', '')}",
                     homology=hom, homology_class=h, homology_detail=r4["detail"],
                     paralogous_pieces=selfp, selfsim=f"{r2['best_pid']}%/{r2['best_cov_short']}",
                     rnaseq=rna, rnaseq_pairs=rna_pairs,
                     rnaseq_detail=" ; ".join(f"gap{p['gap_bp']} bridgeQ{p['bridge_q10']}(all{p['bridge']}) linkModelQ{p['link_model_q10']}(anyQ{p['link_q10']}) intQ{p['internal_median_q10']} readsQ{p['reads_left_q10']}/{p['reads_right_q10']}" for p in pairs.get(mid, [])),
                     used_refseq=used_refseq, used_homology=used_hom,
                     n_independent_support=n_ind_sup, n_any_support=n_all_sup, contra=";".join(contra)))
write_tsv(OUT + "/merge_evidence.tsv", rows)

out = []
def say(*a):
    s = " ".join(map(str, a)); print(s); out.append(s)

for kind in ("eviann", "rebuilt"):
    sub = [r for r in rows if r["kind"] == kind]
    say(f"== {kind}: {len(sub)} merges")
    for line in ("refseq", "mt4", "braker", "homology", "rnaseq", "paralogous_pieces", "eviann_tx"):
        say(f"  {line}:", dict(collections.Counter(r[line] for r in sub).most_common()))
    say("  independent supports:", dict(sorted(collections.Counter(min(r["n_independent_support"], 3) for r in sub).items())))
    say("  any-line supports:", dict(sorted(collections.Counter(min(r["n_any_support"], 3) for r in sub).items())))
    con = [r for r in sub if r["contra"]]
    say("  with >=1 contradicting line:", len(con), dict(collections.Counter(r["contra"] for r in con).most_common(12)))
    # headline categories
    def cat(r):
        c = r["contra"].split(";") if r["contra"] else []
        strong = ("homology" in c and r["homology_class"] == "tandem_dup") or "paralogous pieces" in c
        if strong and (r["rnaseq"] == "contra" or "mt4" in c or "refseq" in c or "braker" in c):
            return "D: false merge (tandem duplicates + an independent annotation or RNA against)"
        if strong:
            return "C: tandem-duplicate signature only"
        if len(c) >= 2:
            return "B2: >=2 contradicting lines"
        if len(c) == 1:
            return "B1: 1 contradicting line"
        if r["n_independent_support"] >= 2:
            return "A2: >=2 independent supports, no contra"
        if r["n_independent_support"] == 1:
            return "A1: 1 independent support, no contra"
        return "A0: no independent support, no contra"
    cc = collections.Counter(cat(r) for r in sub)
    for k in sorted(cc):
        say(f"    {k}: {cc[k]}")
    for r in sub:
        r["category"] = cat(r)
write_tsv(OUT + "/merge_evidence.tsv", rows)
open(OUT + "/b8_summary.txt", "w").write("\n".join(out) + "\n")
