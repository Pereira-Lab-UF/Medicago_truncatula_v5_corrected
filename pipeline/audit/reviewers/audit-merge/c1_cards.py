#!/usr/bin/env python3
"""C: evidence cards for manual inspection. Random stratified sample (seed 20261111): strata = (2 pieces | >=3 pieces) x
(RefSeq gene spans the pieces | not); 15 per stratum. Plus every merge of >=4 pieces and the report's named examples.
Writes out/sample_ids.tsv and out/cards_*.txt"""
import collections, os, random, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *

OUT = A + "/out"
M = {r["merge_id"]: r for r in tsv(OUT + "/merges.tsv")}
E = {r["merge_id"]: r for r in tsv(OUT + "/merge_evidence.tsv")}
R6 = {r["merge_id"]: r for r in tsv(OUT + "/b6_rules.tsv")}
B1 = {r["merge_id"]: r for r in tsv(OUT + "/b1_refseq.tsv")}
P = collections.defaultdict(list)
for p in tsv(OUT + "/b7_rnaseq_pairs.tsv"):
    P[p["merge_id"]].append(p)
v5t = {r["gene_id"]: r for r in tsv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz")}


def card(mid):
    m, e = M[mid], E[mid]
    r6 = R6.get(mid, {})
    L = [f"### {mid}  [{m['kind']}]  {m['chr']}:{m['v5_start']}-{m['v5_end']} ({m['strand']})  merged {m['merged_aa']} aa: {m['merged_desc'][:80]}"]
    for p, aa, cov in zip(m["pieces"].split(";"), m["piece_aa"].split(";"), m["piece_cov_by_merged"].split(";")):
        v = v5t.get(p, {})
        L.append(f"   piece {p} {aa} aa, {float(cov):.0%} of its CDS in merged | {v.get('corrected_description', '')[:70]} | conf {v.get('confidence', '')}"
                 f" | {v.get('curated_name', '')} | Mt4 {v.get('mt4_gene_ids', '')}")
    L.append(f"   gaps between piece CDS (bp): {m['gaps_bp']}; merged CDS in pieces {m['merged_cds_frac_in_pieces']}; sum piece aa {m['sum_piece_aa']}")
    L.append(f"   EviAnn joining tx: {m['eviann_evidence'] or '-'} (evidence protein {m['eviann_evprot'] or '-'}); accepted by {e['rules']}"
             + (f"; R3 RefSeq {r6.get('r3_refseq', '')} locus={r6.get('r3_locus', '')}" if r6.get("r3") == "True" else ""))
    L.append(f"   RefSeq: {e['refseq']} ({e['refseq_detail'][:160]}) product: {B1[mid]['best_product'][:60]}")
    L.append(f"   Mt4.0: {e['mt4']} ({e['mt4_detail'][:170]})")
    L.append(f"   BRAKER3: {e['braker']} ({e['braker_detail']})")
    L.append(f"   homology: {e['homology_class']} {e['homology_detail']}")
    L.append(f"   pieces paralogous: {e['paralogous_pieces']} (best pair {e['selfsim']})")
    for p in P.get(mid, []):
        L.append(f"   RNA {p['left'][-7:]}->{p['right'][-7:]} gap {p['gap_bp']}: bridgeQ10 {p['bridge_q10']} (all {p['bridge']}), "
                 f"model-consistent links {p.get('link_model_q10', '')}, internal junction median Q10 {p['internal_median_q10']} (n={p['n_internal']}), "
                 f"unique reads on CDS L/R {p['reads_left_q10']}/{p['reads_right_q10']}")
    L.append(f"   automated: lines refseq={e['refseq']} mt4={e['mt4']} braker={e['braker']} homology={e['homology']} rna={e['rnaseq']}; "
             f"contra={e['contra'] or '-'}; independent supports={e['n_independent_support']}; category={e['category']}")
    return "\n".join(L)


random.seed(20261111)
strata = collections.defaultdict(list)
for mid, e in sorted(E.items()):
    k = ("2p" if int(e["n_pieces"]) == 2 else ">=3p", "RefSeq+" if e["refseq"] == "support" else "RefSeq-")
    strata[k].append(mid)
sample = []
with open(OUT + "/sample_ids.tsv", "w") as fo:
    fo.write("stratum\tstratum_size\tmerge_id\n")
    for k in sorted(strata):
        pick = random.sample(strata[k], min(15, len(strata[k])))
        for mid in pick:
            fo.write(f"{k[0]}|{k[1]}\t{len(strata[k])}\t{mid}\n")
            sample.append((k, mid))
print({k: len(v) for k, v in strata.items()})
open(OUT + "/cards_sample.txt", "w").write("\n\n".join(f"[{k[0]} {k[1]}]\n" + card(mid) for k, mid in sample) + "\n")
ge4 = [mid for mid, e in E.items() if int(e["n_pieces"]) >= 4]
open(OUT + "/cards_ge4.txt", "w").write("\n\n".join(card(mid) for mid in sorted(ge4)) + "\n")
named = ["MtrunA17_Chr2g0294811", "MtrunA17_Chr4g0042611", "MtrunA17_Chr4g0009751", "MtrunA17_Chr3g0134481", "MtrunA17_Chr4g0010001",
         "MtrunA17_Chr8g0377421", "MtrunA17_Chr8g0377401", "MtrunA17_Chr2g0317041", "MtrunA17_Chr5g0446571", "MtrunA17_Chr6g0458091",
         "MtrunA17_Chr1g0180241", "MtrunA17_Chr8g0343031", "MtrunA17_Chr4g0033181", "MtrunA17_Chr1g0194741", "MtrunA17_Chr1g0211661",
         "MtrunA17_Chr1g0211691", "MtrunA17_Chr5g0397501", "MtrunA17_Chr2g0322801", "MtrunA17_Chr1g0182591"]
open(OUT + "/cards_named.txt", "w").write("\n\n".join(card(mid) for mid in named) + "\n")
print(len(sample), "sampled;", len(ge4), ">=4 pieces;", len(named), "named")
