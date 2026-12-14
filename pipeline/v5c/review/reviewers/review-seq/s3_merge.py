#!/usr/bin/env python3
"""review-seq: one table per difference with decision, my rule, cluster evidence, probe counts in v5/v6/Mt4.0/corrected genome,
and the remaining-difference flags of the final re-alignment. -> merged.pkl"""
import sys
import pandas as pd
DATA = sys.argv[1]; O = DATA + "/v5c2"; W = O + "/review/review-seq"
dec = pd.read_csv(O + "/differences_decisions.tsv", sep="\t", dtype=str, keep_default_na=False)
my = pd.read_csv(W + "/my_decisions.tsv", sep="\t", dtype=str, keep_default_na=False)
assert (dec.v5_seq == my.v5_seq).all() and (dec.v5_pos_1based == my.v5_pos_1based).all() and (dec.type == my.type).all()
dec["rule"] = my["rule"]; dec["level"] = my["level"]; dec["label"] = my["label"]
ev = pd.read_csv(W + "/my_evidence.tsv", sep="\t", dtype=str, keep_default_na=False)
cl = pd.read_csv(O + "/reads/probes.clusters.tsv", sep="\t", dtype=str, keep_default_na=False)[["cluster", "win_start0", "win_end0", "n_events", "class", "len_v5", "len_v6", "max_hp"]]
ev = ev.merge(cl, on="cluster")
def counts(p):
    d = {}
    for l in open(p):
        a, b = l.rstrip("\n").split("\t")
        d[a] = int(b)
    return d
gn = counts(W + "/my_genome_new.counts.tsv")
ev["new_v5probe"] = [gn.get(c + ".v5", -9) for c in ev.cluster]
ev["new_v6probe"] = [gn.get(c + ".v6", -9) for c in ev.cluster]
m = dec.merge(ev, left_on="probe_cluster", right_on="cluster", how="left", suffixes=("", "_ev"))
fs = pd.read_csv(W + "/final_sites.tsv", sep="\t", dtype=str, keep_default_na=False)
fs["key"] = fs.v5_seq + ":" + fs.v5_pos_1based + ":" + fs.type + ":" + fs.len
m["key"] = m.v5_seq + ":" + m.v5_pos_1based + ":" + m.type + ":" + m.len
m = m.merge(fs[["key", "covered", "w3", "span3", "range3", "w10", "w20", "w50", "placement_lo", "placement_hi", "nearest_w20"]], on="key", how="left")
for c in ["v5_pos_1based", "len", "reads_v5", "reads_v6", "v5probe_in_v5", "v5probe_in_v6", "v6probe_in_v5", "v6probe_in_v6", "mt4_v5", "mt4_v6",
          "v6_observed", "v5_observed", "n_events", "len_v5", "len_v6", "HM101_v5", "HM101_v6", "EMS_v5", "EMS_v6", "IBRC_v5", "IBRC_v6", "JCVI_v5", "JCVI_v6",
          "homopolymer_run", "tandem_copies", "win_start0", "win_end0", "n_set_calls_by_llr", "n_set_calls_by_fraction", "covered", "w3", "span3", "range3", "w10", "w20", "w50"]:
    m[c] = pd.to_numeric(m[c], errors="coerce")
for c in ["v6_expected", "v5_expected", "llr_sum", "HM101_llr", "EMS_llr", "IBRC_llr", "JCVI_llr"]:
    m[c] = pd.to_numeric(m[c], errors="coerce")
m.to_pickle(W + "/merged.pkl")
print(m.shape)
print(m.groupby(["decision", "rule"]).size())
