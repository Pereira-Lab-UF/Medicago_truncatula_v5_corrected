#!/usr/bin/env python3
"""Per-difference evidence table for the audit: every v5/v6 difference with the independent evidence gathered for it.

Inputs
  1 differences  results/v5c/evidence/v5_v6_differences_with_decisions.tsv.gz   (the 46,103 differences and decisions)
  2 clusters     read test: probes.clusters.tsv        (which differences share one probe pair)
  3 pooled       read test: <prefix>.pooled.tsv        (reads per read set and pooled verdict, two-probe test)
  4 snv          read test: <prefix>.snv_presence.tsv  (presence of each haplotype at SNV sites)
  5 mt4          reviewer audit-seq: out/c1_probes.tsv (allele in the Mt4.0 assembly, isolated differences)
  6 context      reviewer audit-seq: out/indel_context.tsv (like-for-like repeat context of each indel)
Output: one row per difference, with
  audit_call   'v5 error (independent reads carry the v6 allele)'       two-probe verdict v6, or v6 haplotype present
                                                                         and v5 haplotype absent at an SNV site
               'v6-specific (independent reads carry the v5 allele)'     two-probe verdict v5, or v6 haplotype absent
               'v6 allele present in reads (v5 allele not testable)'     SNV sites whose v5 haplotype is not unique
               'read sets disagree' / 'reads mixed' / 'not decided by reads'
Usage: build_site_evidence.py <differences.tsv.gz> <probes.clusters.tsv> <pooled.tsv> <snv_presence.tsv> <c1_probes.tsv> <indel_context.tsv> <out.tsv.gz>
"""
import collections, csv, gzip, sys
diff, clus, pooled, snv, mt4, ctx, out = sys.argv[1:8]
ev2cl = {}
clrow = {}
for r in csv.DictReader(open(clus), delimiter="\t"):
    clrow[r["cluster"]] = r
    for e in r["events"].replace(";", ",").split(","):
        p, t, n = e.split(":")
        ev2cl[(r["seq"], int(p), t, int(n))] = r["cluster"]
P = {r["cluster"]: r for r in csv.DictReader(open(pooled), delimiter="\t")}
SN = {r["cluster"]: r for r in csv.DictReader(open(snv), delimiter="\t")}
M4 = {(r["v5_seq"], int(r["v5_pos_1based"]), r["type"], int(r["len"])): r for r in csv.DictReader(open(mt4), delimiter="\t")}
CX = {(r["tname"], int(r["tpos"]), r["type"], int(r["len"])): r for r in csv.DictReader(open(ctx), delimiter="\t")}
sets = [c[:-5] for c in next(iter(P.values())) if c.endswith("_call")]
def ctxbin(r):
    n = int(r["len"])
    if n >= 50: return ">=50 bp"
    if n == 1:
        s = int(r["run_short"])
        return "1 bp, run " + ("0" if s == 0 else "1" if s == 1 else "2-3" if s <= 3 else "4-7" if s <= 7 else "8-11" if s <= 11 else "12-19" if s <= 19 else "20-29" if s <= 29 else ">=30")
    ul, cs = int(r["unit_len"]), int(r["copies_short"])
    ub = "unit 1" if ul == 1 else "unit 2" if ul == 2 else "unit 3-6" if ul <= 6 else "unit >=7"
    return f"2-49 bp, {ub}, copies " + ("0" if cs == 0 else "1-2" if cs <= 2 else ">=3")
# like-for-like insertion:deletion ratio of each context bin (shorter allele), over all differences
tot = collections.Counter()
for k, r in CX.items(): tot[(ctxbin(r), r["type"])] += 1
hdr = ["v5_seq", "v5_pos_1based", "type", "len", "v5_bases", "v6_bases_v5_strand", "decision", "reason",
       "context_shorter_allele", "context_ins_del_ratio", "probe_cluster", "differences_in_cluster"] + \
      [f"{s}_reads_{h}" for s in sets for h in ("v5", "v6")] + \
      ["reads_v5_all", "reads_v6_all", "read_sets_calling_v6", "read_sets_calling_v5", "two_probe_verdict",
       "snv_v6_haplotype", "snv_v5_haplotype", "mt4_allele", "audit_call"]
calls = collections.Counter()
with gzip.open(out, "wt") as fo:
    fo.write("\t".join(hdr) + "\n")
    for r in csv.DictReader(gzip.open(diff, "rt"), delimiter="\t"):
        key0 = (r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"]))
        key1 = (r["v5_seq"], int(r["v5_pos_1based"]), r["type"], int(r["len"]))
        cx = CX.get(key0); cb = ratio = ""
        if cx:
            cb = ctxbin(cx); i, d = tot[(cb, "INS")], tot[(cb, "DEL")]
            ratio = f"{i}:{d}"
        c = ev2cl.get(key0, ""); p = P.get(c); s = SN.get(c)
        n_in = clrow[c]["n_events"] if c else ""
        reads = [p[f"{x}_{h}"] if p else "" for x in sets for h in ("v5", "v6")]
        tp = p["pooled_verdict"] if p else "no probe"
        v6h = s["v6_call"] if s else ""; v5h = s["v5_call"] if s else ""
        m = M4.get(key1); m4 = (m["mt4_allele"] if m and m["valid"] == "1" else "")
        if tp == "v6": call = "v5 error (independent reads carry the v6 allele)"
        elif tp == "v5": call = "v6-specific (independent reads carry the v5 allele)"
        elif tp == "conflict": call = "read sets disagree"
        elif s and v6h == "present" and v5h == "absent": call = "v5 error (independent reads carry the v6 allele)"
        elif s and v6h == "absent" and v5h in ("present", "probe not unique", "low", "untestable (expected < 8 reads)"): call = "v6-specific (independent reads carry the v5 allele)" if v5h == "present" else "v6 allele absent from reads (v5 allele not testable)"
        elif s and v6h == "present": call = "v6 allele present in reads (v5 allele not testable)" if v5h != "present" else "both alleles present in reads"
        elif tp == "mixed": call = "reads mixed"
        else: call = "not decided by reads"
        calls[(r["decision"], r["type"], call)] += 1
        fo.write("\t".join([r["v5_seq"], r["v5_pos_1based"], r["type"], r["len"], r["v5_bases"], r["v6_bases_v5_strand"], r["decision"], r["reason"],
                            cb, ratio, c, n_in] + reads +
                           [p["pooled_v5_reads"] if p else "", p["pooled_v6_reads"] if p else "", p["n_sets_v6"] if p else "", p["n_sets_v5"] if p else "", tp,
                            v6h, v5h, m4, call]) + "\n")
for k, v in sorted(calls.items()): print("\t".join(map(str, k)), v, sep="\t")
