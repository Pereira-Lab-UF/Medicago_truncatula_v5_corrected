#!/usr/bin/env python3
"""v5c step 3d (release 2): the differences between v5 and v6 that were NOT applied, as a VCF on published v5
coordinates, so that they can be inspected or tested with other data.

One record per difference (records of one cluster can touch or overlap; this VCF is a list, not a patch).
INFO: WHY   reads_v5    independent reads carry the v5 haplotype (the difference is specific to v6)
            mt4_v5      Mt4.0 carries the v5 haplotype
            long_reads_v5   the long reads of the v6 plant carry the v5 haplotype (an error of the v6 assembly)
            unresolved  no independent evidence decides
            ge50bp      difference of 50 bp or more (never applied)
      CLASS      repeat context of the difference, measured on the shorter allele
      CLS_V5ERR  share of v5 errors among the read-decided differences of that class (sites that Mt4.0 does not decide)
      CLS_N      number of read-decided differences behind CLS_V5ERR
      MT4        allele in Mt4.0 (v5, v6, both, neither, NA)
      R1         release 1: corrected, kept or candidate (found in the second alignment only)
      CLUSTER    probe cluster of the read test
      LR         verdict of the long reads of the v6 plant at the locus (v6, v5, both, neither, undecided, too_few_reads, NA)
      LRC        (flag) candidate of the long-read rule: the long reads carry the v6 haplotype clearly (log-likelihood
                 ratio of 20 or more, no excess of placed reads), Mt4.0 does not carry the v5 allele, nothing at the site
                 speaks against a correction, and the difference is not corrected only because of its class: one in
                 which more than one read-decided difference in ten is real (repeats of 2-bp units, several bases added
                 to a homopolymer), or one that no independent read tests (repeats of 30 units and more).
                 A flagged record that would overlap a correction or another flagged record is not flagged, so the
                 flagged records can be applied together with the corrections.
Usage: C3d_not_applied_vcf.py <differences_decisions.tsv> <v5.fa> <class_rule_support.tsv> <out.vcf>
"""
import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import read_fasta  # noqa: E402

DEC, V5, SUP, OUT = sys.argv[1:5]
G = read_fasta(V5)
order = {n: i for i, n in enumerate(G)}
sup = {}
for r in csv.DictReader(open(SUP), delimiter="\t"):
    if r["Mt4.0_at_the_site"] == "undecided" and r["class"] != "cluster of several differences":
        n = int(r["read_decided_v5_errors"]) + int(r["read_decided_v6_specific"])
        sup[r["class"]] = (r["share_v5_errors"], n)


def clean(x):
    return re.sub(r"[^A-Za-z0-9_.+-]", "", x.replace(">=", "ge").replace(" ", "_"))


recs, bad = [], 0
rows = list(csv.DictReader(open(DEC), delimiter="\t"))
# v5 intervals that the corrections occupy (the bases of the difference and one on each side), per sequence
taken = {}
for r in rows:
    if r["decision"] == "corrected":
        p = int(r["v5_pos_1based"])
        n = int(r["len"]) if r["type"] != "INS" else 0
        taken.setdefault(r["v5_seq"], []).append((p - 1, p + n))
nlrc = ndrop = 0
for r in rows:
    if r["decision"] == "corrected":
        continue
    seq, p, typ = G[r["v5_seq"]], int(r["v5_pos_1based"]), r["type"]
    if typ == "SNV":
        pos, ref, alt = p, r["v5_bases"], r["v6_bases_v5_strand"]
        lab = "SNV in a nuclear organelle-derived copy" if r["organelle_like"] == "True" else "SNV outside organelle-derived copies"
    else:
        if p < 2:                                        # no base before it to anchor the record on: not written
            bad += 1
            continue
        anchor = seq[p - 2].upper()                      # the base before the inserted or deleted bases
        pos = p - 1
        ref, alt = (anchor, anchor + r["v6_bases_v5_strand"]) if typ == "INS" else (anchor + r["v5_bases"], anchor)
        lab = ("insertion in v6: " if typ == "INS" else "deletion in v6: ") + r["context_shorter_allele"]
    ref, alt = ref.upper(), alt.upper()
    if seq[pos - 1:pos - 1 + len(ref)].upper() != ref:
        bad += 1
        continue
    why = "reads_v5" if r["evidence"] == "reads" else "mt4_v5" if r["evidence"] == "Mt4.0" else \
        "long_reads_v5" if r["evidence"] == "long reads" else \
        "ge50bp" if r["reason"].startswith("difference of 50 bp") else "unresolved"
    lab = r.get("class_for_the_rules") or lab          # the class as C2_select.py defines it (2-bp-unit repeats by copies)
    info = [f"WHY={why}", f"CLASS={clean(lab)}"]
    if lab in sup and sup[lab][1]:
        info += [f"CLS_V5ERR={sup[lab][0]}", f"CLS_N={sup[lab][1]}"]
    info += [f"MT4={clean(r['mt4_allele']) or 'NA'}",
             "R1=" + ("candidate" if not r["release1_decision"] else "corrected" if r["release1_decision"] == "corrected" else "kept")]
    info.append("LR=" + (clean(r.get("long_read_verdict", "")) or "NA"))
    if r["probe_cluster"]:
        info.append(f"CLUSTER={r['probe_cluster']}")
    if r.get("long_read_candidate") == "yes":
        a, b = pos, pos + len(ref) - 1                      # 1-based span of the record
        if any(x <= b + 1 and a - 1 <= y for x, y in taken.get(r["v5_seq"], ())):
            ndrop += 1
        else:
            taken.setdefault(r["v5_seq"], []).append((a, b))
            info.append("LRC")
            nlrc += 1
    recs.append((order[r["v5_seq"]], pos, r["v5_seq"], ref, alt, ";".join(info)))
assert bad == 0, f"{bad} records do not match the reference"
recs.sort()
with open(OUT, "w") as fo:
    fo.write("##fileformat=VCFv4.2\n##source=pipeline/v5c/C3d_not_applied_vcf.py\n##reference=MtrunA17r5.0-20161119-ANR.genome.fasta\n")
    for n in G:
        fo.write(f"##contig=<ID={n},length={len(G[n])}>\n")
    for k, t, d in (("WHY", "String", "Why the difference was not applied: reads_v5, mt4_v5, long_reads_v5, unresolved, ge50bp"),
                    ("CLASS", "String", "Repeat context of the difference, measured on the shorter allele"),
                    ("CLS_V5ERR", "Float", "Share of v5 errors among the read-decided differences of this class that Mt4.0 does not decide"),
                    ("CLS_N", "Integer", "Number of read-decided differences behind CLS_V5ERR"),
                    ("MT4", "String", "Allele in the Mt4.0 assembly: v5, v6, both, neither, NA"),
                    ("R1", "String", "Release 1: corrected, kept, or candidate (found in the second alignment only)"),
                    ("LR", "String", "Verdict of the long reads of the v6 plant at the locus: v6, v5, both, neither, undecided, "
                                     "too_few_reads, NA (not tested)"),
                    ("CLUSTER", "String", "Probe cluster of the read test")):
        fo.write(f'##INFO=<ID={k},Number=1,Type={t},Description="{d}">\n')
    fo.write('##INFO=<ID=LRC,Number=0,Type=Flag,Description="Candidate of the long-read rule: the long reads of the v6 plant carry '
             'the v6 haplotype clearly, Mt4.0 does not carry the v5 allele and nothing at the site speaks against a correction; not '
             'corrected only because of its class: more than one read-decided difference in ten of the class is real, or no '
             'independent read tests the class (repeats of 2-bp units, several bases added to a homopolymer, repeats of 30 '
             'units and more). The flagged records do not overlap '
             'each other or the corrections">\n')
    fo.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for _, pos, name, ref, alt, info in recs:
        fo.write(f"{name}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t{info}\n")
print(f"{len(recs)} differences not applied -> {OUT}")
print(f"{nlrc} flagged LRC (candidates of the long-read rule); {ndrop} candidates not flagged because they touch a correction or "
      "another candidate")
