#!/usr/bin/env python3
"""v5c step 2: choose which v5/v6 differences are corrected in v5c.

Policy (evidence in docs/V5_VS_V6.md and results/v5_vs_v6/evidence_dossier.md, dimension v5_base_errors):
- Bases missing from v5 (insertions in v6, < 50 bp) are corrected when the difference has the one-sided pattern of
  CLR-era consensus under-calls (insertions in v6 outnumber deletions in v6 by >= 7:1 in that context):
    1-bp insertions in any context (homopolymer >= 4: 34:1; homopolymer 2-3: 7:1; non-repetitive: 28:1);
    2-49-bp insertions in tandem repeats of >= 3 copies (10:1) or in non-repetitive sequence (563:0).
  Not corrected: 2-49-bp insertions next to only 1-2 tandem copies (193 vs 256 deletions, i.e. symmetric).
- Bases present in v5 but absent from v6 (deletions in v6) are not corrected (no directional evidence).
- SNVs are corrected only in nuclear copies of organelle DNA (organelle_like): there v5 is homogenised toward the
  organelle genome (0 mismatches/kb to the organelle vs 25/kb to v6, C>T-rich v6 alleles). Other SNVs are kept as in v5
  (RNA from an independent A17 stock favours the v5 allele at most informative sites).
- Veto: no correction where RNA-seq reads (PRJNA554677; exact-match votes, either of two independent tests) support v5,
  except at organelle-like sites, where reads from the organelle transcripts carry the v5 base and the vote is uninformative.
- Complex differences: an insertion within 30 bp of an indel that is not applied is left as in v5 (applying part of a
  local difference would create a sequence found in neither assembly).
Deletions/insertions >= 50 bp (copy-number differences of tandem repeats, collapsed arrays) are not applied: v5c keeps
the v5 assembly structure.

Usage: C2_select.py <events.tsv> <sites_rna_strict.tsv> <v_rna_sites_uniq.tsv> <out_dir>
"""
import bisect
import collections
import csv
import os
import sys

EV, RNA1, RNA2, OUT = sys.argv[1:5]


def read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


veto = set()
for path in (RNA1, RNA2):
    for r in read(path):
        # organelle-like sites are not informative: reads from the organelle transcripts themselves carry the v5 base
        org = r.get("organelle_like", r.get("organelle_gene", "False")) == "True"
        if r["verdict"] == "v5" and not org:
            veto.add((r["tname"], int(r["tpos"]), r["type"], int(r["len"])))
rows = read(EV)
# the directional evidence behind the policy: insertions vs deletions in v6, by sequence context
ctx = collections.Counter()
for r in rows:
    if r["type"] == "SNV":
        continue
    n, hp, cp = int(r["len"]), int(r["hp"]), int(r["str_copies"])
    if n >= 50:
        k = "indel >= 50 bp"
    elif n == 1:
        k = "1 bp, homopolymer >= 4" if hp >= 4 else "1 bp, homopolymer 2-3" if hp >= 2 else "1 bp, non-repetitive"
    else:
        k = "2-49 bp, tandem repeat >= 3 copies" if cp >= 3 else "2-49 bp, non-repetitive" if cp == 0 else "2-49 bp, 1-2 tandem copies"
    ctx[(k, r["type"])] += 1
with open(os.path.join(OUT, "context_asymmetry.tsv"), "w") as fo:
    fo.write("context\tinsertions_in_v6\tdeletions_in_v6\tratio\tinsertions_corrected\n")
    for k in sorted({k for k, _ in ctx}):
        i, d = ctx[(k, "INS")], ctx[(k, "DEL")]
        fo.write(f"{k}\t{i}\t{d}\t{i / d:.1f}\t{'no' if k.startswith(('indel', '2-49 bp, 1-2')) else 'yes'}\n" if d else
                 f"{k}\t{i}\t{d}\tno deletions\tyes\n")
out, why = [], collections.Counter()
for r in rows:
    n, typ, cp = int(r["len"]), r["type"], int(r["str_copies"])
    key = (r["tname"], int(r["tpos"]), typ, n)
    if typ == "INS" and n < 50:
        if n == 1:
            cls = "1-bp insertion"
        elif cp >= 3:
            cls = "2-49-bp insertion in tandem repeat (>=3 copies)"
        elif cp == 0:
            cls = "2-49-bp insertion, non-repetitive"
        else:
            why["not applied: 2-49-bp insertion next to 1-2 tandem copies (symmetric class)"] += 1
            continue
    elif typ == "SNV" and r["organelle_like"] == "True":
        cls = "SNV in nuclear organelle-derived copy"
    else:
        why["not applied: " + ("SNV outside organelle-derived copies" if typ == "SNV" else
                                "deletion in v6" if typ == "DEL" else "insertion >= 50 bp")] += 1
        continue
    if key in veto:
        why["vetoed: RNA-seq supports v5 (" + cls + ")"] += 1
        continue
    out.append(dict(r, correction_class=cls))
# complex differences: an insertion within 30 bp of an indel that is not applied is part of one local difference
# (e.g. a shifted base); applying only part of it would create a sequence found in neither assembly, so v5 is kept there.
# Iterate, because dropping an insertion can make its own neighbours complex.
WIN = 30
applied = {(r["tname"], int(r["tpos"]), r["type"], int(r["len"])) for r in out}
indels = collections.defaultdict(list)
for r in rows:
    if r["type"] != "SNV":
        indels[r["tname"]].append((int(r["tpos"]), (r["tname"], int(r["tpos"]), r["type"], int(r["len"]))))
for t in indels:
    indels[t].sort()
changed = True
while changed:
    changed = False
    for r in out:
        k = (r["tname"], int(r["tpos"]), r["type"], int(r["len"]))
        if r["type"] != "INS" or k not in applied:
            continue
        p, lst = int(r["tpos"]), indels[r["tname"]]
        i = bisect.bisect_left(lst, (p - WIN - int(r["len"]),))
        while i < len(lst) and lst[i][0] <= p + WIN + int(r["len"]):
            kk = lst[i][1]
            if kk != k and kk not in applied:
                applied.discard(k)
                changed = True
                break
            i += 1
dropped = [r for r in out if (r["tname"], int(r["tpos"]), r["type"], int(r["len"])) not in applied]
out = [r for r in out if (r["tname"], int(r["tpos"]), r["type"], int(r["len"])) in applied]
for r in dropped:
    why["not applied: part of a complex difference (within 30 bp of an indel that is not applied)"] += 1
for r in out:
    why["applied: " + r["correction_class"]] += 1
# every difference with its decision (the full record behind the corrections)
decision = {}
for r in rows:
    decision[(r["tname"], int(r["tpos"]), r["type"], int(r["len"]))] = ""
appl = {(r["tname"], int(r["tpos"]), r["type"], int(r["len"])): r["correction_class"] for r in out}
drop = {(r["tname"], int(r["tpos"]), r["type"], int(r["len"])) for r in dropped}
with open(os.path.join(OUT, "differences_decisions.tsv"), "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\ttype\tlen\tv5_bases\tv6_bases_v5_strand\tv6_seq\tv6_pos_1based\tv6_strand\t"
             "homopolymer_run\ttandem_copies\torganelle_like\tdecision\treason\n")
    for r in rows:
        k = (r["tname"], int(r["tpos"]), r["type"], int(r["len"]))
        n, typ, cp = k[3], k[2], int(r["str_copies"])
        if k in appl:
            dec, why_ = "corrected", appl[k]
        elif k in drop:
            dec, why_ = "kept as v5", "part of a complex difference (within 30 bp of an indel that is not applied)"
        elif k in veto and (typ != "SNV" or r["organelle_like"] == "True"):
            dec, why_ = "kept as v5", "RNA-seq supports the v5 base"
        elif typ == "INS" and n >= 50:
            dec, why_ = "kept as v5", "insertion >= 50 bp (structural / copy-number difference)"
        elif typ == "INS":
            dec, why_ = "kept as v5", "2-49-bp insertion next to 1-2 tandem copies (no directional evidence)"
        elif typ == "DEL":
            dec, why_ = "kept as v5", "deletion in v6 (no directional evidence)"
        else:
            dec, why_ = "kept as v5", "SNV outside organelle-derived copies (RNA-seq favours v5 at most informative SNVs)"
        pos1 = int(r["tpos"]) + 1
        fo.write(f"{r['tname']}\t{pos1}\t{typ}\t{n}\t{r['ref']}\t{r['alt']}\t{r.get('v6_seq', '')}\t"
                 f"{int(r['v6_pos']) + 1 if r.get('v6_pos') else ''}\t{r.get('v6_strand', '')}\t{r['hp']}\t{cp}\t{r['organelle_like']}\t{dec}\t{why_}\n")
with open(os.path.join(OUT, "corrections.tsv"), "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0].keys()) + ["correction_class"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
with open(os.path.join(OUT, "corrections_summary.tsv"), "w") as fo:
    fo.write("category\tevents\n")
    for k, v in sorted(why.items()):
        fo.write(f"{k}\t{v}\n")
for k, v in sorted(why.items()):
    print(f"{v:7d}  {k}")
print(f"corrections: {len(out)}; vetoed keys available: {len(veto)}")
