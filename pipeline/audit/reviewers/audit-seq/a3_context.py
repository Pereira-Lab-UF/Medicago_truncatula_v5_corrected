#!/usr/bin/env python3
"""Test A3: re-derive the sequence context of every indel from the v5 sequence with own code.
- re-implements the pipeline's hp / str_copies definitions independently and compares with the table;
- tests whether minimap2 placed each indel at its leftmost equivalent slot;
- computes a placement-independent context and a like-for-like context (by the SHORTER allele, i.e. the same
  pair of allele lengths for an insertion in v6 and a deletion in v6);
- writes out/indel_context.tsv for later tests.
Usage: a3_context.py <events.tsv> <v5.fa> <out_tsv>
"""
import collections
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter, period, ins_range, del_range, copies_from  # noqa: E402

EV, V5, OUT = sys.argv[1:4]
ev = list(csv.DictReader(open(EV), delimiter="\t"))
by = collections.defaultdict(list)
for r in ev:
    by[r["tname"]].append(r)


def run_at(seq, p, b):  # own version of "run of base b touching slot/base p"
    l = 0
    while p - 1 - l >= 0 and seq[p - 1 - l] == b:
        l += 1
    r = 0
    while p + r < len(seq) and seq[p + r] == b:
        r += 1
    return l + r


def pipeline_copies(seq, p, unit, maxc=200):  # independent re-implementation of the documented definition
    k, best = len(unit), 0
    for ph in range(k):
        u = unit[ph:] + unit[:ph]
        r, i = 0, p
        while seq[i:i + k] == u and r < maxc:
            r += 1
            i += k
        l, i = 0, p
        while i - k >= 0 and seq[i - k:i] == u and l < maxc:
            l += 1
            i -= k
        best = max(best, r + l)
    return best


rows = []
stats = collections.Counter()
for name, seq in fasta_iter(V5, keep=set(by)):
    for r in by[name]:
        p, n, typ = int(r["tpos"]), int(r["len"]), r["type"]
        if typ == "SNV":
            stats["snv_ref_ok"] += seq[p] == r["ref"]
            stats["snv"] += 1
            continue
        if typ == "DEL":
            stats["del_ref_ok"] += seq[p:p + n] == r["ref"]
            x = r["ref"]
        else:
            x = r["alt"]
        u = period(x)
        my_hp = run_at(seq, p, x[0]) if (len(u) == 1 and n < 50) else 0
        my_cp = pipeline_copies(seq, p, u) if n < 50 else 0
        stats["hp_match"] += my_hp == int(r["hp"])
        stats["cp_match"] += my_cp == int(r["str_copies"])
        stats["indel"] += 1
        if typ == "INS":
            pl, xl, pr = ins_range(seq, p, x)
            ul = period(xl)
            c_v5 = copies_from(seq, pl, ul)                    # complete copies of the unit in v5 at the run
            short_c, long_c = c_v5, c_v5 + n // len(ul)
            run_v5 = run_at(seq, pl, xl[0]) if len(ul) == 1 else 0
            short_run, long_run = (run_v5, run_v5 + n) if len(ul) == 1 else (None, None)
        else:
            pl, pr = del_range(seq, p, n)
            xl = seq[pl:pl + n]
            ul = period(xl)
            c_v5 = copies_from(seq, pl, ul)
            short_c, long_c = c_v5 - n // len(ul), c_v5
            run_v5 = run_at(seq, pl, xl[0]) if len(ul) == 1 else 0   # includes the deleted bases
            short_run, long_run = (run_v5 - n, run_v5) if len(ul) == 1 else (None, None)
        rows.append([name, p, typ, n, r["hp"], r["str_copies"], my_hp, my_cp, p - pl, pr - pl, ul, len(ul),
                     short_c, long_c, short_run if short_run is not None else "", long_run if long_run is not None else "",
                     r["organelle_like"]])
with open(OUT, "w") as fo:
    fo.write("tname\ttpos\ttype\tlen\thp\tstr_copies\tmy_hp\tmy_cp\toffset_from_leftmost\tshift_range\tunit\tunit_len\t"
             "copies_short\tcopies_long\trun_short\trun_long\torganelle_like\n")
    for x in rows:
        fo.write("\t".join(map(str, x)) + "\n")
print(dict(stats))

# placement: was minimap2's slot the leftmost equivalent slot?
off = collections.Counter((x[2], "leftmost" if x[8] == 0 else "not leftmost") for x in rows if x[3] < 50)
print("placement:", dict(off))
offr = collections.Counter((x[2], "range>0") for x in rows if x[3] < 50 and x[9] > 0)
print("events with a non-trivial shift range:", dict(offr))
# where in the range was the event placed? fraction rightmost
rm = collections.Counter((x[2], "rightmost" if x[8] == x[9] else "leftmost" if x[8] == 0 else "middle") for x in rows
                         if x[3] < 50 and x[9] > 0)
print("position within the shift range:", dict(rm))
