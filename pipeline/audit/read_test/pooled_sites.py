#!/usr/bin/env python3
"""Independent read test, pooled over the read sets: one verdict per site.

Input: <prefix>.sites.tsv from analyze_reads.py (per read set: reads with the v5 / v6 haplotype probe, 80 % verdict,
and for 1-bp homopolymer indels the likelihood verdict against the control error profile).
A site counts only when both probes are unique (column uniq == 'both').
Per read set the verdict is the likelihood verdict where there is one (|LLR| >= 3), else the 80 % rule (>= MINR reads).
Pooled verdict: 'v6' / 'v5' when every read set that decides agrees; 'conflict' when read sets disagree;
'mixed' when a read set has >= MINR reads split between the haplotypes; 'too few reads' otherwise.
Also pooled read counts and a pooled 80 % verdict on the summed reads (>= 6 reads), for classes without a profile.
Usage: pooled_sites.py <prefix> [min_reads=4]   -> <prefix>.pooled.tsv, <prefix>.pooled.summary.txt
"""
import collections, csv, sys
PRE = sys.argv[1]; MINR = int(sys.argv[2]) if len(sys.argv) > 2 else 4
rows = list(csv.DictReader(open(PRE + ".sites.tsv"), delimiter="\t"))
sets = [c[:-3] for c in rows[0] if c.endswith("_v5") and c != "len_v5"]
out = open(PRE + ".pooled.tsv", "w")
out.write("\t".join(["cluster", "seq", "win_start0", "class", "decision", "max_hp", "events", "uniq"] +
                    [f"{s}_{x}" for s in sets for x in ("v5", "v6", "call")] +
                    ["pooled_v5_reads", "pooled_v6_reads", "n_sets_v6", "n_sets_v5", "pooled_verdict"]) + "\n")
summ = collections.defaultdict(collections.Counter)
def runbin(r):
    c = r["class"]
    if c.startswith(("INS 1 bp", "DEL 1 bp")):
        n = int(r["max_hp"])           # homopolymer run in v5 at the site
        b = "run 0-3" if n <= 3 else "run 4-7" if n <= 7 else "run 8-11" if n <= 11 else "run 12-15" if n <= 15 else "run 16-19" if n <= 19 else "run 20-23" if n <= 23 else "run >=24"
        return c.split(",")[0] + ", v5 " + b
    return c
for r in rows:
    calls, t5, t6 = [], 0, 0
    for s in sets:
        a, b = int(r[f"{s}_v5"] or 0), int(r[f"{s}_v6"] or 0)
        t5 += a; t6 += b
        llr = r.get(f"{s}_llr", "")
        call = ""
        if r["uniq"] == "both":
            if llr not in ("", None):
                x = float(llr)
                call = "v6" if x >= 3 else "v5" if x <= -3 else ""
            if not call and a + b >= MINR:
                f = b / (a + b)
                call = "v6" if f >= 0.8 else "v5" if f <= 0.2 else "mixed"
        calls.append((a, b, call))
    n6 = sum(1 for c in calls if c[2] == "v6"); n5 = sum(1 for c in calls if c[2] == "v5")
    if r["uniq"] != "both": v = "probes not unique"
    elif n6 and n5: v = "conflict"
    elif n6: v = "v6"
    elif n5: v = "v5"
    elif any(c[2] == "mixed" for c in calls): v = "mixed"
    elif t5 + t6 >= 6 and not any(r.get(f"{s}_llr", "") not in ("", None) for s in sets):
        v = "v6" if t6 / (t5 + t6) >= 0.8 else "v5" if t6 / (t5 + t6) <= 0.2 else "mixed"
    else: v = "too few reads"
    out.write("\t".join([r["cluster"], r["seq"], r["win_start0"], r["class"], r["decision"], r["max_hp"], r["events"], r["uniq"]] +
                        [str(x) for c in calls for x in c] + [str(t5), str(t6), str(n6), str(n5), v]) + "\n")
    summ[(r["decision"], runbin(r))][v] += 1
out.close()
cols = ["v6", "v5", "conflict", "mixed", "too few reads", "probes not unique"]
with open(PRE + ".pooled.summary.txt", "w") as fo:
    def P(s):
        print(s); fo.write(s + "\n")
    P("read sets: " + ", ".join(sets) + f"; per-set verdict needs >= {MINR} reads (80 % rule) or |LLR| >= 3 (1-bp homopolymer indels)")
    P("\t".join(["decision", "class", "sites"] + cols + ["decided", "% v6 of decided"]))
    tot = collections.defaultdict(collections.Counter)
    for k in sorted(summ):
        c = summ[k]; n = sum(c.values()); d = c["v6"] + c["v5"]
        P("\t".join([k[0], k[1], str(n)] + [str(c[x]) for x in cols] + [str(d), f"{100*c['v6']/d:.1f}" if d else "-"]))
        tot[k[0]].update(c)
    for k, c in tot.items():
        d = c["v6"] + c["v5"]
        P(f"ALL {k}: sites {sum(c.values())}; decided {d}: v6 {c['v6']} ({100*c['v6']/max(d,1):.2f} %), v5 {c['v5']} ({100*c['v5']/max(d,1):.2f} %); conflict {c['conflict']}; mixed {c['mixed']}; too few reads {c['too few reads']}; probes not unique {c['probes not unique']}")
