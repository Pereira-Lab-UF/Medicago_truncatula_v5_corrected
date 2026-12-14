#!/usr/bin/env python3
"""review-seq step 2: independent re-derivation of the decision of every difference.
Own implementation of the rules in the docstring of pipeline/v5c/C2_select.py. Contexts (homopolymer run, tandem copies)
are recomputed from the published v5 sequence, the evidence comes from my_evidence.tsv (step 1), the class support is
recomputed. The veto list is an argument (the pipeline's list or my own re-derivation).
Usage: s2_decide.py <DATA/v5c2> <v5.fa> <my_evidence.tsv> <veto.tsv or ''> <out.tsv> [<decisions table to compare with>]"""
import sys
from collections import Counter, defaultdict

D, V5, EVID, VETO, OUT = sys.argv[1:6]
CMP = sys.argv[6] if len(sys.argv) > 6 else D + "/differences_decisions.tsv"


def tsv(path):
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(h, line.rstrip("\n").split("\t")))


def fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line[0] == ">":
                if name:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    yield name, "".join(parts).upper()


G = dict(fasta(V5))
events = list(tsv(D + "/reads/events_all.tsv"))
r1 = {(r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"])): (r["decision"], r["reason"])
      for r in tsv(D + "/reads/decisions_all.tsv")}
assert len(r1) == len(events), (len(r1), len(events))


def smallest_period(s):
    for k in range(1, len(s) + 1):
        if len(s) % k == 0 and s == s[:k] * (len(s) // k):
            return s[:k]


def run_around_slot(seq, p, base):
    i = p
    while i > 0 and seq[i - 1] == base:
        i -= 1
    j = p
    while j < len(seq) and seq[j] == base:
        j += 1
    return j - i


def tandem_copies(seq, p, unit):
    """largest number of adjacent copies of any rotation of `unit` ending at / starting at slot p (as C1 defines it)"""
    k, best = len(unit), 0
    for ph in range(k):
        u = unit[ph:] + unit[:ph]
        r, i = 0, p
        while seq[i:i + k] == u and r < 200:
            r += 1
            i += k
        l, i = 0, p
        while i - k >= 0 and seq[i - k:i] == u and l < 200:
            l += 1
            i -= k
        best = max(best, l + r)
    return best


ctxdiff = Counter()
E = {}
for r in events:
    t, p, typ, n = r["tname"], int(r["tpos"]), r["type"], int(r["len"])
    key = (t, p, typ, n)
    assert key not in E, key
    s = G[t]
    d = dict(key=key, typ=typ, n=n, org=r["organelle_like"] == "True", r1=r1[key][0], r1why=r1[key][1], raw=r)
    if typ == "SNV":
        assert s[p] == r["ref"], key
        d["ctx"], d["run"], d["ul"], d["copies"] = "SNV", None, None, None
    elif n >= 50:
        d["ctx"], d["run"], d["ul"], d["copies"] = ">= 50 bp", None, None, None
    else:
        if typ == "DEL":
            assert s[p:p + n] == r["ref"], key
        x = r["alt"] if typ == "INS" else r["ref"]
        u = smallest_period(x)
        my_hp = run_around_slot(s, p, x[0]) if len(u) == 1 else 0
        my_cp = tandem_copies(s, p, u)
        if str(my_hp) != r["hp"]:
            ctxdiff["hp differs from events_all"] += 1
        if str(my_cp) != r["str_copies"]:
            ctxdiff["str_copies differs from events_all"] += 1
        if u != r["unit"]:
            ctxdiff["unit differs"] += 1
        if n == 1:
            run = my_hp if typ == "INS" else max(my_hp - 1, 0)
            b = ("0" if run == 0 else "1" if run == 1 else "2-3" if run <= 3 else "4-7" if run <= 7 else "8-11" if run <= 11
                 else "12-19" if run <= 19 else "20-21" if run <= 21 else "22-29" if run <= 29 else ">=30")
            d["ctx"], d["run"], d["ul"], d["copies"] = f"1 bp, run of {b}", run, 1, None
        else:
            cs = my_cp if typ == "INS" else max(my_cp - n // len(u), 0)
            ub = ("added to a homopolymer" if len(u) == 1 else "2-bp unit" if len(u) == 2 else "3-6-bp unit" if len(u) <= 6
                  else "unit of 7 bp or more")
            cb = "no copy present" if cs == 0 else "1-2 copies" if cs <= 2 else ">= 3 copies"
            d["ctx"], d["run"], d["ul"], d["copies"] = f"2-49 bp, {ub}, {cb}", None, len(u), cs
    if typ == "SNV":
        d["label"] = "SNV in a nuclear organelle-derived copy" if d["org"] else "SNV outside organelle-derived copies"
    else:
        d["label"] = ("insertion in v6: " if typ == "INS" else "deletion in v6: ") + d["ctx"]
    d["candidate"] = d["r1"] == "candidate"
    d["rnaveto"] = "RNA-seq supports" in d["r1why"]
    d["eligible"] = (not d["candidate"]) and (not d["rnaveto"]) and n < 50 and not (typ == "SNV" and not d["org"])
    E[key] = d
print("context recomputation vs events_all.tsv:", dict(ctxdiff) or "identical")
del G

ev = {r["cluster"]: r for r in tsv(EVID)}
members = defaultdict(list)
clseq = {}
for r in tsv(D + "/reads/probes.clusters.tsv"):
    clseq[r["cluster"]] = r["seq"]
    for x in r["events"].split(";"):
        p, typ, n = x.split(":")
        k = (r["seq"], int(p), typ, int(n))
        assert k in E and "cluster" not in E[k], k
        E[k]["cluster"] = r["cluster"]
        members[r["cluster"]].append(E[k])
unclustered = [d for d in E.values() if "cluster" not in d]
print("events", len(E), "clusters", len(members), "unclustered", len(unclustered))

MAXCOPY = 20


def read_rule(c):
    e, evs = ev[c], members[c]
    if any(d["n"] >= 50 for d in evs):
        return None
    v = e["read_verdict"]
    if v == "v6":
        return ("corrected", "R", "two-probe v6")
    if v == "v5":
        return ("kept as v5", "R", "two-probe v5")
    if v == "conflict":
        if e["EMS_call"] == "v6":
            return ("corrected", "R", "conflict, EMS v6")
        return ("kept as v5", "R", "conflict, EMS v5" if e["EMS_call"] == "v5" else "conflict, EMS no call")
    longest = max([d["run"] for d in evs if d["run"] is not None] or [0])
    if e["uniq"] == "v6 only" and longest < 8 and int(e["v5probe_in_v5"] or 0) <= MAXCOPY:
        if e["v6_presence"] == "present":
            return ("corrected", "R2", "v6 present")
        if e["v6_presence"] == "absent":
            return ("kept as v5", "R2", "v6 absent")
    if e["uniq"] == "v5 only":
        if e["v5_presence"] == "absent" and float(e["v5_expected"] or 0) >= 8:
            return ("corrected", "R3", "v5 absent")
        if e["v5_presence"] == "present":
            return ("kept as v5", "R3", "v5 present")
    return None


RD = {c: read_rule(c) for c in members}


def mtg(c):
    m = ev[c]["mt4_allele"]
    return m if m in ("v5", "v6") else "undecided"


sup = defaultdict(lambda: [0, 0])
agg = defaultdict(lambda: [0.0, 0])
multi = defaultdict(lambda: [0, 0])
sup_tworead = defaultdict(lambda: [0, 0])     # same, counting only two-probe verdicts (rule R), for the report
for c, evs in members.items():
    if any(d["n"] >= 50 or d["candidate"] or d["rnaveto"] for d in evs):
        continue
    rd = RD[c]
    if len(evs) == 1:
        lab = evs[0]["label"]
        if rd:
            sup[(lab, mtg(c))][0 if rd[0] == "corrected" else 1] += 1
            if rd[1] == "R":
                sup_tworead[(lab, mtg(c))][0 if rd[0] == "corrected" else 1] += 1
        elif ev[c]["llr_sum"] != "" and mtg(c) != "v5":
            agg[lab][0] += float(ev[c]["llr_sum"])
            agg[lab][1] += int(ev[c]["reads_v5"] or 0) + int(ev[c]["reads_v6"] or 0)
    elif rd:
        multi[mtg(c)][0 if rd[0] == "corrected" else 1] += 1


def active(lab, mt):
    if mt == "v5":
        a, b = sup.get((lab, "v5"), (0, 0))
        return a + b >= 20 and a >= 0.9 * (a + b)
    a, b = sup.get((lab, "undecided"), (0, 0))
    if a + b >= 20:
        return a >= 0.9 * (a + b)
    l, n = agg.get(lab, (0.0, 0))
    return n >= 100 and l >= 50 and (a + b == 0 or a >= 0.9 * (a + b))


ma, mb = multi.get("undecided", (0, 0))
MULTI = ma + mb >= 20 and ma >= 0.9 * (ma + mb)
vetoC, vetoK = set(), set()
if VETO:
    for r in tsv(VETO):
        if r["cluster"]:
            vetoC.add(r["cluster"])
        else:
            vetoK.add((r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"])))


def mt4_v5_is_evidence(d):
    """False for an insertion in v6 into a homopolymer of 8 bp or more"""
    if d["typ"] != "INS":
        return True
    if d["run"] is not None:
        return d["run"] < 8
    if d["ul"] == 1:
        return (d["copies"] or 0) < 8
    return True


res = {}
for c, evs in members.items():
    small = [d for d in evs if d["n"] < 50]
    big = [d for d in evs if d["n"] >= 50]
    for d in big:
        res[d["key"]] = ("kept as v5", "", "structural")
    if not small:
        continue

    def put(decision, level, rule):
        if decision == "corrected" and level in ("R2", "C") and c in vetoC:
            decision, level, rule = "kept as v5", "", "veto"
        for d in small:
            res[d["key"]] = (decision, level, rule)
    rd = RD[c]
    if rd:
        put(*rd)
        continue
    mt = "undecided" if big else mtg(c)
    if mt == "v6":
        put("corrected", "M", "Mt4.0 v6")
        continue
    if big:
        put("kept as v5", "", "next to structural")
        continue
    elig = all(d["eligible"] for d in small)
    if len(small) == 1:
        d = small[0]
        if elig and active(d["label"], mt):
            put("corrected", "C", "class rule single")
        elif mt == "v5" and mt4_v5_is_evidence(d):
            put("kept as v5", "M", "Mt4.0 v5")
        elif mt == "v5":
            put("kept as v5", "", "unresolved Mt4.0 v5 length in homopolymer")
        elif d["candidate"]:
            put("kept as v5", "", "unresolved candidate")
        elif d["rnaveto"]:
            put("kept as v5", "", "RNA-seq veto")
        else:
            put("kept as v5", "", "unresolved class not corrected")
        continue
    if mt == "v5" and any(mt4_v5_is_evidence(d) for d in small):
        put("kept as v5", "M", "Mt4.0 v5")
    elif mt == "v5":
        put("kept as v5", "", "unresolved Mt4.0 v5 length in homopolymer")
    elif elig and MULTI and any(active(d["label"], mt) for d in small):
        put("corrected", "C", "class rule cluster")
    else:
        put("kept as v5", "", "unresolved cluster")
for d in unclustered:
    if d["key"][0] in ("MtrunA17CP", "MtrunA17MT"):
        res[d["key"]] = ("kept as v5", "", "organelle")
    elif d["n"] >= 50:
        res[d["key"]] = ("kept as v5", "", "structural")
    elif d["eligible"] and active(d["label"], "undecided"):
        res[d["key"]] = ("kept as v5", "", "veto") if d["key"] in vetoK else ("corrected", "C", "class rule single")
    else:
        res[d["key"]] = ("kept as v5", "", "no probe")

LEVEL = {"R": "reads", "R2": "reads", "R3": "reads", "M": "Mt4.0", "C": "class rule", "": ""}
with open(OUT, "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\ttype\tlen\tcluster\tlabel\tr1\tdecision\tlevel\trule\n")
    for r in events:
        k = (r["tname"], int(r["tpos"]), r["type"], int(r["len"]))
        d = E[k]
        fo.write("\t".join([k[0], str(k[1] + 1), k[2], str(k[3]), d.get("cluster", ""), d["label"] if d["n"] < 50 else ">= 50 bp", d["r1"], *res[k]]) + "\n")
print("my decisions:", Counter((v[0], v[1]) for v in res.values()))
print("my rules:", Counter(v[2] for v in res.values()))
with open(OUT.replace(".tsv", "_class_support.tsv"), "w") as fo:
    fo.write("class\tmt4\tv5_errors\tv6_specific\tactive\tllr\treads\tv5_errors_two_probe_only\tv6_specific_two_probe_only\n")
    for lab in sorted({k[0] for k in sup} | set(agg)):
        for mt in ("v6", "undecided", "v5"):
            a, b = sup.get((lab, mt), (0, 0))
            a2, b2 = sup_tworead.get((lab, mt), (0, 0))
            l, n = agg.get(lab, (0.0, 0)) if mt == "undecided" else (0.0, 0)
            act = "" if mt == "v6" else ("yes" if (active(lab, mt) and not lab.startswith("SNV outside")) else "no")
            fo.write(f"{lab}\t{mt}\t{a}\t{b}\t{act}\t{l:.0f}\t{n}\t{a2}\t{b2}\n")
    for mt in ("v6", "undecided", "v5"):
        a, b = multi.get(mt, (0, 0))
        fo.write(f"cluster of several differences\t{mt}\t{a}\t{b}\t\t\t\t\t\n")
print("multi-difference support (undecided):", ma, mb, MULTI)

# ---- compare with the pipeline's table
their = {}
n = 0
for r in tsv(CMP):
    k = (r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"]))
    assert k not in their
    their[k] = r
    n += 1
print("rows in pipeline table:", n, "same keys:", set(their) == set(res))


def their_rule(r):
    x = r["reason"]
    if r["evidence"] == "reads":
        if x.startswith("independent reads carry the v6"):
            return "two-probe v6"
        if x.startswith("independent reads carry the v5"):
            return "two-probe v5"
        if x.startswith("read sets disagree; the read set of the v5 lineage (EMS) carries the v6"):
            return "conflict, EMS v6"
        if x.startswith("read sets disagree; the read set of the v5 lineage (EMS) carries the v5"):
            return "conflict, EMS v5"
        if x.startswith("read sets disagree"):
            return "conflict, EMS no call"
        if x.startswith("v6 haplotype present"):
            return "v6 present"
        if x.startswith("v6 haplotype absent"):
            return "v6 absent"
        if x.startswith("v5 haplotype absent"):
            return "v5 absent"
        if x.startswith("v5 haplotype present"):
            return "v5 present"
    if r["evidence"] == "Mt4.0":
        return "Mt4.0 v6" if r["decision"] == "corrected" else "Mt4.0 v5"
    if r["evidence"] == "class rule":
        return "class rule cluster" if x.startswith("class rule: cluster") else "class rule single"
    if x.startswith("difference of 50 bp"):
        return "structural"
    if x.startswith("unresolved: next to a difference of 50"):
        return "next to structural"
    if x.startswith("unresolved: after this correction"):
        return "veto"
    if x.startswith("unresolved: reads do not decide; Mt4.0 has the v5 length") or x.startswith("unresolved cluster of differences: reads do not decide; Mt4.0"):
        return "unresolved Mt4.0 v5 length in homopolymer"
    if x.startswith("unresolved: found only in the second"):
        return "unresolved candidate"
    if x.startswith("RNA-seq supported"):
        return "RNA-seq veto"
    if x.startswith("unresolved: not decided by reads or Mt4.0, and its class"):
        return "unresolved class not corrected"
    if x.startswith("unresolved cluster of differences: not decided"):
        return "unresolved cluster"
    return "?" + x[:40]


dd = Counter()
exs = defaultdict(list)
for k, mine in res.items():
    r = their[k]
    t = (r["decision"], r["evidence"], their_rule(r))
    m = (mine[0], LEVEL[mine[1]], mine[2])
    if t != m:
        dd[(m, t)] += 1
        if len(exs[(m, t)]) < 5:
            exs[(m, t)].append((k, E[k].get("cluster")))
    # context / class label written by the pipeline
    if E[k]["n"] < 50 and r["context_shorter_allele"] != E[k]["ctx"]:
        dd[("context label differs",)] += 1
    if r["probe_cluster"] != E[k].get("cluster", ""):
        dd[("cluster differs",)] += 1
print("disagreements (mine -> pipeline):", sum(v for k, v in dd.items()))
for k, v in dd.items():
    print(v, k, exs.get(k))
