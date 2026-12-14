#!/usr/bin/env python3
"""review-seq step 1: independent recomputation of the read evidence per probe cluster from the raw count files.
Implements the rules of the docstring of pipeline/v5c/reads/read_evidence.py with own code (no import of the pipeline).
Writes my_evidence.tsv and prints the comparison with reads/evidence.clusters.tsv."""
import math
import sys
from collections import Counter, defaultdict

D = sys.argv[1]
OUT = sys.argv[2]
RD = D + "/reads"
MINR = 4
LENS = [41, 61, 81, 101, 121]


def counts(path):
    c, meta = {}, {}
    with open(path) as fh:
        for line in fh:
            a, b = line.rstrip("\n").split("\t")
            if a[0] == "#":
                meta[a[1:]] = int(b)
            else:
                c[a] = int(b)
    return c, meta


seq_of = {}
with open(RD + "/all.patterns.tsv") as fh:
    for line in fh:
        a, b = line.rstrip("\n").split("\t")
        assert a not in seq_of
        seq_of[a] = b
G5, _ = counts(RD + "/genome_v5.counts.tsv")
G6, _ = counts(RD + "/genome_v6.counts.tsv")
M4, _ = counts(RD + "/genome_mt4.counts.tsv")
# read sets: keep counts per probe ID (not per sequence, unlike the pipeline) -> independent path
set_files = defaultdict(list)
order = []
with open(RD + "/read_sets.tsv") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[0] == "read_set" or not f[0] or f[0][0] == "#":
            continue
        c, meta = counts(f[2])
        assert f[3].endswith("/all.patterns.tsv")
        set_files[f[0]].append((f[1], c, meta))
        if f[0] not in order:
            order.append(f[0])
SETS = order
FILES = [(s, lab, c) for s in SETS for lab, c, _ in set_files[s]]

# ---- controls
ctlR = {m: [k for k in seq_of if k.startswith("ctlR.%d." % m) and G5[k] == 1 and G6[k] == 1] for m in LENS}
print("control windows usable:", {m: len(v) for m, v in ctlR.items()})
depth = {lab: {m: sum(c[k] for k in ctlR[m]) / len(ctlR[m]) for m in LENS} for _, lab, c in FILES}


def expected_plain(lab, L):
    d = depth[lab]
    if L <= LENS[0]:
        return d[LENS[0]]
    if L >= LENS[-1]:
        return d[LENS[-1]]
    for lo, hi in zip(LENS, LENS[1:]):
        if lo <= L <= hi:
            return d[lo] + (d[hi] - d[lo]) * (L - lo) / (hi - lo)


ctlH = defaultdict(list)       # n -> list of base ids (without .n)
for k in seq_of:
    if k.startswith("ctlH.") and k.endswith(".n"):
        base = k[:-2]
        n = int(k.split(".")[1])
        ok = (G5[k] == 1 and G6[k] == 1 and G5[base + ".minus1"] == 0 and G6[base + ".minus1"] == 0
              and G5[base + ".plus1"] == 0 and G6[base + ".plus1"] == 0)
        if ok:
            ctlH[n].append(base)
print("control homopolymers usable:", {n: len(ctlH[n]) for n in sorted(ctlH)})
depth_hp = {lab: {n: sum(c[b + ".n"] for b in ctlH[n]) / len(ctlH[n]) for n in ctlH if ctlH[n]} for _, lab, c in FILES}
profile = {}                   # (set, n) -> (short, exact, long) smoothed shares
rawprof = {}
for s in SETS:
    for n in range(4, 25):
        sh = ex = lo = 0
        for lab, c, _ in set_files[s]:
            for b in ctlH.get(n, []):
                sh += c[b + ".minus1"]
                ex += c[b + ".n"]
                lo += c[b + ".plus1"]
        t = sh + ex + lo
        rawprof[(s, n)] = (sh, ex, lo)
        if t > 0:
            profile[(s, n)] = ((sh + 0.5) / (t + 1.5), (ex + 0.5) / (t + 1.5), (lo + 0.5) / (t + 1.5))


def llr(s, L5, L6, n5, n6):
    """ln P(data | v6 length true) - ln P(data | v5 length true); data = reads with exactly L5 or exactly L6"""
    if L5 > 24 or L6 > 24:
        return None
    p6 = profile.get((s, max(4, min(24, L6))))
    p5 = profile.get((s, max(4, min(24, L5))))
    if p6 is None or p5 is None:
        return None
    if L6 > L5:
        obs5_if6, obs6_if6 = p6[0], p6[1]       # L5 is one short of the true L6
        obs5_if5, obs6_if5 = p5[1], p5[2]       # L6 is one long of the true L5
    else:
        obs5_if6, obs6_if6 = p6[2], p6[1]
        obs5_if5, obs6_if5 = p5[1], p5[0]
    a5, a6 = obs5_if6 / (obs5_if6 + obs6_if6), obs6_if6 / (obs5_if6 + obs6_if6)
    b5, b6 = obs5_if5 / (obs5_if5 + obs6_if5), obs6_if5 / (obs5_if5 + obs6_if5)
    return n6 * math.log(a6 / b6) + n5 * math.log(a5 / b5)


def run_from_probe(seq):
    """length of the homopolymer between two 20-bp flanks of a probe (None if the middle is not one base)"""
    mid = seq[20:len(seq) - 20]
    if len(set(mid)) <= 1:
        return len(mid)
    return None


def presence(pid, L, run):
    exp = 0.0
    obs = 0
    for s, lab, c in FILES:
        if run is None or run < 4:
            exp += expected_plain(lab, L)
        elif run <= 24:
            exp += depth_hp[lab].get(run, 0.0)
        obs += c[pid]
    if exp < 8:
        return exp, obs, "untestable"
    if obs == 0:
        return exp, obs, "absent"
    return exp, obs, ("present" if obs >= 0.3 * exp else "low")


rows = []
with open(RD + "/probes.clusters.tsv") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        rows.append(dict(zip(hdr, line.rstrip("\n").split("\t"))))
out = open(OUT, "w")
cols = ["cluster", "usable", "uniq", "hp1", "run5", "run6"] + [f"{s}_{x}" for s in SETS for x in ("v5", "v6", "call", "llr")] + \
       ["reads_v5", "reads_v6", "sets_v6", "sets_v5", "llr_sum", "read_verdict", "v6_expected", "v6_observed", "v6_presence",
        "v5_expected", "v5_observed", "v5_presence", "mt4_v5", "mt4_v6", "mt4_allele", "v5probe_in_v5", "v5probe_in_v6",
        "v6probe_in_v5", "v6probe_in_v6", "n_set_calls_by_llr", "n_set_calls_by_fraction", "note"]
out.write("\t".join(cols) + "\n")
notes = Counter()
for r in rows:
    c = r["cluster"]
    o = dict.fromkeys(cols, "")
    o["cluster"], o["usable"] = c, r["usable"]
    if r["usable"] != "yes":
        o["uniq"], o["read_verdict"] = "not usable", "no probe"
        out.write("\t".join(str(o[k]) for k in cols) + "\n")
        continue
    k5, k6 = c + ".v5", c + ".v6"
    s5, s6 = seq_of[k5], seq_of[k6]
    assert len(s5) == int(r["len_v5"]) and len(s6) == int(r["len_v6"]), c
    u5 = G5[k5] == 1 and G6[k5] == 0
    u6 = G6[k6] == 1 and G5[k6] == 0
    uniq = "both" if (u5 and u6) else "v6 only" if u6 else "v5 only" if u5 else "neither"
    evs = r["events"].split(";")
    one = evs[0].split(":")
    hp1 = len(evs) == 1 and one[1] in ("INS", "DEL") and one[2] == "1"
    note = []
    run5 = run6 = None
    if hp1:
        run5, run6 = run_from_probe(s5), run_from_probe(s6)
        if run5 is None or run6 is None or abs(run5 - run6) != 1:
            note.append("hp1 probe is not flank20+run+flank20")
            run5, run6 = len(s5) - 40, len(s6) - 40
        elif s5[:20] != s6[:20] or s5[-20:] != s6[-20:]:
            note.append("hp1 flanks differ")
        else:
            b = (s5[20] if run5 else s6[20])
            if s5[19] == b or s5[-20] == b:
                note.append("hp1 run touches same base in flank")
    per = []
    t5 = t6 = 0
    ncall = Counter()
    lsum, anyllr = 0.0, False
    by_llr = by_frac = 0
    mixed_set = False
    for s in SETS:
        a = sum(cc[k5] for _, cc, _ in set_files[s])
        b = sum(cc[k6] for _, cc, _ in set_files[s])
        call, ltxt = "", ""
        if uniq == "both":
            if hp1:
                v = llr(s, run5, run6, a, b)
                if v is not None:
                    anyllr = True
                    lsum += v
                    ltxt = "%.1f" % v
                    if a + b >= MINR and abs(v) >= 3:
                        call = "v6" if v > 0 else "v5"
                        by_llr += 1
            if call == "" and a + b >= MINR:
                fr = b / (a + b)
                if fr >= 0.8:
                    call = "v6"
                    by_frac += 1
                elif fr <= 0.2:
                    call = "v5"
                    by_frac += 1
                else:
                    call = "mixed"
                    mixed_set = True
        ncall[call] += 1
        t5 += a
        t6 += b
        per += [a, b, call, ltxt]
    if uniq != "both":
        verdict = "probes not unique"
    elif ncall["v6"] and ncall["v5"]:
        verdict = "conflict"
    elif ncall["v6"]:
        verdict = "v6"
    elif ncall["v5"]:
        verdict = "v5"
    elif anyllr and t5 + t6 >= MINR and lsum >= 6:
        verdict = "v6"
    elif anyllr and t5 + t6 >= MINR and lsum <= -6:
        verdict = "v5"
    elif mixed_set:
        verdict = "mixed"
    elif not anyllr and t5 + t6 >= 6:
        fr = t6 / (t5 + t6)
        verdict = "v6" if fr >= 0.8 else "v5" if fr <= 0.2 else "mixed"
    else:
        verdict = "too few reads"
    e6 = presence(k6, len(s6), run6 if hp1 else None) if u6 else (0.0, 0, "probe not unique")
    e5 = presence(k5, len(s5), run5 if hp1 else None) if u5 else (0.0, 0, "probe not unique")
    a4, b4 = M4[k5], M4[k6]
    if uniq == "both":
        mt = "v6" if (b4 and not a4) else "v5" if (a4 and not b4) else "both" if (a4 and b4) else "neither"
    else:
        mt = "v6 present" if (u6 and b4) else ""
    vals = [c, r["usable"], uniq, int(hp1), run5 if hp1 else "", run6 if hp1 else ""] + per + \
           [t5, t6, ncall["v6"], ncall["v5"], ("%.1f" % lsum) if anyllr else "", verdict, "%.1f" % e6[0], e6[1], e6[2],
            "%.1f" % e5[0], e5[1], e5[2], a4, b4, mt, G5[k5], G6[k5], G5[k6], G6[k6], by_llr, by_frac, "; ".join(note)]
    for n in note:
        notes[n] += 1
    out.write("\t".join(str(x) for x in vals) + "\n")
out.close()
print("notes:", dict(notes))
print("profiles (raw short/exact/long):")
for s in SETS:
    print(s, " ".join(f"{n}:{rawprof[(s, n)]}" for n in range(4, 25)))
print("depth per file:", {lab: {m: round(v, 2) for m, v in d.items()} for lab, d in depth.items()})
print("depth_hp sum over files:", {n: round(sum(depth_hp[lab].get(n, 0) for _, lab, _ in FILES), 1) for n in range(4, 25)})

# ---- comparison with the pipeline's table
mine = {}
with open(OUT) as fh:
    h = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        d = dict(zip(h, line.rstrip("\n").split("\t")))
        mine[d["cluster"]] = d
theirs = {}
with open(RD + "/evidence.clusters.tsv") as fh:
    h2 = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        d = dict(zip(h2, line.rstrip("\n").split("\t")))
        theirs[d["cluster"]] = d
print("clusters mine/theirs:", len(mine), len(theirs), "same set:", set(mine) == set(theirs))
cmpcols = [x for x in cols if x in h2 and x not in ("cluster",)]
diff = Counter()
ex = defaultdict(list)
for c in mine:
    a, b = mine[c], theirs[c]
    for k in cmpcols:
        x, y = a[k], b[k]
        if x == y:
            continue
        if k.endswith("llr") or k in ("llr_sum", "v6_expected", "v5_expected"):
            try:
                if abs(float(x) - float(y)) <= 0.1001:
                    diff[(k, "rounding (<=0.1)")] += 1
                    continue
            except ValueError:
                pass
        diff[(k, "DIFFERENT")] += 1
        if len(ex[k]) < 8:
            ex[k].append((c, x, y))
print("column differences:", dict(diff))
for k, v in ex.items():
    print(k, v)
