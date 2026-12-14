#!/usr/bin/env python3
"""Release 2, independent evidence per probe cluster: which haplotype do other A17 read sets and the Mt4.0 assembly carry?

Every cluster of nearby v5/v6 differences has two probes, the v5 haplotype and the v6 haplotype (build_probes.py).
A probe is 'unique' when it occurs exactly once in its own assembly and never in the other.

Per read set (reads of all its FASTQ files that were counted with both probes):
  two-probe call, when both probes are unique:
    single 1-bp differences in homopolymers of 4 to 24 bp (length of the longer allele): log-likelihood ratio of 'v6
      length is true' against 'v5 length is true', with the rate at which reads are one base short or long measured on
      control homopolymers of the same length on which v5 and v6 agree; call at |LLR| >= 3 with >= MINR reads.
      'mixed' instead when more than 20 % of the reads have the other length and the reads fit an equal mixture of
      both lengths better than either length alone (log-likelihood ratio >= 3): read errors do not explain them
    single 1-bp differences in runs of more than 24 bp: no call (no read tests them)
    single differences of one or two units in a perfect tandem repeat (unit of 2-6 bp, 3 copies or more in the longer
      allele): the same likelihood ratios, with the rate at which reads are one or two units short or long measured
      per read set on control repeats of the same kind of unit (AT; other 2-bp units; 3 bp; 4-6 bp) and the same
      number of copies on which v5 and v6 agree (build_controls_tandem.py). Reads slip in such repeats when the
      library is amplified, the more the longer the repeat, so a fixed share of the reads is not a valid threshold
      for a deep or strongly amplified read set. Used when the control counts were given and every read set with
      reads at the site has a profile for it; otherwise the rule of the next line
    all other clusters: >= MINR reads and >= 80 % for one haplotype; 'mixed' between 20 and 80 %
Pooled over the read sets:
  v6 / v5      at least one read set calls it, none calls the other, and the pooled reads agree (>= 80 % for that
               haplotype; for the homopolymer and tandem-repeat differences: summed LLR >= 3 and not 'mixed' by
               the test above, applied to the sums). Without any call: >= 6 pooled reads at 80 %, or a summed LLR
               >= 6 / <= -6 with >= MINR pooled reads
  conflict     read sets call different haplotypes
  mixed        the reads carry both haplotypes in numbers that read errors do not explain
  too few reads   fewer than MINR reads, or reads that do not decide (likelihood ratio between the thresholds, runs of
               more than 24 bp)
Haplotype presence (used where one haplotype is not unique, e.g. organelle-derived and multi-copy sites):
  expected reads for a probe = reads per control window of that length (windows identical and unique in v5 and v6);
  for a haplotype of a homopolymer or of a tandem repeat, reads per control repeat of that length, because reads
  cross a long repeat without error less often than they cross other sequence;
  present: observed >= 30 % of expected; absent: 0 reads where >= 8 are expected; low: in between.
  A read set of kind 'hic' (reads of a Hi-C library) covers the genome unevenly, so no absence is concluded from it:
  the expectation and the three states come from the whole-genome sets alone. Its reads count only in two ways: a
  haplotype that it holds in 3 reads or more and at 10 % or more of its own expectation is never 'absent' ('low'
  instead; a few reads among several hundred are read errors, not presence), and a haplotype that the whole-genome
  sets cannot test or see at low depth is 'present' when the Hi-C set alone has it at >= 30 % of its own
  expectation (>= 8).
  The observed number that is written is the sum over all sets.
Mt4.0: v6 / v5 / both / neither, from the exact probes in the Mt4.0 assembly (both probes unique).
The last four columns give how often each probe occurs in the v5 and in the v6 assembly.

Usage: read_evidence.py <probes.clusters.tsv> <all.patterns.tsv> <genome_v5.counts> <genome_v6.counts> <genome_mt4.counts>
                        <read_sets.tsv> <out_prefix> [MINR=4] [<controls_tandem.patterns.tsv> <its counts in v5> <in v6>]
  read_sets.tsv: read_set <tab> label <tab> counts file <tab> patterns file used for that count (id <tab> sequence)
                 [<tab> kind: 'wgs' (default) or 'hic' [<tab> counts of the tandem-repeat control probes in that file]]
Outputs: <out_prefix>.clusters.tsv, <out_prefix>.summary.txt
"""
import collections
import csv
import math
import sys

CL, PAT, G5, G6, M4, SETS, OUT = sys.argv[1:8]
MINR = int(sys.argv[8]) if len(sys.argv) > 8 else 4
TPAT, TG5, TG6 = sys.argv[9:12] if len(sys.argv) > 11 else (None, None, None)
XS = (41, 61, 81, 101, 121)


def load_counts(p):
    d, meta = {}, {}
    for l in open(p):
        k, v = l.rstrip("\n").split("\t")
        if k.startswith("#"):
            meta[k[1:]] = int(v)
        else:
            d[k] = max(int(v), 0)
    return d, meta


def load_pat(p):
    return dict(l.rstrip("\n").split("\t") for l in open(p))


pat = load_pat(PAT)
g5, _ = load_counts(G5)
g6, _ = load_counts(G6)
m4, _ = load_counts(M4)
files = collections.defaultdict(list)      # read set -> [(label, {sequence: count}, reads, bases)]
UNEVEN = set()                             # read sets of kind 'hic'
tfiles = collections.defaultdict(list)     # read set -> [counts of the tandem-repeat control probes per file, or None]
patcache = {}
for l in open(SETS):
    if l.startswith("#") or not l.strip():
        continue
    x = l.rstrip("\n").split("\t")
    rs, label, cf, pf = x[:4]
    if rs == "read_set":
        continue
    if len(x) > 4 and x[4] == "hic":
        UNEVEN.add(rs)
    if pf not in patcache:
        patcache[pf] = load_pat(pf)
    c, meta = load_counts(cf)
    p = patcache[pf]
    files[rs].append((label, {p[k]: v for k, v in c.items() if k in p}, meta.get("reads", 0), meta.get("bases", 0)))
    tfiles[rs].append(load_counts(x[5]) if TPAT and len(x) > 5 and x[5] else None)      # (counts, {reads, bases})
sets = list(files)
rep = open(OUT + ".summary.txt", "w")


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    rep.write(s + "\n")


P("# read sets")
for s in sets:
    P(f"{s}: " + "; ".join(f"{lab} {r / 1e6:.1f} M reads, {b / 430e6:.1f}x" for lab, d, r, b in files[s]) +
      f"; total {sum(b for _, _, _, b in files[s]) / 430e6:.1f}x")
# ---- controls: depth by probe length per file, homopolymer error profile per read set
ctl_r = {m: [pat[k] for k in pat if k.startswith(f"ctlR.{m}.") and g5.get(k) == 1 and g6.get(k) == 1] for m in XS}
depth = {}
for s in sets:
    for lab, d, _, _ in files[s]:
        depth[lab] = {m: sum(d.get(x, 0) for x in ctl_r[m]) / len(ctl_r[m]) for m in XS}


def expect(lab, m):
    dd = depth[lab]
    if m <= 41:
        return dd[41]
    for a, b in zip(XS, XS[1:]):
        if m <= b:
            return dd[a] + (dd[b] - dd[a]) * (m - a) / (b - a)
    return dd[121]


# reads per control homopolymer probe of exact length n, per file (expected depth of a homopolymer probe)
ctl_h = collections.defaultdict(list)
for k in pat:
    if k.startswith("ctlH.") and k.endswith(".n"):
        b = k[:-2]
        if g5[k] == 1 and g6[k] == 1 and g5[b + ".minus1"] == 0 and g6[b + ".minus1"] == 0 and g5[b + ".plus1"] == 0 and g6[b + ".plus1"] == 0:
            ctl_h[int(k.split(".")[1])].append(pat[k])
depth_hp = {}
for s in sets:
    for lab, d, _, _ in files[s]:
        depth_hp[lab] = {n: sum(d.get(x, 0) for x in v) / len(v) for n, v in ctl_h.items() if v}
P("\n# control homopolymers (v5 and v6 agree on the length n): share of reads one base short / exact / one base long")
prof = {}
for s in sets:
    line = []
    for n in range(4, 25):
        c = [0, 0, 0]
        for k in pat:
            if not (k.startswith(f"ctlH.{n}.") and k.endswith(".n")):
                continue
            b = k[:-2]
            if not (g5[k] == 1 and g6[k] == 1 and g5[b + ".minus1"] == 0 and g6[b + ".minus1"] == 0
                    and g5[b + ".plus1"] == 0 and g6[b + ".plus1"] == 0):
                continue
            for lab, d, _, _ in files[s]:
                c[0] += d.get(pat[b + ".minus1"], 0)
                c[1] += d.get(pat[k], 0)
                c[2] += d.get(pat[b + ".plus1"], 0)
        t = sum(c)
        if t:
            prof[(s, n)] = tuple((x + 0.5) / (t + 1.5) for x in c)
            line.append(f"n={n}: {100 * c[0] / t:.1f}/{100 * c[1] / t:.1f}/{100 * c[2] / t:.1f} ({t})")
    P(s, "|", "; ".join(line))


def llr_hp(s, run5, run6, n5, n6):
    """1-bp homopolymer difference: (log-likelihood ratio 'v6 length true' vs 'v5 length true', log-likelihood ratio of
    'an equal mixture of both lengths' vs 'v6 length true', the same vs 'v5 length true'); None when the longer allele
    is a run of less than 4 or more than 24 bp"""
    if max(run5, run6) > 24 or max(run5, run6) < 4:
        return None
    a, b = prof.get((s, min(max(run6, 4), 24))), prof.get((s, min(max(run5, 4), 24)))
    if a is None or b is None:
        return None
    if run6 == run5 + 1:      # v6 longer: reads with run5 are 'one short' if v6 is true; reads with run6 'one long' if v5 is
        p6_v6, p5_v6, p5_v5, p6_v5 = a[1], a[0], b[1], b[2]
    else:
        p6_v6, p5_v6, p5_v5, p6_v5 = a[1], a[2], b[1], b[0]
    p6_v6, p5_v6 = p6_v6 / (p6_v6 + p5_v6), p5_v6 / (p6_v6 + p5_v6)
    p5_v5, p6_v5 = p5_v5 / (p5_v5 + p6_v5), p6_v5 / (p5_v5 + p6_v5)
    l6 = n6 * math.log(p6_v6) + n5 * math.log(p5_v6)
    l5 = n6 * math.log(p6_v5) + n5 * math.log(p5_v5)
    lm = n6 * math.log(0.5 * (p6_v6 + p6_v5)) + n5 * math.log(0.5 * (p5_v6 + p5_v5))
    return l6 - l5, lm - l6, lm - l5


# ---- tandem repeats: slippage profile per read set, from control repeats on which v5 and v6 agree
TOFF = ("minus2", "minus1", "n", "plus1", "plus2")
MINT, MAXW = 300, 4            # reads wanted for a profile; copy numbers pooled on each side at most
tctl = collections.defaultdict(list)       # (unit class, copies) -> [control locus id without the tag]
if TPAT:
    tg5, tg6 = load_counts(TG5)[0], load_counts(TG6)[0]
    for k in load_pat(TPAT):
        if k.endswith(".n"):
            b = k[:-2]
            if tg5[k] == 1 and tg6[k] == 1 and not any(tg5[f"{b}.{x}"] or tg6[f"{b}.{x}"] for x in TOFF if x != "n"):
                f = b.split(".")
                tctl[(f[3].split("_")[0], int(f[2]))].append(b)
tsum = {}                                  # (read set or kind, unit class, copies) -> reads per offset, summed over the loci
kind_of = {s: "hic" if s in UNEVEN else "wgs" for s in sets}
for s in sets:
    if not tfiles[s] or any(d is None for d in tfiles[s]):
        continue
    for (uc, cp), loci in tctl.items():
        tot = [0] * 5
        for b in loci:
            c = [sum(d.get(f"{b}.{x}", 0) for d, _ in tfiles[s]) for x in TOFF]
            if sum(c) >= 10 and max(c) > c[2]:          # this plant has another length here: not a control
                continue
            tot = [a + x for a, x in zip(tot, c)]
        tsum[(s, uc, cp)] = tot
        g = tsum.setdefault((kind_of[s], uc, cp), [0] * 5)
        tsum[(kind_of[s], uc, cp)] = [a + x for a, x in zip(g, tot)]
tcache = {}


def tprof(s, uc, cp):
    """share of the reads of a repeat of `cp` copies that have 2 or 1 units less, the exact number, 1 or 2 more: from
    the control repeats of this copy number and of up to MAXW neighbouring copy numbers on each side (as few as give
    MINT reads); of the read set itself, or of all read sets of its kind when it has too few reads; None without"""
    if (s, uc, cp) not in tcache:
        res = None
        for who in (s, kind_of.get(s)):
            for w in range(MAXW + 1):
                tot = [0] * 5
                for c in range(max(3, cp - w), cp + w + 1):
                    tot = [a + x for a, x in zip(tot, tsum.get((who, uc, c), [0] * 5))]
                if sum(tot) >= MINT:
                    break
            if sum(tot) >= MINT:
                res = tuple((x + 0.5) / (sum(tot) + 2.5) for x in tot)
                break
        tcache[(s, uc, cp)] = res
    return tcache[(s, uc, cp)]


def tandem_site(r, s5, s6):
    """(unit class, copies in v5, copies in v6, units of difference) when the cluster is one difference of one or two
    units in a perfect tandem repeat of a unit of 2-6 bp with 3 copies or more in the longer allele; else None"""
    if not TPAT or r["n_events"] != "1" or not r["class"].startswith(("INS 2-49 bp", "DEL 2-49 bp")) or min(len(s5), len(s6)) < 42:
        return None
    c5, c6 = s5[20:-20], s6[20:-20]
    lo, sh = (c6, c5) if len(c6) > len(c5) else (c5, c6)
    n = len(lo) - len(sh)
    for u in range(2, 7):
        if n % u or n // u > 2 or len(lo) < 3 * u:
            continue
        if all(lo[i] == lo[i + u] for i in range(len(lo) - u)) and lo[n:] == sh:
            unit = lo[:u]
            if len(set(unit)) == 1 or any(u % d == 0 and unit == unit[:d] * (u // d) for d in range(2, u)):
                return None
            uc = ("AT" if unit in ("AT", "TA") else "2") if u == 2 else "3" if u == 3 else "4-6"
            return uc, len(c5) // u, len(c6) // u, n // u
    return None


def llr_3way(n5, n6, p6_v6, p5_v6, p5_v5, p6_v5):
    p6_v6, p5_v6 = p6_v6 / (p6_v6 + p5_v6), p5_v6 / (p6_v6 + p5_v6)
    p5_v5, p6_v5 = p5_v5 / (p5_v5 + p6_v5), p6_v5 / (p5_v5 + p6_v5)
    l6 = n6 * math.log(p6_v6) + n5 * math.log(p5_v6)
    l5 = n6 * math.log(p6_v5) + n5 * math.log(p5_v5)
    lm = n6 * math.log(0.5 * (p6_v6 + p6_v5)) + n5 * math.log(0.5 * (p5_v6 + p5_v5))
    return l6 - l5, lm - l6, lm - l5


def llr_tandem(s, ts, n5, n6):
    """difference of one or two units in a tandem repeat: the three log-likelihood ratios of llr_hp; None when the
    read set has no slippage profile for the two copy numbers"""
    uc, cp5, cp6, k = ts
    a, b = tprof(s, uc, max(cp6, 3)), tprof(s, uc, max(cp5, 3))
    if a is None or b is None:
        return None
    if cp6 > cp5:             # v6 longer: reads with the v5 length are k units short if v6 is true, v6 reads k long if v5 is
        return llr_3way(n5, n6, a[2], a[2 - k], b[2], b[2 + k])
    return llr_3way(n5, n6, a[2], a[2 + k], b[2], b[2 - k])


if TPAT:
    P("\n# control tandem repeats (v5 and v6 agree on the number of copies n): share of reads with 2 units less / 1 less / "
      "exact / 1 more / 2 more (reads of the read set at that n; profiles pool neighbouring n up to", MINT, "reads)")
    for s in sets:
        for uc, name in (("AT", "AT repeats"), ("2", "other 2-bp units"), ("3", "3-bp units"), ("4-6", "4-6-bp units")):
            line = []
            for cp in (3, 5, 8, 10, 12, 15, 20, 25, 30, 35, 40):
                pr = tprof(s, uc, cp)
                own = sum(tsum.get((s, uc, cp), [0]))
                if pr:
                    line.append(f"n={cp}: " + "/".join(f"{100 * x:.1f}" for x in pr) + f" ({own})")
            P(s, "|", name, "|", "; ".join(line) if line else "no profile")


tdepth = {}


def texpect(s, i, uc, cp):
    """expected reads of an exact probe of a tandem repeat of `cp` copies in file i of read set s: the reads per
    control repeat of that kind and copy number (and of as many neighbouring copy numbers as give 30 loci), scaled
    to the reads of the file when the controls were counted on a part of it; None without control counts"""
    if not tfiles[s] or tfiles[s][i] is None:
        return None
    if (s, i, uc, cp) not in tdepth:
        d, meta = tfiles[s][i]
        res = None
        for w in range(MAXW + 1):
            loci = [b for c in range(max(3, cp - w), cp + w + 1) for b in tctl.get((uc, c), [])]
            if len(loci) >= 30:
                res = sum(d.get(b + ".n", 0) for b in loci) / len(loci) * files[s][i][2] / max(1, meta.get("reads", 0))
                break
        tdepth[(s, i, uc, cp)] = res if res is not None else 0.0     # no control repeat of that length: no read expected
    return tdepth[(s, i, uc, cp)]


def presence(seq, L, run=None, ts=None):
    """expected and observed reads of one probe, pooled over the files that counted it. For a 1-bp homopolymer
    difference (`run` = run length in this haplotype) the expectation comes from control runs of that length, because
    reads cross long runs without error less often than they cross other sequence; for a difference of units of a
    tandem repeat (`ts` = kind of unit, copies in this haplotype), from control repeats of that kind and length."""
    exp = obs = expu = obsu = 0.0
    for s in sets:
        for i, (lab, d, _, _) in enumerate(files[s]):
            if seq in d:
                e = expect(lab, L) if run is None or run < 4 else depth_hp[lab].get(run, 0.0) if run <= 24 else 0.0
                if ts is not None and texpect(s, i, ts[0], max(ts[1], 3)) is not None:
                    e = min(e, texpect(s, i, ts[0], max(ts[1], 3)))
                if s in UNEVEN:
                    expu += e
                    obsu += d[seq]
                else:
                    exp += e
                    obs += d[seq]
    st = "untestable" if exp < 8 else "absent" if obs == 0 else "present" if obs >= 0.3 * exp else "low"
    if st == "absent" and obsu >= max(3, 0.1 * expu):
        st = "low"
    if st in ("untestable", "low") and expu >= 8 and obsu >= 0.3 * expu:
        st = "present"
    return exp, int(obs + obsu), st


rows = list(csv.DictReader(open(CL), delimiter="\t"))
out = open(OUT + ".clusters.tsv", "w")
out.write("\t".join(["cluster", "seq", "win_start0", "win_end0", "n_events", "class", "decision_r1", "max_hp", "events", "len_v5", "len_v6",
                     "usable", "uniq"] + [f"{s}_{x}" for s in sets for x in ("v5", "v6", "call", "llr")] +
                    ["reads_v5", "reads_v6", "sets_v6", "sets_v5", "llr_sum", "read_verdict",
                     "v6_expected", "v6_observed", "v6_presence", "v5_expected", "v5_observed", "v5_presence",
                     "mt4_v5", "mt4_v6", "mt4_allele", "v5probe_in_v5", "v5probe_in_v6", "v6probe_in_v5", "v6probe_in_v6"]) + "\n")
tab = collections.defaultdict(collections.Counter)
tabm = collections.defaultdict(collections.Counter)
ntandem = collections.Counter()
for r in rows:
    c = r["cluster"]
    base = [c, r["seq"], r["win_start0"], r["win_end0"], r["n_events"], r["class"], r["decision"], r["max_hp"], r["events"],
            r["len_v5"], r["len_v6"], r["usable"]]
    if r["usable"] != "yes":
        out.write("\t".join(base + ["not usable"] + [""] * (4 * len(sets)) + ["", "", "", "", "", "no probe"] + [""] * 13) + "\n")
        tab[(r["decision"], r["class"])]["no probe"] += 1
        continue
    k5, k6 = c + ".v5", c + ".v6"
    s5, s6 = pat[k5], pat[k6]
    u5 = g5[k5] == 1 and g6[k5] == 0
    u6 = g6[k6] == 1 and g5[k6] == 0
    uniq = "both" if u5 and u6 else "v6 only" if u6 else "v5 only" if u5 else "neither"
    hp1 = r["n_events"] == "1" and r["class"].startswith(("INS 1 bp", "DEL 1 bp"))
    run5, run6 = int(r["len_v5"]) - 40, int(r["len_v6"]) - 40
    per, t5, t6, n6s, n5s, lsum, anyllr = [], 0, 0, 0, 0, 0.0, False
    too_long = hp1 and max(run5, run6) > 24          # no read tests a single run of more than 24 bp
    mix6 = mix5 = 0.0                                # summed log-likelihood ratios: mixture against v6, against v5
    ts0 = tandem_site(r, s5, s6)
    ts = ts0 if uniq == "both" else None
    if ts:                   # the slippage model is used when every read set with reads at the site has a profile
        for s in sets:
            if any(s5 in d and s6 in d and d[s5] + d[s6] for _, d, _, _ in files[s]) and llr_tandem(s, ts, 0, 0) is None:
                ts = None
                ntandem["no profile"] += 1
                break
    ntandem["model"] += ts is not None
    for s in sets:
        a = b = 0
        for lab, d, _, _ in files[s]:
            if s5 in d and s6 in d:
                a += d[s5]
                b += d[s6]
        call, llr = "", ""
        if uniq == "both" and not too_long:
            v = llr_hp(s, run5, run6, a, b) if hp1 else llr_tandem(s, ts, a, b) if ts else None
            if v is not None:
                anyllr = True
                lsum += v[0]
                mix6 += v[1]
                mix5 += v[2]
                llr = f"{v[0]:.1f}"
                if a + b >= MINR:
                    if min(a, b) / (a + b) > 0.2 and min(v[1], v[2]) >= 3:
                        call = "mixed"
                    elif v[0] >= 3:
                        call = "v6"
                    elif v[0] <= -3:
                        call = "v5"
            elif a + b >= MINR:
                f = b / (a + b)
                call = "v6" if f >= 0.8 else "v5" if f <= 0.2 else "mixed"
        t5 += a
        t6 += b
        n6s += call == "v6"
        n5s += call == "v5"
        per += [a, b, call, llr]
    tot = t5 + t6
    if anyllr:           # pooled reads must agree with the call: not better explained by a mixture of both lengths
        blend = tot > 0 and min(t5, t6) / tot > 0.2 and min(mix6, mix5) >= 3
        fit6 = fit5 = tot >= MINR and not blend
    else:
        blend = False
        fit6 = tot >= MINR and t6 / tot >= 0.8
        fit5 = tot >= MINR and t6 / tot <= 0.2
    if uniq != "both":
        v = "probes not unique"
    elif n6s and n5s:
        v = "conflict"
    elif n6s:
        v = "v6" if fit6 and (not anyllr or lsum >= 3) else "mixed" if not fit6 else "too few reads"
    elif n5s:
        v = "v5" if fit5 and (not anyllr or lsum <= -3) else "mixed" if not fit5 else "too few reads"
    elif anyllr and fit6 and lsum >= 6:
        v = "v6"
    elif anyllr and fit5 and lsum <= -6:
        v = "v5"
    elif "mixed" in per[2::4] or (blend and tot >= MINR):
        v = "mixed"
    elif not anyllr and not too_long and tot >= 6:
        v = "v6" if t6 / tot >= 0.8 else "v5" if t6 / tot <= 0.2 else "mixed"
    else:
        v = "too few reads"
    e6 = presence(s6, int(r["len_v6"]), run6 if hp1 else None, (ts0[0], ts0[2]) if ts0 else None) if u6 else (0, 0, "probe not unique")
    e5 = presence(s5, int(r["len_v5"]), run5 if hp1 else None, (ts0[0], ts0[1]) if ts0 else None) if u5 else (0, 0, "probe not unique")
    a4, b4 = m4.get(k5, 0), m4.get(k6, 0)
    mt = ("v6" if b4 and not a4 else "v5" if a4 and not b4 else "both" if a4 and b4 else "neither") if uniq == "both" else \
         ("v6 present" if (u6 and b4) else "")
    out.write("\t".join(map(str, base + [uniq] + per + [t5, t6, n6s, n5s, f"{lsum:.1f}" if anyllr else "", v,
                                                        f"{e6[0]:.1f}", e6[1], e6[2], f"{e5[0]:.1f}", e5[1], e5[2], a4, b4, mt,
                                                        g5[k5], g6[k5], g5[k6], g6[k6]])) + "\n")
    tab[(r["decision"], r["class"])][v] += 1
    tabm[(r["decision"], r["class"])][mt or "-"] += 1
out.close()
if TPAT:
    P(f"\n# tandem-repeat differences decided with the slippage model: {ntandem['model']} clusters; "
      f"{ntandem['no profile']} without a profile in a read set with reads (rule of 80 %)")
cols = ["v6", "v5", "conflict", "mixed", "too few reads", "probes not unique", "no probe"]
P("\n# pooled read verdict per cluster, by release-1 decision and class")
P("\t".join(["decision_r1", "class", "clusters"] + cols + ["Mt4.0 v6", "Mt4.0 v5"]))
tot = collections.defaultdict(collections.Counter)
for k in sorted(tab):
    c = tab[k]
    P("\t".join([k[0], k[1], str(sum(c.values()))] + [str(c[x]) for x in cols] + [str(tabm[k]["v6"]), str(tabm[k]["v5"])]))
    tot[k[0]].update(c)
for k, c in tot.items():
    d = c["v6"] + c["v5"]
    P(f"ALL {k}: clusters {sum(c.values())}; decided {d}: v6 {c['v6']} ({100 * c['v6'] / max(d, 1):.2f} %), v5 {c['v5']}; "
      f"conflict {c['conflict']}; mixed {c['mixed']}; too few reads {c['too few reads']}; not unique {c['probes not unique']}")
