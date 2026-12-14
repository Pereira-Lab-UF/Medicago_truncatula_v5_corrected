#!/usr/bin/env python3
"""HiFi test, step 3: per cluster of v5/v6 differences, which allele do the HiFi reads of the v6 plant carry?

Input: the observations of hifiscan. Per read and target: consistent tags, other tags, expected tags, allele.
A read is 'placed' at the locus of the target when at least 2 of its tags lie where they must lie for a read of that
locus, these are at least 70 % of the tags that such a read must contain, and at most a quarter as many tags lie
elsewhere. Only placed reads are used. The other reads are counted for information: 'partial' (some consistent tags),
'elsewhere' (no consistent tag, 2 or more other tags: another copy of the sequence) and 'no tags' (reads of the
organelle genomes, of satellite repeats, and short reads).

Verdict per cluster, from the placed reads:
  length differences of a homopolymer or of a dinucleotide repeat (both alleles are pure repeats of the same unit):
      log-likelihood ratio (natural log) of 'the v6 length is true' against 'the v5 length is true'. The chance that a
      read shows a length that is d units off is measured on control repeats of the same kind and length on which v5
      and v6 agree (<out>.controls.tsv). All reads with a pure repeat between the anchors count, whatever their length.
      The allele must also be in at least half as large a share of the placed reads as shows the exact length at the
      control repeats (MINFIT): where the placed reads scatter over many lengths they do not come from one locus with
      that allele, and the ratio of two poor explanations says nothing.
  all other clusters: reads with exactly the v6 allele against reads with exactly the v5 allele; a read shows the
      other allele by error with probability EPS (0.02), so each read weighs log(49) = 3.9. The allele must also be
      in more than half of the placed reads: in a cluster that holds long repeats the reads scatter over many
      lengths, and the most frequent allele alone says little.
  v6        LLR >= MINLLR, at least MINREADS reads with the v6 allele, and the v6 allele is the most frequent one
  v5        the same for the v5 allele
  both      (other clusters only) both alleles in 5 reads or more and in 20 % or more of the reads that carry either
  neither   another allele is the most frequent one (8 reads or more)
  undecided / too few reads   otherwise
Flag per cluster (hifi_flag), whatever the verdict:
  too many reads   more than MAXDEPTH (2) times as many placed reads as at the median random control window: copies of
            the sequence that the v6 assembly holds once (their reads carry the same unique 31-mers). The alleles of
            such a locus are a mixture; C2_select.py applies no rule there that rests on the placement of the reads.

Usage: H2_evidence.py <targets.tsv> <probes.clusters.tsv> <out_prefix> <obs.gz> [<obs.gz> ...]
Outputs: <out_prefix>.clusters.tsv, <out_prefix>.controls.tsv, <out_prefix>.summary.txt,
         <out_prefix>.alleles.tsv.gz (every allele seen in the placed reads of a cluster, with its number of reads)
"""
import collections
import csv
import gzip
import math
import os
import re
import sys

csv.field_size_limit(1 << 30)
TG, CL, OUT = sys.argv[1:4]
OBS = sys.argv[4:]
MINREADS, MINLLR, EPS, FLOOR = 8, 10.0, 0.02, 0.002
MAXDEPTH, MINFIT = 2.0, 0.5
rep = open(OUT + ".summary.txt", "w")


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    rep.write(s + "\n")


tg = {r["target"]: r for r in csv.DictReader(open(TG), delimiter="\t")}
placed = collections.defaultdict(collections.Counter)      # target -> allele -> reads
partial = collections.defaultdict(lambda: [0, 0, 0])       # target -> reads with the v6 allele, the v5 allele, another
zero = collections.defaultdict(lambda: [0] * 6)            # target -> elsewhere (v6, v5, other), no tags (v6, v5, other)
nobs = 0
for path in OBS:
    with gzip.open(path, "rt") as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[0] == "#Z":
                for i in range(6):
                    zero[x[1]][i] += int(x[2 + i])
                continue
            t, strand, ok, bad, nexp, al = x
            ok, bad, nexp = int(ok), int(bad), int(nexp)
            if ok >= 2 and bad * 4 <= ok and ok >= 0.7 * nexp:
                placed[t][al] += 1
            else:
                partial[t][0 if al == "6" else 1 if al == "5" else 2] += 1
            nobs += 1
P(f"observations with a consistent tag: {nobs}; targets with placed reads: {len(placed)} of {len(tg)}")
nr = nb = 0
for path in OBS:                                   # the scan log of each part gives the reads and bases that were read
    lg = path.replace(".obs.gz", ".scan.log")
    if os.path.exists(lg):
        m = re.search(r"HIFISCAN reads (\d+) bases (\d+)", open(lg).read())
        if m:
            nr, nb = nr + int(m.group(1)), nb + int(m.group(2))
P(f"reads scanned: {nr}; bases: {nb}")


def pure(s, u):
    """is s a pure repeat of period u (and, for u = 2, not a homopolymer)?"""
    if len(s) < u:
        return False
    if any(s[i] != s[i - u] for i in range(u, len(s))):
        return False
    return u == 1 or len(s) < 2 or s[0] != s[1]


def repeat_kind(m6, m5):
    """-> (unit length, phase, class) when both alleles are pure repeats of the same unit, else None"""
    for u in (1, 2):
        if pure(m6, u) and pure(m5, u) and m6[:u] == m5[:u] and len(m6) != len(m5) and (len(m6) - len(m5)) % u == 0:
            unit = m6[:u]
            cls = ("H", "AT" if unit in "AT" else "CG") if u == 1 else ("D", "AT" if set(unit) == set("AT") else "other")
            return u, unit, cls
    return None


def used(t):
    return placed.get(t, collections.Counter()), "placed"


# ---- controls: depth, and the length profile of repeats by kind and length
ctl_depth = []
prof = collections.defaultdict(collections.Counter)      # (kind, unit class, length) -> Counter(delta in units | 'impure')
nctl = collections.Counter()
for t, r in tg.items():
    if r["kind"] == "ctlR":
        c, how = used(t)
        ctl_depth.append((c["6"], sum(c.values())))
    elif r["kind"] in ("ctlH", "ctlD"):
        m6 = r["allele_v6"]
        u = 1 if r["kind"] == "ctlH" else 2
        cls = (r["kind"][3], t.split(".")[1])
        c, how = used(t)
        nctl[(cls, len(m6))] += 1
        for al, n in c.items():
            s = m6 if al == "6" else "" if al == "." else al
            if s.startswith("*") or not pure(s, u) or s[:u] != m6[:u] or (len(s) - len(m6)) % u:
                prof[(cls, len(m6))]["impure"] += n
            else:
                prof[(cls, len(m6))][(len(s) - len(m6)) // u] += n
ex = sorted(x for x, _ in ctl_depth)
al = sorted(y for _, y in ctl_depth)
if ex:
    P(f"\n# random control windows (20 bp between the anchors, {len(ex)} windows): reads per window with the exact v6 sequence: "
      f"median {ex[len(ex) // 2]}, 5th percentile {ex[len(ex) // 20]}, 95th {ex[len(ex) * 19 // 20]}; exact among all reads "
      f"between the anchors: {sum(ex) / max(1, sum(al)):.4f}")
DEPTH = ex[len(ex) // 2] if ex else 0
DEPTH_ALL = al[len(al) // 2] if al else 0          # placed reads (any allele) at the median random control window
with open(OUT + ".controls.tsv", "w") as fo:
    fo.write("repeat\tunit\tlength_bp\tcontrols\treads\tshare_exact\tminus1_unit\tplus1_unit\tminus2_or_more\tplus2_or_more\tnot_a_pure_repeat\n")
    for (cls, n) in sorted(prof):
        c = prof[(cls, n)]
        tot = sum(c.values())
        if not tot:
            continue
        fo.write(f"{'homopolymer' if cls[0] == 'H' else 'dinucleotide'}\t{cls[1]}\t{n}\t{nctl[(cls, n)]}\t{tot}\t{c[0] / tot:.4f}\t{c[-1] / tot:.4f}\t"
                 f"{c[1] / tot:.4f}\t{sum(v for k, v in c.items() if k != 'impure' and k <= -2) / tot:.4f}\t"
                 f"{sum(v for k, v in c.items() if k != 'impure' and k >= 2) / tot:.4f}\t{c['impure'] / tot:.4f}\n")


def profile(cls, n):
    """P(delta) for a repeat of class cls and true length n: controls of that length, widened to neighbouring lengths
    until 300 reads are found (long repeats have few controls)"""
    u = 1 if cls[0] == "H" else 2
    c, w = collections.Counter(), 0
    while True:
        c = collections.Counter()
        for m in range(n - w * u, n + w * u + 1, u):
            c.update(prof.get((cls, m), {}))
        if sum(v for k, v in c.items() if k != "impure") >= 300 or w >= 10:
            break
        w += 1
    tot = sum(v for k, v in c.items() if k != "impure")
    if tot < 50:
        return None
    p = {d: max(FLOOR, c[d] / tot) for d in range(-6, 7)}
    p["exact_all"] = c[0] / (tot + c["impure"])     # share of all placed reads (impure ones included) with the exact length
    return p


pcache = {}


def llr_repeat(c, m6, m5, u, cls):
    key6, key5 = (cls, len(m6)), (cls, len(m5))
    for k in (key6, key5):
        if k not in pcache:
            pcache[k] = profile(*k)
    p6, p5 = pcache[key6], pcache[key5]
    if not p6 or not p5:
        return None
    l = 0.0
    for al, n in c.items():
        s = m6 if al == "6" else m5 if al == "5" else "" if al == "." else al
        if s.startswith("*") or not pure(s, u) or s[:u] != m6[:u] or (len(s) - len(m6)) % u:
            continue
        d6, d5 = (len(s) - len(m6)) // u, (len(s) - len(m5)) // u
        l += n * (math.log(p6.get(d6, FLOOR)) - math.log(p5.get(d5, FLOOR)))
    return l


# ---- clusters
def fits(n, tot, cls, m):
    """repeat model: is the allele m (n reads of tot placed reads) in at least MINFIT of the share of reads that show the
    exact length at control repeats of that kind and length?"""
    p = pcache.get((cls, len(m)))
    return bool(p) and n >= MINFIT * p["exact_all"] * tot


verd = collections.Counter()
nflag = nfit = 0
with open(OUT + ".clusters.tsv", "w") as fo:
    fo.write("cluster\thifi_target\thifi_reads\thifi_v6\thifi_v5\thifi_other\thifi_top_other\thifi_model\thifi_llr\thifi_verdict\t"
             "hifi_partial_v6\thifi_partial_v5\thifi_partial_other\thifi_elsewhere_v6\thifi_elsewhere_v5\thifi_elsewhere_other\t"
             "hifi_notag_v6\thifi_notag_v5\thifi_notag_other\thifi_flag\n")
    for r in csv.DictReader(open(CL), delimiter="\t"):
        t = r["cluster"]
        if t not in tg:
            fo.write(f"{t}\tno\t" + "\t".join([""] * 18) + "\n")
            verd["not a target"] += 1
            continue
        m6, m5 = tg[t]["allele_v6"], tg[t]["allele_v5"]
        c, how = used(t)
        n6, n5 = c["6"], c["5"]
        oth = collections.Counter({k: v for k, v in c.items() if k not in ("6", "5")})
        no = sum(oth.values())
        top = oth.most_common(1)
        tops = "" if not top else (f"{top[0][0] if len(top[0][0]) <= 60 else str(len(top[0][0])) + ' bp'}:{top[0][1]}")
        rk = repeat_kind(m6, m5)
        llr, model = None, "exact alleles"
        if rk:
            llr = llr_repeat(c, m6, m5, rk[0], rk[2])
            model = f"{'homopolymer' if rk[0] == 1 else 'dinucleotide'} {rk[2][1]}, {len(m6)} against {len(m5)} bp"
            if llr is None:
                model += " (no controls of that length: exact alleles)"
        repeat_model = llr is not None
        if llr is None:
            llr = (n6 - n5) * math.log((1 - EPS) / EPS)
        topn = top[0][1] if top else 0
        tot = n6 + n5 + no
        if n6 + n5 + no < MINREADS:
            v = "too few reads"
        elif topn >= 8 and topn > n6 and topn > n5:
            v = "neither"
        elif not rk and min(n6, n5) >= 5 and min(n6, n5) >= 0.2 * (n6 + n5):
            v = "both"
        elif llr >= MINLLR and n6 >= MINREADS and n6 > n5 and n6 >= topn and (repeat_model or 2 * n6 > tot):
            v = "v6" if not repeat_model or fits(n6, tot, rk[2], m6) else "undecided"
            nfit += v == "undecided"
        elif llr <= -MINLLR and n5 >= MINREADS and n5 > n6 and n5 >= topn and (repeat_model or 2 * n5 > tot):
            v = "v5" if not repeat_model or fits(n5, tot, rk[2], m5) else "undecided"
            nfit += v == "undecided"
        else:
            v = "undecided"
        verd[v] += 1
        flag = "too many reads" if DEPTH_ALL and tot > MAXDEPTH * DEPTH_ALL else ""
        nflag += bool(flag)
        fo.write("\t".join(map(str, [t, "yes", tot, n6, n5, no, tops, model, f"{llr:.1f}", v] + partial.get(t, [0, 0, 0])
                               + zero.get(t, [0] * 6) + [flag])) + "\n")
with gzip.open(OUT + ".alleles.tsv.gz", "wt") as fo:
    fo.write("cluster\tallele\tlength_bp\tplaced_reads\n")
    for r in csv.DictReader(open(CL), delimiter="\t"):
        t = r["cluster"]
        if t not in tg:
            continue
        m6, m5 = tg[t]["allele_v6"], tg[t]["allele_v5"]
        for al, n in sorted(placed.get(t, {}).items(), key=lambda x: (-x[1], x[0])):
            s = m6 if al == "6" else m5 if al == "5" else "" if al == "." else al
            name = "v6" if al == "6" else "v5" if al == "5" else (s if len(s) <= 200 and not s.startswith("*") else "(longer than 200 bp)")
            fo.write(f"{t}\t{name or '(empty)'}\t{s[1:] if s.startswith('*') else len(s)}\t{n}\n")
P("\n# HiFi verdict per cluster")
for k, v in verd.most_common():
    P(f"{v:7d}  {k}")
P(f"\n# clusters flagged 'too many reads' (more than {MAXDEPTH * DEPTH_ALL:.0f} placed reads; median of the random control windows: "
  f"{DEPTH_ALL}): {nflag}")
P(f"# repeat-model verdicts withheld because the allele is in too few of the placed reads: {nfit}")
