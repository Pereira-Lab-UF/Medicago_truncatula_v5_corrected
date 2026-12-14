#!/usr/bin/env python3
"""v5c step 2 (release 2): decide every v5/v6 difference.

Release 1 corrected whole classes of differences on the direction of the v5/v6 comparison alone. Release 2 decides each
site on independent evidence, in this order (docs/AUDIT_REPORT.md gives the numbers behind each rule):

 1. READS. Whole-genome Illumina reads of other A17 read sets, searched for exact probes of the v5 haplotype and of the
    v6 haplotype of each cluster of nearby differences (pipeline/v5c/reads/). A cluster is applied as a whole.
      R   both probes unique: the reads carry the v6 haplotype (two-probe verdict)   -> corrected
          the reads carry the v5 haplotype                                           -> kept as v5 (specific to v6)
      R2  the v5 probe is not unique, the v6 haplotype is present in the reads       -> corrected, but only where
          - v5 has more copies of the v5 haplotype than v6 has (the extra copy is this locus: v5 carries here the
            sequence of another copy, or of the organelle genome). Where v6 has as many copies or more, the two
            assemblies differ in the number of copies, and the difference may be one between copies;
          - the v5 haplotype occurs at most 20 times in v5 (in high-copy repeats a locus cannot be told from its copies);
          - no 1-bp difference of the cluster lies in a homopolymer of 8 bp or more (presence of a length is not
            evidence there), and the cluster is not close to a difference of 50 bp or more (see 4).
          the v6 haplotype is absent from the reads and the v5 haplotype is seen      -> kept as v5
      R3  the v6 probe is not unique, the v5 haplotype is absent from the reads (0 reads where 8 or more are
          expected) and the v6 haplotype is seen (4 reads or more: the reads do cross this sequence)  -> corrected
          the v5 haplotype is present in the reads (not used in homopolymers of 8 bp or more)   -> kept as v5
      Read sets that call different haplotypes: kept as v5 (on evidence when the read set of the v5 lineage, EMS,
      carries the v5 haplotype; otherwise unresolved). Reads that carry both haplotypes ('mixed'), or the v5 haplotype
      in a few reads and the v6 haplotype in none: kept as v5, unresolved; nothing below is applied to such a site,
      with one exception: reads that carry both haplotypes, the v6 haplotype in at least as many reads as the v5
      haplotype, at a site where Mt4.0 carries the v6 allele (exact unique probes) and the long reads of the v6 plant
      carry it too (verdict v6, log-likelihood ratio of MIN_LLR_H or more, no flag): corrected (level M). Two sources
      carry v6 at the site, and the v5 reads are then slippage beyond the measured rate or a second copy.
 2. Mt4.0, the third A17 assembly, where the reads do not decide (it agrees with the reads at 99 % of the sites both
    decide, with one exception):
      M   Mt4.0 carries the v6 haplotype                                        -> corrected
          (not where the reads lean to the v5 allele: summed log-likelihood ratio of -3 or less)
      Mt4.0 carries the v5 haplotype                                            -> kept as v5
      Exception: where v6 has more bases in a homopolymer of 8 bp or more and Mt4.0 has the v5 length. Mt4.0
      under-calls long homopolymers as v5 does (84-93 % of the read-decided sites of that kind are v5 errors), so there
      its agreement with v5 is not evidence: such a site is corrected only by a class rule, and is otherwise kept as
      "unresolved".
      M2  where the exact probes give no Mt4.0 allele (a probe is not unique, or the haplotypes are too long for a
          probe pair): the allele of the one Mt4.0 copy that unique sequence places at the locus (hifi/H3_mt4_check.py;
          seventh argument). v6 allele -> corrected, unless the long reads of the v6 plant speak against it (see 3b),
          a difference of 50 bp or more is close, or too many long reads are placed at the locus; v5 allele -> kept
          (with the exception for homopolymers above).
 3. CLASS RULES, for differences of the first alignment that neither reads nor Mt4.0 decide. The classes are the
    repeat contexts measured on the shorter allele (context_like_for_like.tsv) and "SNV in a nuclear organelle-derived
    copy". A class is corrected by rule when at least 90 % of its read-decided members (at least 20; decisions R, R2
    and R3, among the sites that Mt4.0 does not decide) are v5 errors and the lower 95 % confidence bound of that share
    (Wilson) is at least 80 %, so that a class does not pass on a handful of sites; the support of every class is
    computed here from the evidence and written to class_rule_support.tsv.
      C   a single difference of such a class (where Mt4.0 carries the v5 allele, only if the class holds up among the
          sites with that Mt4.0 state as well: in practice 1-bp insertions in homopolymers of 12-19 bp)
      C   a cluster of several differences that contains a difference of a corrected class, when at least 90 % of the
          read-decided clusters carry the complete v6 haplotype. A cluster too long for a probe pair (no cluster of
          that size can be tested with reads) is corrected only when every one of its differences is of a corrected
          class.
    A class rule is never applied
      - to differences vetoed by RNA-seq in release 1, to single-base differences outside organelle-derived copies,
        and to the extended candidates (differences found only in the second alignment; C1b);
      - where the reads lean to the v5 allele (summed log-likelihood ratio of -3 or less);
      - where v6 carries the v5 haplotype elsewhere at least as often as v5 does (see R2);
      - in sequence of which a probe occurs more than 20 times, except to 1-bp insertions in homopolymers of 4 bp or
        more: there the differences are as one-sided as in unique sequence, for the other classes they are not
        (direction_by_probe_copy_number.tsv);
      - close to a difference of 50 bp or more (see 4).
 3b. LONG READS of the plant that was sequenced for v6 (PacBio HiFi; hifi/H2_evidence.py; sixth argument). They show
    what the v6 plant carries at the locus, which is an error of v5 or a real difference between the plants.
      - Where they carry the v5 haplotype, both haplotypes or a third one, rules R2, R3, M2, C and H are not applied.
        Where they carry the v5 haplotype and nothing else decides: kept as v5 (an error of the v6 assembly).
      - Where more than twice the expected number of long reads is placed at the locus (copies that the assemblies
        hold once), rules R2, M2, C and H are not applied.
      H   LONG-READ RULE, for differences that neither reads nor Mt4.0 decide and that no class rule corrects: the
          long reads carry the v6 haplotype with a log-likelihood ratio of 20 or more (MIN_LLR_H), and at least 90 %
          of the read-decided members (at least 20) of the class with such a long-read verdict are v5 errors
          (long_read_rule_support.tsv). The classes are those of the class rules (repeats of 2-bp units are split
          into 3-19, 20-29 and 30 or more copies); differences of the second alignment and clusters of several
          differences are classes of their own. A class with fewer than 20 tested members takes the result of its family (family()): the neighbouring
          classes of the same kind of repeat within the lengths that the reads test. Homopolymers of 20 bp and more
          and repeats of 2-bp units of 3 copies and more have no family: no class takes the numbers of a class
          that is not like it, so a class of long repeats is corrected only when the reads test enough of its own
          members. Never for a single-base difference
          outside organelle-derived copies on its own, nor for a cluster made only of length differences of repeats.
          The bars of the class rules apply, and two more: independent reads that carry the v5 haplotype while none
          carries the v6 haplotype, and (without a probe pair) the v5 haplotype in 3 or more long reads from elsewhere.
      A difference that rule H leaves alone only because its class is not tested (clear long-read verdict, Mt4.0
      not v5, no bar) is marked as a candidate (column long_read_candidate; flag LRC in the VCF of C3d).
 4. Differences of 50 bp or more are never applied (copy-number differences of repeats; v5c keeps the v5 structure).
    A small difference in the same cluster as one of them is not decided at all, and rules R2 and C are not applied
    to a difference that lies closer to one of them than that large difference is long: the copies of the repeat may
    not correspond one to one there.
 5. RE-ALIGNMENT CHECK (second pass). After a first build, v6 is aligned to the corrected genome. A correction made
    by rule R2, R3, M2, C or H, that is without a direct read or Mt4.0 comparison of the two unique haplotypes,
    is withdrawn when the re-alignment does not confirm it: v6 still differs from the corrected genome within 3 bp,
    or no confident alignment covers the site, or more than one does (C3e_realignment_veto.py writes the list; this
    script reads it as its fifth argument).

Usage: C2_select.py <events_all.tsv> <decisions_all.tsv> <evidence.clusters.tsv> <out_dir> [<realignment_veto.tsv> or -]
                    [<hifi.clusters.tsv> or -] [<mt4_alleles.tsv>]
Outputs: corrections.tsv, differences_decisions.tsv, corrections_summary.tsv, context_like_for_like.tsv,
         class_rule_support.tsv, long_read_rule_support.tsv, direction_by_probe_copy_number.tsv
"""
import collections
import csv
import os
import sys

EV, DEC, EVID, OUT = sys.argv[1:5]
VETO_FILE = sys.argv[5] if len(sys.argv) > 5 and sys.argv[5] not in ("", "-") else ""
HIFI = sys.argv[6] if len(sys.argv) > 6 and sys.argv[6] not in ("", "-") else ""
MT4X = sys.argv[7] if len(sys.argv) > 7 and sys.argv[7] not in ("", "-") else ""
MAXCOPY = 20                     # rules R2, C and H: sequence with more copies than this is "high-copy"
MINR = 4                         # reads needed to say that a haplotype is seen
V5LINE = ("EMS", "EPISYM")       # read sets of the laboratory that built v5
os.makedirs(OUT, exist_ok=True)


def read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


events = read(EV)
dec1 = {(r["v5_seq"], int(r["v5_pos_1based"]) - 1, r["type"], int(r["len"])): (r["decision"], r["reason"]) for r in read(DEC)}
for r in events:
    r["key"] = (r["tname"], int(r["tpos"]), r["type"], int(r["len"]))
    r["d1"], r["why1"] = dec1.get(r["key"], ("", ""))
by_key = {r["key"]: r for r in events}


def context(r):
    """repeat context measured on the SHORTER allele, so that insertions and deletions are counted alike"""
    typ, n, hp, cp, ul = r["type"], int(r["len"]), int(r["hp"]), int(r["str_copies"]), len(r["unit"])
    if typ == "SNV":
        return "SNV", None, None, None
    if n >= 50:
        return ">= 50 bp", None, None, None
    if n == 1:
        run = hp if typ == "INS" else max(hp - 1, 0)
        b = "0" if run == 0 else "1" if run == 1 else "2-3" if run <= 3 else "4-7" if run <= 7 else "8-11" if run <= 11 else \
            "12-19" if run <= 19 else "20-21" if run <= 21 else "22-29" if run <= 29 else ">=30"
        return f"1 bp, run of {b}", 1, run, None
    cs = cp if typ == "INS" else max(cp - n // max(ul, 1), 0)
    ub = "added to a homopolymer" if ul == 1 else "2-bp unit" if ul == 2 else "3-6-bp unit" if ul <= 6 else "unit of 7 bp or more"
    cb = "no copy present" if cs == 0 else "1-2 copies" if cs <= 2 else ">= 3 copies"
    return f"2-49 bp, {ub}, {cb}", ul, None, cs


for r in events:
    r["ctx"], r["ul"], r["run"], r["copies"] = context(r)
# like-for-like direction table over the first-round differences
tab = collections.Counter()
for r in events:
    if r["type"] != "SNV" and r["d1"] != "candidate":
        tab[(r["ctx"], r["type"])] += 1
with open(os.path.join(OUT, "context_like_for_like.tsv"), "w") as fo:
    fo.write("context_on_the_shorter_allele\tv6_longer\tv6_shorter\tratio\n")
    for k in sorted({k for k, _ in tab}):
        i, d = tab[(k, "INS")], tab[(k, "DEL")]
        fo.write(f"{k}\t{i}\t{d}\t{i / d:.1f}\n" if d else f"{k}\t{i}\t{d}\t-\n")


def label(r):
    """class of a single difference for the class rules and for the long-read rule: the repeat context on the shorter
    allele, with the repeats of 2-bp units split by their number of copies (3-19, 20-29, 30 or more). The share of real
    differences between plants grows with the length of such a repeat (Mt4.0 agrees with v6 at 91-92 % of the
    differences in repeats of 10-19 copies, 89 % at 20-24, 82 % at 25-29, 75 % from 30), so one class for all lengths
    would let the short repeats, which the reads test most, speak for the long ones."""
    if r["type"] == "SNV":
        return "SNV in a nuclear organelle-derived copy" if r["organelle_like"] == "True" else "SNV outside organelle-derived copies"
    lab = ("insertion in v6: " if r["type"] == "INS" else "deletion in v6: ") + r["ctx"]
    if r["ul"] == 2 and (r["copies"] or 0) >= 3:
        cp = r["copies"]
        lab = lab.replace(">= 3 copies", "3-19 copies" if cp < 20 else "20-29 copies" if cp < 30 else "30 copies or more")
    return lab


def eligible(r):
    """may a class rule be applied to this difference at all? Not to the extended candidates, not to differences that
    RNA-seq vetoed in release 1, and not to SNVs outside organelle-derived copies: most of those lie in multi-copy
    sequence, for which the read-decided sites (unique probes) are not representative."""
    return (r["d1"] != "candidate" and "RNA-seq supports" not in r["why1"] and int(r["len"]) < 50
            and not (r["type"] == "SNV" and r["organelle_like"] != "True"))


ev = {r["cluster"]: r for r in read(EVID)}
if HIFI:
    csv.field_size_limit(1 << 30)
    for r in read(HIFI):
        if r["cluster"] in ev:
            ev[r["cluster"]].update({k: v for k, v in r.items() if k.startswith("hifi_")})
if MT4X:                                   # the Mt4.0 allele of the copy that unique sequence places at the locus (hifi/H3)
    for r in read(MT4X):
        if r["cluster"] in ev:
            ev[r["cluster"]]["mt4x_allele"] = r["mt4_allele"]
HIFI_AGAINST = {"v5": "carry the v5 haplotype", "both": "carry both haplotypes", "neither": "carry a third haplotype"}


def hifi(c):
    """what the long reads of the v6 plant carry at the locus: v6, v5, both, neither, undecided, too few reads; '' when
    the cluster was not tested"""
    return ev[c].get("hifi_verdict", "") or ""


MIN_LLR_H = 20.0                    # log-likelihood ratio of the long-read verdict that the long-read rule asks for


def hifi_strong(c):
    """do the long reads carry the v6 haplotype clearly enough for the long-read rule? The verdict itself needs a
    log-likelihood ratio of 10 (hifi/H2_evidence.py); among the verdicts between 10 and 20, Mt4.0 carries the v5 allele
    twice as often as among the stronger ones."""
    e = ev[c]
    return hifi(c) == "v6" and float(e.get("hifi_llr") or 0) >= MIN_LLR_H and not e.get("hifi_flag")


def hifi_over(c):
    """text when more than twice the expected number of long reads is placed at the locus ('' otherwise): the reads of
    copies that the v6 assembly holds once carry the same unique 31-mers, and their alleles are a mixture"""
    e = ev[c]
    if e.get("hifi_flag"):
        return (f"{e.get('hifi_reads')} long reads of the v6 plant are placed at this locus, more than twice the number at control "
                "windows: copies of the sequence that the assemblies hold once")
    return ""


def hifi_txt(c):
    e = ev[c]
    return (f"{e.get('hifi_v6') or 0} long reads of the v6 plant placed at the locus carry the v6 haplotype, "
            f"{e.get('hifi_v5') or 0} the v5 haplotype, {e.get('hifi_other') or 0} another")


clusters = collections.defaultdict(list)
for c, e in ev.items():
    for x in e["events"].replace(";", ",").split(","):
        p, t, n = x.split(":")
        k = (e["seq"], int(p), t, int(n))
        if k in by_key:
            by_key[k]["cluster"] = c
            clusters[c].append(by_key[k])
unclustered = [r for r in events if "cluster" not in r]     # organelle sequences and events dropped by the probe builder


BIG = collections.defaultdict(list)                 # differences of 50 bp or more: (v5 start, v5 end, length)
for r in events:
    if int(r["len"]) >= 50:
        a = int(r["tpos"])
        BIG[r["tname"]].append((a, a + (int(r["len"]) if r["type"] == "DEL" else 0), int(r["len"])))


def near_big(evs):
    """is one of these differences closer to a difference of 50 bp or more than that difference is long?
    -> (distance, length of the large difference) or None"""
    best = None
    for r in evs:
        p = int(r["tpos"])
        for a, b, n in BIG.get(r["tname"], ()):
            d = 0 if a <= p <= b else min(abs(p - a), abs(p - b))
            if d <= n and (best is None or d < best[0]):
                best = (d, n)
    return best


def copies(e):
    """how often the probes occur in the assemblies: (v5 probe in v5, v5 probe in v6, v6 probe in v5, v6 probe in v6);
    None without a usable probe pair"""
    if e.get("v5probe_in_v5", "") in ("", None):
        return None
    return tuple(int(e[k]) for k in ("v5probe_in_v5", "v5probe_in_v6", "v6probe_in_v5", "v6probe_in_v6"))


def read_decision(c, evs):
    """decision of a cluster from the independent reads alone: (decision, level, reason) or None. A decision with an
    empty level is 'unresolved, and not to be decided by Mt4.0 or a class rule either'."""
    e = ev[c]
    if any(int(r["len"]) >= 50 for r in evs):
        return None                                                       # the probe pair cannot represent the cluster
    rv = e["read_verdict"]
    hp_long = max([r["run"] for r in evs if r["run"] is not None] or [0])   # longest homopolymer context in the cluster
    n5r, n6r = int(e.get("reads_v5") or 0), int(e.get("reads_v6") or 0)
    if rv == "v6":
        return "corrected", "R", "independent reads carry the v6 allele"
    if rv == "v5":
        return "kept as v5", "R", "independent reads carry the v5 allele (specific to v6)"
    if rv == "conflict":
        lin = [e.get(s + "_call", "") for s in V5LINE]
        if "v5" in lin and "v6" not in lin:
            return "kept as v5", "R", "read sets disagree; the reads of the laboratory that built v5 carry the v5 allele"
        return "kept as v5", "", "unresolved: read sets disagree"
    if rv == "mixed":
        return "kept as v5", "", f"unresolved: the reads carry both haplotypes ({n5r} reads with the v5 and {n6r} with the v6 haplotype)"
    cp = copies(e)
    if e["uniq"] in ("both", "v6 only") and e["v6_presence"] == "absent" and n5r >= 1 and (n6r == 0 or e["uniq"] != "both"):
        # the probe of the v6 haplotype is unique and should be seen, and is not; the v5 haplotype is seen
        if e["uniq"] == "v6 only" and n5r >= MINR and hp_long < 8 and n6r == 0:
            return "kept as v5", "R2", "v6 haplotype absent from independent reads, v5 haplotype present (specific to v6)"
        return "kept as v5", "", (f"unresolved: the reads carry the v5 haplotype ({n5r}) and not the v6 haplotype ({n6r} where "
                                  f"{float(e['v6_expected']):.0f} are expected); too few reads for a verdict")
    if (e["uniq"] == "v6 only" and e["v6_presence"] == "present" and hp_long < 8 and cp and cp[0] <= MAXCOPY and cp[0] > cp[1]
            and not near_big(evs)):
        return "corrected", "R2", (f"v6 haplotype present in independent reads; the v5 haplotype is the sequence of another copy "
                                   f"(it occurs {cp[0]} times in v5 and {cp[1]} times in v6)")
    if e["uniq"] == "v5 only":
        if e["v5_presence"] == "absent" and float(e["v5_expected"] or 0) >= 8 and n6r >= MINR:
            return "corrected", "R3", "v5 haplotype absent from independent reads (the v6 haplotype is not unique; it is seen in the reads)"
        if e["v5_presence"] == "present" and hp_long < 8:
            return "kept as v5", "R3", "v5 haplotype present in independent reads"
    return None


def copies_note(c):
    """text when v6 itself carries the v5 haplotype at least as often as v5 does ('' otherwise)"""
    cp = copies(ev[c])
    if cp and cp[1] >= 1 and cp[0] <= cp[1]:
        return (f"v6 carries the v5 haplotype at {cp[1]} other place(s) and v5 at {cp[0]}: possibly a difference between copies "
                "of a duplication of which v5 holds fewer")
    return ""


def class_bar(c, small):
    """why no class rule may be applied to this cluster ('' when one may)"""
    e = ev[c]
    if hifi(c) in HIFI_AGAINST:
        return f"the long reads of the v6 plant {HIFI_AGAINST[hifi(c)]} at this locus ({hifi_txt(c)})"
    if hifi_over(c):
        return hifi_over(c)
    if e.get("llr_sum") not in ("", None) and float(e["llr_sum"]) <= -3:
        return f"the reads lean to the v5 allele (summed log-likelihood ratio {float(e['llr_sum']):.1f})"
    cp = copies(e)
    if copies_note(c):
        return copies_note(c)
    nb = near_big(small)
    if nb:
        return f"{nb[0]} bp from a difference of {nb[1]} bp (the copies of a repeat may not correspond one to one)"
    if cp and max(cp) > MAXCOPY and not (len(small) == 1 and small[0]["type"] == "INS" and int(small[0]["len"]) == 1
                                         and (small[0]["run"] or 0) >= 4):
        return (f"sequence with more than {MAXCOPY} copies ({max(cp)}): class rules are applied there only to 1-bp insertions in "
                "homopolymers of 4 bp or more")
    return ""


RD = {c: read_decision(c, evs) for c, evs in clusters.items()}


def mt4_placed(c):
    """the Mt4.0 allele of the placed copy, used only where the exact probes cannot give one (a probe is not unique, or
    the haplotypes are too long for a probe pair): 'v6', 'v5' or ''"""
    e = ev[c]
    if e["mt4_allele"] not in ("", "v6 present"):
        return ""
    return {"v6 allele": "v6", "v5 allele": "v5"}.get(e.get("mt4x_allele", ""), "")


def mtgroup(c):
    """the Mt4.0 state used for the decision: exact probes, else the placed copy"""
    m = ev[c]["mt4_allele"]
    return m if m in ("v6", "v5") else (mt4_placed(c) or "undecided")


def mtgroup_probe(c):
    """the Mt4.0 state by the exact probes alone. The support of the class rules and of the long-read rule is counted
    in these groups, as in the first build, so that adding the placed copies does not move a class across a threshold"""
    m = ev[c]["mt4_allele"]
    return m if m in ("v6", "v5") else "undecided"


def mt4_v5_counts(r):
    """does 'Mt4.0 carries the v5 allele' support v5 at this difference? Not where v6 has the longer homopolymer and the
    run is 8 bp or more: Mt4.0 under-calls long homopolymers as v5 does (class_rule_support.tsv, Mt4.0 state v5)."""
    if r["type"] != "INS":
        return True
    if r["run"] is not None:
        return r["run"] < 8
    if r["ul"] == 1:
        return (r["copies"] or 0) < 8
    return True


# ---- support of every class among the differences the reads decide (single differences of the first alignment)
sup = collections.defaultdict(lambda: [0, 0])          # (label, Mt4.0 group) -> [v5 errors, v6-specific]
agg = collections.defaultdict(lambda: [0.0, 0])        # label -> [summed LLR, reads] over sites without a read decision
multi = collections.defaultdict(lambda: [0, 0])        # clusters of several differences, by Mt4.0 group
for c, evs in clusters.items():
    small = [r for r in evs if int(r["len"]) < 50]
    if len(small) != len(evs) or any(r["d1"] == "candidate" or "RNA-seq supports" in r["why1"] for r in small):
        continue
    d = RD[c]
    if len(small) == 1:
        lab = label(small[0])
        if d and d[1]:
            sup[(lab, mtgroup_probe(c))][0 if d[0] == "corrected" else 1] += 1
        elif not d and ev[c]["llr_sum"] not in ("", None) and mtgroup_probe(c) != "v5":
            agg[lab][0] += float(ev[c]["llr_sum"])
            agg[lab][1] += int(ev[c]["reads_v5"] or 0) + int(ev[c]["reads_v6"] or 0)
    elif d and d[1]:
        multi[mtgroup_probe(c)][0 if d[0] == "corrected" else 1] += 1
MIN_N, MIN_F, MIN_LB = 20, 0.90, 0.80


LONG_RUN = 20                        # homopolymers from this length on are not pooled with the shorter runs


def labelh(r):
    """class of a difference for the long-read rule: the class of the class rules (label); differences found only in
    the second alignment are classes of their own"""
    return ("second alignment, " if r["d1"] == "candidate" else "") + label(r)


def family(r):
    """the wider class used when the class itself has too few read-decided members: the neighbouring classes of the same
    kind of repeat, within the lengths that the independent reads test (run lengths of 0-3 bp, or of 4-19 bp; copy
    numbers under 3, or from 3, of one unit size). '' when there is none: a 1-bp difference in a homopolymer of 20 bp or
    more is not pooled with the shorter runs. Independent reads decide almost none of the long runs, and what can be
    measured there is unlike the shorter runs: the differences are not one-sided (3 : 1 at 22-29 bp and 1.3 : 1 from
    30 bp, against 95 : 1 at 12-19 bp), and Mt4.0 carries the v5 length at a fifth or more of them. Classes of
    different kinds of repeat are never pooled."""
    pre = "second alignment, " if r["d1"] == "candidate" else ""
    if r["type"] == "SNV":
        return pre + label(r)
    d = "insertion in v6: " if r["type"] == "INS" else "deletion in v6: "
    if int(r["len"]) == 1:
        run = r["run"] or 0
        if run >= LONG_RUN:
            return ""
        return pre + d + (f"1 bp, homopolymer of 4-{LONG_RUN - 1} bp" if run >= 4 else "1 bp, run of 0-3")
    if r["ul"] == 2 and (r["copies"] or 0) >= 3:
        return ""                       # the classes of 2-bp-unit repeats (3-19, 20-29, 30 or more copies) are not pooled
    u = "added to a homopolymer" if r["ul"] == 1 else "2-bp unit" if r["ul"] == 2 else "unit of 3 bp or more"
    return pre + d + f"2-49 bp, {u}, " + ("3 copies or more" if (r["copies"] or 0) >= 3 else "fewer than 3 copies")


def repeat_length_only(small):
    """is every difference of the cluster a length difference of a homopolymer of 4 bp or more or of a tandem repeat of
    3 copies or more? Such a cluster is one repeat that changed at two points, not several independent differences,
    and the clusters that the reads test are not like it."""
    return all(r["type"] != "SNV" and ((r["run"] or 0) >= 4 if int(r["len"]) == 1 else (r["copies"] or 0) >= 3) for r in small)


def classes_h(r):
    """the class of a single difference for the long-read rule and its family, narrowest first"""
    return tuple(x for x in dict.fromkeys((labelh(r), family(r))) if x)


def cluster_label(small):
    pre = "second alignment, " if any(r["d1"] == "candidate" for r in small) else ""
    return pre + ("cluster of single-base differences" if all(r["type"] == "SNV" for r in small) else
                  "cluster of several differences with an insertion or a deletion")


# the long-read rule (H): the same count as for the class rules, over the differences whose v6 haplotype the long reads
# of the v6 plant confirm. What is left as 'specific to v6' there is a difference between the plants, not an error of
# the v6 assembly.
suph = collections.defaultdict(lambda: [0, 0])         # (class, Mt4.0 group) -> [v5 errors, differences between the plants]
FAMILY_OF = {}                                         # class -> its family ('' when it has none)
for c, evs in clusters.items():
    small = [r for r in evs if int(r["len"]) < 50]
    if len(small) == len(evs) == 1:
        FAMILY_OF[labelh(small[0])] = family(small[0])
    if len(small) != len(evs) or any("RNA-seq supports" in r["why1"] for r in small) or not hifi_strong(c):
        continue
    d = RD[c]
    if not (d and d[1]):
        continue
    i = 0 if d[0] == "corrected" else 1
    if len(small) == 1:
        for lab in classes_h(small[0]):
            suph[(lab, mtgroup_probe(c))][i] += 1
    elif not repeat_length_only(small):
        suph[(cluster_label(small), mtgroup_probe(c))][i] += 1
MIN_NH, MIN_FH = 20, 0.90


def wilson_lb(a, n, z=1.96):
    """lower bound of the 95 % Wilson interval of the share a / n"""
    if n == 0:
        return 0.0
    ph = a / n
    return (ph + z * z / (2 * n) - z * ((ph * (1 - ph) + z * z / (4 * n)) / n) ** 0.5) / (1 + z * z / n)


def passes(a, b):
    return a + b >= MIN_N and a / (a + b) >= MIN_F and wilson_lb(a, a + b) >= MIN_LB


# direction of the single 1-bp differences of the first alignment by the number of copies of the probes: are the
# differences in multi-copy sequence as one-sided as in unique sequence?
dcp = collections.Counter()
for c, evs in clusters.items():
    if len(evs) != 1 or evs[0]["d1"] == "candidate" or evs[0]["type"] == "SNV" or int(evs[0]["len"]) != 1:
        continue
    cp = copies(ev[c])
    if cp is None:
        continue
    grp = "both probes unique" if ev[c]["uniq"] == "both" else f"2-{MAXCOPY} copies" if max(cp) <= MAXCOPY else f"more than {MAXCOPY} copies"
    dcp[(evs[0]["ctx"], grp, evs[0]["type"])] += 1
with open(os.path.join(OUT, "direction_by_probe_copy_number.tsv"), "w") as fo:
    fo.write("# single 1-bp differences of the first alignment: v6 longer / v6 shorter, by repeat context (on the shorter allele)\n"
             "# and by how often the probes of the site occur in the assemblies\n")
    fo.write("context_on_the_shorter_allele\tprobe_copies\tv6_longer\tv6_shorter\tratio\n")
    for ctx in sorted({k[0] for k in dcp}, key=lambda x: (int(x.split("run of ")[1].split("-")[0].replace(">=", "")), x)):
        for grp in ("both probes unique", f"2-{MAXCOPY} copies", f"more than {MAXCOPY} copies"):
            i, d = dcp[(ctx, grp, "INS")], dcp[(ctx, grp, "DEL")]
            fo.write(f"{ctx}\t{grp}\t{i}\t{d}\t" + (f"{i / d:.1f}" if d else "-") + "\n")


def qualifies_h(labs, mt):
    """is the long-read rule active for this difference? `labs`: its class and its family, narrowest first; the first
    one with MIN_NH read-decided members decides -> (bool, text)"""
    grp = "v5" if mt == "v5" else "undecided"
    for lab in labs:
        a, b = suph.get((lab, grp), [0, 0])
        if a + b >= MIN_NH:
            return a / (a + b) >= MIN_FH, (f"{a} of {a + b} read-decided differences of the class '{lab}' with the v6 haplotype in "
                                           "the long reads are v5 errors")
    return False, f"fewer than {MIN_NH} read-decided differences in its class" + (" and in its family" if len(labs) > 1 else "")


def eligible_h(r):
    """may the long-read rule be applied to this difference? Not to differences that RNA-seq vetoed in release 1, and not
    to single-base differences outside organelle-derived copies: there the differences between the plants are as frequent
    as the errors of v5 (long_read_rule_support.tsv)."""
    return ("RNA-seq supports" not in r["why1"] and int(r["len"]) < 50
            and not (r["type"] == "SNV" and r["organelle_like"] != "True"))


def h_bar(c, small):
    """why the long-read rule may not be applied to this cluster ('' when it may): the bars of the class rules, and
    independent reads that carry the v5 haplotype while none carries the v6 haplotype (not for a single 1-bp difference
    in a homopolymer of 4 bp or more, where reads are one base short by error and the likelihood ratio is used)"""
    bar = class_bar(c, small)
    if bar:
        return bar
    e = ev[c]
    if copies(e) is None:              # no probe pair, so no count of the copies in the assemblies: ask the long reads
        nel = int(e.get("hifi_elsewhere_v5") or 0) + int(e.get("hifi_notag_v5") or 0)
        if nel >= 3:
            return (f"the v5 haplotype occurs in {nel} long reads of the v6 plant that do not come from this locus: possibly a "
                    "difference between copies")
    n5, n6 = int(e.get("reads_v5") or 0), int(e.get("reads_v6") or 0)
    hp1 = len(small) == 1 and int(small[0]["len"]) == 1 and (small[0]["run"] or 0) >= 4
    if n5 >= 1 and n6 == 0 and not hp1 and e.get("uniq") == "both":
        return f"the independent reads carry the v5 haplotype ({n5}) and none carries the v6 haplotype"
    return ""


def qualifies(lab, mt):
    """is the class rule active for this class, given the Mt4.0 state of the site? -> (bool, text)"""
    if mt == "v5":
        a, b = sup.get((lab, "v5"), [0, 0])
        return passes(a, b), f"{a} of {a + b} read-decided sites of this class with the v5 allele in Mt4.0 are v5 errors"
    a, b = sup.get((lab, "undecided"), [0, 0])      # only sites that Mt4.0 does not decide either (no selection)
    if a + b >= MIN_N:
        return passes(a, b), f"{a} of {a + b} read-decided sites of this class are v5 errors"
    return False, f"only {a + b} read-decided sites in this class"


with open(os.path.join(OUT, "class_rule_support.tsv"), "w") as fo:
    fo.write("class\tMt4.0_at_the_site\tread_decided_v5_errors\tread_decided_v6_specific\tshare_v5_errors\tlower_95pct_bound\t"
             "summed_LLR_of_undecided_sites\treads_at_undecided_sites\tclass_rule_active\n")
    for lab in sorted({k[0] for k in sup} | set(agg)):
        for mt in ("v6", "undecided", "v5"):
            a, b = sup.get((lab, mt), [0, 0])
            ok = (qualifies(lab, mt)[0] and not lab.startswith("SNV outside")) if mt != "v6" else True
            l, n = agg.get(lab, [0.0, 0]) if mt == "undecided" else (0.0, 0)
            share = f"{a / (a + b):.3f}\t{wilson_lb(a, a + b):.3f}" if a + b else "\t"
            fo.write(f"{lab}\t{mt}\t{a}\t{b}\t{share}\t{l:.0f}\t{n}\t")
            fo.write(("yes (Mt4.0 carries the v6 allele: corrected on that evidence)" if mt == "v6" else "yes" if ok else "no") + "\n")
    for mt in ("v6", "undecided", "v5"):
        a, b = multi.get(mt, [0, 0])
        fo.write(f"cluster of several differences\t{mt}\t{a}\t{b}\t" + (f"{a / (a + b):.3f}\t{wilson_lb(a, a + b):.3f}" if a + b else "\t")
                 + "\t\t\t\n")
with open(os.path.join(OUT, "long_read_rule_support.tsv"), "w") as fo:
    fo.write("# Long-read rule (H): differences decided by independent reads (rules R, R2, R3) whose v6 haplotype the long reads of the\n"
             "# v6 plant confirm. 'v5 errors': the independent reads carry the v6 haplotype. 'differences between the plants': they\n"
             f"# carry the v5 haplotype. A class is active at {MIN_FH:.0%} v5 errors or more among {MIN_NH} differences or more; a class with fewer\n"
             "# takes the result of its family (the neighbouring classes of the same kind of repeat: runs of 0-3 bp, homopolymers\n"
             "# of 4-19 bp, one unit size with fewer than 3 or with 3 or more copies). Homopolymers of 20 bp and more have no\n"
             f"# family. Only long-read verdicts with a log-likelihood ratio of {MIN_LLR_H:.0f} or more are counted, as the rule asks,\n"
             "# and no locus with more than twice the expected number of placed long reads.\n"
             "# Mt4.0 = v6 sites are corrected on Mt4.0 and are listed for comparison.\n")
    fo.write("class\tMt4.0_at_the_site\tv5_errors\tdifferences_between_the_plants\tshare_v5_errors\tlower_95pct_bound\tenough_differences\tactive\n")
    for lab in sorted({k[0] for k in suph}):
        for mt in ("v6", "undecided", "v5"):
            a, b = suph.get((lab, mt), [0, 0])
            if a + b == 0:
                continue
            en = a + b >= MIN_NH
            if mt == "v6":
                act = "-"
            elif "SNV outside organelle-derived copies" in lab:
                act = "never (a single-base difference is corrected by this rule only inside a cluster)"
            elif en:
                act = "yes" if a / (a + b) >= MIN_FH else "no"
            elif FAMILY_OF.get(lab):
                fa, fb = suph.get((FAMILY_OF[lab], mt), [0, 0])
                act = (("yes" if fa / (fa + fb) >= MIN_FH else "no") + f" (by its family: {FAMILY_OF[lab]})" if fa + fb >= MIN_NH
                       else "no (too few differences in the class and in its family)")
            else:
                act = "no (too few differences)"
            fo.write(f"{lab}\t{mt}\t{a}\t{b}\t{a / (a + b):.3f}\t{wilson_lb(a, a + b):.3f}\t{'yes' if en else 'no'}\t{act}\n")
ma, mb = multi.get("undecided", [0, 0])
MULTI_OK = passes(ma, mb)
CAND = set()       # clusters that the long-read rule leaves alone only because their class is not tested (see decide)
why = collections.Counter()
VETO_C = {}                                        # cluster -> why the re-alignment check did not confirm its correction
if VETO_FILE:
    for r in read(VETO_FILE):
        if r["cluster"]:
            VETO_C.setdefault(r["cluster"], r["not_confirmed_because"])


def decide(c, evs):
    """-> list of (event, decision, level, reason)"""
    e = ev[c]
    small = [r for r in evs if int(r["len"]) < 50]
    big = [r for r in evs if int(r["len"]) >= 50]
    res = [(r, "kept as v5", "", "difference of 50 bp or more (structural; never applied)") for r in big]
    if not small:
        return res

    def all_(decision, level, reason):
        if decision == "corrected" and level in ("R2", "R3", "M2", "C", "H") and c in VETO_C:
            txt = (f"unresolved: {VETO_C[c]} after this correction (rule {level}); withdrawn by the re-alignment check")
            return res + [(r, "kept as v5", "", txt) for r in small]
        return res + [(r, decision, level, reason) for r in small]
    d = RD[c]
    hv = "" if big else hifi(c)
    if d:
        if d[0] == "corrected" and d[1] in ("R2", "R3") and hv in HIFI_AGAINST:
            return all_("kept as v5", "", f"unresolved: rule {d[1]} would correct ({d[2]}), but the long reads of the v6 plant "
                        f"{HIFI_AGAINST[hv]} at this locus ({hifi_txt(c)})")
        if d[0] == "corrected" and d[1] == "R2" and not big and hifi_over(c):
            # the rule compares the copies in the two assemblies; here the assemblies hold fewer copies than the plant
            return all_("kept as v5", "", f"unresolved: rule R2 would correct ({d[2]}), but {hifi_over(c)}")
        if (ev[c]["read_verdict"] == "mixed" and not big and ev[c].get("mt4_allele") == "v6" and hifi_strong(c)
                and int(ev[c].get("reads_v6") or 0) >= int(ev[c].get("reads_v5") or 0)
                and not (ev[c].get("llr_sum") not in ("", None) and float(ev[c]["llr_sum"]) <= -3)):
            # the short reads carry both haplotypes, most of them the v6 haplotype; two other sources carry v6 at the site
            return all_("corrected", "M", "Mt4.0 and the long reads of the v6 plant carry the v6 allele; the independent reads carry "
                        f"both haplotypes ({ev[c]['reads_v5']} reads with the v5 and {ev[c]['reads_v6']} with the v6 haplotype)")
        if d[0] == "kept as v5" and d[1] and hv == "v6":
            return all_(d[0], d[1], d[2] + "; the long reads of the v6 plant carry the v6 haplotype: a difference between the plants")
        if d[0] == "kept as v5" and d[1] and hv == "v5":
            return all_(d[0], d[1], d[2] + "; the long reads of the v6 plant carry the v5 haplotype as well: an error of the v6 assembly")
        return all_(*d)
    mt = "undecided" if big else mtgroup(c)
    if hv == "v5":                     # the plant that was sequenced for v6 carries the v5 haplotype: v6 is wrong here
        if mt == "v6":
            return all_("kept as v5", "", "unresolved: Mt4.0 carries the v6 allele, but the long reads of the v6 plant carry the v5 "
                        f"haplotype at this locus ({hifi_txt(c)})")
        return all_("kept as v5", "H", f"the long reads of the v6 plant carry the v5 haplotype at this locus ({hifi_txt(c)}): an "
                    "error of the v6 assembly")
    placed = (not big) and e["mt4_allele"] not in ("v6", "v5") and bool(mt4_placed(c))     # Mt4.0 state from the placed copy
    pl = " (the Mt4.0 copy that unique sequence places at the locus)" if placed else ""
    if mt == "v6":
        if e.get("llr_sum") not in ("", None) and float(e["llr_sum"]) <= -3:
            return all_("kept as v5", "", "unresolved: Mt4.0 carries the v6 allele, but the reads lean to the v5 allele (summed "
                        f"log-likelihood ratio {float(e['llr_sum']):.1f})")
        if placed:
            if hv in HIFI_AGAINST:
                return all_("kept as v5", "", "unresolved: the Mt4.0 copy placed at the locus carries the v6 allele, but the long "
                            f"reads of the v6 plant {HIFI_AGAINST[hv]} at this locus ({hifi_txt(c)})")
            nb = near_big(small)
            if nb:
                return all_("kept as v5", "", "unresolved: the Mt4.0 copy placed at the locus carries the v6 allele, but the site lies "
                            f"{nb[0]} bp from a difference of {nb[1]} bp (the copies of a repeat may not correspond one to one)")
            if hifi_over(c):
                return all_("kept as v5", "", "unresolved: the Mt4.0 copy placed at the locus carries the v6 allele, but "
                            + hifi_over(c))
            return all_("corrected", "M2", "the Mt4.0 copy placed at the locus carries the v6 allele (reads do not decide; the exact "
                        "probes are not unique or too long)" + ("; the long reads of the v6 plant carry the v6 haplotype" if hv == "v6" else ""))
        return all_("corrected", "M", "Mt4.0 carries the v6 allele (reads do not decide)")
    if big:
        return all_("kept as v5", "", "unresolved: next to a difference of 50 bp or more; not decided by reads")
    elig = all(eligible(r) for r in small)
    bar = class_bar(c, small) if elig else ""
    # a cluster is a class of its own for the long-read rule (single-base differences inside it included)
    eligh = hifi_strong(c) and (all(eligible_h(r) for r in small) if len(small) == 1 else
                                not any("RNA-seq supports" in r["why1"] for r in small) and not repeat_length_only(small))
    lr = "; the long reads of the v6 plant carry the v6 haplotype" if hv == "v6" else ""
    if hv == "v6" and not hifi_strong(c):
        lr += (f" (log-likelihood ratio {float(e.get('hifi_llr') or 0):.1f}; the long-read rule asks for {MIN_LLR_H:.0f})"
               if not e.get("hifi_flag") else " (" + hifi_over(c) + ")")
    if len(small) == 1:
        r = small[0]
        if elig:
            ok, txt = qualifies(label(r), mt)
            if ok and bar:
                return all_("kept as v5", "", f"unresolved: not decided by reads or Mt4.0; its class ({label(r)}) is corrected by rule, "
                            f"but not here: {bar}")
            if ok:
                return all_("corrected", "C", "class rule: " + label(r) + " (" + txt + ")" + lr)
        if mt == "v5" and mt4_v5_counts(r):
            return all_("kept as v5", "M", "Mt4.0 carries the v5 allele (reads do not decide)" + pl + lr)
        if eligh:
            okh, txth = qualifies_h(classes_h(r), mt)
            barh = h_bar(c, small) if okh else ""
            if okh and barh:
                return all_("kept as v5", "", "unresolved: not decided by independent reads or Mt4.0; the long reads of the v6 plant "
                            f"carry the v6 haplotype and its class is corrected by the long-read rule, but not here: {barh}")
            if okh:
                return all_("corrected", "H", f"long-read rule: {hifi_txt(c)}; {txth}")
            if mt == "undecided" and r["type"] == "INS" and not h_bar(c, small):
                # A candidate: the long reads carry the v6 haplotype clearly, Mt4.0 does not carry the v5 allele, nothing
                # at the site speaks against a correction, and only the class is one that the independent reads do not
                # test (long repeats). Not corrected; marked in the table and in the VCF of the differences not applied.
                CAND.add(c)
        if mt == "v5":
            return all_("kept as v5", "", "unresolved: reads do not decide; Mt4.0 has the v5 length, which is not evidence in a homopolymer "
                        "of 8 bp or more; " + ("found only in the second alignment" if r["d1"] == "candidate" else
                                                "its class is not corrected by rule where Mt4.0 has the v5 length: " + label(r)) + lr)
        if r["d1"] == "candidate":
            reason = "unresolved: found only in the second alignment; not decided by reads or Mt4.0"
        elif "RNA-seq supports" in r["why1"]:
            reason = "RNA-seq supported the v5 base (release 1); not decided by reads or Mt4.0"
        else:
            reason = "unresolved: not decided by reads or Mt4.0, and its class is not corrected by rule: " + label(r)
        return all_("kept as v5", "", reason + lr + ("; " + copies_note(c) if copies_note(c) else ""))
    if mt == "v5" and any(mt4_v5_counts(r) for r in small):
        return all_("kept as v5", "M", "Mt4.0 carries the v5 haplotype (reads do not decide)" + pl + lr)
    if mt == "v5":
        return all_("kept as v5", "", "unresolved cluster of differences: reads do not decide; Mt4.0 has the v5 lengths, which is not "
                    "evidence in homopolymers of 8 bp or more" + lr)
    if elig and MULTI_OK:
        q = sorted(label(r) for r in small if qualifies(label(r), mt)[0])
        if q and bar:
            return all_("kept as v5", "", "unresolved cluster of differences: not decided by reads or Mt4.0; it holds a difference of a "
                        f"class corrected by rule, but not here: {bar}")
        if q and e["usable"] != "yes" and len(q) < len(small) and not eligh:
            return all_("kept as v5", "", "unresolved cluster of differences: too long for a probe pair, and not every difference in it "
                        "is of a class corrected by rule")
        if q and not (e["usable"] != "yes" and len(q) < len(small)):
            return all_("corrected", "C", f"class rule: cluster of differences containing a difference of a corrected class ({q[0]}); "
                        f"{ma} of {ma + mb} read-decided clusters carry the complete v6 haplotype" + lr)
    if eligh:
        okh, txth = qualifies_h((cluster_label(small),), mt)
        barh = h_bar(c, small) if okh else ""
        if okh and barh:
            return all_("kept as v5", "", "unresolved cluster of differences: not decided by independent reads or Mt4.0; the long reads "
                        f"of the v6 plant carry the complete v6 haplotype, but the long-read rule is not applied here: {barh}")
        if okh:
            return all_("corrected", "H", f"long-read rule, cluster of differences: {hifi_txt(c)}; {txth}")
    return all_("kept as v5", "", "unresolved cluster of differences: not decided by reads or Mt4.0" + lr
                + ("; " + copies_note(c) if copies_note(c) else ""))


results = {}
for c, evs in clusters.items():
    for r, d, lvl, reason in decide(c, evs):
        results[r["key"]] = (d, lvl, reason)
for r in unclustered:
    n = int(r["len"])
    if r["tname"] in ("MtrunA17CP", "MtrunA17MT"):
        results[r["key"]] = ("kept as v5", "", "organelle genome: not assessed")
    elif n >= 50:
        results[r["key"]] = ("kept as v5", "", "difference of 50 bp or more (structural; never applied)")
    else:                       # no cluster, so no evidence of any kind: never corrected
        results[r["key"]] = ("kept as v5", "", "unresolved: no probe could be built; not decided")
LEVEL = {"R": "reads", "R2": "reads", "R3": "reads", "M": "Mt4.0", "M2": "Mt4.0", "C": "class rule", "H": "long reads", "": ""}
cols = [c for c in events[0].keys() if c not in ("key", "d1", "why1", "ctx", "ul", "run", "copies", "cluster")]
with open(os.path.join(OUT, "corrections.tsv"), "w") as fo:
    fo.write("\t".join(cols + ["correction_class", "evidence", "evidence_detail", "cluster"]) + "\n")
    for r in events:
        d, lvl, reason = results[r["key"]]
        if d == "corrected":
            fo.write("\t".join([r[c] for c in cols] + [r["ctx"], LEVEL[lvl], lvl + ": " + reason, r.get("cluster", "")]) + "\n")
with open(os.path.join(OUT, "differences_decisions.tsv"), "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\ttype\tlen\tv5_bases\tv6_bases_v5_strand\tv6_seq\tv6_pos_1based\tv6_strand\thomopolymer_run\t"
             "tandem_copies\torganelle_like\tfound_in\tcontext_shorter_allele\tprobe_cluster\trelease1_decision\trelease1_reason\t"
             "decision\tevidence\treason\treads_v5\treads_v6\tread_sets_v6\tread_sets_v5\tread_verdict\tv6_haplotype_in_reads\t"
             "v5_haplotype_in_reads\tmt4_allele\tlong_reads_v6\tlong_reads_v5\tlong_reads_other\tlong_read_verdict\t"
             "mt4_allele_of_the_placed_copy\tlong_read_candidate\tclass_for_the_rules\n")
    for r in events:
        d, lvl, reason = results[r["key"]]
        e = ev.get(r.get("cluster", ""), {})
        rnd = "second alignment (outside the first strict blocks)" if r["d1"] == "candidate" else "first alignment"
        fo.write("\t".join(map(str, [r["tname"], int(r["tpos"]) + 1, r["type"], r["len"], r["ref"], r["alt"], r.get("v6_seq", ""),
                                    int(r["v6_pos"]) + 1 if r.get("v6_pos") else "", r.get("v6_strand", ""), r["hp"], r["str_copies"],
                                    r["organelle_like"], rnd, r["ctx"], r.get("cluster", ""),
                                    "" if r["d1"] == "candidate" else r["d1"], "" if r["d1"] == "candidate" else r["why1"],
                                    d, LEVEL[lvl], reason, e.get("reads_v5", ""), e.get("reads_v6", ""), e.get("sets_v6", ""),
                                    e.get("sets_v5", ""), e.get("read_verdict", ""), e.get("v6_presence", ""), e.get("v5_presence", ""),
                                    e.get("mt4_allele", ""), e.get("hifi_v6", ""), e.get("hifi_v5", ""), e.get("hifi_other", ""),
                                    e.get("hifi_verdict", ""), e.get("mt4x_allele", ""),
                                    "yes" if d != "corrected" and r.get("cluster", "") in CAND else "",
                                    label(r) if int(r["len"]) < 50 else ""])) + "\n")
        t = "SNV" if r["type"] == "SNV" else ("insertion in v6" if r["type"] == "INS" else "deletion in v6")
        why[(d, LEVEL[lvl] or "-", t)] += 1
        why[("release 1 -> release 2", (r["d1"] or "-") + " -> " + d, t)] += 1
with open(os.path.join(OUT, "corrections_summary.tsv"), "w") as fo:
    fo.write("decision\tevidence\ttype\tdifferences\n")
    for k, v in sorted(why.items()):
        fo.write("\t".join(k) + f"\t{v}\n")
        print(f"{v:7d}  " + " | ".join(k))
