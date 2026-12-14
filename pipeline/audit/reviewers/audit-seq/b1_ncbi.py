#!/usr/bin/env python3
"""Test B: NCBI RefSeq (Gnomon, RS_2025_04) models of the SAME v5 assembly that NCBI had to modify relative to the genome
("inserted N bases", "deleted N bases", transl_except at genomic stop codons). NCBI built these from its own transcript
and protein evidence, without v6. Exact positions come from the cDNA_match Gap strings (walked in transcript order; on '-'
features the walk starts at the high genomic end; verified by self-consistency below); inserted bases come from the
RefSeq transcript sequences.
Compared, in both directions, with the v5/v6 differences (decisions table) and with strict 1:1 coverage (v6_to_v5.paf,
primary, MAPQ 60, de < 0.001, depth exactly 1, as in the pipeline).
Usage: b1_ncbi.py <refseq.gff.gz> <assembly_report.txt> <rna.fna.gz> <v5.fa> <decisions.tsv.gz> <v6_to_v5.paf>
                  <r1.9.gff3> <out_dir>
"""
import bisect
import collections
import csv
import gzip
import os
import re
import sys
from urllib.parse import unquote

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import fasta_iter, rc, ins_range, del_range  # noqa: E402

GFF, REP, RNA, V5, DEC, PAF, R19, OUT = sys.argv[1:9]
ORG = {"MT": "MtrunA17MT", "Pltd": "MtrunA17CP"}
acc = {}
for line in open(REP):
    if line[0] == "#":
        continue
    f = line.rstrip("\n").split("\t")
    acc[f[6]] = ORG.get(f[0], f[0])


def attrs(s):
    return {k: unquote(v) for k, v in (x.split("=", 1) for x in s.strip().split(";") if "=" in x)}


# ---------- RefSeq GFF ----------
mod_tx = {}            # transcript -> note
cds = collections.defaultdict(list)    # transcript -> [(v5seq, s0, e0, strand)]
cds_mod = set()        # transcripts whose CDS carries a protein 'modified' note
tx_gene = {}
cm = collections.defaultdict(list)     # cDNA_match id -> lines
texcept = []
for line in gzip.open(GFF, "rt"):
    if line[0] == "#":
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    seq = acc.get(f[0], f[0])
    a = attrs(f[8])
    if f[2] in ("mRNA", "transcript", "lnc_RNA"):
        tx_gene[a.get("ID", "")] = a.get("gene", "")
        if "modified relative to this genomic sequence" in a.get("Note", ""):
            mod_tx[a["ID"].replace("rna-", "")] = a["Note"]
    elif f[2] == "CDS":
        tx = a.get("Parent", "").replace("rna-", "")
        cds[tx].append((seq, int(f[3]) - 1, int(f[4]), f[6]))
        if "modified relative" in a.get("Note", ""):
            cds_mod.add(tx)
        if "transl_except" in a:
            for m in re.finditer(r"pos:(complement\()?(\d+)\.\.(\d+)\)?,aa:(\w+)", a["transl_except"]):
                texcept.append((seq, int(m.group(2)) - 1, int(m.group(3)), tx, m.group(4)))
    elif f[2] == "cDNA_match":
        t = a["Target"].split()
        cm[a["ID"]].append((seq, int(f[3]), int(f[4]), f[6], t[0], int(t[1]), int(t[2]), a.get("Gap", "")))
texcept = sorted(set(texcept))
print("modified transcripts (note):", len(mod_tx), "; CDS with protein-modified note:", len(cds_mod),
      "; cDNA_match alignments:", len(cm), "; transl_except codons:", len(texcept))

need = {v[0][4] for v in cm.values()}
rna = {n: s for n, s in fasta_iter(RNA, keep=need)}
print("transcript sequences loaded:", len(rna), "of", len(need))
v5 = {n: s for n, s in fasta_iter(V5)}

# ---------- NCBI sites from the Gap walks ----------
sites = []   # (seq, kind, pos0 slot/start, len, inserted_seq(+ strand) or deleted seq, tx)
walk_ok = collections.Counter()
for aid, lines in cm.items():
    for seq, gs, ge, strand, tx, ts, te, gap in lines:
        if not gap:
            walk_ok["no_gap_segment"] += 1
            continue
        ops = [(o[0], int(o[1:])) for o in gap.split()]
        g = gs if strand == "+" else ge     # 1-based pointer to the next genomic base
        t = ts                              # 1-based pointer to the next transcript base
        for op, n in ops:
            if op == "M":
                g = g + n if strand == "+" else g - n
                t += n
            elif op == "I":                 # transcript bases absent from the genome: NCBI 'inserted'
                x = rna[tx][t - 1:t - 1 + n]
                slot = g - 1 if strand == "+" else g     # 0-based slot (bases before it)
                sites.append((seq, "I", slot, n, x if strand == "+" else rc(x), tx))
                t += n
            elif op == "D":                 # genomic bases absent from the transcript: NCBI 'deleted'
                s0 = g - 1 if strand == "+" else g - n
                sites.append((seq, "D", s0, n, v5[seq][s0:s0 + n], tx))
                g = g + n if strand == "+" else g - n
        end_ok = (g == ge + 1) if strand == "+" else (g == gs - 1)
        walk_ok["walk_end_ok" if end_ok and t == te + 1 else "walk_end_BAD"] += 1
print("Gap walks:", dict(walk_ok))
# self-consistency of the walk direction: for '-' features, does the transcript match the genome at the segment
# boundaries? check by re-deriving each M block for every walked segment (exact sequence identity)
mm = collections.Counter()
for aid, lines in cm.items():
    for seq, gs, ge, strand, tx, ts, te, gap in lines:
        ops = [(o[0], int(o[1:])) for o in gap.split()] if gap else [("M", ge - gs + 1)]
        g = gs if strand == "+" else ge
        t = ts
        for op, n in ops:
            if op == "M":
                gseq = v5[seq][g - 1:g - 1 + n] if strand == "+" else rc(v5[seq][g - n:g])
                tseq = rna[tx][t - 1:t - 1 + n]
                mm["M_identical" if gseq == tseq else "M_mismatch"] += 1
                g = g + n if strand == "+" else g - n
                t += n
            elif op == "I":
                t += n
            elif op == "D":
                g = g + n if strand == "+" else g - n
print("walk check, match blocks identical between v5 and the RefSeq transcript:", dict(mm))

# ---------- strict 1:1 coverage (depth exactly 1) ----------
iv = collections.defaultdict(list)
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    tags = {x[:2]: x[5:] for x in f[12:]}
    if tags.get("tp") != "P" or int(f[11]) != 60 or float(tags["de"]) >= 0.001 or f[5] in ("MtrunA17CP", "MtrunA17MT"):
        continue
    iv[f[5]].append((int(f[7]), int(f[8])))
dep1 = {}
for t, v in iv.items():
    ev = sorted([(s, 1) for s, e in v] + [(e, -1) for s, e in v])
    d, last, out = 0, None, []
    for p, x in ev:
        if d == 1 and last is not None and p > last:
            out.append((last, p))
        d += x
        last = p
    # merge touching
    m = []
    for s, e in out:
        if m and s <= m[-1][1]:
            m[-1] = (m[-1][0], max(m[-1][1], e))
        else:
            m.append((s, e))
    dep1[t] = m


def depth1(t, a, b):
    v = dep1.get(t, [])
    i = bisect.bisect_right(v, (a, 10 ** 12)) - 1
    return i >= 0 and v[i][0] <= a and b <= v[i][1]


# ---------- events ----------
ev = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(DEC, "rt"), delimiter="\t"):
    ev[r["v5_seq"]].append((int(r["v5_pos_1based"]) - 1, r))
for t in ev:
    ev[t].sort(key=lambda x: x[0])
evpos = {t: [x[0] for x in v] for t, v in ev.items()}


def events_near(t, a, b):
    p = evpos.get(t, [])
    i, j = bisect.bisect_left(p, a), bisect.bisect_right(p, b)
    return [ev[t][k][1] for k in range(i, j)]


def norm_ins(seq, slot, x):
    pl, xl, pr = ins_range(seq, slot, x)
    return pl, xl, pr


rows = []
for seq, kind, pos, n, x, tx in sites:
    s = v5[seq]
    if kind == "I":
        pl, xl, pr = norm_ins(s, pos, x)
        near = events_near(seq, pl - 10, pr + 10)
        same = [r for r in near if r["type"] == "INS" and norm_ins(s, int(r["v5_pos_1based"]) - 1, r["v6_bases_v5_strand"])[:2] == (pl, xl)]
        lo, hi = pl, pr
    else:
        pl, pr = del_range(s, pos, n)
        near = events_near(seq, pl - 10, pr + n + 10)
        same = [r for r in near if r["type"] == "DEL" and int(r["len"]) == n and pl <= int(r["v5_pos_1based"]) - 1 <= pr]
        lo, hi = pl, pr + n
    if same:
        r = same[0]
        cls = f"v6 shows the same {'insertion' if kind == 'I' else 'deletion'}: {r['decision']} ({r['reason'][:60]})"
    elif near:
        cls = "v6 differs nearby, not the same indel: " + ",".join(sorted({f"{r['type']}{r['len']}:{r['decision']}" for r in near}))
    elif depth1(seq, lo - 10, hi + 10):
        cls = "v6 == v5 here (inside strict 1:1 block, no difference)"
    else:
        cls = "not assessable (outside strict 1:1 blocks)"
    hp = 0
    if kind == "I" and len(set(xl)) == 1:
        b = xl[0]
        L = 0
        while pl + L < len(s) and s[pl + L] == b:
            L += 1
        hp = L
    rows.append([seq, kind, pos + 1, n, x, tx, pl + 1, pr - pl, hp, s[max(0, pl - 12):pl].lower() + s[pl:pr + (n if kind == 'D' else 0)] + s[pr + (n if kind == 'D' else 0):pr + (n if kind == 'D' else 0) + 12].lower(), cls])
with open(os.path.join(OUT, "b1_ncbi_sites.tsv"), "w") as fo:
    fo.write("v5_seq\tkind(I=NCBI inserted, D=NCBI deleted)\tpos_1based\tlen\tbases(+strand)\ttranscript\tleftmost_1based\t"
             "shift_range\tv5_homopolymer_run\tv5_context\tv6_and_v5c\n")
    for x in rows:
        fo.write("\t".join(map(str, x)) + "\n")
print("\nNCBI modification sites from Gap walks:", len(rows), collections.Counter(x[1] for x in rows))
c = collections.Counter((x[1], x[10].split(":")[0] if not x[10].startswith("v6 shows") else x[10]) for x in rows)
for k in sorted(c):
    print(f"  {c[k]:4d}  {k}")
# per site uniqueness (several transcripts of one gene share a site)
uniq = {(x[0], x[1], x[6], x[3]): x for x in rows}
c = collections.Counter((x[1], x[10] if x[10].startswith("v6 shows") else x[10].split(":")[0]) for x in uniq.values())
print("\nunique genomic NCBI sites:", len(uniq))
for k in sorted(c):
    print(f"  {c[k]:4d}  {k}")

# ---------- transl_except codons (stop codons NCBI read through) vs SNVs ----------
c = collections.Counter()
for seq, s0, e0, tx, aa in texcept:
    near = [r for r in events_near(seq, s0, e0 - 1) if r["type"] == "SNV"]
    if near:
        c["SNV in the codon: " + near[0]["decision"] + " / organelle_like=" + near[0]["organelle_like"]] += 1
    elif depth1(seq, s0 - 10, e0 + 10):
        c["no v6 difference (inside strict block)"] += 1
    else:
        c["not assessable"] += 1
print("\ntransl_except codons (genomic stop read through by NCBI):", len(texcept))
for k in sorted(c):
    print(f"  {c[k]:4d}  {k}")

# ---------- reverse direction: v5/v6 indels inside RefSeq CDS ----------
# CDS intervals per transcript, micro-gaps (< 25 bp) closed; flag modified transcripts
cds_iv = collections.defaultdict(list)    # seq -> (s, e, tx, modified)
for tx, segs in cds.items():
    segs = sorted(segs, key=lambda x: x[1])
    merged = []
    for seq, s, e, st in segs:
        if merged and merged[-1][0] == seq and s - merged[-1][2] < 25:
            merged[-1] = (seq, merged[-1][1], max(e, merged[-1][2]))
        else:
            merged.append((seq, s, e))
    modf = tx in mod_tx or tx in cds_mod
    for seq, s, e in merged:
        cds_iv[seq].append((s, e, tx, modf))
for t in cds_iv:
    cds_iv[t].sort()
cds_start = {t: [x[0] for x in v] for t, v in cds_iv.items()}
ncbi_I = {(x[0], x[6] - 1, x[3]) for x in rows if x[1] == "I"}
ncbi_I_pos = collections.defaultdict(list)
for x in rows:
    ncbi_I_pos[(x[0], x[1])].append(x[6] - 1)


def cds_hits(t, a, b):
    """RefSeq CDS intervals containing [a, b) strictly (>= 3 bp from each end)"""
    out = []
    for s, e, tx, modf in cds_iv.get(t, []):
        if s + 3 <= a and b <= e - 3:
            out.append((tx, modf))
    return out


# r1.9 CDS
r19 = collections.defaultdict(list)
for line in open(R19):
    if line[0] == "#":
        continue
    f = line.split("\t")
    if len(f) > 8 and f[2] == "CDS":
        r19[f[0]].append((int(f[3]) - 1, int(f[4])))
for t in r19:
    r19[t].sort()
r19s = {t: [x[0] for x in v] for t, v in r19.items()}


def in_r19(t, a, b):
    v = r19.get(t, [])
    i = bisect.bisect_right(r19s.get(t, []), a) - 1
    while i >= 0 and i >= bisect.bisect_right(r19s.get(t, []), a) - 30:
        s, e = v[i]
        if s + 3 <= a and b <= e - 3:
            return True
        i -= 1
    return False


def site_class(t, kind, lo, hi, fs):
    h = cds_hits(t, lo, hi)
    if not h:
        return "not inside a RefSeq CDS"
    if kind == "INS" and (t, lo, ) and any(p == lo for p in ncbi_I_pos.get((t, "I"), [])):
        return "NCBI inserted the same base(s) here"
    if kind == "DEL" and any(abs(p - lo) <= 0 for p in ncbi_I_pos.get((t, "D"), [])):
        return "NCBI deleted the same base(s) here"
    if any(not m for _, m in h):
        return "inside an UNMODIFIED RefSeq CDS (" + ("frameshifting" if fs else "in-frame") + ")"
    return "inside a modified RefSeq CDS, NCBI changed nothing here (" + ("frameshifting" if fs else "in-frame") + ")"


out2 = []
tab = collections.Counter()
for t, lst in ev.items():
    s = v5[t]
    for p, r in lst:
        n = int(r["len"])
        if r["type"] == "INS" and n < 50:
            pl, xl, pr = ins_range(s, p, r["v6_bases_v5_strand"])
            lo, hi = pl, pr
            kind = "INS"
        elif r["type"] == "DEL" and n < 50:
            pl, pr = del_range(s, p, n)
            lo, hi = pl, pr + n
            kind = "DEL"
        else:
            continue
        fs = n % 3 != 0
        cl = site_class(t, kind, lo, hi, fs)
        r19in = in_r19(t, lo, hi)
        dec = r["decision"] + ("" if r["decision"] == "corrected" else " / " + r["reason"][:40])
        tab[(kind, dec, cl)] += 1
        if cl != "not inside a RefSeq CDS" or r19in:
            out2.append([t, p + 1, kind, n, r["decision"], r["reason"], int(r19in), cl])
with open(os.path.join(OUT, "b1_events_in_refseq_cds.tsv"), "w") as fo:
    fo.write("v5_seq\tv5_pos_1based\ttype\tlen\tdecision\treason\tinside_r19_CDS\tncbi_view\n")
    for x in out2:
        fo.write("\t".join(map(str, x)) + "\n")
print("\nv5/v6 indels (< 50 bp) by decision and NCBI's view of the site:")
for k in sorted(tab):
    if k[2] != "not inside a RefSeq CDS":
        print(f"  {tab[k]:5d}  {k}")
print("  (not inside a RefSeq CDS: " + ", ".join(f"{k[0]}/{k[1][:20]}={v}" for k, v in sorted(tab.items()) if k[2] == "not inside a RefSeq CDS") + ")")
# corrected insertions inside r1.9 CDS: NCBI view
c = collections.Counter(x[7] for x in out2 if x[4] == "corrected" and x[2] == "INS" and x[6] == 1)
print("\ncorrected insertions inside r1.9 CDS, NCBI view:", sum(c.values()))
for k in sorted(c):
    print(f"  {c[k]:5d}  {k}")
