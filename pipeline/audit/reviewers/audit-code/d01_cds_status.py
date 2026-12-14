"""Independent re-derivation of the C4 CDS statuses (identical / changed_ok / disrupted / repaired / invalid_both).
Inputs: published r1.9 GFF3 (INRAE), v5 genome, corrections VCF (bundle evidence), v5c genome, r19_on_v5c.gff3 (C4 output).
The corrected CDS is built from v5 + VCF only (own equivalence-interval computation), under two placement rules:
  gene-aware: an insertion goes inside a CDS segment only if none of its equivalent slots is at/outside a segment boundary
  naive:      an insertion goes inside if its left-normalised (VCF) slot is strictly inside the segment
It is then compared with (a) r19_cds_check.tsv and (b) the CDS cut from the delivered v5c genome at the C4 coordinates."""
import sys, collections, gzip, csv, bisect
sys.path.insert(0, "lib")
import pysam
from agff import read_gff, rc, tr
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
PUB = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"
VCF = S + "/v5c/bundle/MtrunA17r5.0c_bundle/evidence/corrections_v5_coordinates.vcf.gz"
v5 = pysam.FastaFile("ref/v5.fa"); v5c = pysam.FastaFile("ref/v5c.fa")
snv, ins = collections.defaultdict(dict), collections.defaultdict(list)
for l in gzip.open(VCF, "rt"):
    if l[0] == "#": continue
    c, pos, _, ref, alt = l.split("\t")[:5]
    pos = int(pos)
    if len(ref) == len(alt) == 1:
        snv[c][pos - 1] = alt
    else:
        assert len(ref) == 1 and alt.startswith(ref) and pos > 1   # no slot-0 insertions in this VCF
        ins[c].append((pos, alt[1:]))                               # slot (0-based, insert before base `pos`) and bases
def status(cds):
    if len(cds) % 3: return "frame"
    p = tr(cds)
    return "stop" if "*" in p[:-1] else "ok"
# equivalence intervals computed here from the SNV-corrected v5 sequence
EQ = {}
for c in ins:
    seq = list(v5.fetch(c).upper())
    for p, a in snv[c].items():
        seq[p] = a
    seq = "".join(seq)
    lst = []
    for slot, x in ins[c]:
        l, xl = slot, x
        while l > 0 and seq[l - 1] == xl[-1]:
            xl = xl[-1] + xl[:-1]; l -= 1
        r, xr = slot, x
        while r < len(seq) and seq[r] == xr[0]:
            xr = xr[1:] + xr[0]; r += 1
        assert l == slot, ("VCF insertion not left-normalised", c, slot, l)
        lst.append((l, r, x))
    lst.sort()
    EQ[c] = (lst, [x[0] for x in lst])
fs = read_gff(PUB, {"mRNA", "CDS"})
cds = collections.defaultdict(list); tx = {}
for f in fs:
    if f.type == "mRNA": tx[f.get("ID")] = f
    else:
        for p in f.parents(): cds[p].append((f.start - 1, f.end))       # 0-based half-open
def corrected(c, segs, rule):
    """corrected sequence of each segment (+ strand), concatenated in genomic order"""
    lst, keys = EQ.get(c, ([], []))
    out = []
    for s, e in sorted(segs):
        b = list(v5.fetch(c, s, e).upper())
        for p in range(s, e):
            if p in snv[c]: b[p - s] = snv[c][p]
        # insertions with left slot in (s, e)... and, for the gene-aware rule, also those with left slot <= s are outside
        i = bisect.bisect_right(keys, s)
        add = []
        while i < len(lst) and lst[i][0] < e:
            l, r, x = lst[i]
            if rule == "naive" or r < e:
                add.append((l, x))
            i += 1
        for l, x in sorted(add, reverse=True):
            b[l - s:l - s] = list(x)
        out.append("".join(b))
    return "".join(out)
chk = {r["transcript"]: r for r in csv.DictReader(open(S + "/v5c/r19_cds_check.tsv"), delimiter="\t")}
# C4 coordinates on v5c
c4 = collections.defaultdict(list)
for f in read_gff(S + "/v5c/r19_on_v5c.gff3", {"CDS"}):
    for p in f.parents(): c4[p].append((f.seq, f.start, f.end))
cnt = collections.Counter(); diff_rule = []; mism = []; genome_mism = []
for tid, segs in cds.items():
    t = tx[tid]
    a = "".join(v5.fetch(t.seq, s, e).upper() for s, e in sorted(segs))
    if t.strand == "-": a = rc(a)
    res = {}
    for rule in ("gene-aware", "naive"):
        b = corrected(t.seq, segs, rule)
        if t.strand == "-": b = rc(b)
        sa, sb = status(a), status(b)
        if sa == "ok" and sb == "ok":
            st = "identical" if tr(a) == tr(b) else "changed_ok"
        elif sa == "ok": st = "disrupted"
        elif sb == "ok": st = "repaired"
        else: st = "invalid_both"
        res[rule] = (st, b)
    cnt[("gene-aware", res["gene-aware"][0])] += 1
    cnt[("naive", res["naive"][0])] += 1
    if res["gene-aware"][0] != res["naive"][0]:
        diff_rule.append((tid, res["gene-aware"][0], res["naive"][0]))
    r = chk.get(tid)
    if r is None or r["status"] != res["gene-aware"][0]:
        mism.append((tid, r and r["status"], res["gene-aware"][0]))
    # the delivered genome at the C4 coordinates gives the same corrected CDS?
    g = "".join(v5c.fetch(c, s - 1, e).upper() for c, s, e in sorted(c4[tid], key=lambda x: x[1]))
    if t.strand == "-": g = rc(g)
    if g != res["gene-aware"][1]:
        genome_mism.append((tid, len(g), len(res["gene-aware"][1])))
print("transcripts", len(cds))
for k, v in sorted(cnt.items()): print(k, v)
print("status differs from r19_cds_check.tsv:", len(mism), mism[:10])
print("v5c genome CDS at C4 coordinates != CDS rebuilt from v5+VCF (gene-aware):", len(genome_mism), genome_mism[:10])
print("status depends on the placement rule (gene-aware vs naive):", len(diff_rule), collections.Counter((a, b) for _, a, b in diff_rule))
with open("out/d01_rule_dependent.tsv", "w") as fo:
    fo.write("transcript\tgene_aware\tnaive\n")
    for x in diff_rule: fo.write("\t".join(x) + "\n")
