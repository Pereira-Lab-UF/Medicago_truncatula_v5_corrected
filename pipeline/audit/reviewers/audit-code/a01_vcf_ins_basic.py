"""Basic facts on the corrections VCF and insertions.tsv: sortedness, slot-0/end insertions, overlapping equivalence
intervals, SNVs next to insertion anchors, insertions on masked contigs, consistency VCF <-> insertions.tsv <-> corrections.tsv."""
import csv, collections, gzip, sys
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
V = S + "/v5c"
fai = {l.split()[0]: int(l.split()[1]) for l in open(S + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta.fai")}
# VCF order
rec = []
for l in open(V + "/corrections.vcf"):
    if l[0] == "#": continue
    f = l.rstrip("\n").split("\t")
    rec.append((f[0], int(f[1]), f[3], f[4], f[7]))
unsorted, prev = 0, {}
first_unsorted = None
for c, p, r, a, i in rec:
    if c in prev and p < prev[c]:
        unsorted += 1
        if first_unsorted is None: first_unsorted = (c, prev[c], p)
    prev[c] = max(prev.get(c, 0), p)
dup_pos = collections.Counter((c, p) for c, p, *_ in rec)
print("VCF records", len(rec), "SNV", sum(len(r) == len(a) for _, _, r, a, _ in rec), "INS", sum(len(a) > len(r) for _, _, r, a, _ in rec))
print("VCF records out of order (POS < max previous POS on same chrom):", unsorted, "first:", first_unsorted)
print("VCF positions with >1 record:", sum(1 for v in dup_pos.values() if v > 1), [k for k, v in dup_pos.items() if v > 1][:5])
chrom_order = []
for c, *_ in rec:
    if not chrom_order or chrom_order[-1] != c: chrom_order.append(c)
print("chromosome blocks in VCF (should equal number of distinct chroms if grouped):", len(chrom_order), len(set(chrom_order)))
# insertions
ins = list(csv.DictReader(open(V + "/insertions.tsv"), delimiter="\t"))
print("insertions.tsv rows", len(ins), "bp", sum(int(r["len"]) for r in ins))
masked = {l.split("\t")[0] for l in open(V + "/masked_regions.bed")}
print("insertions at slot 0:", sum(int(r["slot_left"]) == 0 for r in ins), " at sequence end:", sum(int(r["slot_left"]) == fai[r["tname"]] for r in ins),
      " slot_right at end:", sum(int(r["slot_right"]) == fai[r["tname"]] for r in ins), " on masked contigs:", sum(r["tname"] in masked for r in ins))
by = collections.defaultdict(list)
for r in ins: by[r["tname"]].append((int(r["slot_left"]), int(r["slot_right"]), int(r["len"]), r["seq"]))
ovl, ex = 0, []
for t, v in by.items():
    v.sort()
    for a, b in zip(v, v[1:]):
        if b[0] <= a[1]:   # next canonical slot inside previous equivalence interval
            ovl += 1
            if len(ex) < 5: ex.append((t, a, b))
print("consecutive insertions with overlapping equivalence intervals (next slot_left <= previous slot_right):", ovl, ex)
# SNVs adjacent to insertion anchor
snv = {(c, p) for c, p, r, a, _ in rec if len(r) == len(a)}
adj = [(t, a[0]) for t, v in by.items() for a in v if (t, a[0]) in snv]   # anchor base = slot_left-1 (0-based) = POS slot_left (1-based)
print("insertions whose VCF anchor base is an SNV-corrected base:", len(adj), adj[:5])
# corrections.tsv vs insertions/VCF
corr = list(csv.DictReader(open(V + "/corrections.tsv"), delimiter="\t"))
ct = collections.Counter(r["type"] for r in corr)
print("corrections.tsv", len(corr), dict(ct), "on masked contigs:", collections.Counter(r["type"] for r in corr if r["tname"] in masked))
print("INS in corrections.tsv not on masked:", sum(1 for r in corr if r["type"] == "INS" and r["tname"] not in masked),
      "bp", sum(int(r["len"]) for r in corr if r["type"] == "INS" and r["tname"] not in masked))
