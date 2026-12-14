"""Rebuild v5c by inserting every correction at its RAW (un-normalised, minimap2) slot from corrections.tsv, independently
of C3's normalisation/merging, and compare with the delivered genome. Equal => normalisation never changed a sequence."""
import csv, collections, sys
import pysam
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
v5 = pysam.FastaFile("ref/v5.fa"); v5c = pysam.FastaFile("ref/v5c.fa")
masked = {l.split("\t")[0] for l in open(S + "/v5c/masked_regions.bed")}
corr = collections.defaultdict(list)
for r in csv.DictReader(open(S + "/v5c/corrections.tsv"), delimiter="\t"):
    corr[r["tname"]].append(r)
same, diff = 0, []
for c in v5.references:
    if c in masked:
        ok = v5c.fetch(c) == "N" * v5.get_reference_length(c)
        same += ok
        if not ok: diff.append(c)
        continue
    s = list(v5.fetch(c).upper())
    ins = []
    for r in corr.get(c, []):
        if r["type"] == "SNV":
            assert s[int(r["tpos"])] == r["ref"]; s[int(r["tpos"])] = r["alt"]
        else:
            ins.append((int(r["tpos"]), r["alt"]))
    # insert at raw slots; ties (same raw slot) keep file order
    base = "".join(s); parts, last = [], 0
    for p, x in sorted(ins, key=lambda t: t[0]):
        parts.append(base[last:p]); parts.append(x); last = p
    parts.append(base[last:]); t = "".join(parts)
    if t == v5c.fetch(c): same += 1
    else:
        q = v5c.fetch(c); i = next(i for i, (a, b) in enumerate(zip(t, q)) if a != b)
        diff.append((c, len(t), len(q), i, t[i-10:i+10], q[i-10:i+10]))
print("sequences identical (raw-slot rebuild vs delivered v5c):", same, "of", len(v5.references), "differences:", diff[:5])
