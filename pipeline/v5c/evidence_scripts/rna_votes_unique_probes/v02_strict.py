#!/usr/bin/env python3
"""Strict (primary, mapq==60, de<0.001) event counts; v5 depth from strict blocks; nuclear only.
Writes v_strict_events.tsv (nuclear, depth-1) and v_depth1.bed (v5 nuclear depth-1 strict intervals)."""
import collections, bisect
import pandas as pd

D = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/cmp/wf/v5_base_errors_verify/"
A = pd.read_csv(D + "v_alns.tsv", sep="\t")
A["de"] = A["de"].astype(float)
prim = A[A.primary == 1]
q60 = prim[prim.mapq == 60]
strict = q60[q60.de < 0.001]
print("primary", len(prim), "mapq60", len(q60), "strict", len(strict))
print("alignment columns: q60 %.2f Mb, strict %.2f Mb, q60 & de>=0.001 %.2f Mb" % (
    q60.alen.sum() / 1e6, strict.alen.sum() / 1e6, (q60.alen.sum() - strict.alen.sum()) / 1e6))
print("v5 span strict %.2f Mb, v6 span strict %.2f Mb" % ((strict.te - strict.ts).sum() / 1e6, (strict.qe - strict.qs).sum() / 1e6))

# depth along v5 from strict blocks
iv = collections.defaultdict(list)
for r in strict.itertuples():
    iv[r.tname].append((r.ts, r.te))
dep1 = {}; dep2 = {}
tot1 = tot2 = 0
for t, L in iv.items():
    ev = sorted([(s, 1) for s, e in L] + [(e, -1) for s, e in L])
    d = 0; prev = None; o1 = []; o2 = []
    for p, x in ev:
        if prev is not None and p > prev:
            if d == 1: o1.append([prev, p])
            elif d >= 2: o2.append([prev, p])
        d += x; prev = p
    def mg(o):
        out = []
        for s, e in o:
            if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
            else: out.append([s, e])
        return out
    dep1[t] = mg(o1); dep2[t] = mg(o2)
nuc = [t for t in dep1 if t.startswith("MtrunA17Chr")]
n1 = sum(e - s for t in nuc for s, e in dep1[t]); n2 = sum(e - s for t in nuc for s, e in dep2[t])
a1 = sum(e - s for t in dep1 for s, e in dep1[t]); a2 = sum(e - s for t in dep2 for s, e in dep2[t])
print("v5 depth1 all %.3f Mb (nuclear %.3f), depth>=2 all %.3f Mb (nuclear %.3f)" % (a1 / 1e6, n1 / 1e6, a2 / 1e6, n2 / 1e6))
print("strict targets:", strict.tname.value_counts().to_dict() if strict.tname.nunique() < 50 else "")
with open(D + "v_depth1.bed", "w") as fo:
    for t in nuc:
        for s, e in dep1[t]:
            fo.write(f"{t}\t{s}\t{e}\n")

def in_iv(ivs, starts, p):
    i = bisect.bisect_right(starts, p) - 1
    return i >= 0 and ivs[i][0] <= p < ivs[i][1]

E = pd.read_csv(D + "v_events.tsv", sep="\t", keep_default_na=False)
E = E[E.aid.isin(set(strict.aid))]
print("events in strict blocks (no depth filter):", E.type.value_counts().to_dict())
Enuc = E[E.tname.str.startswith("MtrunA17Chr")]
print("  nuclear only (no depth filter):", Enuc.type.value_counts().to_dict())
print("  non-nuclear targets:", E[~E.tname.str.startswith("MtrunA17Chr")].groupby(["tname", "type"]).size().to_dict())
st2 = {t: [s for s, e in dep2[t]] for t in dep2}
keep = []
for r in E.itertuples():
    t = r.tname
    if t not in dep2:
        keep.append(True); continue
    if r.type == "INS":
        p = [r.tpos - 1, r.tpos]
    elif r.type == "DEL":
        p = [r.tpos, r.tpos + r.len - 1]
    else:
        p = [r.tpos]
    keep.append(not any(in_iv(dep2[t], st2[t], x) for x in p))
E = E.assign(dep1=keep)
print("events in depth>=2 (dropped):", (~E.dep1).sum(), E[~E.dep1].type.value_counts().to_dict())
F = E[E.dep1 & E.tname.str.startswith("MtrunA17Chr")]
c = F.type.value_counts().to_dict()
Mb = n1 / 1e6
print("NUCLEAR depth-1 counts:", c, "per Mb:", {k: round(v / Mb, 2) for k, v in c.items()})
tot = sum(c.values())
import math
print("total %d, 1 per %.0f bp, QV %.1f; indels %d (%.1f/Mb) ins:del %.1f" % (
    tot, n1 / tot, -10 * math.log10(tot / n1), c["INS"] + c["DEL"], (c["INS"] + c["DEL"]) / Mb, c["INS"] / c["DEL"]))
F.to_csv(D + "v_strict_events.tsv", sep="\t", index=False)
