import pandas as pd, numpy as np, bisect, sys
from collections import defaultdict
pd.set_option("display.width", 320); pd.set_option("display.max_columns", 50); pd.set_option("display.max_rows", 300)
D = sys.argv[1]
m = pd.read_pickle("merged.pkl")
big = m[m.len >= 50]
print("differences of 50 bp or more:", len(big), "| by type:", big.type.value_counts().to_dict(), "| size quantiles:", big.len.quantile([.5, .9, .99]).to_dict(), "| max", big.len.max())
B = defaultdict(list)
for r in big.itertuples():
    a = r.v5_pos_1based - 1
    B[r.v5_seq].append((a, a + (r.len if r.type == "DEL" else 0), r.len, r.type))
for t in B: B[t].sort()
# strict-block ends of the ORIGINAL alignment (primary, MAPQ 60, de < 0.001) and of any primary MAPQ60 block
ends = defaultdict(list); ends_any = defaultdict(list)
for line in open(D + "/cmp/v6_to_v5.paf"):
    f = line.split("\t", 12)
    tags = dict((t[:2], t[5:]) for t in f[12].rstrip("\n").split("\t") if t[:2] in ("tp", "de"))
    if tags.get("tp") != "P" or int(f[11]) != 60:
        continue
    ends_any[f[5]] += [int(f[7]), int(f[8])]
    if float(tags["de"]) < 0.001:
        ends[f[5]] += [int(f[7]), int(f[8])]
for d in (ends, ends_any):
    for t in d: d[t].sort()
def dist_big(t, p):
    best = (10**12, 0, "")
    for a, b, n, typ in B.get(t, []):
        d = 0 if a <= p <= b else min(abs(p - a), abs(p - b))
        if d < best[0]: best = (d, n, typ)
    return best
def dist_end(d, t, p):
    v = d.get(t, [])
    i = bisect.bisect_left(v, p)
    c = [abs(v[j] - p) for j in (i - 1, i) if 0 <= j < len(v)]
    return min(c) if c else 10**12
c = m[(m.decision == "corrected")].copy()
x = [dist_big(t, p - 1) for t, p in zip(c.v5_seq, c.v5_pos_1based)]
c["d_big"] = [a[0] for a in x]; c["big_len"] = [a[1] for a in x]; c["big_type"] = [a[2] for a in x]
c["d_end"] = [dist_end(ends, t, p - 1) for t, p in zip(c.v5_seq, c.v5_pos_1based)]
c["within_unit"] = c.d_big <= c.big_len            # closer to the structural difference than its own length
bins = [0, 50, 100, 200, 1000, 5000, 20000, 100000, 1e13]
print("\ncorrected differences by distance to the nearest difference of >= 50 bp (kept by rule 4):")
print(pd.crosstab(c.level, pd.cut(c.d_big, bins, right=False)).to_string())
print("\n... closer to it than its own length (inside the span over which a tandem copy of that size could be shifted):")
print(pd.crosstab(c.level, c.within_unit).to_string())
print("\ncorrected differences by distance to the nearest end of a strict block of the original alignment:")
print(pd.crosstab(c.level, pd.cut(c.d_end, bins, right=False)).to_string())
tot = len(c)
# chance expectation: fraction of the genome within these distances
L = 430e6
for w in (100, 1000, 5000, 20000):
    cov = sum(min(2 * w + (b - a), 10**9) for t in B for a, b, n, typ in B[t])
    print(f"   share of the genome within {w} bp of a >=50-bp difference: {100 * cov / L:.3f} %  | share of corrected differences: {100 * (c.d_big <= w).mean():.3f} %  | of R2: {100 * (c[c.level == 'R2'].d_big <= w).mean():.2f} %")
print("\nwithin 200 bp of a >= 50-bp difference, by rule:")
z = c[c.d_big < 200]
print(z.groupby("level").size().to_string())
cols = ["probe_cluster", "v5_seq", "v5_pos_1based", "type", "len", "level", "rule", "context_shorter_allele", "uniq", "reads_v5", "reads_v6", "d_big", "big_len", "big_type", "w20", "w50", "v5probe_in_v6"]
print(z.sort_values("d_big")[cols].head(60).to_string())
c.to_pickle("corr_struct.pkl")
# R2 near structural, v5 haplotype present in v6
r2 = c[c.level == "R2"]
print("\nR2: within_unit:", r2.within_unit.sum(), "of", len(r2), "| and v5 haplotype also in v6:", (r2.within_unit & (r2.v5probe_in_v6 > 0)).sum())
print("R2 within 20 kb of a >=50bp difference:", (r2.d_big <= 20000).sum(), "| within 100 kb:", (r2.d_big <= 100000).sum())
print("all rules: within_unit by level and v5 haplotype present in v6:")
print(pd.crosstab([c.level, c.v5probe_in_v6 > 0], c.within_unit).to_string())
