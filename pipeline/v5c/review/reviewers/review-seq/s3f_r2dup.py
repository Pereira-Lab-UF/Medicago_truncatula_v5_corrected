import pandas as pd, numpy as np, bisect
from collections import defaultdict, Counter
pd.set_option("display.width", 320); pd.set_option("display.max_columns", 50); pd.set_option("display.max_rows", 300)
r = pd.read_pickle("r2_kinds.pkl")
x = r[r.kind.str.startswith("v6 has at least") & (r.v5probe_in_v6 <= 20)].set_index("probe_cluster")
loc = defaultdict(list)
for l in open("r2_in_v6.tsv"):
    i, n, p, s = l.rstrip("\n").split("\t"); loc[i].append((n, int(p), s))
# original alignment v6 -> v5 : all records
import sys
PAF = sys.argv[1]
aln = defaultdict(list)     # v6 seq -> (qs, qe, tname, ts, te, strand, mapq, tp, de)
for line in open(PAF):
    f = line.split("\t", 12)
    qn, off = f[0].rsplit(":", 1); off = int(off)
    tags = dict((t[:2], t[5:]) for t in f[12].rstrip("\n").split("\t") if t[:2] in ("tp", "de"))
    aln[qn].append((int(f[2]) + off, int(f[3]) + off, f[5], int(f[7]), int(f[8]), f[4], int(f[11]), tags.get("tp"), float(tags.get("de", "nan"))))
def where(n, p):
    out = []
    for qs, qe, t, ts, te, st, mq, tp, de in aln.get(n, []):
        if qs <= p < qe:
            # approximate v5 position by linear interpolation (indels are rare)
            tpos = ts + (p - qs) if st == "+" else te - (p - qs)
            out.append((t, tpos, mq, tp, de))
    return out
rows = []
for c, d in x.iterrows():
    v6h = loc.get(c + ".v6", []); v5h = loc.get(c + ".v5", [])
    if len(v6h) != 1 or not v5h:
        rows.append((c, "unexpected counts", None, None, None, None)); continue
    n6, p6, s6 = v6h[0]
    same = [abs(p - p6) for n, p, s in v5h if n == n6]
    dist = min(same) if same else None
    # where do the v6 copies carrying the v5 haplotype align in v5?
    tgt = []
    for n, p, s in v5h:
        w = where(n, p)
        tgt.append(w)
    here = sum(1 for w in tgt for (t, tp_, mq, tp, de) in w if t == d.v5_seq and abs(tp_ - d.v5_pos_1based) < 2000)
    anywhere = sum(1 for w in tgt if w)
    best = [(t, tp_, mq, tp, round(de, 4)) for w in tgt for (t, tp_, mq, tp, de) in w][:3]
    rows.append((c, "ok", dist, len(v5h), here, anywhere, best))
t = pd.DataFrame(rows, columns=["cluster", "status", "dist_same_chr", "v5hap_copies_in_v6", "v5hap_copies_aligned_to_this_v5_site", "v5hap_copies_aligned_anywhere", "example"][:len(rows[0])] if False else None)
t = pd.DataFrame([(a[0], a[1], a[2], a[3], a[4], a[5], a[6] if len(a) > 6 else None) for a in rows], columns=["cluster", "status", "dist_same_chr", "v5hap_copies_in_v6", "aligned_to_this_site", "aligned_anywhere", "example"])
print(t.status.value_counts().to_string())
ok = t[t.status == "ok"]
print("clusters:", len(ok))
print("distance in v6 between the v6-haplotype copy and the nearest copy carrying the v5 haplotype (same chromosome):")
print(pd.cut(ok.dist_same_chr, [0, 1000, 10000, 50000, 200000, 1e6, 1e9], right=False).value_counts(dropna=False).sort_index().to_string())
print("number of v6 copies carrying the v5 haplotype that the ORIGINAL v6->v5 alignment places at this same v5 site (+-2 kb):")
print(ok.aligned_to_this_site.value_counts().sort_index().to_string())
print("v6 copies with the v5 haplotype that align anywhere in v5:"); print((ok.aligned_anywhere > 0).value_counts().to_string())
m = ok.merge(x.reset_index()[["probe_cluster", "v5_seq", "v5_pos_1based", "type", "reads_v5", "reads_v6", "v6_expected", "v5probe_in_v5", "v5probe_in_v6"]], left_on="cluster", right_on="probe_cluster")
print(m[["cluster", "v5_seq", "v5_pos_1based", "type", "reads_v5", "reads_v6", "v5probe_in_v5", "v5probe_in_v6", "dist_same_chr", "aligned_to_this_site", "aligned_anywhere", "example"]].head(60).to_string())
m.to_pickle("r2_dup.pkl")
