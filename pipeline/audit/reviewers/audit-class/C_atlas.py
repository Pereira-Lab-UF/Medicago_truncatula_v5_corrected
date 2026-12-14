#!/usr/bin/env python3
"""Test C (atlas): MtExpress V3 salmon counts (INRAE; 1,941 libraries on r1.9 5.1.9 models), class by class, with controls
for the ways 'has reads' can mislead:
  - antisense ORFs (unsupported ORFs whose CDS overlaps an NCBI coding CDS on the other strand): stranded vs unstranded
    libraries (salmon cannot exclude antisense reads in unstranded libraries);
  - ORFs inside a same-strand intron of another gene (r1.9 or NCBI): pre-mRNA reads have nowhere else to go;
  - reference: retained protein-coding genes with / without UTRs.
'Expressed' (main call) = >= 10 reads and CPM >= 1 in >= 3 STRANDED libraries. Lenient call = CPM >= 1 in >= 3 libraries (any).
Run under the heavy lock (loads a 367 MB matrix)."""
import collections, csv, sys
import numpy as np, pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S, load_r19, load_ncbi, Index, iv_overlap, wilson
D = S + "/audit/coord/mtexpress_dl/x"
lib = {r["id"]: r for r in csv.DictReader(open(D + "/mtexpress_v3.libraries.tsv"), delimiter="\t")}
hdr = open(D + "/mtexpress_v3.counts.matrix.gene.tsv").readline().rstrip("\n").split("\t")[1:]
strand = []
for h in hdr:
    prj, rid = h.split(".", 1)
    r = lib.get(rid)
    strand.append(r["strandedness"] if r and r["prj"] == prj else "?")
strand = np.array(strand)
print("libraries:", len(hdr), collections.Counter(strand))
M = pd.read_csv(D + "/mtexpress_v3.counts.matrix.gene.tsv", sep="\t", index_col=0, dtype={h: np.float32 for h in hdr})
tot = M.sum(axis=0).values
keep = tot >= 1e6
M = M.loc[:, keep]; tot = tot[keep]; strand = strand[keep]
cpm = M.values / tot * 1e6
st = np.isin(strand, ["reverse", "forward"])
un = strand == "unstranded"
print("libraries with >= 1 M gene reads:", M.shape[1], "stranded", int(st.sum()), "unstranded", int(un.sum()))
cnt = M.values
g = pd.DataFrame(index=M.index)
g["n_cpm1_all"] = (cpm >= 1).sum(1)
g["n_expr_st"] = ((cpm[:, st] >= 1) & (cnt[:, st] >= 10)).sum(1)
g["n_expr_un"] = ((cpm[:, un] >= 1) & (cnt[:, un] >= 10)).sum(1)
g["max_cpm_st"] = cpm[:, st].max(1)
g["max_cpm_un"] = cpm[:, un].max(1)
g["mean_cpm_st"] = cpm[:, st].mean(1)
g["mean_cpm_un"] = cpm[:, un].mean(1)
g["never10"] = (cnt >= 10).sum(1) == 0
del M, cpm, cnt
# context: same-strand intron of another gene (r1.9 or NCBI)
r19, _ = load_r19()
ng, ntx = load_ncbi()
introns = []
for m in r19.values():
    ex = sorted(m.exons or m.cds)
    for i in range(len(ex) - 1):
        introns.append((m.seq, m.strand, ex[i][1] + 1, ex[i + 1][0] - 1, m.gid))
for m in ntx.values():
    if m.kind != "mRNA":
        continue
    ex = sorted(m.exons)
    for i in range(len(ex) - 1):
        introns.append((m.seq, m.strand, ex[i][1] + 1, ex[i + 1][0] - 1, m.gid))
iidx = Index([(s, st_, a, b, (a, b, gid)) for s, st_, a, b, gid in introns if b >= a])
intronic = {}
for gid, m in r19.items():
    s, e = m.cds[0][0], m.cds[-1][1]
    hit = [x for x in iidx.query(m.seq, m.strand, s, e) if x[2] != gid and x[0] <= s and x[1] >= e]
    intronic[gid] = bool(hit)
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
U = pd.read_csv(A + "/out/F_utr_per_gene.tsv", sep="\t", keep_default_na=False, index_col=0)
d = B[["fate", "aa", "ncbi_cat"]].join(U[["utr"]]).join(g, how="left")
d["intronic"] = [intronic.get(x, False) for x in d.index]
d["antisense"] = d.ncbi_cat == "NCBI coding opposite strand only"
d["expr_st"] = d.n_expr_st >= 3
d["lenient"] = d.n_cpm1_all >= 3
d.to_csv(A + "/out/C_atlas_per_gene.tsv", sep="\t")
order = ["protein_coding", "unsupported_orf", "pseudogene", "pseudogene_disrupted", "gene_fragment", "transposable_element", "lncRNA_candidate"]
pd.set_option("display.width", 250)
def summ(y):
    n = len(y)
    if n == 0:
        return {}
    k = int(y.expr_st.sum()); lo, hi = wilson(k, n)
    return dict(n=n, lenient_any=f"{y.lenient.mean():.1%}", expr_stranded=f"{k/n:.1%} ({lo:.1%}-{hi:.1%})",
                never_10_reads=f"{y.never10.mean():.1%}", med_max_cpm_st=round(float(y.max_cpm_st.median()), 2))
rows = []
for c in order:
    y = d[d.fate == c]
    rows.append(dict(cls=c, ctx="all", **summ(y)))
    for lab, z in (("UTR(any)", y[y.utr != "none"]), ("no UTR", y[y.utr == "none"]), ("antisense to NCBI CDS", y[y.antisense]),
                   ("in same-strand intron", y[y.intronic & ~y.antisense]), ("free-standing", y[~y.intronic & ~y.antisense])):
        if len(z):
            rows.append(dict(cls=c, ctx=lab, **summ(z)))
print(pd.DataFrame(rows).to_string(index=False))
a = d[(d.fate == "unsupported_orf") & d.antisense]
print("\nantisense unsupported ORFs: expressed in >=3 unstranded libs:", int((a.n_expr_un >= 3).sum()), "of", len(a),
      "; in >=3 stranded libs:", int((a.n_expr_st >= 3).sum()))
p = d[(d.fate == "protein_coding")]
print("retained protein_coding: expressed in >=3 unstranded libs:", f"{(p.n_expr_un >= 3).mean():.1%}", "; stranded:", f"{(p.n_expr_st >= 3).mean():.1%}")
# unsupported ORFs: which have independent transcript evidence and of what kind
u = d[d.fate == "unsupported_orf"].copy()
u["tx_utr"] = u.utr != "none"
u["tx_atlas"] = u.expr_st & ~u.antisense
u["tx_ncbi"] = u.ncbi_cat.isin(["NCBI lncRNA/ncRNA"]) | u.ncbi_cat.str.startswith("NCBI coding (")
u.to_csv(A + "/out/C_atlas_unsupported.tsv", sep="\t")
print("\nunsupported ORFs (n=%d): own-strand stranded-atlas expression (not antisense): %d; INRAE UTR: %d; NCBI lncRNA or coding model: %d;"
      " any of the three: %d; none: %d; none and also not antisense: %d" % (len(u), u.tx_atlas.sum(), u.tx_utr.sum(), u.tx_ncbi.sum(),
      (u.tx_atlas | u.tx_utr | u.tx_ncbi).sum(), (~(u.tx_atlas | u.tx_utr | u.tx_ncbi)).sum(), (~(u.tx_atlas | u.tx_utr | u.tx_ncbi) & ~u.antisense).sum()))
print("transcribed (stranded atlas, not antisense) by ORF length: <100 aa:", int((u.tx_atlas & (u.aa < 100)).sum()), " >=100 aa:", int((u.tx_atlas & (u.aa >= 100)).sum()))
