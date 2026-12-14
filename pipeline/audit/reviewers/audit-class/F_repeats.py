#!/usr/bin/env python3
"""Independent TE evidence: fraction of each r1.9 CDS covered by INRAE's own repeat annotation in the r1.9 GFF3
(repeat_region from BLASTN / LTRharvest / TIRvish / HelitronScanner / Tephra, LTR/TRIM retrotransposons, TIR elements,
LTRdigest / TIRvish protein_match), on either strand. Cross-tab by v5c class."""
import collections, sys
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, load_r19, Index, iv_overlap, merge_iv
r19, reps = load_r19(want_repeats=True)
print("repeat features:", len(reps), collections.Counter((r[4], r[5]) for r in reps).most_common(12))
idx = Index([(s, ".", a, b, (src, typ)) for s, st, a, b, src, typ, nm in reps])
idx_iv = Index([(s, ".", a, b, (a, b, src, typ)) for s, st, a, b, src, typ, nm in reps])
rows = []
for g, m in r19.items():
    L = m.cds_len()
    hits = idx_iv.query(m.seq, ".", m.cds[0][0], m.cds[-1][1])
    allv = merge_iv([(a, b) for a, b, src, typ in hits])
    elem = merge_iv([(a, b) for a, b, src, typ in hits if typ != "protein_match"])
    pm = merge_iv([(a, b) for a, b, src, typ in hits if typ == "protein_match"])
    rows.append(dict(gene_id=g, rep_cov=iv_overlap(m.cds, allv) / L, rep_elem_cov=iv_overlap(m.cds, elem) / L,
                     te_protein_match_cov=iv_overlap(m.cds, pm) / L,
                     rep_sources=",".join(sorted({f"{src}:{typ}" for a, b, src, typ in hits if iv_overlap(m.cds, [(a, b)]) > 0}))))
d = pd.DataFrame(rows).set_index("gene_id")
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
d = d.join(B[["fate"]])
d.to_csv(A + "/out/F_repeats.tsv", sep="\t")
order = ["protein_coding", "unsupported_orf", "pseudogene", "gene_fragment", "transposable_element", "lncRNA_candidate"]
pd.set_option("display.width", 200)
out = []
for f in order:
    y = d[d.fate == f]
    out.append(dict(cls=f, n=len(y), cds_ge50_in_repeat=f"{(y.rep_cov >= .5).mean():.1%}", in_TE_element_ge50=f"{(y.rep_elem_cov >= .5).mean():.1%}",
                    TE_protein_match_any=f"{(y.te_protein_match_cov > 0).mean():.1%}", no_repeat=f"{(y.rep_cov == 0).mean():.1%}"))
print(pd.DataFrame(out).to_string(index=False))
