#!/usr/bin/env python3
"""Flag organelle-derived (NUPT/NUMT-like) v5 CDS and site windows: minimap2 -c -x asm10 vs v5 CP+MT;
organelle-like = identity >= 90% over >= 50% of the query (CDS) / >= 80% of the window (sites)."""
import os, collections
import pandas as pd
D = os.path.dirname(os.path.abspath(__file__))
def flag(paf, minfrac):
    best = collections.defaultdict(float)
    for l in open(paf):
        f = l.split('\t'); ql = int(f[1]); m = int(f[9]); bl = int(f[10])
        if bl and m / bl >= 0.90:
            best[f[0]] = max(best[f[0]], (int(f[3]) - int(f[2])) / ql)
    return {k for k, v in best.items() if v >= minfrac}
cds = {k.rsplit('.', 1)[0] for k in flag(D + '/cds_vs_org.paf', 0.5)}
g = pd.read_csv(D + '/gene_cds_effects.tsv', sep='\t', dtype={'change': str})
g['organelle_like'] = g.v5_gene_id.isin(cds)
g.to_csv(D + '/gene_cds_effects.tsv', sep='\t', index=False)
print('v5 nuclear pc genes with organelle-like CDS:', int(g.organelle_like.sum()), 'of', len(g))
ct = pd.crosstab(g.organelle_like, g.disrupted); ct['frac'] = ct[True] / ct.sum(axis=1); print(ct)
print('organelle-like genes, category:', g[g.organelle_like].category.value_counts().to_dict())
print('non-organelle genes, category:', g[~g.organelle_like].category.value_counts().to_dict())
na = g[~g.organelle_like]
ct = pd.crosstab(na.status_main, na.disrupted); ct['frac'] = ct[True] / ct.sum(axis=1); print('\nnon-organelle genes: status x disrupted'); print(ct.sort_values(True, ascending=False))
na1 = na.assign(v6c=na.v6_classes.fillna('').str.split(';').str[0])
ct = pd.crosstab(na1.v6c, na1.disrupted); ct['frac'] = ct[True] / ct.sum(axis=1); print('\nnon-organelle genes: v6 class x disrupted'); print(ct.sort_values(True, ascending=False))
A = na[na.assessable]
print('\nnon-organelle assessable: %d, identical CDS %d (%.4f), +boundary-ambiguous-only %d' % (len(A), (A.category == 'no_difference').sum(), (A.category == 'no_difference').mean(), (A.category == 'boundary_ambiguous_only').sum()))
# CDS event rates organelle vs not
for lab, sub in [('organelle-like', g[g.organelle_like]), ('other', g[~g.organelle_like])]:
    mb = (sub.cds_bp * sub.cds_cov_strict).sum() / 1e6
    print(f"{lab}: CDS Mb {mb:.3f}; SNV/Mb {sub.n_snv.sum()/mb:.1f}; indel/Mb {(sub.n_ins.sum()+sub.n_del.sum())/mb:.1f}")
s = pd.read_csv(D + '/sites.tsv', sep='\t')
sw = flag(D + '/sites_vs_org.paf', 0.8)
s['organelle_like'] = [(f"{x}_v5" in sw) or (f"{x}_v6" in sw) for x in s.site]
s.to_csv(D + '/sites.tsv', sep='\t', index=False)
print('\nexonic sites organelle-like:', int(s.organelle_like.sum()), 'of', len(s))
print(pd.crosstab(s.type, s.organelle_like))
