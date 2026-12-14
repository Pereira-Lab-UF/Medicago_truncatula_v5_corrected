import sys, pandas as pd
E = sys.argv[1]
a = pd.read_csv(E + '/rnaseq_votes_exact_reads.tsv', sep='\t', keep_default_na=False)
b = pd.read_csv(E + '/rnaseq_votes_unique_probes.tsv', sep='\t', keep_default_na=False)
x = a[(a.cls=='1bp INS') & (a.organelle_like.astype(str)=='False') & (a.verdict=='mixed')]
print('mixed 1bp INS (exact): hp>=12', (x.hp>=12).sum(), ' hp>=11', (x.hp>=11).sum(), ' hp>=10', (x.hp>=10).sum(), ' n', len(x))
print(x.hp.value_counts().sort_index().to_dict())
# SNV per gene, probe test, all probes and unique-only
s = b[(b.cls=='SNV') & (b.organelle_gene.astype(str)=='False')]
for nm, t in [('all', s), ('unique', s[s.unique.astype(str)=='True'])]:
    t = t[t.verdict.isin(['v5','v6','mixed'])]
    g = t.groupby('gene').verdict.agg(lambda v: v.iloc[0] if v.nunique()==1 else 'conflict')
    print('SNV per gene', nm, g.value_counts().to_dict())
print('SNV non-org probe sites', len(s), ' p5_in6>0 (v5 31-mer elsewhere in v6):', (s.p5_in6>0).sum(), ' p5_in5>1:', (s.p5_in5>1).sum())
print('probe len distribution', s.p5.str.len().value_counts().to_dict())
# exact-read test: SNV non-org
t = a[(a.cls=='SNV') & (a.organelle_like.astype(str)=='False')]
print('exact SNV non-org', t.verdict.value_counts().to_dict())
# organelle-like SNV, exact
o = a[(a.cls=='SNV') & (a.organelle_like.astype(str)=='True')]
print('exact organelle-like SNV', o.verdict.value_counts().to_dict())
# all organelle-like (any class) exact
o2 = a[a.organelle_like.astype(str)=='True']
print('exact organelle-like any', o2.verdict.value_counts().to_dict())
# vetoes: v5 verdicts, non-org (per C2_select logic), by type
v = set()
for t, org in [(a,'organelle_like'), (b,'organelle_gene')]:
    for r in t[(t.verdict=='v5') & (t[org].astype(str)!='True')].itertuples():
        v.add((r.tname, int(r.tpos), r.type, int(r.len)))
import collections
print('veto keys by type', collections.Counter(k[2] for k in v))
