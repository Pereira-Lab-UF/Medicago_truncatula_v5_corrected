# Recompute the RNA-seq vote table of section 2.1, the SNV numbers of 2.2/4.3, from the committed vote tables
import sys, pandas as pd
E = sys.argv[1]
a = pd.read_csv(E + '/rnaseq_votes_exact_reads.tsv', sep='\t', keep_default_na=False)
b = pd.read_csv(E + '/rnaseq_votes_unique_probes.tsv', sep='\t', keep_default_na=False)
print('exact columns', list(a.columns)); print('probe columns', list(b.columns))
print('exact cls', a.cls.value_counts().to_dict()); print('exact verdicts', a.verdict.value_counts().to_dict())
print('exact organelle_like', a.organelle_like.value_counts().to_dict())
print('probe cls', b.cls.value_counts().to_dict()); print('probe verdicts', b.verdict.value_counts().to_dict())
print('probe organelle_gene', b.organelle_gene.value_counts().to_dict(), 'unique', b.unique.value_counts().to_dict())
for nm, t, org in [('exact', a, 'organelle_like'), ('probe', b, 'organelle_gene')]:
    t = t.copy(); t['org'] = t[org].astype(str) == 'True'
    print('\n###', nm)
    print(pd.crosstab([t.cls, t.org], t.verdict))
# test 1: 1-bp insertions, exonic, non organelle
x = a[(a.cls=='1bp INS') & (a.organelle_like.astype(str)=='False')]
print('\nexact 1bp INS non-org verdicts', x.verdict.value_counts().to_dict())
print('  mixed by hpbin', x[x.verdict=='mixed'].hpbin.value_counts().to_dict())
print('  hpbin x verdict'); print(pd.crosstab(x.hpbin, x.verdict))
x47 = x[(x.hp>=4)&(x.hp<=7)]
print('  hp 4-7 verdicts', x47.verdict.value_counts().to_dict())
y = b[(b.cls=='1bp INS') & (b.organelle_gene.astype(str)=='False')]
print('probe 1bp INS non-org verdicts (all)', y.verdict.value_counts().to_dict())
yu = y[y.unique.astype(str)=='True']
print('probe 1bp INS non-org unique verdicts', yu.verdict.value_counts().to_dict())
for nm, t, org in [('exact', a, 'organelle_like'), ('probe', b, 'organelle_gene')]:
    z = t[(t.cls=='>=2bp INS') & (t[org].astype(str)=='False')]
    if nm == 'probe': 
        print('probe >=2bp all', z.verdict.value_counts().to_dict()); z = z[z.unique.astype(str)=='True']
    print(nm, '>=2bp INS non-org verdicts', z.verdict.value_counts().to_dict())
# SNVs
for nm, t, org in [('exact', a, 'organelle_like'), ('probe', b, 'organelle_gene')]:
    s = t[t.cls=='SNV']
    print(nm, 'SNV org verdicts', s[s[org].astype(str)=='True'].verdict.value_counts().to_dict(),
          ' non-org', s[s[org].astype(str)=='False'].verdict.value_counts().to_dict())
    if nm=='probe':
        su = s[(s.unique.astype(str)=='True') & (s[org].astype(str)=='False')]
        print('  probe SNV non-org unique verdicts', su.verdict.value_counts().to_dict(),
              ' genes v5', su[su.verdict=='v5'].gene.nunique(), ' genes v6', su[su.verdict=='v6'].gene.nunique())
        sn = s[s[org].astype(str)=='False']
        print('  probe SNV non-org sites', len(sn), ' exonic (gene!="")', (sn.gene!='').sum())
