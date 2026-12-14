# Recompute section 2 / 2.1 / 4.3 / 4.4 / 5.1 counts from the committed differences table
import sys, pandas as pd, numpy as np
f = sys.argv[1]
d = pd.read_csv(f, sep='\t', dtype={'v5_bases':str,'v6_bases_v5_strand':str})
print('rows', len(d))
print(d['type'].value_counts())
print('decision x type'); print(pd.crosstab(d['reason'], d['type']))
print(pd.crosstab(d['decision'], d['type']))
ins = d[d.type=='INS']; dele = d[d.type=='DEL']; snv = d[d.type=='SNV']
print('INS', len(ins), 'DEL', len(dele), 'SNV', len(snv), 'total', len(d))
# context classes as in the asymmetry table
def ctx(r):
    L = r['len']; hp = r['homopolymer_run']; tc = r['tandem_copies']
    if L >= 50: return 'indel >=50'
    if L == 1:
        if hp >= 4: return '1bp hp>=4'
        if hp >= 2: return '1bp hp2-3'
        return '1bp nonrep'
    if tc >= 3: return '2-49 TR>=3'
    if tc >= 1 and tc <= 2: return '2-49 1-2 copies'  # guess
    return '2-49 nonrep'
for name, sub in [('INS',ins),('DEL',dele)]:
    print(name, sub.apply(ctx, axis=1).value_counts().to_dict())
print('homopolymer_run / tandem_copies distribution for 1-bp INS:')
one = ins[ins['len']==1]
print('1bp ins', len(one), ' hp>=4', (one.homopolymer_run>=4).sum(), (one.homopolymer_run>=4).mean())
print('1bp del', (dele['len']==1).sum())
print('tandem copies (2-49) INS:', ins[(ins['len']>=2)&(ins['len']<50)].tandem_copies.value_counts().sort_index().head(10).to_dict())
print('tandem copies (2-49) DEL:', dele[(dele['len']>=2)&(dele['len']<50)].tandem_copies.value_counts().sort_index().head(10).to_dict())
print('organelle_like by type:'); print(pd.crosstab(d.organelle_like, d.type))
corr = d[d.decision=='corrected']
print('corrected by type', corr.type.value_counts().to_dict(), 'bases INS', corr[corr.type=='INS']['len'].sum())
# corrected INS by class
ci = corr[corr.type=='INS']
print('corrected 1bp', (ci['len']==1).sum(), ' 2-49', ((ci['len']>=2)).sum(), ' bases 2-49', ci[ci['len']>=2]['len'].sum())
print(ci.reason.value_counts().to_dict())
for r, g in ci.groupby('reason'): print(r, len(g), g['len'].sum())
print('per chromosome inserted bp:'); print(ci.groupby('v5_seq')['len'].sum().to_string())
# 1bp INS hp>=4 fraction of all 1bp INS
print('frac 1bp INS with hp>=4: %.4f' % ((one.homopolymer_run>=4).sum()/len(one)))
# one difference per X kb over 423 Mb
print('kb per difference (423e6):', 423e6/len(d)/1e3)
# indels 
print('indels', len(ins)+len(dele), ' 1bp ins', len(one), '1bp del', (dele['len']==1).sum())
# deletions >=50
print('DEL >=50', (dele['len']>=50).sum(), 'INS>=50', (ins['len']>=50).sum())
print('SNV organelle', snv.organelle_like.sum())
print(pd.crosstab(snv.organelle_like, snv.decision))
