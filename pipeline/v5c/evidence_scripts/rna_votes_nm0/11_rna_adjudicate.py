#!/usr/bin/env python3
"""Adjudicate exonic v5/v6 differences with A17 RNA-seq (PRJNA554677; 6 root samples x 3M pairs, mates as single reads).
Each read was aligned (minimap2 splice:sr, secondary kept) to the v5 and v6 versions of a 400-bp window; a read votes for
the version with the higher alignment score (only one version reported => vote for it). Site verdict needs >= 3 votes:
'v6' if >= 80% of votes favour v6, 'v5' if <= 20%, else 'mixed'."""
import os, sys, collections
import pandas as pd
STRICT = len(sys.argv) > 1 and sys.argv[1] == 'strict'   # count only votes whose winning alignment has NM == 0
D = os.path.dirname(os.path.abspath(__file__))
sites = pd.read_csv(D + '/sites.tsv', sep='\t')
votes = collections.defaultdict(lambda: [0, 0])  # site -> [v5, v6]
def flush(grp):
    best = collections.defaultdict(dict)
    nm = collections.defaultdict(dict)
    for site, ver, AS, NM in grp:
        if AS > best[site].get(ver, -1e9): best[site][ver] = AS; nm[site][ver] = NM
    for site, d in best.items():
        a5, a6 = d.get('v5'), d.get('v6')
        if STRICT:
            win = 'v6' if (a6 is not None and (a5 is None or a6 > a5)) else ('v5' if a5 is not None and (a6 is None or a5 > a6) else None)
            if win is None or nm[site][win] != 0: continue
        if a5 is not None and a6 is not None:
            if a6 > a5: votes[site][1] += 1
            elif a5 > a6: votes[site][0] += 1
        elif a6 is not None: votes[site][1] += 1
        elif a5 is not None: votes[site][0] += 1
grp = []; nreads = 0
for l in open(D + '/rna_sites.sam'):
    f = l.rstrip('\n').split('\t')
    flag = int(f[1])
    if not flag & 256 and not flag & 2048:
        if grp: flush(grp)
        grp = []; nreads += 1
    AS = next((int(x[5:]) for x in f[6:] if x.startswith('AS:i:')), None)
    NM = next((int(x[5:]) for x in f[6:] if x.startswith('NM:i:')), None)
    site, ver = f[2].rsplit('_', 1)
    grp.append((site, ver, AS, NM))
if grp: flush(grp)
sites['votes_v5'] = [votes[s][0] for s in sites.site]; sites['votes_v6'] = [votes[s][1] for s in sites.site]
n = sites.votes_v5 + sites.votes_v6
sites['verdict'] = 'uninformative'
sites.loc[(n >= 3) & (sites.votes_v6 >= 0.8 * n), 'verdict'] = 'v6'
sites.loc[(n >= 3) & (sites.votes_v6 <= 0.2 * n), 'verdict'] = 'v5'
sites.loc[(n >= 3) & (sites.votes_v6 > 0.2 * n) & (sites.votes_v6 < 0.8 * n), 'verdict'] = 'mixed'
sites['in_cds'] = sites.cds_gene.notna()
def cls(r):
    if r.type == 'SNV': return 'SNV'
    if r.len == 1: return '1bp ' + r.type
    return '>=2bp ' + r.type
sites['cls'] = sites.apply(cls, axis=1)
sites['hpbin'] = pd.cut(sites.hp, [-1, 3, 7, 11, 1000], labels=['<4', '4-7', '8-11', '>=12'])
sites.to_csv(D + ('/sites_rna_strict.tsv' if STRICT else '/sites_rna.tsv'), sep='\t', index=False)
print('reads with >=1 alignment:', nreads)
nn = sites[~sites.organelle_like]
print('\nnon-organelle exonic sites: verdict by class'); print(pd.crosstab(nn.cls, nn.verdict, margins=True))
print('\nnon-organelle, CDS only'); c = nn[nn.in_cds]; print(pd.crosstab(c.cls, c.verdict, margins=True))
print('\nnon-organelle indels: verdict by v5 homopolymer run'); i = nn[nn.type != 'SNV']; print(pd.crosstab(i.hpbin, i.verdict, margins=True))
o = sites[sites.organelle_like]
print('\norganelle-like sites (confounded by organelle transcripts):'); print(pd.crosstab(o.cls, o.verdict, margins=True))
inf = nn[nn.verdict != 'uninformative']
print('\ninformative non-organelle sites: %d; v6 supported %.3f, v5 supported %.3f, mixed %.3f' % (len(inf), (inf.verdict == 'v6').mean(), (inf.verdict == 'v5').mean(), (inf.verdict == 'mixed').mean()))
# disrupted genes: per gene, CDS sites verdicts
g = pd.read_csv(D + '/gene_cds_effects.tsv', sep='\t', dtype={'change': str})
dis = set(g[g.disrupted].v5_gene_id)
ds = sites[sites.cds_gene.isin(dis) & ~sites.organelle_like]
per = ds.groupby('cds_gene').verdict.agg(lambda v: 'v6' if (v == 'v6').any() and not (v == 'v5').any() else ('v5' if (v == 'v5').any() and not (v == 'v6').any() else ('conflict' if (v == 'v5').any() else 'uninformative')))
print('\ndisrupted non-organelle genes with RNA verdict at their CDS sites:', per.value_counts().to_dict())
