"""For each new v6 pc gene in shared sequence: what did v5 annotate at the orthologous v5 locus?"""
import collections
from common import *
v6,v5,m=load()
new=pd.read_csv(W+'/new_pc_genes.tsv',sep='\t',dtype=str,keep_default_na=False)
paf=load_paf(S+'/cmp/v6_to_v5.paf')
v5r=v5[v5.release!='r1.6_only']
iv=collections.defaultdict(list)
for r in v5r.itertuples(): iv[r.chr].append((int(r.start)-1,int(r.end),r.gene_id,r.biotype,r.strand,r.confidence))
for k in iv: iv[k].sort()
fate=m.set_index('v5_gene_id').status
rows=[]
for r in new.itertuples():
    pr=project(paf.get(r.chr,[]),int(r.start)-1,int(r.end))
    hits=[]
    for t,x,y,q,o in pr:
        for s,e,g,b,st,cf in iv.get(t,[]):
            if s<y and e>x: hits.append((g,b,st,cf))
    # strand of projection
    al=[a for a in paf.get(r.chr,[]) if a[0]<int(r.end) and a[1]>int(r.start)-1]
    ps=al[0][5] if al else '+'
    v6s=r.strand; exp5=v6s if ps=='+' else ('-' if v6s=='+' else '+')
    kinds=set()
    for g,b,st,cf in set(hits):
        kinds.add(f"{b}_{'same' if st==exp5 else 'opp'}")
    rows.append(dict(gene_id=r.gene_id,v5_hits=';'.join(sorted(set(h[0] for h in hits))),kinds=';'.join(sorted(kinds)),
        v5_fates=';'.join(sorted(set(str(fate.get(h[0],'')) for h in hits)))))
d=pd.DataFrame(rows)
d['cat']=d.kinds.map(lambda k: 'no v5 gene' if not k else ('v5 pc same strand' if 'protein_coding_same' in k else ('v5 pc opposite strand only' if 'protein_coding_opp' in k else 'v5 non-coding gene only')))
print(d.cat.value_counts())
pcs=d[d.cat=='v5 pc same strand']
print('fates of the v5 same-strand pc genes at new loci:'); print(pcs.v5_fates.str.split(';').explode().str.split(';').str[0].value_counts().head(15))
d.to_csv(W+'/new_pc_v5_locus.tsv',sep='\t',index=False)
