"""Partition the 1,116 new v6 pc genes into mutually exclusive buckets (first match wins)."""
from common import *
from fam import fam_first
new=pd.read_csv(W+'/new_pc_genes.tsv',sep='\t',dtype=str,keep_default_na=False)
for c in ['tx','any_hom','novel_seq','collapsed_in_v5','copy_of_v5','tf']: new[c]=new[c]=='True'
new['start']=new.start.astype(int)
new['fam']=new.corrected_description.map(fam_first)
loc=pd.read_csv(W+'/new_pc_v5_locus.tsv',sep='\t',dtype=str,keep_default_na=False).set_index('gene_id')
new['v5locus']=new.gene_id.map(loc.cat)
def bucket(r):
    if r.chr=='chr5' and 35_500_000<=r.start<=37_700_000 and (r.copy_of_v5 or r.collapsed_in_v5 or 'TAR1' in r.corrected_description or 'rDNA' in r.corrected_description): return '1 chr5 9.4-kb tandem array (rDNA-like) ORF'
    if r.best_arabidopsis.startswith(('ATCG','ATMG')): return '2 organelle-derived (NUPT/NUMT)'
    if r.fam.startswith('TE/'): return '3 TE/repeat-derived ORF'
    if r.copy_of_v5 or r.collapsed_in_v5: return '4 extra copy of a v5 gene (identical protein elsewhere / v5-collapsed region)'
    if r.tx and r.any_hom and r.fam!='uncharacterized/DUF': return '5 transcribed + homology, named'
    if r.tx: return '6 transcribed, weak/no homology or uncharacterized'
    if r.any_hom and r.fam!='uncharacterized/DUF': return '7 protein-only, named homology'
    return '8 protein-only, uncharacterized/no homology'
new['bucket']=new.apply(bucket,axis=1)
t=new.groupby('bucket').agg(n=('gene_id','size'),novel_seq=('novel_seq','sum'),tx=('tx','sum'),tf=('tf','sum'),high_med=('confidence',lambda s: s.isin(['High','Medium']).sum()))
print(t); print(t.sum())
print('\nv5 locus status by bucket'); print(pd.crosstab(new.bucket,new.v5locus))
print('\nbucket 5 by family'); print(new[new.bucket.str.startswith('5')].fam.value_counts())
print('\nbucket 4 descriptions'); print(new[new.bucket.str.startswith('4')].corrected_description.value_counts().head(12))
print('\nbucket 7 by family'); print(new[new.bucket.str.startswith('7')].fam.value_counts())
new.to_csv(W+'/new_pc_genes_bucketed.tsv',sep='\t',index=False)
# NCR / defensin detail
n=new[new.fam=='NCR peptide']; print('\nNCR-like new pc',len(n),'tx',n.tx.sum(),'copy_of_v5',n.copy_of_v5.sum(),'collapsed',n.collapsed_in_v5.sum(),'novel',n.novel_seq.sum(),'Late nodulin desc',n.corrected_description.str.contains('Late nodulin').sum())
d=new[new.fam.str.startswith('defensin')]; print('DEFL new pc',len(d),'tx',d.tx.sum())
nl=new[new.fam.str.startswith('NBS')]; print('NLR new pc',len(nl),'tx',nl.tx.sum(),'novel',nl.novel_seq.sum(),'High/Med',nl.confidence.isin(['High','Medium']).sum())
