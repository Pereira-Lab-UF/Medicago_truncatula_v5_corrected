"""New protein-coding genes in v6 (relation_to_v5 == 'new'): evidence, location in novel vs shared sequence, categories."""
import re, collections
from common import *
v6,v5,m=load()
unc=bed_index(S+'/cmp/v6_to_v5.uncovered.bed')
unc60=bed_index(S+'/cmp/v6_to_v5_q60.uncovered.bed')
dep=bed_index(S+'/cmp/v6_to_v5.target_depth.bed')   # v5 coords, collapsed in v5
paf=load_paf(S+'/cmp/v6_to_v5.paf')
# liftoff v5 genes (any type) on v6 coords
lift=collections.defaultdict(list)
for l in open(S+'/t2t/liftoff/v5_on_v6.gff3_polished'):
    f=l.split('\t')
    if len(f)>8 and f[2]=='gene': lift[f[0]].append((int(f[3])-1,int(f[4])))
lift={k:merge(v) for k,v in lift.items()}
# v5 gene intervals (all biotypes) on v5 coords
v5iv=collections.defaultdict(list)
for r in v5.itertuples():
    if r.release!='r1.6_only' and r.start==r.start: v5iv[r.chr].append((int(r.start)-1,int(r.end)))
v5iv={k:merge(v) for k,v in v5iv.items()}

pc=v6[v6.gene_class=='protein_coding'].copy()
def annotate(df):
    df=df.copy()
    s=(df.start-1).astype(int); e=df.end.astype(int); L=e-s
    df['unc_frac']=[overlap_bp(unc.get(c,[]),a,b)/(b-a) for c,a,b in zip(df.chr,s,e)]
    df['unc60_frac']=[overlap_bp(unc60.get(c,[]),a,b)/(b-a) for c,a,b in zip(df.chr,s,e)]
    df['lift_ovl']=[overlap_bp(lift.get(c,[]),a,b)>0 for c,a,b in zip(df.chr,s,e)]
    col=[];v5g=[];tgt=[];mq=[]
    for c,a,b in zip(df.chr,s,e):
        pr=project(paf.get(c,[]),a,b)
        col.append(any(overlap_bp(dep.get(t,[]),x,y)>0 for t,x,y,q,o in pr))
        v5g.append(any(overlap_bp(v5iv.get(t,[]),x,y)>0 for t,x,y,q,o in pr))
        best=max(pr,key=lambda z:z[4]) if pr else None
        tgt.append(f'{best[0]}:{best[1]}-{best[2]}' if best else '')
        mq.append(max([q for *_,q,o in pr]) if pr else -1)
    df['collapsed_in_v5']=col; df['v5_gene_at_projection']=v5g; df['v5_projection']=tgt; df['max_mapq']=mq
    df['novel_seq']=df.unc_frac>=0.5
    df['tx']=df.transcript_evidence.str.contains('complete|transcript_only')
    named_refseq=(df.ncbi_refseq!='')&~df.ncbi_refseq.str.contains(r'\| uncharacterized',case=False)
    df['hom_sp']=df.best_swissprot!=''; df['hom_at']=df.best_arabidopsis!=''; df['refseq']=df.ncbi_refseq!=''; df['refseq_named']=named_refseq
    df['pfam']=df.pfam_architecture!=''; df['panther_']=df.panther!=''
    df['any_hom']=df.hom_sp|df.hom_at|named_refseq|df.pfam|df.panther_
    df['curated']=(df.curated_name!='')|df.evidence_basis.str.contains('expert-curated')
    df['tf']=df.dna_binding_tf=='yes'
    df['copy_of_v5']=df.label_source.str.startswith('v5 label of an identical protein at another locus')
    return df
new=annotate(pc[pc.relation_to_v5=='new'])
new.to_csv(W+'/new_pc_genes.tsv',sep='\t',index=False)
N=len(new); print('NEW protein-coding genes (relation new):',N)
for c in ['tx','hom_sp','hom_at','refseq','refseq_named','pfam','panther_','any_hom','curated','tf','copy_of_v5','novel_seq','collapsed_in_v5','lift_ovl','v5_gene_at_projection']:
    print(f'  {c}: {new[c].sum()} ({100*new[c].mean():.1f}%)')
print('  unc60>=0.5:',(new.unc60_frac>=0.5).sum())
print('  transcript AND any homology:',(new.tx&new.any_hom).sum(),' neither:',(~new.tx&~new.any_hom).sum())
print('  only v5-paralog evidence (coding_evidence == v5 paralog):',(new.coding_evidence=='v5 paralog').sum())
print('confidence'); print(new.confidence.value_counts())
print('novel vs shared x tx'); print(pd.crosstab(new.novel_seq,new.tx,margins=True))
print('novel vs shared x confidence'); print(pd.crosstab(new.novel_seq,new.confidence,margins=True))
print('collapsed_in_v5 x novel'); print(pd.crosstab(new.collapsed_in_v5,new.novel_seq,margins=True))
print('shared-seq new genes: v5 had any gene at projected locus:',(~new.novel_seq&new.v5_gene_at_projection).sum(),'of',(~new.novel_seq).sum())
print('per chr'); print(pd.crosstab(new.chr,new.novel_seq,margins=True))
print('protein length quantiles'); print(pd.to_numeric(new.protein_length).describe())
# same calc for all pc genes for baseline
allpc=annotate(pc)
print('baseline: all v6 pc genes in novel sequence', allpc.novel_seq.sum(), 'of', len(allpc))
print(pd.crosstab(allpc.relation_to_v5, allpc.novel_seq, margins=True))
allpc[['gene_id','relation_to_v5','unc_frac','unc60_frac','collapsed_in_v5','novel_seq','tx','any_hom']].to_csv(W+'/all_pc_novelty.tsv',sep='\t',index=False)
# all v6 genes by class in novel seq
allg=v6.copy(); s=(allg.start-1).astype(int); e=allg.end.astype(int)
allg['novel_seq']=[overlap_bp(unc.get(c,[]),a,b)/(b-a)>=0.5 for c,a,b in zip(allg.chr,s,e)]
print('all v6 genes in novel seq by class'); print(pd.crosstab(allg.gene_class,allg.novel_seq,margins=True))
