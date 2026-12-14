import pandas as pd
pd.set_option('display.width',250); pd.set_option('display.max_columns',40); pd.set_option('display.max_rows',400); pd.set_option('display.max_colwidth',120)
R='/home/user/Medicago_truncatula_v5_fix_gene_description/results'
S='/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad'
W=S+'/cmp/wf/gene_content'
def load():
    v6=pd.read_csv(S+'/t2t/out/v6_genes_reviewed.tsv',sep='\t',dtype=str,keep_default_na=False)
    v5=pd.read_csv(R+'/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz',sep='\t',dtype=str,keep_default_na=False)
    m=pd.read_csv(R+'/t2t/v5_to_v6.tsv',sep='\t',dtype=str,keep_default_na=False)
    for d in (v6,v5):
        d['start']=pd.to_numeric(d.start,errors='coerce'); d['end']=pd.to_numeric(d.end,errors='coerce')
    m['status0']=m.status.str.split(';').str[0].str.strip()
    m['v6cls']=m.status.str.split(';').str[1].fillna('').str.strip()
    return v6,v5,m
def merge(iv):
    out=[]
    for s,e in sorted(iv):
        if out and s<=out[-1][1]: out[-1][1]=max(out[-1][1],e)
        else: out.append([s,e])
    return out
def bed_index(path):
    import collections
    d=collections.defaultdict(list)
    for l in open(path):
        f=l.split('\t'); d[f[0]].append((int(f[1]),int(f[2])))
    return {k:merge(v) for k,v in d.items()}
def overlap_bp(merged, s, e):
    """merged: sorted merged intervals list; s,e 0-based half-open"""
    import bisect
    if not merged: return 0
    starts=[a for a,b in merged]
    i=max(0,bisect.bisect_right(starts,s)-1); tot=0
    while i<len(merged) and merged[i][0]<e:
        a,b=merged[i]; tot+=max(0,min(b,e)-max(a,s)); i+=1
    return tot
def load_paf(path):
    """primary alignments; query coords offset-corrected. returns dict qseq -> sorted list of tuples
    (qs,qe,tname,ts,te,strand,mapq,matches,alen)"""
    import collections
    d=collections.defaultdict(list)
    for line in open(path):
        f=line.rstrip('\n').split('\t')
        tp=[x for x in f[12:] if x.startswith('tp:A:')]
        if tp and tp[0]!='tp:A:P': continue
        qn,off=f[0].rsplit(':',1); off=int(off)
        d[qn].append((int(f[2])+off,int(f[3])+off,f[5],int(f[7]),int(f[8]),f[4],int(f[11]),int(f[9]),int(f[10])))
    for k in d: d[k].sort()
    return d
def project(alns, s, e):
    """linear projection of query [s,e) through overlapping alignment blocks -> list of (tname,ts,te,mapq,qoverlap)"""
    out=[]
    for qs,qe,tn,ts,te,st,mq,mt,al in alns:
        if qe<=s: continue
        if qs>=e: break
        a,b=max(s,qs),min(e,qe)
        fa=(a-qs)/max(1,qe-qs); fb=(b-qs)/max(1,qe-qs)
        if st=='+': x,y=ts+fa*(te-ts), ts+fb*(te-ts)
        else: x,y=te-fb*(te-ts), te-fa*(te-ts)
        out.append((tn,int(x),int(y)+1,mq,b-a))
    return out
