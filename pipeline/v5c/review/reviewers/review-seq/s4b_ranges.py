import sys
from collections import defaultdict
DATA=sys.argv[1]; O=DATA+"/v5c2"
def fasta(path):
    seqs,name,parts={},None,[]
    for line in open(path,"rb"):
        if line[:1]==b">":
            if name is not None: seqs[name]=b"".join(parts)
            name,parts=line[1:].split()[0].decode(),[]
        else: parts.append(line.rstrip())
    seqs[name]=b"".join(parts); return seqs
v5=fasta(DATA+"/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta")
snv=defaultdict(list)
for l in list(open(O+"/snvs.tsv"))[1:]:
    f=l.rstrip("\n").split("\t"); snv[f[0]].append((int(f[1]),f[3]))
rows=[l.rstrip("\n").split("\t") for l in list(open(O+"/edits.tsv"))[1:]]
by=defaultdict(list)
for f in rows: by[f[0]].append(f)
for n,es in by.items():
    s=bytearray(v5[n].upper())
    for p,a in snv.get(n,[]): s[p:p+1]=a.encode()
    s=bytes(s)
    es.sort(key=lambda f:(int(f[2]),f[1]!="I"))
    for i,f in enumerate(es):
        left,right,ln,seq=int(f[2]),int(f[3]),int(f[4]),f[5].encode()
        if f[1]=="I":
            x,ins=left,seq
            while x<len(s) and s[x:x+1]==ins[:1]: ins=ins[1:]+ins[:1]; x+=1
            notleft = left>0 and s[left-1:left]==seq[-1:]
        else:
            x=left
            while x+ln<len(s) and s[x:x+1]==s[x+ln:x+ln+1]: x+=1
            notleft = left>0 and s[left-1:left]==s[left+ln-1:left+ln]
        if x!=right or notleft:
            nb=[ (g[1],g[2],g[3],g[4],g[5][:20],g[8]) for g in es[max(0,i-2):i+3]]
            print(n,f[1],"left",left,"right",right,"true_right",x,"notleft",notleft,"len",ln,f[5][:30],"aln",f[8],"| context",s[left-12:left].decode()+"|"+s[left:left+25].decode(),"| neighbours",nb)
