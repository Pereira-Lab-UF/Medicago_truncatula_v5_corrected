# Do the protein-coding genes on the 10 masked contigs have an identical/near-identical protein on a v5 chromosome?
import sys, collections
faa = sys.argv[1]
seqs = {}; n = None; b = []
for l in open(faa):
    if l[0] == '>':
        if n: seqs[n] = ''.join(b).rstrip('*')
        n = l[1:].split()[0]; b = []
    else: b.append(l.strip())
if n: seqs[n] = ''.join(b).rstrip('*')
masked = ['Chr0c%02d' % i for i in (12, 19, 20, 22, 27, 28, 29, 30, 31, 32)]
gid = lambda k: k.replace('mRNA:', '').replace('MtrunA17Chr', 'MtrunA17_Chr') if 'MtrunA17Chr' in k and '_' not in k.split('MtrunA17')[1][:1] else k
mk = [k for k in seqs if any(m in k for m in masked)]
chrom = {k: v for k, v in seqs.items() if not any(m in k for m in masked) and 'Chr0c' not in k}
byseq = collections.defaultdict(list)
for k, v in chrom.items(): byseq[v].append(k)
exact = [k for k in mk if seqs[k] in byseq]
print('proteins on masked contigs', len(mk), ' with an identical chromosomal protein', len(exact))
open(sys.argv[2], 'w').write(''.join('>%s\n%s\n' % (k, seqs[k]) for k in mk))
open(sys.argv[3], 'w').write(''.join('>%s\n%s\n' % (k, v) for k, v in chrom.items()))
