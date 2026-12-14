# (a) fraction of v5 (non-N) sequence covered by any primary v5->v6 alignment; (b) clustering of non-organelle SNVs.
import sys, csv, gzip, collections, bisect, re
paf, fai, fa, diff = sys.argv[1:5]
L = {l.split()[0]: int(l.split()[1]) for l in open(fai)}
iv = collections.defaultdict(list)
for l in open(paf):
    f = l.split('\t'); tags = {x[:2]: x[5:] for x in f[12:]}
    if tags.get('tp') != 'P': continue
    qn, off = f[0].rsplit(':', 1); off = int(off)
    iv[qn].append((int(f[2]) + off, int(f[3]) + off))
def ulen(v):
    t = 0; cs = ce = None
    for s, e in sorted(v):
        if cs is None: cs, ce = s, e
        elif s <= ce: ce = max(ce, e)
        else: t += ce - cs; cs, ce = s, e
    return t + (ce - cs if cs is not None else 0)
# N content per sequence
nn = collections.Counter(); name = None
for l in open(fa):
    if l[0] == '>': name = l[1:].split()[0]
    else: nn[name] += l.count('N') + l.count('n')
nuc = [k for k in L if k not in ('MtrunA17CP', 'MtrunA17MT')]
cov = sum(ulen(iv[k]) for k in nuc); tot = sum(L[k] for k in nuc); totN = sum(nn[k] for k in nuc)
print('v5 nuclear: covered by primary alignments %.3f Mb of %.3f Mb (%.2f%%); of non-N %.2f%%' % (cov/1e6, tot/1e6, 100*cov/tot, 100*cov/(tot-totN)))
chrom = [k for k in nuc if 'Chr0' not in k]
c2 = sum(ulen(iv[k]) for k in chrom); t2 = sum(L[k] for k in chrom); n2 = sum(nn[k] for k in chrom)
print('v5 chromosomes only: %.2f%% of all bases, %.2f%% of non-N bases' % (100*c2/t2, 100*c2/(t2-n2)))
rows = [r for r in csv.DictReader(gzip.open(diff, 'rt'), delimiter='\t') if r['type'] == 'SNV' and r['organelle_like'] != 'True']
pos = collections.defaultdict(list)
for r in rows: pos[r['v5_seq']].append(int(r['v5_pos_1based']))
for k in pos: pos[k].sort()
cl = 0
for k, p in pos.items():
    for x in p:
        n = bisect.bisect_right(p, x + 500) - bisect.bisect_left(p, x - 500) - 1
        if n >= 3: cl += 1
print('non-organelle SNVs %d; clustered (>=3 other SNVs within +-500 bp) %d = %.1f%%' % (len(rows), cl, 100*cl/len(rows)))
w = collections.Counter((r['v5_seq'], int(r['v5_pos_1based']) // 100000) for r in rows)
nw = sum(L[k] // 100000 + 1 for k in nuc); top = sorted(w.values(), reverse=True)[:max(1, nw // 100)]
print('top 1%% of 100-kb windows (%d of %d) hold %.1f%% of these SNVs' % (len(top), nw, 100*sum(top)/len(rows)))
