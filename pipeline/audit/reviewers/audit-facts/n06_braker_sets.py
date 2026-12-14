import sys, collections
gff, cdsfa, aafa = sys.argv[1:4]
cds = collections.defaultdict(set); par = {}; srcs = collections.defaultdict(set)
for line in open(gff):
    if line.startswith('#'): continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 9: continue
    a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
    if f[2] == 'mRNA': par[a['ID']] = a.get('Parent', a['ID']); srcs[a['ID']].add(f[1])
    elif f[2] == 'CDS': cds[a['Parent']].add((int(f[3]), int(f[4]))); srcs[a['Parent']].add(f[1])
def ulen(iv):
    t = 0; cs = ce = None
    for s, e in sorted(iv):
        if cs is None: cs, ce = s, e
        elif s <= ce + 1: ce = max(ce, e)
        else: t += ce - cs + 1; cs, ce = s, e
    return t + (ce - cs + 1 if cs is not None else 0)
real = {m for m in par if ulen(cds[m]) > 3}; stop = {m for m in par if ulen(cds[m]) == 3}
ids = lambda p: {l[1:].split()[0] for l in open(p) if l.startswith('>')}
aa = ids(aafa); cd = ids(cdsfa)
print('transcripts real CDS', len(real), ' stop-only', len(stop), ' protein ids', len(aa), ' cds ids', len(cd))
print('protein ids == real-CDS transcripts:', aa == real, ' |aa - real|', len(aa - real), ' |real - aa|', len(real - aa), ' |aa & stop|', len(aa & stop))
print('examples aa-real', sorted(aa - real)[:5], ' real-aa', sorted(real - aa)[:5])
print('genes with >=1 real-CDS transcript', len({par[m] for m in real}), ' genes in protein file', len({x.rsplit('.', 1)[0] for x in aa}))
print('GSAman-touched transcripts', sum(1 for m in par if 'GSAman' in srcs[m]), ' of which stop-only', sum(1 for m in stop if 'GSAman' in srcs[m]))
print('cds ids that are stop-only transcripts', len(cd & stop), ' cds ids that are real', len(cd & real), ' cds ids in neither', len(cd - real - stop))
