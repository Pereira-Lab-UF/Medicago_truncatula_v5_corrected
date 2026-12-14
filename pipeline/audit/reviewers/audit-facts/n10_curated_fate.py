# v5c fate of the gene models INRAE created by hand in r1.8 and r1.9 (release notes), and the 3 'invalid on both' CDSs
import sys, csv, gzip, collections
notes, idmap, cdschk = sys.argv[1:4]
created = {}
for l in open(notes):
    f = l.rstrip('\n').split('\t')
    if len(f) > 6 and f[0].startswith('MtrunA17') and f[4] == 'Created': created[f[6]] = ('r1.9', f[8], f[10])
    elif len(f) > 2 and f[0] == '5.1.8' and f[2] == 'Created': created[f[1]] = ('r1.8', '', '')
fate = {r['r19_gene_id']: r['fate'] for r in csv.DictReader(gzip.open(idmap, 'rt'), delimiter='\t')}
c = collections.Counter(); ex = collections.defaultdict(list)
for g, (rel, name, note) in created.items():
    fz = fate.get(g, 'NOT IN r1.9 id map')
    k = fz.split(' MtrunA17')[0] if fz.startswith('merged into') else fz
    c[(rel, k)] += 1; ex[(rel, k)].append(g + ('(' + name + ')' if name else ''))
for k, v in sorted(c.items()): print(k, v, ex[k][:6])
print('total created', len(created), collections.Counter(v[0] for v in created.values()))
print('--- invalid_both CDSs:')
for r in csv.DictReader(open(cdschk), delimiter='\t'):
    if r.get('status', '') == 'invalid_both' or 'invalid_both' in r.values():
        g = list(r.values())[0]; print(g, fate.get(g), 'curated r1.8/r1.9' if g in created else '')
