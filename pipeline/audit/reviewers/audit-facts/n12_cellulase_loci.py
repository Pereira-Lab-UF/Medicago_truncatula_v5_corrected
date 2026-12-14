# What did v5c do at the three loci INRAE fused by hand in June 2026?
import sys, csv, gzip
tab, idmap, gt = sys.argv[1:4]
loci = [('MtrunA17Chr3', 51978141, 51980925, 'MtrunA17_Chr3g0136375', 483), ('MtrunA17Chr4', 13538298, 13543237, 'MtrunA17_Chr4g0018345', 486), ('MtrunA17Chr5', 2575745, 2579466, 'MtrunA17_Chr5g0397175', 502)]
v5 = [r for r in csv.DictReader(gzip.open(tab, 'rt'), delimiter='\t') if r['start']]
fate = {r['r19_gene_id']: (r['v5c_gene_id'], r['fate']) for r in csv.DictReader(gzip.open(idmap, 'rt'), delimiter='\t')}
G = list(csv.DictReader(gzip.open(gt, 'rt'), delimiter='\t'))
print('v5c gene table columns:', list(G[0].keys())[:40])
gi = {r.get('gene_id'): r for r in G}
for c, s, e, inrae, aa in loci:
    print('\n== INRAE 2026 fusion', inrae, '%s:%d-%d' % (c, s, e), aa, 'aa')
    for r in v5:
        if r['chr'] == c and int(float(r['end'])) >= s and int(float(r['start'])) <= e:
            v = fate.get(r['gene_id'])
            print('  r1.9', r['gene_id'], r['start'], r['end'], r['strand'], r['biotype'], r['protein_length'], '|', r['corrected_description'][:60], '| v5c:', v)
            if v and v[0] in gi:
                g = gi[v[0]]
                print('     v5c gene', v[0], {k: g.get(k) for k in ['gene_class', 'gene_source', 'change', 'protein_length', 'start', 'end', 'merged_from', 'v6_gene_ids'] if k in g})
