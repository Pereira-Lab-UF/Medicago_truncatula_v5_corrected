# Does Mt4.0 (JCVI, A17) place the swapped arms like v5 or like v6? Uses mt4_gene_ids of v5 genes (Medtr<chr>g...).
# Also: count protein-coding genes in the swapped arms (report: 3,890) and INRAE's own correspondence table as a 2nd source.
import sys, re, collections, csv, gzip, glob, os
tab, corrdir = sys.argv[1:3]
rows = list(csv.DictReader(gzip.open(tab, 'rt'), delimiter='\t'))
J4, J8 = 46925617, 37031548
def seg(r):
    c, s, e = r['chr'], r['start'], r['end']
    if not s: return None
    s, e = int(float(s)), int(float(e))
    if c == 'MtrunA17Chr4': return 'Chr4 distal' if s >= J4 else 'Chr4 proximal'
    if c == 'MtrunA17Chr8': return 'Chr8 distal' if s >= J8 else 'Chr8 proximal'
    return None
cnt = collections.defaultdict(collections.Counter); pc = collections.Counter(); straddle = []
for r in rows:
    k = seg(r)
    if not k: continue
    s, e = int(float(r['start'])), int(float(r['end']))
    if (r['chr'] == 'MtrunA17Chr4' and s < J4 <= e) or (r['chr'] == 'MtrunA17Chr8' and s < J8 <= e): straddle.append(r['gene_id'])
    if r['biotype'] == 'protein_coding' and r.get('release', '') != 'r1.6_only': pc[k] += 1
    for m in re.findall(r'Medtr(\d|U)g', r['mt4_gene_ids'] or ''):
        cnt[k]['Medtr%sg' % m] += 1
print('biotype values', collections.Counter(r['biotype'] for r in rows).most_common(8)); print('release values', collections.Counter(r['release'] for r in rows).most_common(5))
for k in ['Chr4 proximal', 'Chr4 distal', 'Chr8 proximal', 'Chr8 distal']:
    print(k, 'protein-coding (table rows):', pc[k], ' Mt4.0 chromosome of mt4_gene_ids:', dict(cnt[k].most_common(5)))
print('protein-coding genes in the two distal arms:', pc['Chr4 distal'] + pc['Chr8 distal'])
print('genes straddling a junction:', straddle)
# second source: INRAE correspondence tables (v5 <-> Mt4.0)
for f in sorted(glob.glob(os.path.join(corrdir, '*'))):
    print('corr file:', os.path.basename(f))
