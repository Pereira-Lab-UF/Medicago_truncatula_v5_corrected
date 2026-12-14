# INRAE correspondence table v5 genes -> R108 Hi-C (Kaur et al. 2021) genes: which R108 scaffold holds each v5 arm?
import sys, csv, gzip, collections, re
tab, corr = sys.argv[1:3]
pos = {}
for r in csv.DictReader(gzip.open(tab, 'rt'), delimiter='\t'):
    if r['start']: pos[r['gene_id']] = (r['chr'], int(float(r['start'])))
J4, J8 = 46925617, 37031548
def seg(g):
    c, s = pos.get(g, (None, None))
    if c == 'MtrunA17Chr4': return 'v5 Chr4 distal' if s >= J4 else 'v5 Chr4 proximal'
    if c == 'MtrunA17Chr8': return 'v5 Chr8 distal' if s >= J8 else 'v5 Chr8 proximal'
best = {}
for l in open(corr):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    if len(f) < 14: continue
    m = re.search(r'identity=([\d.]+)/', f[13]); idt = float(m.group(1)) if m else 0
    qc = re.search(r'qcov=(\d+)%', f[13]); q = int(qc.group(1)) if qc else 0
    sc = re.search(r'HiC_scaffold_(\d+)', f[6])
    if not sc: continue
    k = (q, idt)
    if f[0] not in best or k > best[f[0]][0]: best[f[0]] = (k, int(sc.group(1)))
c = collections.defaultdict(collections.Counter)
for g, (_, s) in best.items():
    k = seg(g)
    if k: c[k]['R108 HiC_scaffold_%d' % s] += 1
for k in ['v5 Chr4 proximal', 'v5 Chr4 distal', 'v5 Chr8 proximal', 'v5 Chr8 distal']:
    print(k, dict(c[k].most_common(4)))
