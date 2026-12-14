# Independent check: NCBI Gnomon (RefSeq RS_2025_04, same v5 assembly) marks proteins whose CDS needed "inserted N bases"
# (genome lacks bases) or "deleted N bases" (genome has extra bases). Do the project's applied insertions (v5 lacks bases)
# fall in Gnomon "inserted" CDS more often than in "deleted"/unmodified CDS? Do kept v6-deletions match "deleted" CDS?
import sys, gzip, csv, collections, bisect, re, urllib.parse
gff, rep, diff = sys.argv[1:4]
acc2name = {}
for l in open(rep):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    if len(f) > 6: acc2name[f[6]] = f[0]
cds = collections.defaultdict(list); note = {}
for l in gzip.open(gff, 'rt'):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    if len(f) < 9 or f[2] != 'CDS': continue
    a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
    pid = a.get('protein_id') or a.get('ID'); chrom = acc2name.get(f[0], f[0])
    cds[pid].append((chrom, int(f[3]), int(f[4])))
    n = urllib.parse.unquote(a.get('Note', ''))
    if 'modified relative to this genomic sequence' in n: note[pid] = n
def cat(pid):
    n = note.get(pid, '')
    ins, dele = 'inserted' in n, 'deleted' in n
    return 'inserted only' if ins and not dele else 'deleted only' if dele and not ins else 'both' if ins and dele else ('stop substitution only' if n else 'unmodified')
ev = collections.defaultdict(lambda: collections.defaultdict(list))
for r in csv.DictReader(gzip.open(diff, 'rt'), delimiter='\t'):
    key = ('applied INS' if (r['type'] == 'INS' and r['decision'] == 'corrected') else
           'v6 DEL (kept)' if r['type'] == 'DEL' else 'SNV' if r['type'] == 'SNV' else 'INS kept')
    ev[key][r['v5_seq']].append(int(r['v5_pos_1based']))
for k in ev:
    for c in ev[k]: ev[k][c].sort()
def hit(pid, key):
    for c, s, e in cds[pid]:
        L = ev[key].get(c, [])
        if bisect.bisect_right(L, e) - bisect.bisect_left(L, s) > 0: return True
    return False
tab = collections.defaultdict(collections.Counter)
for pid in cds:
    if not cds[pid][0][0].startswith('MtrunA17Chr'): continue
    c = cat(pid)
    tab[c]['n'] += 1
    for key in ['applied INS', 'v6 DEL (kept)', 'SNV']:
        if hit(pid, key): tab[c][key] += 1
print('%-24s %8s %22s %22s %16s' % ('RefSeq protein class', 'n', 'with applied v5c INS', 'with v6 DEL (kept)', 'with SNV'))
for c in ['inserted only', 'deleted only', 'both', 'stop substitution only', 'unmodified']:
    t = tab[c]
    if t['n']: print('%-24s %8d %13d (%5.1f%%) %13d (%5.1f%%) %8d (%4.1f%%)' % (c, t['n'], t['applied INS'], 100*t['applied INS']/t['n'], t['v6 DEL (kept)'], 100*t['v6 DEL (kept)']/t['n'], t['SNV'], 100*t['SNV']/t['n']))
