# Locate the chr4/chr8 arm junctions from both whole-genome alignments, and list N runs near them.
import sys, re
paf56, paf65, fa5, fa6 = sys.argv[1:5]
def blocks(paf, qwant, minlen=10000):
    out = []
    for l in open(paf):
        f = l.split('\t'); tags = {x[:2]: x[5:] for x in f[12:]}
        if tags.get('tp') != 'P' or int(f[11]) < 60: continue
        qn, off = f[0].rsplit(':', 1); off = int(off)
        if qn not in qwant: continue
        qs, qe = int(f[2]) + off, int(f[3]) + off
        if qe - qs < minlen: continue
        out.append((qn, qs, qe, f[4], f[5], int(f[7]), int(f[8]), float(tags.get('de', 'nan'))))
    return sorted(out)
def show(bl, qn, lo, hi):
    for b in bl:
        if b[0] == qn and b[2] >= lo and b[1] <= hi:
            print('   %s:%d-%d (%s) -> %s:%d-%d de=%.4f len=%d' % (b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7], b[2]-b[1]))
b56 = blocks(paf56, {'MtrunA17Chr4', 'MtrunA17Chr8'})
b65 = blocks(paf65, {'chr4', 'chr8'})
print('== v5 -> v6 (query v5) around v5 Chr4 46.5-47.5 Mb'); show(b56, 'MtrunA17Chr4', 46.5e6, 47.5e6)
print('== v5 -> v6 around v5 Chr8 36.6-37.5 Mb'); show(b56, 'MtrunA17Chr8', 36.6e6, 37.5e6)
print('== v6 -> v5 (query v6) around v6 chr4 51.8-52.8 Mb'); show(b65, 'chr4', 51.8e6, 52.8e6)
print('== v6 -> v5 around v6 chr8 43.9-44.9 Mb'); show(b65, 'chr8', 43.9e6, 44.9e6)
# target-chromosome switch along each query chromosome (ignore blocks < 50 kb to smooth paralog hits)
for nm, bl, q in [('v5->v6', b56, 'MtrunA17Chr4'), ('v5->v6', b56, 'MtrunA17Chr8'), ('v6->v5', b65, 'chr4'), ('v6->v5', b65, 'chr8')]:
    seq = [b for b in bl if b[0] == q and b[2]-b[1] >= 50000]
    sw = [(seq[i][2], seq[i+1][1], seq[i][4], seq[i+1][4]) for i in range(len(seq)-1) if seq[i][4] != seq[i+1][4]]
    print(nm, q, 'target switches (end of block, start of next, from, to):', [(a, b, c, d) for a, b, c, d in sw])
    # extent of the distal segment mapped to the other chromosome
    other = {'MtrunA17Chr4': 'chr8', 'MtrunA17Chr8': 'chr4', 'chr4': 'MtrunA17Chr8', 'chr8': 'MtrunA17Chr4'}[q]
    segs = [b for b in seq if b[4] == other]
    if segs: print('    query span aligned to', other, ': %d - %d (%.2f Mb), n blocks %d, sum %.2f Mb' % (min(b[1] for b in segs), max(b[2] for b in segs), (max(b[2] for b in segs)-min(b[1] for b in segs))/1e6, len(segs), sum(b[2]-b[1] for b in segs)/1e6))
def nruns(fa, want):
    seqs = {}; name = None; buf = []
    for l in open(fa):
        if l[0] == '>':
            if name in want: seqs[name] = ''.join(buf)
            name = l[1:].split()[0]; buf = []
        elif name in want: buf.append(l.strip())
    if name in want: seqs[name] = ''.join(buf)
    return {k: [(m.start(), m.end()) for m in re.finditer(r'[Nn]+', v)] for k, v in seqs.items()}, {k: len(v) for k, v in seqs.items()}
n5, L5 = nruns(fa5, {'MtrunA17Chr4', 'MtrunA17Chr8'}); n6, L6 = nruns(fa6, {'chr4', 'chr8'})
print('lengths', L5, L6)
for nm, runs, jun in [('v5 Chr4', n5['MtrunA17Chr4'], 46.93e6), ('v5 Chr8', n5['MtrunA17Chr8'], 37.03e6), ('v6 chr4', n6['chr4'], 52.28e6), ('v6 chr8', n6['chr8'], 44.35e6)]:
    near = [(s, e, e-s) for s, e in runs if abs(s - jun) < 2e6 or abs(e - jun) < 2e6]
    print(nm, 'all N runs:', len(runs), ' within 2 Mb of junction:', near)
print('v5 Chr4 N runs (all):', [(s, e-s) for s, e in n5['MtrunA17Chr4']]); print('v5 Chr8 N runs (all):', [(s, e-s) for s, e in n5['MtrunA17Chr8']])
