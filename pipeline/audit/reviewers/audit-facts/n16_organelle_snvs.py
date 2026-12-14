# Section 2.2 recomputed on the committed 845 organelle-like SNVs: organelle base at the site (v5 window aligned to
# v5 CP/MT with minimap2 asm20 --cs), v5/v6 agreement with it, mismatches/kb of the window to the organelle,
# v5-v6 SNVs/kb in the same window, and the G:C->A:T share of v5->v6 changes (vs non-organelle SNVs).
import sys, subprocess, re, collections, statistics, gzip, csv
diff, v5fa, mm2, tmp = sys.argv[1:5]
seqs = {}; name = None; buf = []
for l in open(v5fa):
    if l[0] == '>':
        if name: seqs[name] = ''.join(buf)
        name = l[1:].split()[0]; buf = []
    else: buf.append(l.strip())
seqs[name] = ''.join(buf)
rows = list(csv.DictReader(gzip.open(diff, 'rt'), delimiter='\t'))
snv = [r for r in rows if r['type'] == 'SNV']
org = [r for r in snv if r['organelle_like'] == 'True']
pos_by_chr = collections.defaultdict(list)
for r in snv: pos_by_chr[r['v5_seq']].append(int(r['v5_pos_1based']))
for k in pos_by_chr: pos_by_chr[k].sort()
with open(tmp + '/win.fa', 'w') as fo:
    for r in org:
        c, p = r['v5_seq'], int(r['v5_pos_1based']) - 1
        w0 = max(0, p - 500); fo.write('>%s:%d:%d\n%s\n' % (c, p, p - w0, seqs[c][w0:p + 501]))
with open(tmp + '/org.fa', 'w') as fo:
    for o in ('MtrunA17CP', 'MtrunA17MT'): fo.write('>%s\n%s\n' % (o, seqs[o]))
paf = subprocess.run([mm2, '-cx', 'asm20', '--cs', '-t', '1', '--secondary=no', tmp + '/org.fa', tmp + '/win.fa'], capture_output=True, text=True, check=True).stdout
tok = re.compile(r'(:[0-9]+|\*[a-z][a-z]|[+\-][a-z]+)')
best = {}
for l in paf.splitlines():
    f = l.split('\t'); qn = f[0]; qs, qe = int(f[2]), int(f[3]); off = int(qn.rsplit(':', 1)[1])
    if not (qs <= off < qe): continue
    alen, match = int(f[10]), int(f[9])
    if alen < 500 or match / alen < 0.90: continue
    if qn in best and best[qn][0] >= alen: continue
    cs = [x for x in f[12:] if x.startswith('cs:Z:')][0][5:]
    strand, ts = f[4], int(f[7]); te = int(f[8])
    # walk the cs string along the query (cs is on the target + strand; for '-' alignments the query is reverse-complemented)
    qlen = int(f[1]); q = qs if strand == '+' else qe; t = ts; obase = None; mm = 0
    target_q = off
    for m in tok.findall(cs):
        op, v = m[0], m[1:]
        if op == ':':
            n = int(v)
            if strand == '+':
                if q <= target_q < q + n: obase = seqs[f[5]][t + (target_q - q)]
                q += n
            else:
                if q - n <= target_q < q: obase = seqs[f[5]][t + (q - 1 - target_q)]
                q -= n
            t += n
        elif op == '*':
            mm += 1
            here = (q == target_q) if strand == '+' else (q - 1 == target_q)
            if here: obase = v[0]
            q = q + 1 if strand == '+' else q - 1; t += 1
        elif op == '+':  # insertion in query relative to target
            q = q + len(v) if strand == '+' else q - len(v)
        elif op == '-':
            t += len(v)
    if obase is None: continue
    comp = {'a': 't', 'c': 'g', 'g': 'c', 't': 'a'}
    ob = obase.lower() if strand == '+' else comp.get(obase.lower(), 'n')
    best[qn] = (alen, ob.upper(), mm / alen * 1000)
agree = collections.Counter(); mmk = []; difk = []
for r in org:
    c, p = r['v5_seq'], int(r['v5_pos_1based']) - 1
    qn = '%s:%d:%d' % (c, p, p - max(0, p - 500))
    if qn not in best: agree['unresolved'] += 1; continue
    _, ob, mpk = best[qn]; v5b, v6b = r['v5_bases'].upper(), r['v6_bases_v5_strand'].upper()
    agree['v5=org' if v5b == ob else 'v6=org' if v6b == ob else 'neither'] += 1
    mmk.append(mpk)
    lst = pos_by_chr[c]; import bisect
    n = bisect.bisect_right(lst, p + 1 + 500) - bisect.bisect_left(lst, p + 1 - 500)
    difk.append(n / 1.001)
print('organelle-like SNVs', len(org), ' resolvable', sum(v for k, v in agree.items() if k != 'unresolved'), dict(agree))
print('median v5-window mismatches/kb to organelle %.2f ; identical windows %.1f%%' % (statistics.median(mmk), 100 * sum(1 for x in mmk if x == 0) / len(mmk)))
print('median v5-v6 SNVs/kb in the same windows %.1f' % statistics.median(difk))
def gc2at(rs):
    n = sum(1 for r in rs if (r['v5_bases'].upper(), r['v6_bases_v5_strand'].upper()) in (('C', 'T'), ('G', 'A')))
    return n, len(rs), 100 * n / len(rs)
print('G:C->A:T share (v5->v6): organelle-like %d/%d = %.1f%% ; other SNVs %d/%d = %.1f%%' % (gc2at(org) + gc2at([r for r in snv if r['organelle_like'] != 'True'])))
