# Coordinate-convention check on the committed differences table: v6 base(s) at v6_pos equal the recorded v6 allele
# (reverse-complemented when v6_strand is '-'); v5 base(s) at v5_pos equal the recorded v5 allele.
import sys, csv, gzip, collections
diff, v5fa, v6fa = sys.argv[1:4]
rows = list(csv.DictReader(gzip.open(diff, 'rt'), delimiter='\t'))
comp = str.maketrans('ACGTacgtN', 'TGCAtgcaN')
rc = lambda s: s.translate(comp)[::-1]
def stream(fa, want):
    name = None; buf = []
    for l in open(fa):
        if l[0] == '>':
            if name in want: yield name, ''.join(buf).upper()
            name = l[1:].split()[0]; buf = []
        elif name in want: buf.append(l.strip())
    if name in want: yield name, ''.join(buf).upper()
by6 = collections.defaultdict(list); by5 = collections.defaultdict(list)
for r in rows:
    if r['v6_seq']: by6[r['v6_seq']].append(r)
    by5[r['v5_seq']].append(r)
res = collections.Counter()
for name, seq in stream(v6fa, set(by6)):
    for r in by6[name]:
        p = int(r['v6_pos_1based']) - 1; t = r['type']
        if t == 'SNV' or t == 'INS':
            allele = r['v6_bases_v5_strand']; n = len(allele)
            got = seq[p:p + n]; exp = allele if r['v6_strand'] == '+' else rc(allele)
            res[(t, 'v6 match' if got == exp else 'v6 MISMATCH')] += 1
for name, seq in stream(v5fa, set(by5)):
    for r in by5[name]:
        if r['type'] in ('SNV', 'DEL'):
            p = int(r['v5_pos_1based']) - 1; a = r['v5_bases']
            res[(r['type'], 'v5 match' if seq[p:p + len(a)] == a else 'v5 MISMATCH')] += 1
for k, v in sorted(res.items()): print(k, v)
