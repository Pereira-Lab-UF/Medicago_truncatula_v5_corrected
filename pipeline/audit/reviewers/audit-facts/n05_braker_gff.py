# Verify the 'defective BRAKER3 GFF3' claim directly on the figshare file, and look for an innocent explanation.
import sys, collections, re
gff, cdsfa, aafa = sys.argv[1:4]
ftype = collections.Counter(); src = collections.Counter()
mrna_parent = {}; cds = collections.defaultdict(list); exons = collections.defaultdict(list); mrna_span = {}
genes_feat = 0
for line in open(gff):
    if line.startswith('#') or not line.strip(): continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 9: continue
    ftype[f[2]] += 1; src[f[1]] += 1
    a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
    if f[2] == 'gene': genes_feat += 1
    if f[2] in ('mRNA', 'transcript'):
        mrna_parent[a['ID']] = a.get('Parent'); mrna_span[a['ID']] = (f[0], int(f[3]), int(f[4]), f[6])
    elif f[2] == 'CDS':
        cds[a['Parent']].append((int(f[3]), int(f[4])))
    elif f[2] == 'exon':
        exons[a['Parent']].append((int(f[3]), int(f[4])))
print('feature types', dict(ftype)); print('sources', dict(src)); print('gene features', genes_feat)
genes = collections.defaultdict(list)
for m, g in mrna_parent.items(): genes[g].append(m)
print('mRNAs', len(mrna_parent), 'genes (distinct Parent of mRNA)', len(genes))
def union_len(iv):
    iv = sorted(set(iv)); tot = 0; cs = ce = None
    for s, e in iv:
        if cs is None: cs, ce = s, e
        elif s <= ce + 1: ce = max(ce, e)
        else: tot += ce - cs + 1; cs, ce = s, e
    if cs is not None: tot += ce - cs + 1
    return tot
only_stop_tx = {m for m in mrna_parent if cds[m] and union_len(cds[m]) == 3}
nocds_tx = {m for m in mrna_parent if not cds[m]}
print('transcripts whose CDS union is exactly 3 bp', len(only_stop_tx), ' transcripts without CDS', len(nocds_tx))
g_all_bad = [g for g, ms in genes.items() if all(m in only_stop_tx or m in nocds_tx for m in ms)]
g_any_bad = [g for g, ms in genes.items() if any(m in only_stop_tx for m in ms)]
print('genes with ALL transcripts 3-bp/no CDS', len(g_all_bad), ' genes with >=1 such transcript', len(g_any_bad))
# duplicated 3-bp exon/CDS rows (stop codon emitted as an extra exon + CDS)
dup3 = sum(1 for m in mrna_parent if any(e - s + 1 == 3 for s, e in exons[m]))
print('transcripts with a 3-bp exon row', dup3)
# is the 3-bp CDS at the transcript end (= stop codon)?
end_ok = 0
for m in only_stop_tx:
    c, s, e, st = mrna_span[m]; (cs, ce) = sorted(set(cds[m]))[0]
    if (st == '-' and cs == s) or (st == '+' and ce == e): end_ok += 1
print('3-bp-only CDS located at the 3\' end of the mRNA (stop codon position):', end_ok, 'of', len(only_stop_tx))
# do the deposited CDS / protein FASTA files carry full-length sequences for these transcripts?
def read_fa(p):
    d = {}; n = None; b = []
    for l in open(p):
        if l.startswith('>'):
            if n: d[n] = ''.join(b)
            n = l[1:].split()[0]; b = []
        else: b.append(l.strip())
    if n: d[n] = ''.join(b)
    return d
cfa = read_fa(cdsfa); afa = read_fa(aafa)
print('CDS fasta records', len(cfa), 'example ids', list(cfa)[:3]); print('protein fasta records', len(afa), 'example ids', list(afa)[:3])
def lookup(d, m):
    for k in (m, m.replace('.t', '.T'), re.sub(r'\.t\d+$', '', m)):
        if k in d: return d[k]
    return None
L = [len(lookup(cfa, m)) for m in only_stop_tx if lookup(cfa, m) is not None]
A = [len(lookup(afa, m)) for m in only_stop_tx if lookup(afa, m) is not None]
import statistics
print('3-bp-CDS transcripts found in CDS fasta:', len(L), ' median CDS length there', statistics.median(L) if L else None, ' n<=3bp', sum(1 for x in L if x <= 3))
print('3-bp-CDS transcripts found in protein fasta:', len(A), ' median protein length', statistics.median(A) if A else None)
# compare deposited CDS length with the exon span: does the FASTA CDS = union of exons (no UTR in BRAKER)?
eq = sum(1 for m in only_stop_tx if lookup(cfa, m) is not None and len(lookup(cfa, m)) == union_len(exons[m]))
print('of these, CDS fasta length == exon union length:', eq)
ex = sorted(only_stop_tx)[:3]
for m in ex: print(m, mrna_span[m], 'cds rows', sorted(set(cds[m])), 'exons', sorted(set(exons[m]))[:6], 'fasta CDS len', len(lookup(cfa, m) or ''), 'aa', len(lookup(afa, m) or ''))
