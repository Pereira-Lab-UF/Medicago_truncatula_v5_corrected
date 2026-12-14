#!/usr/bin/env python3
"""Genome-wide error spectrum in confident 1:1 blocks (v6 chunk -> v5, mapq 60, de < 0.001, primary).
Writes strict_events.tsv (events annotated with homopolymer/STR context, excluded if v5 target depth >= 2)
and prints the stats. One v5 chromosome in memory at a time."""
import os, sys, re, collections
import pandas as pd
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
from fa import Fai
S = '/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad'
v5 = Fai(S + '/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta')
al = pd.read_csv(D + '/alns.tsv', sep='\t')
st = al[(al.mapq == 60) & (al.de < 0.001)].copy()
ev = pd.read_csv(D + '/events.tsv', sep='\t', keep_default_na=False)
ev = ev[ev.aid.isin(set(st.aid))].copy()
print(f"strict alignments {len(st)} of {len(al)} primary; v5 bp spanned {int((st.te-st.ts).sum())}; v6 bp {int((st.qe-st.qs).sum())}; alignment columns {int(st.alen.sum())}")

# target depth among strict blocks
def merge_depth(iv):
    evs = sorted([(s, 1) for s, e in iv] + [(e, -1) for s, e in iv])
    d = 0; last = None; cov1 = cov2 = 0; dup = []
    for p, x in evs:
        if last is not None and p > last:
            if d >= 1: cov1 += p - last
            if d >= 2: cov2 += p - last; dup.append((last, p))
        d += x; last = p
    return cov1, cov2, dup
dupiv = {}; C1 = C2 = 0
for t, g in st.groupby('tname'):
    c1, c2, dup = merge_depth(list(zip(g.ts, g.te)))
    C1 += c1; C2 += c2; dupiv[t] = dup
print(f"v5 bp covered by strict blocks {C1}; covered >=2x {C2}")
def in_dup(t, p):
    for s, e in dupiv.get(t, []):
        if s <= p < e: return True
    return False
ev['dup'] = [in_dup(t, p) for t, p in zip(ev.tname, ev.tpos)]
print('events in >=2x target regions (excluded):', int(ev.dup.sum()))
ev = ev[~ev.dup].copy()
MB = (C1 - C2) / 1e6

# context per event
def run_at(seq, p, b):
    """length of run of base b touching slot p (between seq[p-1] and seq[p])"""
    l = 0
    while p - 1 - l >= 0 and seq[p - 1 - l] == b: l += 1
    r = 0
    while p + r < len(seq) and seq[p + r] == b: r += 1
    return l + r
def period(s):
    for k in range(1, len(s) + 1):
        if len(s) % k == 0 and s[:k] * (len(s) // k) == s: return s[:k]
def str_copies(seq, p, unit, maxc=200):
    """copies of unit (any rotation-consistent placement) in v5 immediately around slot p: count to the right
    from p and to the left ending at p (exact unit tiling)"""
    k = len(unit); n = 0; i = p
    # slide: find the best phase such that the tract spanning p is a tandem of a rotation of unit
    best = 0
    for ph in range(k):
        u = (unit[ph:] + unit[:ph])
        r = 0; i = p
        while seq[i:i + k] == u and r < maxc: r += 1; i += k
        l = 0; i = p
        while i - k >= 0 and seq[i - k:i] == u and l < maxc: l += 1; i -= k
        best = max(best, r + l)
    return best
hp = []; strc = []; units = []; ctx = []
chrom_cache = {}
for t, g in ev.groupby('tname'):
    seq = v5.chrom(t)
    for idx, r in g.iterrows():
        p = r.tpos
        if r.type != 'SNV' and r.len >= 50:
            units.append(''); hp.append(0); strc.append(0); ctx.append(idx); continue
        if r.type == 'INS':
            s = r.qseq
            u = period(s)
            units.append(u)
            hp.append(run_at(seq, p, s[0]) if len(u) == 1 else 0)
            strc.append(str_copies(seq, p, u))
        elif r.type == 'DEL':
            s = r.tseq; u = period(s); units.append(u)
            # run of the deleted base(s) in v5 (including deleted bases): slot at p, then count
            if len(u) == 1:
                hp.append(run_at(seq, p, s[0]))   # run touching slot p (includes deleted bases, which start at p)
            else:
                hp.append(0)
            strc.append(str_copies(seq, p, u))
        else:
            units.append('')
            # SNV: max homopolymer run length adjacent (either side) in v5, excluding the base itself
            hp.append(max(run_at(seq, p, seq[p - 1]) if p > 0 else 0, run_at(seq, p + 1, seq[p + 1]) if p + 1 < len(seq) else 0))
            strc.append(0)
        ctx.append(idx)
    del seq
ev['hp'] = pd.Series(hp, index=ctx); ev['str_copies'] = pd.Series(strc, index=ctx); ev['unit'] = pd.Series(units, index=ctx, dtype=object)
ev['hp'] = ev.hp.astype(int); ev['str_copies'] = ev.str_copies.astype(int)
ev.to_csv(D + '/strict_events.tsv', sep='\t', index=False)

n = ev.type.value_counts().to_dict()
print(f"\nMb assessed (strict, depth 1): {MB:.2f}")
for k in ['SNV', 'INS', 'DEL']:
    print(f"{k}: {n.get(k,0)}  per Mb {n.get(k,0)/MB:.2f}")
indel = ev[ev.type != 'SNV']
print(f"indels total {len(indel)} per Mb {len(indel)/MB:.2f}; ins:del ratio {n['INS']/n['DEL']:.1f}")
bins = [0, 1, 2, 3, 10, 49, 999, 10**9]; labels = ['1', '2', '3', '4-10', '11-49', '50-999', '>=1000']
indel = indel.assign(sz=pd.cut(indel.len, bins, labels=labels))
print('\nsize spectrum (count):'); print(pd.crosstab(indel.sz, indel.type))
print('bp inserted in v6 (INS) %d, bp deleted (DEL) %d' % (indel[indel.type=='INS'].len.sum(), indel[indel.type=='DEL'].len.sum()))
print('fraction of indels not multiple of 3: %.3f' % ((indel.len % 3 != 0).mean()))

for typ in ['INS', 'DEL']:
    one = ev[(ev.type == typ) & (ev.len == 1)]
    print(f"\n1-bp {typ} (n={len(one)}): v5 homopolymer run of the same base touching the slot:")
    vc = one.hp.clip(upper=12).value_counts().sort_index()
    print(' '.join(f"{k}:{v}" for k, v in vc.items()))
    thr = 4 if typ == 'INS' else 5  # for DEL the run includes the deleted base, so v5 run>=5 <=> v6 run>=4
    print(f"  fraction with v5 run >=4: {(one.hp >= 4).mean():.3f}; >=1 (extends a run): {(one.hp >= 1).mean():.3f}; >=6: {(one.hp>=6).mean():.3f}")
    print('  inserted/deleted base:', one.qseq.value_counts().to_dict() if typ == 'INS' else one.tseq.value_counts().to_dict())
multi = ev[(ev.type != 'SNV') & (ev.len >= 2) & (ev.len < 50)]
print('\n2-49 bp indels: fraction duplicating an adjacent tandem repeat unit (str_copies>=1): %.3f; >=3 copies: %.3f' % ((multi.str_copies >= 1).mean(), (multi.str_copies >= 3).mean()))
print('  top units:', multi.unit.value_counts().head(10).to_dict())

# SNV spectrum (collapse strand: report as v5>v6 with pyrimidine reference)
comp = str.maketrans('ACGT', 'TGCA')
snv = ev[ev.type == 'SNV']
def cls(a, b):
    if a in 'GA': a, b = a.translate(comp), b.translate(comp)
    return f"{a}>{b}"
sp = collections.Counter(cls(a, b) for a, b in zip(snv.tseq, snv.qseq))
ts = sp['C>T'] + sp['T>C']; tv = sum(sp.values()) - ts
print('\nSNV spectrum v5>v6 (strand-collapsed):', dict(sp), f'Ts/Tv {ts/tv:.2f}')
print('SNVs with v5 base N:', int((snv.tseq == 'N').sum()))
print('SNVs adjacent to homopolymer >=4 in v5: %.3f' % ((snv.hp >= 4).mean()))
# clustering: SNVs with another event within 10 bp
evs = ev.sort_values(['tname', 'tpos'])
gap = evs.groupby('tname').tpos.diff()
gapn = -evs.groupby('tname').tpos.diff(-1)
near = ((gap <= 10) | (gapn <= 10))
print('SNVs with another event within 10 bp: %.3f' % near[evs.type == 'SNV'].mean())
print('1-bp INS with another event within 10 bp: %.3f' % near[(evs.type == 'INS') & (evs.len == 1)].mean())
# distribution over 1-Mb v5 windows (per chromosome)
evs['win'] = evs.tname + ':' + (evs.tpos // 1_000_000).astype(str)
w = evs[(evs.type != 'SNV') & (evs.len == 1)].groupby('win').size()
print('\n1-bp indels per 1-Mb v5 window: median %.0f, 90th pct %.0f, max %d (%s)' % (w.median(), w.quantile(.9), w.max(), w.idxmax()))
w2 = evs[evs.type == 'SNV'].groupby('win').size()
print('SNVs per 1-Mb window: median %.0f, 90th pct %.0f, max %d (%s)' % (w2.median(), w2.quantile(.9), w2.max(), w2.idxmax()))
print('top SNV windows:', w2.sort_values(ascending=False).head(8).to_dict())
pc = evs.groupby(['tname', 'type']).size().unstack(fill_value=0)
print(pc)
