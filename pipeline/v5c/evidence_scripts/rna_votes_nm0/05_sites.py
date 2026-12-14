#!/usr/bin/env python3
"""Build paired v5/v6 windows (±200 bp) around every strict-block difference that lies in a v5 protein-coding exon
(CDS or UTR), for RNA-seq adjudication. v6 window = v5 window with all strict events of the same alignment applied
(checked against the real v6 sequence). Writes sites.tsv and sites.fa."""
import os, sys, re, bisect
import pandas as pd
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
from fa import Fai, rc
S = '/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad'
v5 = Fai(S + '/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta'); v6 = Fai(S + '/src/t2t/A17_T2T.v6.0.fa')
W = 200
ex = {}; cds = {}
for l in open(D + '/v5_pc.gtf'):
    f = l.split('\t')
    if f[2] in ('exon', 'CDS'):
        gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        (ex if f[2] == 'exon' else cds).setdefault(f[0], []).append((int(f[3]) - 1, int(f[4]), gid))
for d in (ex, cds):
    for k in d: d[k].sort()
def hit(d, t, p):
    iv = d.get(t, []); i = bisect.bisect_right(iv, (p, 10**12)) - 1; out = None
    j = i
    while j >= 0 and j > i - 50:
        s, e, g = iv[j]
        if s <= p <= e: return g
        j -= 1
    return None
ev = pd.read_csv(D + '/strict_events.tsv', sep='\t', keep_default_na=False)
ev = ev[~ev.tname.isin(['MtrunA17MT', 'MtrunA17CP']) & (ev.len < 50)].sort_values(['aid', 'tpos'])
ev['exon_gene'] = [hit(ex, t, p) for t, p in zip(ev.tname, ev.tpos)]
ev['cds_gene'] = [hit(cds, t, p) for t, p in zip(ev.tname, ev.tpos)]
sel = ev[ev.exon_gene.notna()]
al = pd.read_csv(D + '/alns.tsv', sep='\t').set_index('aid')
byaid = {a: g for a, g in ev.groupby('aid')}
out = []; fo = open(D + '/sites.fa', 'w'); bad = 0
for i, r in enumerate(sel.itertuples()):
    a = al.loc[r.aid]
    s0, e0 = r.tpos - W, r.tpos + (r.len if r.type == 'DEL' else 0) + W
    if s0 < a.ts or e0 > a.te: continue
    w5 = v5.fetch(r.tname, s0, e0)
    g = byaid[r.aid]; g = g[(g.tpos >= s0) & (g.tpos + g.len * (g.type != 'INS') <= e0)]
    # skip windows whose edge cuts an event
    lst = list(w5)
    for e in g.sort_values('tpos', ascending=False).itertuples():
        o = e.tpos - s0
        if e.type == 'SNV': lst[o] = e.qseq
        elif e.type == 'DEL': lst[o:o + e.len] = [''] * e.len
        else: lst.insert(o, e.qseq)
    w6 = ''.join(lst)
    # verify against v6
    first = g.iloc[0]
    # v6 coordinates of window: walk from this event's qpos
    if a.strand == '+':
        shift_before = sum((e.len if e.type == 'INS' else -e.len if e.type == 'DEL' else 0) for e in g.itertuples() if e.tpos < r.tpos)
        q0 = r.qpos - (r.tpos - s0) - shift_before
        real = v6.fetch(a.qname, q0, q0 + len(w6))
    else:
        shift_after = sum((e.len if e.type == 'INS' else -e.len if e.type == 'DEL' else 0) for e in g.itertuples() if e.tpos > r.tpos)
        evlen = r.len if r.type == 'INS' else (1 if r.type == 'SNV' else 0)
        q1 = r.qpos + evlen + (e0 - (r.tpos + (r.len if r.type != 'INS' else 0))) + shift_after
        real = rc(v6.fetch(a.qname, q1 - len(w6), q1))
    if real != w6: bad += 1; continue
    sid = f"s{i}"
    fo.write(f">{sid}_v5\n{w5}\n>{sid}_v6\n{w6}\n")
    out.append(dict(site=sid, tname=r.tname, tpos=r.tpos, type=r.type, len=r.len, tseq=r.tseq, qseq=r.qseq[:30], hp=r.hp,
                    exon_gene=r.exon_gene, cds_gene=r.cds_gene, n_events_in_window=len(g)))
pd.DataFrame(out).to_csv(D + '/sites.tsv', sep='\t', index=False)
print('exonic events', len(sel), 'sites written', len(out), 'v6 mismatch (skipped)', bad, 'in CDS', sum(1 for o in out if o['cds_gene']))
