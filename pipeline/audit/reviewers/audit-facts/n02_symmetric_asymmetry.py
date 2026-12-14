# Re-classify indels by the context of the SAME allele for insertions and deletions.
# In C1_events.py, hp/str_copies are measured on v5: for a deletion in v6 the deleted base/unit is in v5 and is counted;
# for an insertion in v6 it is not. Here: longer-allele context (= v5 for DEL, v5 + inserted copies for INS) and
# shorter-allele context (= v5 for INS, v5 minus deleted copies for DEL).
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep='\t', dtype={'v5_bases':str,'v6_bases_v5_strand':str}, keep_default_na=False)
d = d[d.type.isin(['INS','DEL'])].copy()
def period(s):
    for k in range(1, len(s)+1):
        if len(s) % k == 0 and s[:k]*(len(s)//k) == s: return s[:k]
seqcol = d.apply(lambda r: r.v6_bases_v5_strand if r.type=='INS' else r.v5_bases, axis=1)
d['m'] = [len(s)//len(period(s)) for s in seqcol]
def cls(n, hp, cp):
    if n >= 50: return 'indel >= 50 bp'
    if n == 1: return '1 bp, hp >= 4' if hp >= 4 else '1 bp, hp 2-3' if hp >= 2 else '1 bp, non-repetitive (run 1)'
    return '2-49 bp, >= 3 copies' if cp >= 3 else '2-49 bp, single copy' if cp <= 1 else '2-49 bp, 2 copies'
def tab(name, f):
    d['c'] = [f(r) for r in d.itertuples()]
    t = pd.crosstab(d.c, d.type)[['INS','DEL']]
    t['ratio'] = (t.INS / t.DEL).round(1)
    print('\n==', name); print(t.to_string())
# report definition (v5 context for both)
tab('as in report (v5 context for both alleles: hp/str_copies as committed)',
    lambda r: ('1 bp, hp >= 4' if r.homopolymer_run>=4 else '1 bp, hp 2-3' if r.homopolymer_run>=2 else '1 bp, non-rep') if r.len==1 and r.len<50
              else ('indel >= 50 bp' if r.len>=50 else ('2-49 TR>=3' if r.tandem_copies>=3 else '2-49 nonrep (cp==0)' if r.tandem_copies==0 else '2-49 1-2 copies')))
# longer allele: run/copies including the indel unit for both
tab('LONGER allele context (INS: v5 + inserted; DEL: v5 as is)',
    lambda r: cls(r.len, r.homopolymer_run + (1 if r.type=='INS' else 0), r.tandem_copies + (r.m if r.type=='INS' else 0)))
# shorter allele: run/copies excluding the indel unit for both
tab('SHORTER allele context (INS: v5 as is; DEL: v5 minus deleted)',
    lambda r: cls(r.len, r.homopolymer_run - (1 if r.type=='DEL' else 0), r.tandem_copies - (r.m if r.type=='DEL' else 0)))
# the 'non-repetitive' 2-49 class under the shorter-allele definition: INS cp==0 vs DEL cp-m==0
x = d[(d.len>=2)&(d.len<50)]
print('\n2-49 bp, no other copy in the shorter allele: INS', ((x.type=='INS')&(x.tandem_copies==0)).sum(),
      ' DEL', ((x.type=='DEL')&(x.tandem_copies-x.m==0)).sum())
print('2-49 bp DEL tandem_copies==0 (impossible by construction?):', ((x.type=='DEL')&(x.tandem_copies==0)).sum(), ' min DEL cp', x[x.type=='DEL'].tandem_copies.min())
print('1-bp DEL hp==0:', ((d.type=='DEL')&(d.len==1)&(d.homopolymer_run==0)).sum(), ' min 1bp DEL hp', d[(d.type=='DEL')&(d.len==1)].homopolymer_run.min())
