#!/usr/bin/env python3
"""Parse v6_to_v5.paf (query = v6 1-Mb chunks '<seq>:<off0>', target = v5) and write every SNV/indel.
Outputs (in this directory):
  alns.tsv   : one row per primary alignment: aid, qname, qs, qe (genome coords), strand, tname, ts, te, mapq, de, alen, nm
  events.tsv : aid, type (SNV/INS/DEL), tname, tpos (0-based; INS = slot before target base tpos), len,
               tseq (v5 bases, target + strand; '' for INS), qseq (v6 bases on target + strand; '' for DEL),
               qname, qpos (0-based genome start of the v6 bases on v6 + strand; for DEL = v6 slot), strand
cs bases are interpreted as target-forward-strand; verified separately in 02_verify.py.
"""
import re, sys, os
D = os.path.dirname(os.path.abspath(__file__))
PAF = sys.argv[1]
fa = open(os.path.join(D, 'alns.tsv'), 'w')
fe = open(os.path.join(D, 'events.tsv'), 'w')
fa.write('aid\tqname\tqs\tqe\tstrand\ttname\tts\tte\tmapq\tde\talen\tnm\n')
fe.write('aid\ttype\ttname\ttpos\tlen\ttseq\tqseq\tqname\tqpos\tstrand\n')
tok = re.compile(r'(:[0-9]+|\*[a-z][a-z]|[+\-][a-z]+|~[a-z]{2}[0-9]+[a-z]{2})')
aid = 0
for line in open(PAF):
    f = line.rstrip('\n').split('\t')
    tags = {x[:2]: x[5:] for x in f[12:]}
    if tags.get('tp') != 'P':
        continue
    qn, off = f[0].rsplit(':', 1); off = int(off)
    qs, qe = int(f[2]) + off, int(f[3]) + off
    strand, tn, ts, te = f[4], f[5], int(f[7]), int(f[8])
    mapq, de = int(f[11]), float(tags.get('de', 'nan'))
    fa.write(f"{aid}\t{qn}\t{qs}\t{qe}\t{strand}\t{tn}\t{ts}\t{te}\t{mapq}\t{de}\t{f[10]}\t{tags.get('NM','')}\n")
    t = ts
    q = qs if strand == '+' else qe   # for '-', q is the exclusive upper end, walking down
    for m in tok.findall(tags['cs']):
        op, v = m[0], m[1:]
        if op == ':':
            n = int(v); t += n; q = q + n if strand == '+' else q - n
        elif op == '*':
            qp = q if strand == '+' else q - 1
            fe.write(f"{aid}\tSNV\t{tn}\t{t}\t1\t{v[0].upper()}\t{v[1].upper()}\t{qn}\t{qp}\t{strand}\n")
            t += 1; q = q + 1 if strand == '+' else q - 1
        elif op == '+':
            n = len(v); qp = q if strand == '+' else q - n
            fe.write(f"{aid}\tINS\t{tn}\t{t}\t{n}\t\t{v.upper()}\t{qn}\t{qp}\t{strand}\n")
            q = q + n if strand == '+' else q - n
        elif op == '-':
            n = len(v)
            fe.write(f"{aid}\tDEL\t{tn}\t{t}\t{n}\t{v.upper()}\t\t{qn}\t{q}\t{strand}\n")
            t += n
        else:
            raise SystemExit('unexpected cs op ' + m)
    if t != te or q != (qe if strand == '+' else qs):
        print('coordinate walk mismatch', aid, t, te, q, qs, qe, strand, file=sys.stderr)
    aid += 1
print('alignments', aid)
