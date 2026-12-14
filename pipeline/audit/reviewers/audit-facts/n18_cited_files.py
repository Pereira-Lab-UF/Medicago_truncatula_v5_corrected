# Every backticked path cited in the report: present in the repository and/or the v5c bundle?
import sys, re, os
rep, R, B = sys.argv[1:4]
txt = open(rep).read()
paths = sorted({p for p in re.findall(r'`([^`\s]+)`', txt) if ('/' in p or re.search(r'\.(tsv|gz|vcf|bed|md|py|sh|gff3|fa|fasta|xlsx)$', p))})
for p in paths:
    if p.startswith(('MtrunA17', 'chr', 'mt4_', 'gene_class', 'Evidence=', 'SLOTR', '-')) and '/' not in p: continue
    cands = []
    for root, lab in [(R, 'repo'), (os.path.join(R, 'results/v5c'), 'repo:results/v5c'), (B, 'bundle')]:
        for q in [p, p + '.gz', p[:-3] if p.endswith('.gz') else p]:
            if os.path.exists(os.path.join(root, q)): cands.append('%s/%s' % (lab, q)); break
    print('%-62s %s' % (p, ', '.join(cands) if cands else 'NOT FOUND'))
