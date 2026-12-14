# Verify the example coordinates/sequences of report section 2.1 (samtools faidx equivalent via .fai offsets).
import sys
def faidx(fa, region):
    name, rng = region.rsplit(':', 1); s, e = map(int, rng.replace(',', '').split('-'))
    for l in open(fa + '.fai'):
        f = l.split('\t')
        if f[0] == name:
            ln, off, lb, lB = int(f[1]), int(f[2]), int(f[3]), int(f[4]); break
    out = []
    with open(fa, 'rb') as fh:
        for p in range(s - 1, e):
            fh.seek(off + (p // lb) * lB + p % lb); out.append(fh.read(1).decode())
    return ''.join(out)
v5, v6 = sys.argv[1:3]
claims = [
 ('Expansin-A11 v5', v5, 'MtrunA17Chr1:8442432-8442462', 'CCTTCCGCATCACTACCCCATAAAAAGTTGC'),
 ('Expansin-A11 v6', v6, 'chr1:8441753-8441784', '...CTACCCCCATAA...'),
 ('NUP214 v5', v5, 'MtrunA17Chr1:33498198-33498228', 'TTGAATCTCTGATTTGGGGATTCCAATGTTG'),
 ('NUP214 v6', v6, 'chr1:41449918-41449949', '...ATTTGGGGGATTC...'),
 ('MtARF1 v5', v5, 'MtrunA17Chr1:46380372-46380415', 'TCCTTTCTCTTCTCTCTCTCTCTCTCTCTCTCTCTCCTTTTT'),
 ('MtARF1 v6', v6, 'chr1:54349457-54349502', 'TCCTTTCTCTTCTCTCTCTCTCTCTCTCTCTCTCTCTCCTTTTT'),
]
for nm, fa, reg, claim in claims:
    got = faidx(fa, reg)
    if claim.startswith('...'):
        core = claim.strip('.'); ok = core in got
    else:
        ok = got == claim
    print('%-16s %-32s len=%d got=%s claim=%s -> %s' % (nm, reg, len(got), got, claim, 'MATCH' if ok else 'MISMATCH'))
