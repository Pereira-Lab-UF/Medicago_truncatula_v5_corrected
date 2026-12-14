"""Minimal faidx random-access reader (no whole-genome loading)."""
class Fai:
    def __init__(self, fasta):
        self.f = open(fasta, 'rb')
        self.idx = {}
        for l in open(fasta + '.fai'):
            n, ln, off, lb, lw = l.split()[:5]
            self.idx[n] = (int(ln), int(off), int(lb), int(lw))
    def length(self, n):
        return self.idx[n][0]
    def fetch(self, n, s, e):
        """0-based half-open, returns uppercase str"""
        ln, off, lb, lw = self.idx[n]
        s = max(0, s); e = min(ln, e)
        if e <= s:
            return ''
        bs = off + (s // lb) * lw + s % lb
        be = off + ((e - 1) // lb) * lw + (e - 1) % lb + 1
        self.f.seek(bs)
        return self.f.read(be - bs).replace(b'\n', b'').replace(b'\r', b'').decode().upper()
    def chrom(self, n):
        return self.fetch(n, 0, self.idx[n][0])

_rc = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def rc(s):
    return s.translate(_rc)[::-1]
