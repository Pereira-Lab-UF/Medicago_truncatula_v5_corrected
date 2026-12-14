"""Independent GFF3 / GTF parsing helpers for the audit (written from scratch; does not use v5c_lib)."""
import gzip, collections
from urllib.parse import unquote

def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)

class F:
    __slots__ = ("seq", "src", "type", "start", "end", "strand", "phase", "a", "raw", "ln")
    def __init__(self, f, ln):
        self.seq, self.src, self.type = f[0], f[1], f[2]
        self.start, self.end = int(f[3]), int(f[4])
        self.strand, self.phase, self.raw, self.ln = f[6], f[7], f[8], ln
        a = {}
        for kv in f[8].strip().split(";"):
            if not kv:
                continue
            k, _, v = kv.partition("=")
            a[k] = v            # raw (still percent-encoded)
        self.a = a
    def get(self, k, d=""):
        v = self.a.get(k)
        return unquote(v) if v is not None else d
    def parents(self):
        v = self.a.get("Parent")
        return [unquote(x) for x in v.split(",")] if v else []

def read_gff(p, types=None):
    out = []
    for ln, line in enumerate(opn(p), 1):
        if line.startswith("#"):
            if line.startswith("##FASTA"):
                break
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) != 9:
            continue
        if types and f[2] not in types:
            continue
        out.append(F(f, ln))
    return out

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s):
    return s.translate(COMP)[::-1]

_B = "TCAG"; _AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: _AA[16 * i + 4 * j + k] for i, a in enumerate(_B) for j, b in enumerate(_B) for k, c in enumerate(_B)}
def tr(s):
    s = s.upper()
    return "".join(CODE.get(s[i:i + 3], "X") for i in range(0, len(s) - len(s) % 3, 3))

def spliced(fa, seq, segs, strand):
    """segs: list of (start1, end1) 1-based inclusive; returns transcript-oriented sequence"""
    s = "".join(fa.fetch(seq, a - 1, b) for a, b in sorted(segs))
    return rc(s) if strand == "-" else s.upper()

def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]

def overlap_bp(a, b):
    """a, b: merged sorted lists of 1-based inclusive intervals"""
    i = j = t = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo <= hi:
            t += hi - lo + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return t

def subtract(a, b):
    """a minus b, both lists of 1-based inclusive intervals (b merged)"""
    out = []
    for s, e in sorted(a):
        cur = s
        for bs, be in b:
            if be < cur or bs > e:
                continue
            if bs > cur:
                out.append((cur, bs - 1))
            cur = max(cur, be + 1)
            if cur > e:
                break
        if cur <= e:
            out.append((cur, e))
    return merge(out)

def gtf_attrs(col9):
    a = {}
    for part in col9.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        k, _, v = part.partition(" ")
        a[k] = v.strip().strip('"')
    return a
