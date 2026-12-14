"""Shared helpers for the v5c build: FASTA access, coordinate mapping between v5 and v5c, translation, GFF parsing."""
import bisect
import collections
import csv
import gzip
from urllib.parse import quote, unquote

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def translate(cds):
    return "".join(CODON.get(cds[i:i + 3].upper(), "X") for i in range(0, len(cds) - 2, 3))


def read_fasta(path):
    seqs, name, buf = {}, None, []
    op = gzip.open if path.endswith(".gz") else open
    for line in op(path, "rt"):
        if line[0] == ">":
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def orf_status(cds):
    """'ok' (length multiple of 3, no internal stop), 'frame' (length not a multiple of 3), 'stop' (internal stop)."""
    if len(cds) % 3:
        return "frame"
    p = translate(cds)
    if "*" in p[:-1]:
        return "stop"
    return "ok"


class Mapper:
    """v5 <-> v5c coordinates. Insertions are stored with their canonical (leftmost) slot and the rightmost equivalent
    slot. 0-based half-open intervals throughout."""

    def __init__(self, insertions_tsv):
        d = collections.defaultdict(list)
        for r in csv.DictReader(open(insertions_tsv), delimiter="\t"):
            d[r["tname"]].append((int(r["slot_left"]), int(r["slot_right"]), int(r["len"])))
        self.ins = {}
        for t, v in d.items():
            v.sort()
            pl = [x[0] for x in v]
            pr = [x[1] for x in v]
            ln = [x[2] for x in v]
            cum = [0]
            for x in ln:
                cum.append(cum[-1] + x)
            # canonical v5c start of each inserted block
            blk = [pl[i] + cum[i] for i in range(len(v))]
            self.ins[t] = (pl, pr, ln, cum, blk)

    def _left(self, t, x):
        """total inserted length at canonical slots <= x"""
        if t not in self.ins:
            return 0
        pl, pr, ln, cum, blk = self.ins[t]
        return cum[bisect.bisect_right(pl, x)]

    def point(self, t, x):
        """canonical v5 -> v5c for base x"""
        return x + self._left(t, x)

    def feature(self, t, s, e):
        """gene-aware lift of a feature [s, e): insertions whose equivalent placements straddle a boundary are put
        outside the feature, so a run touching a feature end does not change its length."""
        if t not in self.ins:
            return s, e
        pl, pr, ln, cum, blk = self.ins[t]
        i = bisect.bisect_right(pl, s)          # insertions with pl <= s: before the feature (or straddling its start)
        left = cum[i]
        inside = 0
        j = i
        while j < len(pl) and pl[j] < e:
            if pr[j] < e:                     # entirely inside: changes the feature length
                inside += ln[j]
            j += 1
        return s + left, e + left + inside

    def inside_insertions(self, t, s, e):
        """insertions that the gene-aware rule places inside [s, e)"""
        if t not in self.ins:
            return []
        pl, pr, ln, cum, blk = self.ins[t]
        out = []
        j = bisect.bisect_right(pl, s)
        while j < len(pl) and pl[j] < e:
            if pr[j] < e:
                out.append((pl[j], ln[j]))
            j += 1
        return out

    def back(self, t, y, side):
        """v5c -> v5 for base y. Bases inside an inserted block have no v5 counterpart: side='start' snaps to the next
        v5 base, side='end' to the previous one."""
        if t not in self.ins:
            return y
        pl, pr, ln, cum, blk = self.ins[t]
        k = bisect.bisect_right(blk, y) - 1    # last inserted block starting at or before y
        if k < 0:
            return y
        if y < blk[k] + ln[k]:                 # inside inserted bases
            return pl[k] if side == "start" else pl[k] - 1
        return y - cum[k + 1]


def parse_attrs(col9):
    return {k: unquote(v) for k, v in (kv.split("=", 1) for kv in col9.strip().rstrip(";").split(";") if "=" in kv)}


def fmt_attrs(d):
    return ";".join(f"{k}={quote(str(v), safe=' :/(),.|-+_*[]#!?@{}~')}" for k, v in d.items() if v not in (None, ""))


def read_gff(path):
    """Return list of [seqid, source, type, start(1-based), end, score, strand, phase, attrs dict] (comments dropped)."""
    out = []
    op = gzip.open if path.endswith(".gz") else open
    for line in op(path, "rt"):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        f[3], f[4] = int(f[3]), int(f[4])
        f[8] = parse_attrs(f[8])
        out.append(f)
    return out
