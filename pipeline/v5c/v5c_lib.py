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


class EditMap:
    """v5 <-> corrected-genome coordinates through a list of edits: insertions AND deletions (release 2).

    edits.tsv columns: tname, kind, left, right, len, seq (further columns are ignored)
      kind I: `len` bases are inserted at the slot before v5 base `left`; the equivalent slots are left..right
      kind D: the v5 bases [left, left+len) are deleted; the equivalent start positions are left..right
    `left` is the canonical placement (the one the genome was built with). Edits do not overlap. 0-based, half-open.
    """

    def __init__(self, edits_tsv):
        d = collections.defaultdict(list)
        for r in csv.DictReader(open(edits_tsv), delimiter="\t"):
            d[r["tname"]].append((int(r["left"]), 0 if r["kind"] == "I" else 1, int(r["right"]), int(r["len"]), r["kind"]))
        self.ed = {}
        for t, v in d.items():
            v.sort()
            left = [x[0] for x in v]
            right = [x[2] for x in v]
            ln = [x[3] for x in v]
            kind = [x[4] for x in v]
            cum = [0]
            for k, n in zip(kind, ln):
                cum.append(cum[-1] + (n if k == "I" else -n))
            span = max((right[i] - left[i] + ln[i]) for i in range(len(v))) + 1
            # aligned blocks (v5 start, new start, size)
            blocks, c5, cn = [], 0, 0
            for i in range(len(v)):
                if left[i] > c5:
                    blocks.append((c5, cn, left[i] - c5))
                    cn += left[i] - c5
                    c5 = left[i]
                if kind[i] == "I":
                    cn += ln[i]
                else:
                    c5 += ln[i]
            blocks.append((c5, cn, 10 ** 12))
            self.ed[t] = (left, right, ln, kind, cum, span, blocks, [b[1] for b in blocks])

    def point(self, t, x):
        """canonical v5 -> new coordinate of base x; None when the base is deleted"""
        if t not in self.ed:
            return x
        left, right, ln, kind, cum, span, blocks, bn = self.ed[t]
        k = bisect.bisect_right(left, x) - 1
        if k < 0:
            return x
        # an insertion and a deletion can share `left` (the insertion sorts first): edit k is the deletion then
        if kind[k] == "D" and x < left[k] + ln[k]:
            return None
        return x + cum[k + 1]

    def feature(self, t, s, e, force=()):
        """gene-aware lift of the v5 feature [s, e). An edit that can be placed outside the feature is placed outside,
        so that a repeat touching a feature end does not change the feature. `force` holds v5 boundary coordinates
        (s or e) at which an ambiguous edit must instead go INSIDE the feature (used at splice junctions, where the
        intron side of the boundary is the splice dinucleotide). Returns (new_s, new_e)."""
        return self.feature_n(t, s, e, force)[:2]

    def feature_n(self, t, s, e, force=(), collect=None):
        """as feature(), plus the number of edits placed inside the feature: (new_s, new_e, n_inside). When `collect`
        is a list, (left, kind) of every edit placed inside is appended to it."""
        if t not in self.ed:
            return s, e, 0
        left, right, ln, kind, cum, span, blocks, bn = self.ed[t]
        i0 = bisect.bisect_left(left, s - span)
        before = cum[i0]              # edits that lie entirely before the feature under every placement
        inside = nin = 0
        j = i0
        while j < len(left) and left[j] <= e:
            l, r, n = left[j], right[j], ln[j]
            if kind[j] == "I":
                # equivalent slots l..r; slot s is the start boundary, slot e the end boundary
                if r < s:
                    before += n
                elif (l <= s <= r and s in force) or (l <= e <= r and e in force):
                    inside += n                                  # forced into the feature at that boundary
                    nin += 1
                    if collect is not None:
                        collect.append((left[j], kind[j]))
                elif l <= s:
                    before += n                                  # outside, before the feature
                elif r >= e:
                    pass                                         # outside, after the feature
                else:
                    inside += n                                  # every placement is strictly inside
                    nin += 1
                    if collect is not None:
                        collect.append((left[j], kind[j]))
            else:
                # deleted bases [x, x+n) for x in l..r
                before_ok = l + n <= s
                after_ok = r >= e
                inside_ok = max(l, s) <= min(r, e - n)
                if inside_ok and ((before_ok and s in force) or (after_ok and e in force)):
                    inside -= n
                    nin += 1
                    if collect is not None:
                        collect.append((left[j], kind[j]))
                elif before_ok:
                    before -= n
                elif after_ok:
                    pass
                elif inside_ok:
                    inside -= n
                    nin += 1
                    if collect is not None:
                        collect.append((left[j], kind[j]))
                else:                                            # every placement straddles a boundary: canonical one
                    a, b = l, l + n
                    if a < s:
                        before -= s - a
                    inside -= max(0, min(b, e) - max(a, s))
                    nin += 1
                    if collect is not None:
                        collect.append((left[j], kind[j]))
            j += 1
        ns = s + before
        return ns, ns + (e - s) + inside, nin

    def back(self, t, y, side):
        """new coordinate -> v5 for base y. Inserted bases have no v5 counterpart: side='start' snaps to the next v5
        base, side='end' to the previous one."""
        if t not in self.ed:
            return y
        left, right, ln, kind, cum, span, blocks, bn = self.ed[t]
        k = bisect.bisect_right(bn, y) - 1
        if k < 0:                              # bases inserted before the first v5 base
            return blocks[0][0]
        s5, sn, size = blocks[k]
        if y < sn + size:
            return s5 + (y - sn)
        # y lies in bases inserted after block k
        return blocks[k + 1][0] if side == "start" else s5 + size - 1

    def chain_blocks(self, t, length5):
        """aligned blocks [(v5 start, new start, size)] of sequence t (the last block is closed at length5)"""
        if t not in self.ed:
            return [(0, 0, length5)]
        out = []
        for s5, sn, size in self.ed[t][6]:
            size = min(size, length5 - s5)
            if size > 0:
                out.append((s5, sn, size))
        return out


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
