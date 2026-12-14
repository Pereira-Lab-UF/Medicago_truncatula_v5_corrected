"""Small shared helpers for the audit (own implementation; nothing imported from the pipeline)."""
import gzip

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def fasta_iter(path, upper=True, keep=None):
    """Yield (name, seq) one record at a time. keep: optional set of names to keep (others skipped cheaply)."""
    op = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None and (keep is None or name in keep):
                    s = "".join(buf)
                    yield name, (s.upper() if upper else s)
                name, buf = line[1:].split()[0], []
            elif keep is None or name in keep:
                buf.append(line.strip())
    if name is not None and (keep is None or name in keep):
        s = "".join(buf)
        yield name, (s.upper() if upper else s)


def read_fasta(path, upper=True, keep=None):
    return dict(fasta_iter(path, upper, keep))


def period(s):
    for k in range(1, len(s) + 1):
        if len(s) % k == 0 and s[:k] * (len(s) // k) == s:
            return s[:k]


def ins_range(seq, p, x):
    """Equivalent placements of inserting x at slot p of seq: (leftmost slot, rotated x there, rightmost slot)."""
    pl, xl = p, x
    while pl > 0 and seq[pl - 1] == xl[-1]:
        xl = xl[-1] + xl[:-1]
        pl -= 1
    pr, xr = p, x
    while pr < len(seq) and seq[pr] == xr[0]:
        xr = xr[1:] + xr[0]
        pr += 1
    return pl, xl, pr


def del_range(seq, p, n):
    """Equivalent placements of deleting seq[p:p+n]: (leftmost start, rightmost start)."""
    pl = p
    while pl > 0 and seq[pl - 1] == seq[pl + n - 1]:
        pl -= 1
    pr = p
    while pr + n < len(seq) and seq[pr] == seq[pr + n]:
        pr += 1
    return pl, pr


def copies_from(seq, i, u, maxc=10000):
    k, c = len(u), 0
    while c < maxc and seq[i:i + k] == u:
        c += 1
        i += k
    return c
