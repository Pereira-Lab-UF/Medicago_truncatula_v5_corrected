"""Reviewer's own helpers (independent of the pipeline's v5c_lib)."""
import gzip, sys, collections
from urllib.parse import unquote

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TABLE = {}
for i, a in enumerate(BASES):
    for j, b in enumerate(BASES):
        for k, c in enumerate(BASES):
            TABLE[a + b + c] = AAS[16 * i + 4 * j + k]
_C = str.maketrans("ACGTNacgtnRYKMSWrykmsw", "TGCANtgcanYRMKSWyrmksw")


def revcomp(s):
    return s.translate(_C)[::-1]


def xlate(nt):
    nt = nt.upper()
    return "".join(TABLE.get(nt[i:i + 3], "X") for i in range(0, len(nt) - len(nt) % 3, 3))


def fasta(path):
    d, name, buf = {}, None, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    d[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.rstrip("\n"))
    if name is not None:
        d[name] = "".join(buf)
    return d


def attrs(s):
    d = {}
    for kv in s.strip().strip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = unquote(v)
    return d


def gff(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for n, line in enumerate(fh, 1):
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                yield n, None, line
                continue
            yield n, f, line


def tsv(path):
    import csv
    csv.field_size_limit(10 ** 9)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            yield r
