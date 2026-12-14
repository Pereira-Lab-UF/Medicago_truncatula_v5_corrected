"""Minimal faidx random access (independent of the analyst's fa.py)."""
import os

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


class Fasta:
    def __init__(self, path):
        self.path = path
        self.idx = {}
        for line in open(path + ".fai"):
            n, L, off, lb, lbytes = line.split("\t")[:5]
            self.idx[n] = (int(L), int(off), int(lb), int(lbytes))
        self.fh = open(path, "rb")

    def length(self, n):
        return self.idx[n][0]

    def fetch(self, n, s, e):
        """0-based half-open, upper-case"""
        L, off, lb, lbytes = self.idx[n]
        s = max(0, s); e = min(L, e)
        if e <= s:
            return ""
        b0 = off + (s // lb) * lbytes + s % lb
        b1 = off + (e // lb) * lbytes + e % lb
        self.fh.seek(b0)
        raw = self.fh.read(b1 - b0).decode()
        return raw.replace("\n", "").replace("\r", "").upper()
