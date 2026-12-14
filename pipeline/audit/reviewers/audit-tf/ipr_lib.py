"""Helpers: load the INRAE r1.9 InterProScan 5 r87 extract, PlantTFDB Mtr list and the INRAE v5->Mt4.0v2 table."""
import gzip, collections, re

def load_ipr(path, genes=None):
    """gene -> list of dicts (db, acc, desc, start, end, evalue, ipr, iprdesc)."""
    d = collections.defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if genes is not None and f[0] not in genes:
                continue
            d[f[0]].append(dict(len=int(f[1]), db=f[2], acc=f[3], desc=f[4], start=int(f[5]), end=int(f[6]),
                                evalue=f[7], ipr=f[8] if f[8] != "-" else "", iprdesc=f[9] if f[9] != "-" else ""))
    return d

def accs(hits):
    s = set()
    for h in hits:
        s.add(h["acc"])
        if h["ipr"]:
            s.add(h["ipr"])
    return s

def fmt(hits, dbs=("Pfam", "SMART", "ProSiteProfiles", "CDD", "PANTHER", "SUPERFAMILY", "Gene3D", "ProSitePatterns", "TIGRFAM", "PIRSF", "Hamap", "SFLD")):
    out = []
    for h in sorted(hits, key=lambda x: (dbs.index(x["db"]) if x["db"] in dbs else 99, x["start"])):
        if h["db"] not in dbs:
            continue
        lab = h["desc"] if h["desc"] not in ("-", "") else h["iprdesc"]
        out.append(f'{h["db"]}:{h["acc"]}[{lab[:45]}]{h["start"]}-{h["end"]}(E={h["evalue"]}){"/"+h["ipr"] if h["ipr"] else ""}')
    return "; ".join(out)

def load_mt4(path):
    """v5 gene -> list of (Mt4 gene, qcov, scov)."""
    m = collections.defaultdict(list)
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        mm = re.search(r"qcov=(\d+)%, scov=(\d+)%", f[13])
        m[f[0]].append((f[6], int(mm.group(1)) if mm else 0, int(mm.group(2)) if mm else 0))
    return m

def load_planttfdb_mtr(path):
    g = {}
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            g[f[1]] = f[2]
    return g

def read_fasta(path):
    seqs, name, buf = {}, None, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs
