"""Shared helpers for the audit-merge scripts (own code; does not import the project's pipeline)."""
import collections, csv, gzip, urllib.parse

S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
R = "/home/user/Medicago_truncatula_v5_fix_gene_description"
A = S + "/audit/audit-merge"
R19_GFF = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"
R19_PROT = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/fasta/MtrunA17r5.0-ANR-EGN-r1.9.prot.fasta"
R19_NAMES = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gene_names.tsv"
V5C_GFF = R + "/results/v5c/annotation/MtrunA17r5.0c.gff3.gz"
V5C_ON_V5_GFF = R + "/results/v5c/annotation/MtrunA17r5.0c_on_MtrunA17r5.0.gff3.gz"
V5C_FA = S + "/v5c/MtrunA17r5.0c.genome.fa"
V5_FA = S + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta"
V6_FA = S + "/src/t2t/A17_T2T.v6.0.fa"
NCBI_GFF = S + "/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_genomic.gff.gz"
NCBI_REPORT = S + "/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_assembly_report.txt"
csv.field_size_limit(10 ** 9)

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for x in _b:
    for y in _b:
        for z in _b:
            CODON[x + y + z] = _aa[_i]
            _i += 1


def translate(s):
    s = s.upper()
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def rc(s):
    return s.upper()[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def tsv(p):
    with opn(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def attrs(col9):
    d = {}
    for kv in col9.strip().rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = urllib.parse.unquote(v)
    return d


def merge_iv(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def ilen(iv):
    return sum(e - s + 1 for s, e in iv)


def ovl(a, b):
    """bp overlap of two sorted merged interval lists"""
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


def read_models(path, gene_types=("gene", "pseudogene", "ncRNA_gene", "transposable_element_gene"),
                tx_types=("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript", "transcript"),
                key=lambda a: a["ID"], seqmap=None, keep=None):
    """genes -> dict(chr, strand, start, end, attrs, txs={tid: dict(exons, cds, attrs)})"""
    genes, gid_of, txs = {}, {}, {}
    with opn(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            t = f[2]
            if t not in gene_types and t not in tx_types and t not in ("exon", "CDS"):
                continue
            a = attrs(f[8])
            ch = seqmap.get(f[0], f[0]) if seqmap else f[0]
            if t in gene_types:
                k = key(a)
                if keep is not None and k not in keep:
                    continue
                genes[k] = dict(id=k, chr=ch, strand=f[6], start=int(f[3]), end=int(f[4]), attrs=a, txs={}, type=t)
                gid_of[a["ID"]] = k
            elif t in tx_types:
                p = a.get("Parent", "")
                if p in gid_of:
                    txs[a["ID"]] = dict(id=a["ID"], gene=gid_of[p], exons=[], cds=[], attrs=a, type=t,
                                        start=int(f[3]), end=int(f[4]))
                    genes[gid_of[p]]["txs"][a["ID"]] = txs[a["ID"]]
            else:
                for p in a.get("Parent", "").split(","):
                    if p in txs:
                        txs[p]["exons" if t == "exon" else "cds"].append((int(f[3]), int(f[4])))
    for t in txs.values():
        t["exons"] = merge_iv(t["exons"])
        t["cds"] = merge_iv(t["cds"])
    return genes


def ncbi_seqmap():
    m = {}
    for line in open(NCBI_REPORT):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) > 6:
            m[f[6]] = f[0] if f[0].startswith("MtrunA17") else ("MtrunA17" + ("MT" if f[0] == "MT" else "CP"))
    return m


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with opn(path) as fh:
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


def write_tsv(path, rows, cols=None):
    if not rows:
        open(path, "w").close()
        return
    cols = cols or list(rows[0].keys())
    with open(path, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
