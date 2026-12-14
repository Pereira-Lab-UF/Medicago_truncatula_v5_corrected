"""Shared helpers for the audit-class tests (independent of the project's code)."""
import bisect
import collections
import gzip
import re
import urllib.parse

S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
R = "/home/user/Medicago_truncatula_v5_fix_gene_description"
A = S + "/audit/audit-class"
R19_GFF = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"
R19_PROT = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/fasta/MtrunA17r5.0-ANR-EGN-r1.9.prot.fasta"
NCBI_GFF = S + "/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_genomic.gff.gz"
NCBI_PROT = S + "/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_protein.faa.gz"
NCBI_REPORT = S + "/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_assembly_report.txt"
GENE_TABLE = R + "/results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz"
IDMAP = R + "/results/v5c/tables/id_map_r1.9_to_v5c.tsv.gz"
V5TABLE = R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz"
V5GENOME = S + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta"


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def attrs(col9):
    out = {}
    for kv in col9.strip().rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = urllib.parse.unquote(v)
    return out


def read_fasta(path):
    seqs, k, buf = {}, None, []
    with opn(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if k is not None:
                    seqs[k] = "".join(buf)
                k, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if k is not None:
        seqs[k] = "".join(buf)
    return seqs


def ncbi_seqmap():
    m = {}
    for line in open(NCBI_REPORT):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        m[f[6]] = f[0]
    m["NC_029641.1"] = "MtrunA17MT_ncbi"
    m["NC_003119.8"] = "MtrunA17CP_ncbi"
    return m


class Model:
    """A transcript model: exons, CDS segments (with phase of first CDS segment in transcription order)."""
    __slots__ = ("gid", "tid", "seq", "strand", "exons", "cds", "phase0", "kind", "info")

    def __init__(self, gid, tid, seq, strand, kind):
        self.gid, self.tid, self.seq, self.strand, self.kind = gid, tid, seq, strand, kind
        self.exons, self.cds, self.phase0, self.info = [], [], 0, {}

    def finish(self, phases=None):
        self.exons.sort()
        self.cds.sort()
        if self.cds and phases:
            first = self.cds[0] if self.strand == "+" else self.cds[-1]
            self.phase0 = phases.get(first, 0)

    def cds_len(self):
        return sum(e - s + 1 for s, e in self.cds)

    def frames(self):
        """[(s, e, codon_pos_at_s_for_plus / at_e_for_minus...)] -> list of (s, e, f) where f is the codon position of base s
        in transcription-order indexing (for minus strand: of base e)."""
        out = []
        idx = (3 - self.phase0) % 3
        segs = self.cds if self.strand == "+" else self.cds[::-1]
        for s, e in segs:
            out.append((s, e, idx % 3))
            idx += e - s + 1
        return out


def codon_pos(frames, strand, x):
    for s, e, f in frames:
        if s <= x <= e:
            return (f + (x - s)) % 3 if strand == "+" else (f + (e - x)) % 3
    return None


def inframe_overlap(m1, m2):
    """(total CDS overlap bp, in-frame CDS overlap bp) for two models on the same strand."""
    if m1.seq != m2.seq or m1.strand != m2.strand or not m1.cds or not m2.cds:
        return 0, 0
    f1, f2 = m1.frames(), m2.frames()
    tot = inf = 0
    for s1, e1, a in f1:
        for s2, e2, b in f2:
            lo, hi = max(s1, s2), min(e1, e2)
            if lo > hi:
                continue
            n = hi - lo + 1
            tot += n
            if m1.strand == "+":
                p1, p2 = (a + lo - s1) % 3, (b + lo - s2) % 3
            else:
                p1, p2 = (a + e1 - hi) % 3, (b + e2 - hi) % 3
            if p1 == p2:
                inf += n
    return tot, inf


def iv_overlap(a, b):
    """bp overlap of two sorted interval lists"""
    i = j = n = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo <= hi:
            n += hi - lo + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return n


def merge_iv(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


class Index:
    """Interval index per (seq, strand) for objects with span (start, end)."""

    def __init__(self, items):  # items: (seq, strand, start, end, obj)
        d = collections.defaultdict(list)
        for seq, st, s, e, o in items:
            d[(seq, st)].append((s, e, o))
        self.d, self.starts, self.maxlen = {}, {}, {}
        for k, v in d.items():
            v.sort(key=lambda x: x[0])
            self.d[k] = v
            self.starts[k] = [x[0] for x in v]
            self.maxlen[k] = max(e - s for s, e, _ in v) + 1

    def query(self, seq, strand, s, e):
        k = (seq, strand)
        v = self.d.get(k)
        if not v:
            return []
        i = bisect.bisect_left(self.starts[k], s - self.maxlen[k])
        out = []
        while i < len(v) and v[i][0] <= e:
            if v[i][1] >= s:
                out.append(v[i][2])
            i += 1
        return out


def load_r19(want_repeats=False):
    """r1.9 protein-coding models (one mRNA per gene) keyed by locus_tag; optional repeat features."""
    genes = {}
    tx2g = {}
    phases = collections.defaultdict(dict)
    reps = []
    with open(R19_GFF) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            typ = f[2]
            if typ == "mRNA":
                a = attrs(f[8])
                lt = a.get("locus_tag")
                m = Model(lt, a["ID"], f[0], f[6], "r19")
                m.info["product"] = a.get("product", "")
                genes[lt] = m
                tx2g[a["ID"]] = lt
            elif typ in ("CDS", "exon"):
                a = attrs(f[8])
                for p in a.get("Parent", "").split(","):
                    if p in tx2g:
                        m = genes[tx2g[p]]
                        iv = (int(f[3]), int(f[4]))
                        if typ == "CDS":
                            m.cds.append(iv)
                            phases[tx2g[p]][iv] = int(f[7]) if f[7] in "012" else 0
                        else:
                            m.exons.append(iv)
            elif want_repeats and (typ in ("repeat_region", "LTR_retrotransposon", "TRIM_retrotransposon",
                                           "terminal_inverted_repeat_element") or typ == "protein_match"):
                a = attrs(f[8])
                reps.append((f[0], f[6], int(f[3]), int(f[4]), f[1], typ, a.get("Name", a.get("ID", ""))))
    for lt, m in genes.items():
        m.finish(phases[lt])
    return genes, reps


def load_ncbi():
    """NCBI RefSeq models: coding mRNAs (with protein id, product, model_evidence), pseudogenes, lncRNAs and other ncRNA
    genes. Returns dict of lists of Model, plus gene info."""
    sm = ncbi_seqmap()
    genes = {}
    txs = {}
    phases = collections.defaultdict(dict)
    with gzip.open(NCBI_GFF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            typ = f[2]
            seq = sm.get(f[0], f[0])
            if typ in ("gene", "pseudogene"):
                a = attrs(f[8])
                genes[a["ID"]] = dict(id=a["ID"], seq=seq, strand=f[6], start=int(f[3]), end=int(f[4]),
                                      biotype=a.get("gene_biotype", ""), desc=a.get("description", ""), name=a.get("Name", ""),
                                      exons=[], src=f[1])
            elif typ in ("mRNA", "lnc_RNA", "transcript", "tRNA", "rRNA", "snoRNA", "snRNA", "ncRNA", "primary_transcript"):
                a = attrs(f[8])
                par = a.get("Parent", "")
                m = Model(par, a["ID"], seq, f[6], typ)
                m.info.update(product=a.get("product", ""), model_evidence=a.get("model_evidence", ""))
                txs[a["ID"]] = m
            elif typ == "exon":
                a = attrs(f[8])
                p = a.get("Parent", "")
                iv = (int(f[3]), int(f[4]))
                if p in txs:
                    txs[p].exons.append(iv)
                elif p in genes:
                    genes[p]["exons"].append(iv)
                    if a.get("model_evidence"):
                        genes[p]["model_evidence"] = a["model_evidence"]
            elif typ == "CDS":
                a = attrs(f[8])
                p = a.get("Parent", "")
                if p in txs:
                    iv = (int(f[3]), int(f[4]))
                    txs[p].cds.append(iv)
                    txs[p].info["protein_id"] = a.get("protein_id", "")
                    if a.get("exception"):
                        txs[p].info["cds_exception"] = a["exception"]
                    if a.get("product", "").startswith("LOW QUALITY"):
                        txs[p].info["lowq"] = True
                    phases[p][iv] = int(f[7]) if f[7] in "012" else 0
    for t, m in txs.items():
        m.finish(phases[t])
    return genes, txs


ME_RE = dict(
    rnaseq_cov=re.compile(r"(\d+)% coverage of the annotated genomic feature by RNAseq"),
    intron_samples=re.compile(r"including (\d+) samples? with support for all annotated introns"),
    proteins=re.compile(r"(\d+) Proteins?\b"),
    ests=re.compile(r"(\d+) ESTs?\b"),
    mrnas=re.compile(r"(\d+) mRNAs?\b"),
)


def parse_me(s):
    out = {}
    for k, rx in ME_RE.items():
        m = rx.search(s or "")
        out[k] = int(m.group(1)) if m else 0
    return out


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / den
    return (max(0.0, c - h), min(1.0, c + h))
