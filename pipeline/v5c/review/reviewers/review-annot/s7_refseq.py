#!/usr/bin/env python3
"""RefSeq models (v5 coordinates) vs r1.9 genes: which RefSeq mRNAs overlap which r1.9 CDS (same strand); writes refseq_tx.tsv and r19_refseq_overlap.tsv"""
import sys, collections, gzip, bisect
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from rv_lib import tsv, attrs
D = sys.argv[1]; R = D + "/v5c2/review/review-annot"
acc = {}
for l in open(D + "/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_assembly_report.txt"):
    if not l.startswith("#"):
        f = l.rstrip("\n").split("\t"); acc[f[6]] = f[0]
tx, gene = {}, {}
for l in gzip.open(D + "/src/ncbi/GCF_003473485.1_MtrunA17r5.0-ANR_genomic.gff.gz", "rt"):
    if l.startswith("#"): continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    a = attrs(f[8])
    if f[2] in ("gene", "pseudogene"):
        gene[a["ID"]] = dict(name=a.get("Name", ""), biotype=a.get("gene_biotype", ""), seq=acc.get(f[0], f[0]), s=int(f[3]), e=int(f[4]), strand=f[6], pseudo=a.get("pseudo", ""), desc=a.get("description", ""))
    elif f[2] in ("mRNA", "lnc_RNA", "transcript", "tRNA", "rRNA", "snoRNA", "snRNA", "ncRNA", "primary_transcript", "antisense_RNA", "miRNA") and a.get("Parent") in gene:
        tx[a["ID"]] = dict(id=a.get("transcript_id", a["ID"]), type=f[2], gene=a["Parent"], seq=acc.get(f[0], f[0]), strand=f[6], product=a.get("product", ""), exons=[], cds=[], prot="",
                           partial=a.get("partial", ""), exception=a.get("exception", ""), note=a.get("Note", ""), cds_exc="")
    elif f[2] in ("exon", "CDS"):
        p = a.get("Parent")
        if p in tx:
            tx[p]["exons" if f[2] == "exon" else "cds"].append((int(f[3]), int(f[4])))
            if f[2] == "CDS":
                tx[p]["prot"] = a.get("protein_id", "")
                tx[p]["cds_exc"] = a.get("exception", "") + "|" + a.get("Note", "")[:80]
        elif p in gene and f[2] == "CDS":   # CDS directly under gene (organelle)
            k = "cdsgene:" + p
            tx.setdefault(k, dict(id=k, type="mRNA", gene=p, seq=acc.get(f[0], f[0]), strand=f[6], product=a.get("product", ""), exons=[], cds=[], prot=a.get("protein_id", ""), partial="", exception="", note="", cds_exc=""))
            tx[k]["cds"].append((int(f[3]), int(f[4]))); tx[k]["exons"].append((int(f[3]), int(f[4])))
print("refseq genes", len(gene), "tx", len(tx), collections.Counter(t["type"] for t in tx.values()).most_common(6))
with open(R + "/refseq_tx.tsv", "w") as fo:
    fo.write("tx\tid\ttype\tgene\tgene_name\tbiotype\tseq\tstrand\tprot\tproduct\tcds\texons\tcds_exception\n")
    for k, t in tx.items():
        g = gene[t["gene"]]
        fo.write("\t".join([k, t["id"], t["type"], t["gene"], g["name"], g["biotype"], t["seq"], t["strand"], t["prot"], t["product"], ",".join(f"{a}-{b}" for a, b in sorted(t["cds"])),
                            ",".join(f"{a}-{b}" for a, b in sorted(t["exons"])), t["cds_exc"]]) + "\n")
# index of refseq CDS by (seq, strand)
idx = collections.defaultdict(list)
for k, t in tx.items():
    if t["cds"]:
        c = sorted(t["cds"]); idx[(t["seq"], t["strand"])].append((c[0][0], c[-1][1], k))
for k in idx: idx[k].sort()
starts = {k: [x[0] for x in v] for k, v in idx.items()}
LONG = max(x[1] - x[0] for v in idx.values() for x in v) + 1
def ov(a, b):
    return sum(max(0, min(x[1], y[1]) - max(x[0], y[0]) + 1) for x in a for y in b)
n = 0
with open(R + "/r19_refseq_overlap.tsv", "w") as fo:
    fo.write("gene_id\trefseq_tx\trefseq_gene\tprot\tcds_overlap_bp\tr19_cds_bp\trefseq_cds_bp\tsame_frame_bp\n")
    for r in tsv(R + "/r19_v5.tsv"):
        if not r["cds"]: continue
        c5 = [tuple(map(int, x.split("-"))) for x in r["cds"].split(",")]
        key = (r["seq"], r["strand"])
        v, st = idx.get(key, []), starts.get(key, [])
        lo, hi = c5[0][0], c5[-1][1]
        i = bisect.bisect_left(st, lo - LONG)
        # frame of each r1.9 CDS base: (pos, frame)
        def frames(cds, strand):
            d = {}; acc_ = 0
            segs = sorted(cds) if strand == "+" else sorted(cds, reverse=True)
            for a, b in segs:
                rng = range(a, b + 1) if strand == "+" else range(b, a - 1, -1)
                for p in rng:
                    d[p] = acc_ % 3; acc_ += 1
            return d
        f5 = None
        while i < len(v) and v[i][0] <= hi:
            if v[i][1] >= lo:
                t = tx[v[i][2]]
                o = ov(c5, t["cds"])
                if o:
                    if f5 is None: f5 = frames(c5, r["strand"])
                    fr = frames(t["cds"], t["strand"])
                    same = sum(1 for p, x in f5.items() if fr.get(p) == x)
                    fo.write(f"{r['gene_id']}\t{v[i][2]}\t{gene[t['gene']]['name']}\t{t['prot']}\t{o}\t{sum(b - a + 1 for a, b in c5)}\t{sum(b - a + 1 for a, b in t['cds'])}\t{same}\n"); n += 1
            i += 1
print("overlap rows", n)
