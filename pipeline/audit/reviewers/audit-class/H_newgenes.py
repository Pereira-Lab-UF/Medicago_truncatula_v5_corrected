#!/usr/bin/env python3
"""Test H: the 720 new genes (444 protein-coding) and the 20 re-annotated r1.9 ncRNAs, on ORIGINAL v5 coordinates.
For each: r1.9 genes overlapping (either strand, any biotype; CDS overlap with r1.9 coding genes), NCBI at the locus (same-frame
coding, other, pseudogene, lncRNA), the project's evidence bucket, expression (v5c featureCounts, 7 libraries)."""
import collections, glob, gzip, random, sys
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S, R, attrs, Model, Index, inframe_overlap, iv_overlap, load_ncbi, load_r19, merge_iv
GFF = R + "/results/v5c/annotation/MtrunA17r5.0c_on_MtrunA17r5.0.gff3.gz"
ng = pd.read_csv(R + "/results/v5c/evidence/new_genes.tsv", sep="\t", dtype=str, keep_default_na=False)
nc = pd.read_csv(R + "/results/v5c/evidence/ncrna_reannotated_as_coding.tsv", sep="\t", dtype=str, keep_default_na=False)
want = set(ng.gene_id) | set(nc.gene_id)
genes, t2g, ph = {}, {}, collections.defaultdict(dict)
for line in gzip.open(GFF, "rt"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = attrs(f[8])
    if f[2] in ("gene", "ncRNA_gene", "pseudogene") and a.get("ID") in want:
        genes[a["ID"]] = Model(a["ID"], "", f[0], f[6], a.get("gene_class", ""))
    elif f[2] in ("mRNA", "lnc_RNA") and a.get("Parent") in genes and a.get("Parent") not in [m.gid for m in []]:
        if a["Parent"] not in t2g.values() or a["ID"].endswith(".1"):
            t2g[a["ID"]] = a["Parent"]
    elif f[2] in ("exon", "CDS") and a.get("Parent") in t2g and a["Parent"].endswith(".1"):
        m = genes[t2g[a["Parent"]]]
        iv = (int(f[3]), int(f[4]))
        (m.cds if f[2] == "CDS" else m.exons).append(iv)
        if f[2] == "CDS":
            ph[m.gid][iv] = int(f[7]) if f[7] in "012" else 0
for g, m in genes.items():
    m.finish(ph[g])
print("models on original v5 coordinates:", len(genes))
r19, _ = load_r19()
# all r1.9 genes incl. non-coding: spans from the raw GFF gene features
spans = []
for line in open(S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"):
    if line.startswith("#"):
        continue
    f = line.split("\t")
    if len(f) > 8 and f[2] == "gene":
        a = attrs(f[8])
        spans.append((f[0], f[6], int(f[3]), int(f[4]), a.get("ID", "").replace("gene:", "")))
sidx = Index([(s, ".", a, b, (st, a, b, gid)) for s, st, a, b, gid in spans])
cidx = Index([(m.seq, m.strand, m.cds[0][0], m.cds[-1][1], m) for m in r19.values()])
ngn, ntx = load_ncbi()
ncod = Index([(m.seq, m.strand, m.cds[0][0], m.cds[-1][1], m) for m in ntx.values() if m.kind == "mRNA" and m.cds])
nany = Index([(m.seq, m.strand, m.exons[0][0], m.exons[-1][1], m) for m in ntx.values() if m.exons])
pse = Index([(g["seq"], g["strand"], g["start"], g["end"], g) for g in ngn.values() if g["biotype"] in ("pseudogene", "transcribed_pseudogene")])
# expression (v5c featureCounts)
cnt = {}
for f in sorted(glob.glob(S + "/cmp/rnaseq/counts/*_v5c.txt")):
    t = pd.read_csv(f, sep="\t", comment="#", index_col=0)
    cnt[f] = t.iloc[:, -1]
C = pd.DataFrame(cnt).sum(axis=1)
bucket = dict(l.rstrip("\n").split("\t", 1) for l in open(R + "/pipeline/v5c/data/new_pc_buckets.tsv") if not l.startswith("gene_id"))
v6 = pd.read_csv(S + "/t2t/out/v6_genes_reviewed.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
rows = []
for r in list(ng.itertuples()) + [dict(gene_id=x.gene_id, gene_class="ncRNA->protein_coding", v6_gene_ids=x.v6_gene_ids) for x in nc.itertuples()]:
    gid = r.gene_id if hasattr(r, "gene_id") else r["gene_id"]
    cls = r.gene_class if hasattr(r, "gene_class") else r["gene_class"]
    v6id = r.v6_gene_ids if hasattr(r, "v6_gene_ids") else r["v6_gene_ids"]
    m = genes.get(gid)
    if m is None:
        rows.append(dict(gene_id=gid, cls=cls, note="no model on v5 coords")); continue
    s, e = (m.exons or m.cds)[0][0], (m.exons or m.cds)[-1][1]
    ov = [x for x in sidx.query(m.seq, ".", s, e) if x[3] != gid.replace("MtrunA17_", "MtrunA17")]
    same = [x for x in ov if x[0] == m.strand]
    opp = [x for x in ov if x[0] != m.strand]
    cds_ov = 0
    if m.cds:
        for o in cidx.query(m.seq, m.strand, m.cds[0][0], m.cds[-1][1]):
            if o.gid != gid:
                cds_ov = max(cds_ov, iv_overlap(m.cds, o.cds))
    best, prod = 0.0, ""
    if m.cds:
        L = m.cds_len()
        for n in ncod.query(m.seq, m.strand, m.cds[0][0], m.cds[-1][1]):
            tot, inf = inframe_overlap(m, n)
            if inf / L > best:
                best, prod = inf / L, n.info.get("product", "")
    anyn = [n for n in nany.query(m.seq, m.strand, s, e) if iv_overlap(merge_iv(m.exons or m.cds), merge_iv(n.exons)) > 0]
    pz = [p for p in pse.query(m.seq, m.strand, s, e)]
    rows.append(dict(gene_id=gid, cls=cls, chr=m.seq, strand=m.strand, start=s, end=e, aa=(m.cds_len() // 3 - 1) if m.cds else 0,
                     r19_same_strand=";".join(sorted({x[3] for x in same})), r19_opposite=";".join(sorted({x[3] for x in opp})),
                     r19_cds_ov_bp=cds_ov, ncbi_inframe=round(best, 2), ncbi_product=prod[:60],
                     ncbi_any_same_strand=";".join(sorted({ngn.get(n.gid, {}).get("biotype", n.kind) for n in anyn})),
                     ncbi_pseudo=bool(pz), reads_v5c_7libs=C.get(gid, float("nan")), bucket=bucket.get(v6id, ""),
                     v6_evidence=v6.coding_evidence.get(v6id, ""), v6_tx=v6.transcript_evidence.get(v6id, ""),
                     v6_ncbi=v6.ncbi_refseq.get(v6id, "")[:90]))
d = pd.DataFrame(rows)
d.to_csv(A + "/out/H_newgenes.tsv", sep="\t", index=False)
pc = d[d.cls == "protein_coding"]
print("new genes:", d.cls.value_counts().to_dict())
print("organelle placements:", d[d.chr.isin(["MtrunA17CP", "MtrunA17MT"])].cls.value_counts().to_dict())
print("\n444 protein-coding new genes:")
print("  overlapping an r1.9 gene on the same strand:", int((pc.r19_same_strand != "").sum()), "| opposite strand:", int((pc.r19_opposite != "").sum()),
      "| CDS overlap with an r1.9 coding gene (same strand):", int((pc.r19_cds_ov_bp > 0).sum()))
print("  NCBI coding same frame >= 50 %:", int((pc.ncbi_inframe >= 0.5).sum()), "| >0:", int((pc.ncbi_inframe > 0).sum()),
      "| NCBI pseudogene:", int(pc.ncbi_pseudo.sum()), "| NCBI lncRNA only:", int(((pc.ncbi_inframe == 0) & pc.ncbi_any_same_strand.str.contains("lncRNA")).sum()))
pc = pc.assign(refseq_support=pc.v6_evidence.str.contains("RefSeq"), tx=~pc.v6_tx.isin(["", "protein_only"]))
r = pc[pc.refseq_support]
print("  with 'RefSeq' support in the project's evidence:", len(r), "| of these with an NCBI same-frame model AT THE LOCUS (>= 50 %):",
      int((r.ncbi_inframe >= 0.5).sum()), "| RefSeq note says 'CDS overlap 0%':", int(r.v6_ncbi.str.contains("CDS overlap 0%").sum()))
print("  expressed (>=10 reads, 7 libs, v5c counts):", int((pc.reads_v5c_7libs >= 10).sum()), "of", len(pc))
print("  by evidence: transcript", int(pc.tx.sum()), "; RefSeq (no transcript)", int((pc.refseq_support & ~pc.tx).sum()), "; homology+domain only", int((~pc.refseq_support & ~pc.tx).sum()))
print("  buckets:", pc.bucket.value_counts().to_dict())
x = d[d.cls == "ncRNA->protein_coding"]
print("\n20 re-annotated ncRNAs: NCBI same-frame >= 50 %:", int((x.ncbi_inframe >= 0.5).sum()), "; expressed >=10 reads:", int((x.reads_v5c_7libs >= 10).sum()), "; aa:", x.aa.tolist())
random.seed(20261111)
samp = pc.sample(30, random_state=20261111)
samp.to_csv(A + "/out/H_newgenes_sample30.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 50)
print(samp[["gene_id", "aa", "r19_same_strand", "r19_opposite", "ncbi_inframe", "ncbi_product", "ncbi_any_same_strand", "reads_v5c_7libs", "bucket", "v6_evidence", "v6_tx"]].to_string(index=False))
