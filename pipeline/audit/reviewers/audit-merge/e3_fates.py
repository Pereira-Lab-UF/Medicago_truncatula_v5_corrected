#!/usr/bin/env python3
"""E: the 191 r1.9 models broken by the corrections.
(a) every correction inside each CDS (v5 coordinates, from the published VCF), its v6 placement and sequence context;
(b) what NCBI RefSeq (Gnomon, same v5 assembly, independent pipeline) did there: a coding model at the locus, and whether its
    cDNA_match alignment inserts base(s) into the genome at the same site (Gap 'I' op = transcript base absent from the genome);
(c) for the 104 made pseudogenes: curated name, v6 class, RNA-seq expression on v5c (unique reads, strand-specific),
    homolog coverage of the old protein, RefSeq product;
(d) for the 52 replaced: homolog coverage and RefSeq identity of the old (r1.9) and new (v6) proteins.
Writes out/e3_broken_models.tsv"""
import bisect, collections, gzip, os, pickle, sys, re
sys.path.insert(0, os.path.dirname(__file__))
from lib import *
import pysam

OUT = A + "/out"
r19 = pickle.load(open(OUT + "/r19_models.pkl", "rb"))
rs = pickle.load(open(OUT + "/refseq_models.pkl", "rb"))
chg = {r["gene_id"]: r for r in tsv(R + "/results/v5c/evidence/r1.9_cds_changed_by_corrections.tsv")}
dis = [g for g, r in chg.items() if r["cds_status_on_corrected_sequence"] == "disrupted"]
gt = {r["gene_id"]: r for r in tsv(R + "/results/v5c/tables/MtrunA17r5.0c_gene_table.tsv.gz")}
v5t = {r["gene_id"]: r for r in tsv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz")}
idmap = {r["r19_gene_id"]: r for r in tsv(R + "/results/v5c/tables/id_map_r1.9_to_v5c.tsv.gz")}
names = {r["locus_tag"]: r["acronym"] for r in tsv(R19_NAMES)}
fa5, fa6 = pysam.FastaFile(V5_FA), pysam.FastaFile(V6_FA)
# corrections and their v6 placement
vcf = collections.defaultdict(list)
for line in gzip.open(R + "/results/v5c/evidence/corrections_v5_coordinates.vcf.gz", "rt"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
    vcf[f[0]].append((int(f[1]), int(info.get("SLOTR", f[1])), f[3], f[4], info.get("CLASS", "")))
diffs = {}
for r in tsv(R + "/results/v5c/evidence/v5_v6_differences_with_decisions.tsv.gz"):
    if r["decision"] == "corrected":
        diffs[(r["v5_seq"], int(r["v5_pos_1based"]))] = r
# RefSeq cDNA_match gaps per XM accession
sm = ncbi_seqmap()
ins_sites = collections.defaultdict(list)   # XM -> genomic positions where the transcript has extra bases (I ops), both readings
del_sites = collections.defaultdict(list)
for line in gzip.open(NCBI_GFF, "rt"):
    if "\tcDNA_match\t" not in line or "Gap=" not in line:
        continue
    f = line.rstrip("\n").split("\t")
    a = attrs(f[8])
    xm = a["Target"].split()[0]
    s, e = int(f[3]), int(f[4])
    ops = re.findall(r"([MID])(\d+)", a["Gap"])
    for direction in ("fwd", "rev"):
        pos = s if direction == "fwd" else e
        for op, n in ops:
            n = int(n)
            if op == "M":
                pos = pos + n if direction == "fwd" else pos - n
            elif op == "D":   # genome bases absent from the transcript
                del_sites[xm].append((sm.get(f[0], f[0]), pos, n, direction))
                pos = pos + n if direction == "fwd" else pos - n
            elif op == "I":   # transcript bases absent from the genome
                ins_sites[xm].append((sm.get(f[0], f[0]), pos, n, direction))
xm_of = {}
for m in rs["mrna"].values():
    xm_of[m["id"]] = m["id"].replace("rna-", "")
# expression
LIBS = ["root_0h_r1", "root_48h_r1", "shoot_48h_r1"]
bams = [pysam.AlignmentFile(f"{S}/audit/shared/rnaseq_v5c.{l}.bam") for l in LIBS]
tot = sum(b.mapped for b in bams)
v5cg = read_models(V5C_GFF, keep=set(dis))


def expr(gid):
    g = v5cg.get(gid)
    if not g:
        return 0, 0.0
    ex = merge_iv([e for t in g["txs"].values() for e in t["exons"]])
    n = 0
    for b in bams:
        seen = set()
        for r in b.fetch(g["chr"], ex[0][0] - 1, ex[-1][1]):
            if r.mapping_quality < 10 or r.query_name in seen:
                continue
            rev = r.is_reverse if not r.is_read1 else not r.is_reverse
            if ("-" if rev else "+") != g["strand"]:
                continue
            if ovl(merge_iv([(x + 1, y) for x, y in r.get_blocks()]), ex) > 0:
                seen.add(r.query_name)
                n += 1
    return n, n / (tot / 2) * 1e6


# homology of old/new proteins
def hits(path):
    h = collections.defaultdict(list)
    if not os.path.exists(path):
        return h
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        h[f[0]].append(dict(sid=f[1], pid=float(f[2]), qs=int(f[4]), qe=int(f[5]), ss=int(f[6]), se=int(f[7]), bits=float(f[9]), ql=int(f[10]), sl=int(f[11])))
    return h


HS = hits(A + "/dmnd/e_sprot.tsv")
for k, v in hits(A + "/dmnd/e_ath.tsv").items():
    HS[k] += v
HR = hits(A + "/dmnd/e_refseq.tsv")


def best_cov(q):
    best = (0.0, "")
    per = collections.defaultdict(list)
    for h in HS.get(q, []):
        if h["pid"] >= 35:
            per[h["sid"]].append(h)
    for s, hs in per.items():
        hs.sort(key=lambda h: -h["bits"])
        qc = sum(h["qe"] - h["qs"] + 1 for h in hs[:1]) / hs[0]["ql"]
        sc = sum(h["se"] - h["ss"] + 1 for h in hs[:1]) / hs[0]["sl"]
        if min(qc, sc) > best[0]:
            best = (min(qc, sc), f"{s.split('|')[-1]}:{hs[0]['pid']:.0f}:{qc:.2f}:{sc:.2f}")
    return best


def refseq_ident(q):
    for h in HR.get(q, []):
        if h["pid"] >= 95 and (h["qe"] - h["qs"] + 1) / h["ql"] >= 0.9 and (h["se"] - h["ss"] + 1) / h["sl"] >= 0.9:
            return h["sid"]
    return ""


rows = []
for gid in sorted(dis):
    g = r19[gid]
    ch, st = g["chr"], g["strand"]
    t = list(g["txs"].values())[0]
    cds = t["cds"]
    sites = [v for v in vcf.get(ch, []) if any(a <= v[0] <= b or a <= v[1] <= b for a, b in cds)]
    site_txt, v6_txt = [], []
    for pos, slotr, ref, alt, cls in sites:
        ctx5 = fa5.fetch(ch, pos - 15, pos + 15).upper()
        d = diffs.get((ch, pos + 1)) or diffs.get((ch, pos))
        if d:
            p6 = int(d["v6_pos_1based"])
            ctx6 = fa6.fetch(d["v6_seq"], p6 - 16, p6 + 15).upper()
            v6_txt.append(f"{d['v6_seq']}:{p6}({d['v6_strand']}) {ctx6}")
        site_txt.append(f"{ch}:{pos} {ref}>{alt} [{cls}] slots {pos}-{slotr} v5 {ctx5}")
    # RefSeq coding models at the locus
    loc = [m for m in rs["mrna"].values() if m["chr"] == ch and m["strand"] == st and ovl(m["cds"], cds) >= 0.3 * ilen(cds)]
    rs_txt, rs_ins = [], False
    for m in loc:
        xm = xm_of[m["id"]]
        near = []
        for (c2, p, n, d) in ins_sites.get(xm, []):
            for pos, slotr, ref, alt, cls in sites:
                if c2 == ch and pos - 3 <= p <= slotr + 3:
                    near.append(f"I{n}@{p}")
        if near:
            rs_ins = True
        rs_txt.append(f"{m.get('protein_id', '')} {m['product'][:50]}" + (f" [genome base(s) inserted at the site: {','.join(sorted(set(near)))}]" if near else
                                                                          (" [model modified relative to genome elsewhere]" if "modified relative" in m.get("note", "") else "")))
    fate = idmap[gid]["fate"]
    fcls = ("replaced" if "replaced by the v6 model" in fate else "merged" if ("merged" in fate) else
            "pseudogene" if "kept as non-coding" in fate else fate[:30])
    n_reads, cpm = expr(gid) if fcls == "pseudogene" else ("", "")
    bo = best_cov("old:" + gid)
    bn = best_cov("new:" + gid) if fcls == "replaced" else (0.0, "")
    rows.append(dict(gene_id=gid, fate=fcls, chr=ch, strand=st, curated_name=names.get(gid, ""),
                     v5_desc=v5t.get(gid, {}).get("corrected_description", ""), v5_conf=v5t.get(gid, {}).get("confidence", ""),
                     v6_classes=gt.get(gid, {}).get("v6_classes", ""), v5c_class=gt.get(gid, {}).get("gene_class", ""),
                     n_corrections_in_cds=len(sites), corrections=" ; ".join(site_txt), v6_context=" ; ".join(v6_txt),
                     refseq_models=" ; ".join(rs_txt), refseq_inserted_base_at_site=rs_ins,
                     old_aa=len(chg[gid]["v5_protein"]), old_best_homolog_mincov=round(bo[0], 2), old_best_homolog=bo[1],
                     new_aa=gt.get(gid, {}).get("protein_length", "") if fcls == "replaced" else "",
                     new_best_homolog_mincov=round(bn[0], 2) if fcls == "replaced" else "", new_best_homolog=bn[1],
                     old_refseq_identical=refseq_ident("old:" + gid), new_refseq_identical=refseq_ident("new:" + gid) if fcls == "replaced" else "",
                     unique_reads_v5c=n_reads, cpm=round(cpm, 2) if cpm != "" else ""))
write_tsv(OUT + "/e3_broken_models.tsv", rows)
c = collections.Counter(r["fate"] for r in rows)
print(dict(c))
print("RefSeq coding model at locus:", collections.Counter((r["fate"], bool(r["refseq_models"])) for r in rows))
print("RefSeq inserted base(s) at the same site:", collections.Counter((r["fate"], r["refseq_inserted_base_at_site"]) for r in rows))
