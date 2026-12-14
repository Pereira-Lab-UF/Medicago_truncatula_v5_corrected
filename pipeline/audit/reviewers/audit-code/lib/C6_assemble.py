#!/usr/bin/env python3
"""v5c step 6: assemble the final annotation of the corrected v5 genome (v5c).

Starting point: the INRAE r1.9 models lifted to v5c (C4), and the v6 protein-coding / lncRNA / lncRNA_candidate models
projected onto v5c by Liftoff (C5). Rules, in order:
 1. Genes on hard-masked redundant contigs are removed (their chromosomal copy stays).
 2. Split v5 genes are merged: a v6 model that this project accepted as a split fix ('merged (v5 split fixed)') or a
    RefSeq rebuild ('rebuilt', except the 4 flagged as possibly mis-spliced) replaces its v5 pieces when its projection is
    clean (Liftoff coverage and identity >= 0.95, valid ORF on v5c, same protein as in v6) and overlaps no other
    protein-coding gene. It replaces the pieces its projection covers; a listed piece it does not cover stays a gene of its
    own. The merged gene keeps the ID of the piece holding the start codon. When it covers only one of several listed
    pieces, it replaces that piece's model if it is >= 10 % longer (the v5 model is truncated) or the v5 model is disrupted
    on v5c.
 3. v5 models whose CDS is disrupted on v5c by a sequence correction (or invalid in v5 already) are replaced by their
    v6 model when it projects cleanly (the gene keeps its v5 ID).
 4. Isoforms: transcript-supported v6 transcripts (EviAnn Evidence=complete/transcript_only) of the matching v6 gene are
    added to unchanged v5 genes when they project cleanly, overlap only that gene, and add a new intron chain or extend the
    3' end by >= 200 bp.
 5. New genes: v6-only genes that hold up (protein-coding: transcript evidence, an identical RefSeq model, or homology plus
    a protein domain; not rDNA-array, organelle-derived, transposon-derived or extra copies of collapsed v5 genes; plus
    v6 lncRNAs and transcribed lncRNA candidates), when they project cleanly to the place the whole-genome alignment
    predicts and do not overlap an existing gene on the same strand (a UTR-level overlap of < 20 % of either gene is
    allowed). A v5 'ncRNA' gene overlapped by such a coding gene is re-annotated with the coding model instead (v5 ID
    kept). IDs: MtrunA17c_<Chr>g<number>.
 6. Classes: the v6 assessment of each v5 gene (protein_coding, pseudogene, gene_fragment, transposable_element,
    unsupported_orf, lncRNA_candidate), except that curated genes and v5 models made 'pseudogene' only by a v6-specific base
    stay protein_coding when their ORF is intact on v5c.
Outputs in <out_dir>: MtrunA17r5.0c.gff3, genes.tsv, id_map.tsv, gene2go.tsv, assembly_log.tsv, summary.txt.
Usage: C6_assemble.py <config.tsv>   (key<TAB>path lines; see run_v5c.sh)
"""
import bisect
import collections
import csv
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "t2t"))
from v5c_lib import fmt_attrs, orf_status, rc, read_fasta, read_gff, translate  # noqa: E402
from t2t_common import dapseq  # noqa: E402

csv.field_size_limit(10 ** 9)
CFG = dict(l.rstrip("\n").split("\t", 1) for l in open(sys.argv[1]) if l.strip() and not l.startswith("#"))
OUT = CFG["out_dir"]
LOG = []


def log(gene, step, outcome, detail=""):
    LOG.append((gene, step, outcome, detail))


def tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    return list(csv.DictReader(op(path, "rt"), delimiter="\t"))


G = read_fasta(CFG["v5c_genome"])
V5T = {r["gene_id"]: r for r in tsv(CFG["v5_table"])}
V6T = {r["gene_id"]: r for r in tsv(CFG["v6_table"])}
MAP = {r["v5_gene_id"]: r for r in tsv(CFG["v5_to_v6"])}
CHK = {r["gene_id"]: r for r in tsv(CFG["r19_cds_check"])}
BUCKET = {r["gene_id"]: r["bucket"] for r in tsv(CFG["new_pc_buckets"])}
MASKED = {r["contig"] for r in tsv(CFG["redundant_contigs"]) if r["mask"] == "True"}
V6PROT = read_fasta(CFG["v6_proteins"])
EVID = {}
for f in read_gff(CFG["eviann_gff"]):
    if f[2] in ("mRNA", "lnc_RNA", "transcript"):
        EVID[f[8]["ID"]] = f[8].get("Evidence", "")
V6TX = {r["transcript_id"]: r for r in tsv(CFG["v6_transcripts"])}


def evidence_of(v6_tid):
    src = V6TX.get(v6_tid, {}).get("source_transcript", "")
    if src.startswith("XLOC"):          # EviAnn lncRNAs: transcript-assembled by construction
        return "transcript_only"
    return EVID.get(src, "")


# ---------------------------------------------------------------- models
class Tx:
    def __init__(self, tid, ttype, exons, cds, attrs, origin, span=None):
        self.id, self.type, self.exons, self.cds, self.attrs, self.origin = tid, ttype, sorted(exons), sorted(cds), attrs, origin
        self.span = span

    def chain(self):
        return tuple((self.exons[i][1], self.exons[i + 1][0]) for i in range(len(self.exons) - 1))


class Gene:
    def __init__(self, gid, seqid, strand, attrs, origin):
        self.id, self.seqid, self.strand, self.attrs, self.origin = gid, seqid, strand, attrs, origin
        self.txs, self.extra, self.cls, self.change, self.label, self.flags = [], [], "", [], {}, []

    def span(self):
        return min(t.exons[0][0] for t in self.txs), max(t.exons[-1][1] for t in self.txs)

    def exon_iv(self):
        return merge([e for t in self.txs for e in t.exons])

    def cds_iv(self):
        return merge([c for t in self.txs for c in t.cds])


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def ovl(a, b):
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


def cds_seq(seqid, cds, strand):
    s = "".join(G[seqid][a - 1:b] for a, b in sorted(cds)).upper()
    return rc(s) if strand == "-" else s


def protein(seqid, cds, strand):
    return translate(cds_seq(seqid, cds, strand)).rstrip("*")


def models_from_gff(path, origin, key):
    """genes keyed by `key(attrs)`; transcripts and their exon/CDS children."""
    feats = read_gff(path)
    genes, tx_parent, txs = {}, {}, {}
    gtypes = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
    ttypes = {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"}
    for f in feats:
        if f[2] in gtypes:
            g = Gene(key(f[8]), f[0], f[6], f[8], origin)
            g.gtype = f[2]
            genes[f[8]["ID"]] = g
    for f in feats:
        if f[2] in ttypes and f[8].get("Parent") in genes:
            t = Tx(f[8]["ID"], f[2], [], [], f[8], origin, (f[3], f[4]))
            txs[f[8]["ID"]] = t
            genes[f[8]["Parent"]].txs.append(t)
    for f in feats:
        if f[2] in ("exon", "CDS"):
            for p in f[8].get("Parent", "").split(","):
                if p in txs:
                    (txs[p].exons if f[2] == "exon" else txs[p].cds).append((f[3], f[4]))
        elif f[2] not in gtypes and f[2] not in ttypes and f[2] not in ("five_prime_UTR", "three_prime_UTR"):
            p = f[8].get("Parent", "")
            if p in genes:
                genes[p].extra.append(f)
    for t in txs.values():
        t.exons.sort()
        t.cds.sort()
        if not t.exons:  # tRNA/rRNA/miRNA precursors have no exon features: one exon spanning the transcript
            t.exons = [t.span]
    return {g.id: g for g in genes.values()}, feats


# r1.9 on v5c
R19, r19_feats = models_from_gff(CFG["r19_on_v5c"], "r1.9", lambda a: a.get("locus_tag", a["ID"]))
# v6 on v5c (Liftoff, polished)
L6, l6_feats = models_from_gff(CFG["v6_on_v5c"], "v6", lambda a: a["ID"])
l6_gene_attr = {g.id: g.attrs for g in L6.values()}

final = dict(R19)      # gene_id -> Gene
for g in final.values():
    g.cls = ""
    g.change = []

# ---------------------------------------------------------------- 1. masked contigs
removed = {}
for gid in list(final):
    if final[gid].seqid in MASKED:
        v6g = MAP.get(gid, {}).get("v6_gene_ids", "")
        twins = sorted({x for x in MAP if x != gid and MAP[x].get("v6_gene_ids") and v6g and
                        set(MAP[x]["v6_gene_ids"].split(";")) & set(v6g.split(";")) and not MAP[x]["v5_gene_id"].startswith("MtrunA17_Chr0c")})
        removed[gid] = ("removed: on a masked redundant contig (duplicate of chromosome sequence)", ";".join(twins))
        log(gid, "mask", "removed", ";".join(twins))
        del final[gid]


# ---------------------------------------------------------------- helpers for v6 projections
def lift_ok(g6id, need_cds=True):
    """QC of a projected v6 gene; returns (ok, reason)."""
    g = L6.get(g6id)
    if g is None:
        return False, "not projected by Liftoff"
    a = g.attrs
    cov, ident = float(a.get("coverage", 0)), float(a.get("sequence_ID", 0))
    if cov < 0.95 or ident < 0.95:
        return False, f"projection coverage {cov:.2f} identity {ident:.2f}"
    if need_cds:
        rep = V6T[g6id]["representative_transcript"]
        t = next((t for t in g.txs if t.id == rep), None)
        if t is None or not t.cds:
            return False, "representative transcript not projected with a CDS"
        cs = cds_seq(g.seqid, t.cds, g.strand)
        if orf_status(cs) != "ok":
            return False, f"projected CDS invalid ({orf_status(cs)})"
        p = translate(cs).rstrip("*")
        ref = V6PROT.get(rep, "").rstrip("*.")
        if ref and p != ref:
            same = sum(x == y for x, y in zip(p, ref)) / max(len(p), len(ref))
            if same < 0.98:
                return False, f"projected protein differs from v6 ({same:.2f})"
    return True, ""


# exon index of the r1.9 genes plus incremental additions (merged/adopted/extended/new genes); candidates are
# re-checked against the current models, so stale entries are harmless
EXON_IDX, ADDED = {}, collections.defaultdict(list)
_d = collections.defaultdict(list)
for _gid, _g in final.items():
    for _s, _e in _g.exon_iv():
        _d[(_g.seqid, _g.strand)].append((_s, _e, _gid))
for _k, _v in _d.items():
    _v.sort()
    EXON_IDX[_k] = (_v, [x[0] for x in _v])
LONGEST = max(e - s for v in _d.values() for s, e, _ in v) + 1


def add_index(g):
    for s, e in g.exon_iv():
        ADDED[(g.seqid, g.strand)].append((s, e, g.id))


def neighbours(seqid, strand, s, e):
    v, starts = EXON_IDX.get((seqid, strand), ([], []))
    i = bisect.bisect_left(starts, s - LONGEST)
    out = set()
    while i < len(v) and v[i][0] <= e:
        if v[i][1] >= s:
            out.add(v[i][2])
        i += 1
    out |= {gid for a, b, gid in ADDED.get((seqid, strand), ()) if a <= e and b >= s}
    return {x for x in out if x in final}


def make_txs(gid, g6, rep_first=True, only_supported_alts=True):
    rep = V6T[g6.id]["representative_transcript"]
    out = []
    order = sorted(g6.txs, key=lambda t: (t.id != rep, t.id))
    seen = set()
    for t in order:
        ev = evidence_of(t.id)
        if t.id != rep and only_supported_alts and ev not in ("complete", "transcript_only"):
            continue
        if t.cds and orf_status(cds_seq(g6.seqid, t.cds, g6.strand)) != "ok":
            continue
        key = (t.chain(), t.exons[0][0], t.exons[-1][1])
        if key in seen:
            continue
        seen.add(key)
        out.append(Tx(None, t.type, t.exons, t.cds, {"source_transcript": t.id, "evidence": ev}, "v6"))
    for i, t in enumerate(out, 1):
        t.id = f"{gid}.{i}"
    return out


# ---------------------------------------------------------------- 2. merges (split fixes and rebuilds)
claimed = {}
n_merge = collections.Counter()
for g6id, r in sorted(V6T.items()):
    rel = r["relation_to_v5"]
    if r["gene_class"] != "protein_coding" or rel not in ("merged (v5 split fixed)", "rebuilt"):
        continue
    if "mis-splicing" in r["gene_model_flag"]:
        n_merge["skipped: rebuilt model flagged as possibly mis-spliced"] += 1
        log(g6id, "merge", "skipped", "rebuilt model flagged possible mis-splicing")
        continue
    pieces = [p for p in r["v5_gene_ids"].split(";") if p]
    live = [p for p in pieces if p in final and final[p].origin == "r1.9"]
    if not live:
        n_merge["skipped: pieces missing"] += 1
        log(g6id, "merge", "skipped", "pieces missing: " + ";".join(pieces))
        continue
    ok, why = lift_ok(g6id)
    g6 = L6.get(g6id)
    if ok and not any(final[p].seqid == g6.seqid and final[p].strand == g6.strand for p in live):
        ok, why = False, "projected to another sequence or strand"
    if ok:
        ex6, cds6 = g6.exon_iv(), g6.cds_iv()
        # the pieces the projection covers; a listed piece it does not cover (the v6 gene starts or ends elsewhere, or the
        # piece sat on a masked contig) stays a gene of its own
        inside = [p for p in live if final[p].seqid == g6.seqid and final[p].strand == g6.strand
                  and ovl(final[p].cds_iv() or final[p].exon_iv(), ex6) > 0]
        if not inside:
            ok, why = False, "overlaps none of the v5 pieces"
        elif len(inside) == 1 and len(pieces) > 1:
            # one of several listed pieces: a replacement, accepted when the v6 model is clearly longer (the v5 model is
            # truncated) or the v5 model does not survive the corrected sequence
            p = inside[0]
            l5, l6 = sum(b - a + 1 for a, b in final[p].cds_iv()), sum(b - a + 1 for a, b in cds6)
            if CHK.get(p, {}).get("status") not in ("disrupted", "invalid_both") and l6 < 1.1 * l5:
                ok, why = False, f"covers only {p} and is not longer than its v5 model"
    if ok:
        s, e = g6.span()
        for other in sorted(neighbours(g6.seqid, g6.strand, s, e)):
            if other in inside:
                continue
            og = final[other]
            if og.cds_iv() and ovl(og.cds_iv(), cds6) > 0:
                ok, why = False, f"overlaps the CDS of {other}"
                break
    if not ok:
        n_merge["rejected: " + re.sub(r"[0-9.]+", "#", why)] += 1
        log(g6id, "merge", "rejected", why)
        continue
    left_out = [p for p in pieces if p not in inside]
    if len(inside) == 1 and left_out:
        g = final[inside[0]]
        g.txs = make_txs(g.id, g6)
        g.origin, g.v6 = "adopted", g6id
        g.change.append("model replaced by the longer v6 model (v5 model truncated)"
                        if CHK.get(g.id, {}).get("status") not in ("disrupted", "invalid_both")
                        else "model replaced by the v6 model (v5 model disrupted by a sequence correction)")
        claimed[g.id] = g6id
        add_index(g)
        n_merge["accepted: one piece covered (model replaced)"] += 1
        log(g.id, "merge", "accepted", f"{g6id} replaces the model of {g.id}; pieces not covered: {';'.join(left_out)}")
        continue
    live = inside
    # merged gene ID: the piece holding the start codon (else the 5'-most piece)
    rep = next(t for t in g6.txs if t.id == r["representative_transcript"])
    start = rep.cds[0][0] if g6.strand == "+" else rep.cds[-1][1]
    holder = [p for p in live if any(a <= start <= b for a, b in final[p].cds_iv())]
    if holder:
        mid = holder[0]
    else:
        mid = sorted(live, key=lambda p: final[p].span()[0] if g6.strand == "+" else -final[p].span()[1])[0]
    ng = Gene(mid, g6.seqid, g6.strand, dict(final[mid].attrs), "merged")
    ng.gtype = "gene"
    ng.txs = make_txs(mid, g6)
    ng.cls = "protein_coding"
    ng.change = ["merged split gene" if rel.startswith("merged") else "model rebuilt from RefSeq protein"]
    ng.merged_from = live
    ng.v6 = g6id
    ng.extra = []
    for p in live:
        claimed[p] = g6id
        if p != mid:
            removed[p] = (f"merged into {mid}", mid)
        del final[p]
    final[mid] = ng
    add_index(ng)
    n_merge["accepted" + (" (some listed pieces not covered)" if left_out else "")] += 1
    log(mid, "merge", "accepted", f"{g6id} <- {';'.join(live)}" + (f"; pieces not covered: {';'.join(left_out)}" if left_out else ""))

# ---------------------------------------------------------------- 3. disrupted / invalid v5 models
v6_by_v5 = collections.defaultdict(list)
for g6id, r in V6T.items():
    for p in r["v5_gene_ids"].split(";"):
        if p:
            v6_by_v5[p].append(g6id)
n_adopt = collections.Counter()
for gid, g in list(final.items()):
    if g.origin != "r1.9" or gid not in CHK or CHK[gid]["status"] not in ("disrupted", "invalid_both"):
        continue
    cands = [x for x in v6_by_v5.get(gid, []) if V6T[x]["gene_class"] == "protein_coding"
             and V6T[x]["relation_to_v5"] in ("same", "modified", "v5 model (lifted)", "rebuilt", "merged (v5 split fixed)")]
    done = False
    for g6id in cands:
        ok, why = lift_ok(g6id)
        g6 = L6.get(g6id)
        if ok and (g6.seqid != g.seqid or g6.strand != g.strand or ovl(g6.cds_iv(), g.cds_iv() or g.exon_iv()) == 0):
            ok, why = False, "projection does not overlap the v5 gene"
        if ok:
            s, e = g6.span()
            for other in sorted(neighbours(g6.seqid, g6.strand, s, e)):
                if other != gid and final[other].cds_iv() and ovl(final[other].cds_iv(), g6.cds_iv()) > 0:
                    ok, why = False, f"overlaps the CDS of {other}"
                    break
        if ok:
            g.txs = make_txs(gid, g6)
            g.origin = "adopted"
            g.v6 = g6id
            g.change.append("model replaced by the v6 model (v5 model disrupted by a sequence correction)"
                            if CHK[gid]["status"] == "disrupted" else "model replaced by the v6 model (v5 CDS invalid)")
            add_index(g)
            n_adopt["adopted"] += 1
            log(gid, "adopt", "accepted", g6id)
            done = True
            break
        log(gid, "adopt", "rejected", f"{g6id}: {why}")
    if not done:
        g.flags.append("CDS disrupted by sequence correction; no valid replacement model" if CHK[gid]["status"] == "disrupted"
                       else "CDS invalid (frameshift or internal stop) in v5 and v5c")
        g.change.append("CDS disrupted by sequence correction (kept as non-coding)" if CHK[gid]["status"] == "disrupted" else "")
        g.disrupted = True
        n_adopt["no replacement"] += 1

# ---------------------------------------------------------------- 4. isoforms
n_iso = collections.Counter()
for gid, g in list(final.items()):
    if g.origin != "r1.9" or not g.txs or g.txs[0].type != "mRNA" or getattr(g, "disrupted", False):
        continue
    v6s = [x for x in v6_by_v5.get(gid, []) if V6T[x]["gene_class"] == "protein_coding" and V6T[x]["relation_to_v5"] in ("same", "modified")]
    if not v6s:
        continue
    have_chains = {t.chain() for t in g.txs}
    end3 = max(t.exons[-1][1] for t in g.txs) if g.strand == "+" else min(t.exons[0][0] for t in g.txs)
    own_cds = g.cds_iv()
    added = []
    for g6id in v6s:
        g6 = L6.get(g6id)
        if g6 is None or g6.seqid != g.seqid or g6.strand != g.strand:
            continue
        a = g6.attrs
        if float(a.get("coverage", 0)) < 0.95 or float(a.get("sequence_ID", 0)) < 0.95:
            continue
        for t in g6.txs:
            ev = evidence_of(t.id)
            if ev not in ("complete", "transcript_only") or not t.cds:
                continue
            if orf_status(cds_seq(g.seqid, t.cds, g.strand)) != "ok":
                n_iso["rejected: invalid ORF"] += 1
                continue
            if ovl(merge(t.cds), own_cds) == 0:
                continue
            s, e = t.exons[0][0], t.exons[-1][1]
            clash = [o for o in neighbours(g.seqid, g.strand, s, e) if o != gid and ovl(final[o].exon_iv(), merge(t.exons)) > 0]
            if clash:
                n_iso["rejected: overlaps another gene"] += 1
                continue
            ch = t.chain()
            ext = (t.exons[-1][1] - end3) if g.strand == "+" else (end3 - t.exons[0][0])
            if ch in have_chains and ext < 200:
                continue
            have_chains.add(ch)
            added.append(Tx(None, "mRNA", t.exons, t.cds, {"source_transcript": t.id, "evidence": ev}, "v6"))
            n_iso["new intron chain" if ch not in {x.chain() for x in g.txs} else "3' extension"] += 1
    if added:
        for i, t in enumerate(added, len(g.txs) + 1):
            t.id = f"{gid}.{i}"
        g.txs += added
        g.change.append(f"{len(added)} isoform(s) added from v6 (transcript-supported)")
        add_index(g)
        n_iso["genes with added isoforms"] += 1

# ---------------------------------------------------------------- 5. new genes
# expected v5 position of each v6 locus from the whole-genome alignment (v6 chunks -> v5, primary alignments)
aln = collections.defaultdict(list)
for line in open(CFG["v6_to_v5_paf"]):
    f = line.split("\t")
    if "tp:A:P" not in line:
        continue
    qn, off = f[0].rsplit(":", 1)
    aln[qn].append((int(f[2]) + int(off), int(f[3]) + int(off), f[5], int(f[7]), int(f[8]), f[4]))
for k in aln:
    aln[k].sort()
astart = {k: [x[0] for x in v] for k, v in aln.items()}


def expected_v5(chrom6, pos6):
    v = aln.get(chrom6, [])
    i = bisect.bisect_right(astart.get(chrom6, []), pos6) - 1
    if i >= 0 and v[i][0] <= pos6 < v[i][1]:
        qs, qe, tn, ts, te, st = v[i]
        frac = (pos6 - qs) / max(1, qe - qs)
        return tn, int(ts + frac * (te - ts)) if st == "+" else int(te - frac * (te - ts))
    return None, None


def legit_pc(r):
    b = BUCKET.get(r["gene_id"], "")
    if not b or b[0] in "1234":
        return False, "excluded bucket: " + (b[2:] if b else "none")
    ev = r["coding_evidence"]
    tx = r["transcript_evidence"] not in ("", "protein_only")
    if tx or "RefSeq" in ev or ("homology" in ev and "domain" in ev):
        return True, b[2:]
    return False, "insufficient evidence: " + ev


new_genes, n_new = [], collections.Counter()
cand = []
for g6id, r in V6T.items():
    if r["gene_class"] == "protein_coding" and r["relation_to_v5"] == "new":
        ok, why = legit_pc(r)
        if not ok:
            n_new["not legit: " + why.split(":")[0]] += 1
            log(g6id, "new", "not legit", why)
            continue
        cand.append((g6id, "protein_coding"))
    elif r["gene_class"] == "lncRNA":
        cand.append((g6id, "lncRNA"))
    elif r["gene_class"] == "lncRNA_candidate" and r["relation_to_v5"] == "new":
        cand.append((g6id, "lncRNA_candidate"))
for g6id, cls in cand:
    r = V6T[g6id]
    ok, why = lift_ok(g6id, need_cds=(cls == "protein_coding"))
    g6 = L6.get(g6id)
    if ok:
        tn, ep = expected_v5(r["chr"], (int(r["start"]) + int(r["end"])) // 2)
        if tn is None:
            ok, why = False, "locus not in v5 (no alignment)"
        else:
            s, e = g6.span()
            # v5 -> v5c drift is < 10 kb; allow 50 kb
            if tn != g6.seqid or abs((s + e) // 2 - ep) > 50000:
                ok, why = False, f"projected to {g6.seqid}:{s} but the alignment predicts {tn}:{ep}"
    reannotate = None
    if ok:
        s, e = g6.span()
        ex6, cds6 = g6.exon_iv(), g6.cds_iv()
        big = []
        for o in neighbours(g6.seqid, g6.strand, s, e):
            og = final[o]
            x = ovl(og.exon_iv(), ex6)
            if x == 0:
                continue
            small = (x < 0.2 * sum(b - a + 1 for a, b in ex6) and x < 0.2 * sum(b - a + 1 for a, b in og.exon_iv())
                     and not (og.cds_iv() and cds6 and ovl(og.cds_iv(), cds6)))
            if not small:  # a small UTR-level overlap between neighbouring genes is allowed
                big.append(o)
        if big and cls == "protein_coding" and len(big) == 1 and final[big[0]].origin == "r1.9" \
                and final[big[0]].txs[0].type == "ncRNA":
            reannotate = big[0]  # a v5 'ncRNA' that is a transcript-supported coding gene in v6
        elif big:
            ok, why = False, "overlaps " + ",".join(sorted(big)[:3])
    if ok and reannotate:
        og = final[reannotate]
        og.txs = make_txs(reannotate, g6)
        og.origin, og.v6 = "adopted", g6id
        og.change.append("v5 ncRNA re-annotated as protein-coding (v6 model)")
        add_index(og)
        n_new["v5 ncRNA re-annotated as protein-coding"] += 1
        log(reannotate, "new", "ncRNA re-annotated", g6id)
        continue
    if not ok:
        n_new[f"rejected {cls}: " + re.sub(r"Chr\S+|[0-9.]+", "#", why)[:60]] += 1
        log(g6id, "new", "rejected", why)
        continue
    ng = Gene(None, g6.seqid, g6.strand, {}, "new")
    ng.v6 = g6id
    ng.cls = cls
    ng.gtype = "gene" if cls != "lncRNA" else "ncRNA_gene"
    ng.txs = make_txs("TMP", g6, only_supported_alts=(cls == "protein_coding"))
    if not ng.txs:
        n_new[f"rejected {cls}: no transcript with a valid model"] += 1
        log(g6id, "new", "rejected", "no transcript with a valid model")
        continue
    if cls == "lncRNA":
        for t in ng.txs:
            t.type, t.cds = "lnc_RNA", []
    ng.change = ["new gene from v6"]
    ng.id = f"__new_{g6id}"
    new_genes.append(ng)
    final[ng.id] = ng
    add_index(ng)
    n_new[f"added {cls}"] += 1
# IDs for new genes, in position order per sequence
per_seq = collections.defaultdict(list)
for k in [k for k in final if k.startswith("__new_")]:
    per_seq[final[k].seqid].append(k)
for seq, ks in per_seq.items():
    tag = seq.replace("MtrunA17", "")
    for i, k in enumerate(sorted(ks, key=lambda k: final[k].span()[0]), 1):
        g = final.pop(k)
        g.id = f"MtrunA17c_{tag}g{i * 10:06d}"
        for j, t in enumerate(g.txs, 1):
            t.id = f"{g.id}.{j}"
        final[g.id] = g

# ---------------------------------------------------------------- 6. classes and labels
CODING_FIX = re.compile(r"lifted v\d CDS has a frameshift or in-frame stop codon on v\d")
n_cls = collections.Counter()
for gid, g in final.items():
    v5r, m = V5T.get(gid, {}), MAP.get(gid, {})
    if g.origin in ("merged", "adopted", "new"):
        r6 = V6T[g.v6]
        lab = dict(description=r6["corrected_description"], confidence=r6["confidence"], dna_binding_tf=r6["dna_binding_tf"],
                   tf_family=r6["tf_family"], dapseq_recommendation=r6["dapseq_recommendation"], tf_dapseq_caveat=r6["tf_dapseq_caveat"],
                   curated_name=r6["curated_name"] or v5r.get("curated_name", ""), gene_model_flag=r6["gene_model_flag"],
                   best_swissprot=r6["best_swissprot"], best_arabidopsis=r6["best_arabidopsis"], ncbi_refseq=r6["ncbi_refseq"],
                   panther=r6["panther"], interpro_family=r6["interpro_family"], pfam_architecture=r6["pfam_architecture"],
                   mt4_gene_ids=r6["mt4_gene_ids"] or v5r.get("mt4_gene_ids", ""), review_status=r6["review_status"],
                   review_rationale=r6["review_rationale"], label_source=r6["label_source"])
        if g.origin == "new" and g.cls != "protein_coding":
            lab["dna_binding_tf"], lab["tf_family"] = "no", ""
        g.label = lab
        if g.origin != "new":
            g.cls = "protein_coding"
        continue
    lab = dict(description=v5r.get("corrected_description", g.attrs.get("description", "")), confidence=v5r.get("confidence", ""),
               dna_binding_tf=v5r.get("dna_binding_tf", ""), tf_family=v5r.get("tf_family", ""),
               dapseq_recommendation=g.attrs.get("dapseq_recommendation", ""), tf_dapseq_caveat=v5r.get("tf_dapseq_caveat", ""),
               curated_name=v5r.get("curated_name", ""), gene_model_flag=v5r.get("gene_model_flag", ""),
               best_swissprot=v5r.get("best_swissprot", ""), best_arabidopsis=v5r.get("best_arabidopsis", ""),
               ncbi_refseq=v5r.get("ncbi_refseq", ""), panther=v5r.get("panther", ""), interpro_family=v5r.get("interpro_family", ""),
               pfam_architecture=v5r.get("pfam_architecture", ""), mt4_gene_ids=v5r.get("mt4_gene_ids", ""),
               review_status=v5r.get("review_status", ""), review_rationale=v5r.get("review_rationale", ""), label_source="v5 (this project)")
    g.label = lab
    ttype = g.txs[0].type if g.txs else ""
    if ttype != "mRNA":
        g.cls = "ncRNA"
        continue
    st = m.get("status", "")
    v6cls = [c for c in m.get("v6_classes", "").split(";") if c]
    if st.startswith("organelle") or not v6cls:
        cls = "protein_coding"
        if not v6cls and not st.startswith("organelle"):
            g.flags.append("no v6 counterpart (" + (st or "not assessed") + "); r1.9 biotype kept")
    elif "protein_coding" in v6cls:
        cls = "protein_coding"
    else:
        cls = v6cls[0]
        if cls in ("partial_model", "readthrough"):
            cls = "protein_coding"
            g.flags.append(f"v6 counterpart is a {v6cls[0].replace('_', ' ')}")
    intact = CHK.get(gid, {}).get("v5c_orf") == "ok" and not getattr(g, "disrupted", False)
    if cls != "protein_coding" and intact:
        reasons = " ".join(V6T[x]["class_reason"] for x in m.get("v6_gene_ids", "").split(";") if x in V6T)
        if lab["curated_name"]:
            g.flags.append(f"v6 assessment: {cls.replace('_', ' ')}; kept protein_coding (curated gene with an intact ORF)")
            cls = "protein_coding"
        elif cls == "pseudogene" and CODING_FIX.search(reasons):
            g.flags.append("v6 pseudogene call came from a v6-specific base; ORF intact on v5c")
            cls = "protein_coding"
    if getattr(g, "disrupted", False):
        # the r1.9 ORF does not survive the corrected sequence and no valid v6 model replaces it
        g.flags.append(f"ORF disrupted on the corrected sequence; no valid v6 model (v6 assessment: {cls.replace('_', ' ')})")
        cls = "pseudogene"
    g.cls = cls
    n_cls[cls] += 1
    if cls != "protein_coding":
        g.change.append(f"reclassified: {cls.replace('_', ' ')}")
        if lab["dna_binding_tf"] == "yes" or lab["dapseq_recommendation"]:
            lab["dapseq_recommendation"] = dapseq(cls, lab["description"], lab["dna_binding_tf"], "", "", False,
                                                  g.attrs.get("inrae_product", "")) or lab["dapseq_recommendation"]
            lab["dna_binding_tf"], lab["tf_family"] = "no", ""

# ---------------------------------------------------------------- write GFF3, tables
R19BT = {"mRNA": "protein_coding", "ncRNA": "ncRNA", "tRNA": "tRNA", "rRNA": "rRNA", "pre_miRNA": "miRNA"}
GTYPE = {"protein_coding": "gene", "pseudogene": "pseudogene", "transposable_element": "transposable_element_gene",
         "lncRNA": "ncRNA_gene", "ncRNA": "ncRNA_gene"}
SRC = {"r1.9": "INRAE_r1.9", "merged": "v5c_v6model", "adopted": "v5c_v6model", "new": "v5c_v6model"}
go5 = collections.defaultdict(set)
for f in read_gff(CFG["r19_gff"]):
    if f[2] == "mRNA" and "Ontology_term" in f[8]:
        go5[f[8].get("locus_tag", "")].update(f[8]["Ontology_term"].split(","))


def utr(t, strand):
    if not t.cds:
        return []
    cs, ce = t.cds[0][0], t.cds[-1][1]
    out = []
    for s, e in t.exons:
        if s < cs:
            out.append(("five_prime_UTR" if strand == "+" else "three_prime_UTR", s, min(e, cs - 1)))
        if e > ce:
            out.append(("three_prime_UTR" if strand == "+" else "five_prime_UTR", max(s, ce + 1), e))
    return out


def phases(cds, strand):
    segs = cds if strand == "+" else cds[::-1]
    out, acc = {}, 0
    for s, e in segs:
        out[(s, e)] = (3 - acc % 3) % 3
        acc += e - s + 1
    return out


rows_out, gff = [], []
for gid in sorted(final, key=lambda k: (final[k].seqid, final[k].span()[0])):
    g = final[gid]
    s, e = g.span()
    lab = g.label
    cls = g.cls
    name = lab["curated_name"] or next((t.attrs.get("Name", "").split("|")[0] for t in g.txs if "|" in t.attrs.get("Name", "")), "") or gid
    gtype = GTYPE.get(cls, "gene")
    merged_from = ";".join(getattr(g, "merged_from", []))
    v6ids = getattr(g, "v6", "") or MAP.get(gid, {}).get("v6_gene_ids", "")
    gattrs = {"ID": gid, "Name": name, "description": lab["description"], "gene_class": cls,
              "r19_biotype": "" if g.origin == "new" else R19BT.get(R19[gid].txs[0].type if gid in R19 else "mRNA", "protein_coding"),
              "gene_source": {"r1.9": "r1.9", "merged": "r1.9_merged_v6model", "adopted": "r1.9_v6model", "new": "new_from_v6"}[g.origin],
              "confidence": lab["confidence"], "dna_binding_tf": lab["dna_binding_tf"], "tf_family": lab["tf_family"],
              "dapseq_recommendation": lab["dapseq_recommendation"], "curated_name": lab["curated_name"],
              "gene_model_flag": "; ".join(x for x in [lab["gene_model_flag"]] + g.flags if x),
              "change": "; ".join(x for x in g.change if x), "merged_from": merged_from, "v6_gene_ids": v6ids,
              "mt4_gene_ids": lab["mt4_gene_ids"]}
    gff.append([g.seqid, SRC[g.origin], gtype, s, e, ".", g.strand, ".", gattrs])
    for t in g.txs:
        ttype = t.type
        if cls == "pseudogene":
            ttype = "pseudogenic_transcript"
        elif cls == "lncRNA":
            ttype = "lnc_RNA"
        keep_cds = ttype == "mRNA" and t.cds
        ta = {"ID": t.id, "Parent": gid}
        if t.origin == "r1.9":
            for k in ("Name", "Dbxref", "product", "Ontology_term", "inrae_ec_number", "inrae_product"):
                if t.attrs.get(k):
                    ta[k] = t.attrs[k]
            ta["source_transcript"] = "r1.9 " + t.attrs.get("ID", "")
        else:
            ta["product"] = lab["description"] if keep_cds else ""
            ta["source_transcript"] = "v6 " + t.attrs.get("source_transcript", "")
            ta["evidence"] = t.attrs.get("evidence", "")
        gff.append([g.seqid, "INRAE_r1.9" if t.origin == "r1.9" else "v5c_v6model", ttype,
                    t.exons[0][0], t.exons[-1][1], ".", g.strand, ".", ta])
        for i, (a, b) in enumerate(t.exons, 1):
            gff.append([g.seqid, ".", "exon", a, b, ".", g.strand, ".", {"ID": f"{t.id}.exon{i}", "Parent": t.id}])
        if keep_cds:
            ph = phases(t.cds, g.strand)
            for a, b in t.cds:
                gff.append([g.seqid, ".", "CDS", a, b, ".", g.strand, str(ph[(a, b)]), {"ID": f"{t.id}.cds", "Parent": t.id}])
            for typ, a, b in utr(t, g.strand):
                gff.append([g.seqid, ".", typ, a, b, ".", g.strand, ".", {"Parent": t.id}])
    for x in g.extra:  # mature miRNAs
        xa = dict(x[8])
        xa["Parent"] = gid
        gff.append([x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], xa])
    rep = g.txs[0]
    prot = protein(g.seqid, rep.cds, g.strand) if (rep.cds and cls not in ("pseudogene", "lncRNA", "ncRNA")) else ""
    go = set()
    for p in ([gid] + getattr(g, "merged_from", [])):
        go |= go5.get(p, set())
    if g.origin == "new":
        go = set()
    rows_out.append(dict(gene_id=gid, gene_name=name, gene_class=cls, r19_biotype=gattrs["r19_biotype"], gene_source=gattrs["gene_source"],
                         change=gattrs["change"] or "unchanged", description=lab["description"], confidence=lab["confidence"],
                         dna_binding_tf=lab["dna_binding_tf"], tf_family=lab["tf_family"], dapseq_recommendation=lab["dapseq_recommendation"],
                         tf_dapseq_caveat=lab["tf_dapseq_caveat"], curated_name=lab["curated_name"], gene_model_flag=gattrs["gene_model_flag"],
                         merged_from=merged_from, v6_gene_ids=v6ids, v6_classes=MAP.get(gid, {}).get("v6_classes", ""),
                         best_swissprot=lab["best_swissprot"], best_arabidopsis=lab["best_arabidopsis"], ncbi_refseq=lab["ncbi_refseq"],
                         panther=lab["panther"], interpro_family=lab["interpro_family"], pfam_architecture=lab["pfam_architecture"],
                         mt4_gene_ids=lab["mt4_gene_ids"], ensembl_gene_id=V5T.get(gid, {}).get("ensembl_gene_id", ""),
                         genbank_protein=V5T.get(gid, {}).get("genbank_protein", ""),
                         r19_description=V5T.get(gid, {}).get("original_description", ""), review_status=lab["review_status"],
                         review_rationale=lab["review_rationale"], label_source=lab["label_source"],
                         cds_insertions=CHK.get(gid, {}).get("insertions_in_cds", "") if g.origin == "r1.9" else "",
                         chr=g.seqid, start=s, end=e, strand=g.strand, n_transcripts=len(g.txs), representative_transcript=rep.id,
                         protein_length=len(prot), go_ids=",".join(sorted(go))))
with open(os.path.join(OUT, "MtrunA17r5.0c.gff3"), "w") as fo:
    fo.write("##gff-version 3\n")
    for name in G:
        fo.write(f"##sequence-region {name} 1 {len(G[name])}\n")
    for f in gff:
        fo.write("\t".join([f[0], f[1], f[2], str(f[3]), str(f[4]), f[5], f[6], f[7], fmt_attrs(f[8])]) + "\n")
cols = list(rows_out[0].keys())
with open(os.path.join(OUT, "genes.tsv"), "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows_out)
with open(os.path.join(OUT, "id_map.tsv"), "w") as fo:
    fo.write("r19_gene_id\tv5c_gene_id\tfate\n")
    for gid in sorted(R19):
        if gid in final:
            fo.write(f"{gid}\t{gid}\t{'; '.join(x for x in final[gid].change if x) or 'unchanged'}\n")
        else:
            why, tgt = removed.get(gid, ("removed", ""))
            fo.write(f"{gid}\t{tgt if why.startswith('merged') else ''}\t{why}{'' if why.startswith('merged') else ('; chromosomal copy: ' + tgt if tgt else '')}\n")
with open(os.path.join(OUT, "assembly_log.tsv"), "w") as fo:
    fo.write("id\tstep\toutcome\tdetail\n")
    for r in LOG:
        fo.write("\t".join(map(str, r)) + "\n")
summ = [("merges", dict(n_merge)), ("model replacements", dict(n_adopt)), ("isoforms", dict(n_iso)), ("new genes", dict(n_new)),
        ("classes of r1.9 protein-coding genes", dict(n_cls)), ("final genes", len(final)),
        ("final classes", dict(collections.Counter(g.cls for g in final.values()))),
        ("final origins", dict(collections.Counter(g.origin for g in final.values()))), ("removed r1.9 genes", len(removed))]
with open(os.path.join(OUT, "summary.txt"), "w") as fo:
    for k, v in summ:
        fo.write(f"{k}: {v}\n")
        print(f"{k}: {v}")
