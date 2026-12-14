#!/usr/bin/env python3
"""v5c step 6 (release 2): assemble the final annotation of the corrected v5 genome.

Starting point: the INRAE r1.9 models lifted to the corrected genome (C4), the v6 protein-coding / lncRNA /
lncRNA_candidate models projected onto it by Liftoff (C5), and the NCBI RefSeq models of v5 (same assembly; lifted here
through the edit list). Evidence tables from the audit of release 1 are read from data/ (data/README.md).
Rules, in order:
 1. Genes on hard-masked redundant contigs are removed. Each is linked to its twin on the chromosome copy
    (r19_genes_removed table; the twin inherits the v6 counterpart of the removed gene when it has none of its own).
 2. Split v5 genes are merged: a v6 model that this project accepted as a split fix ('merged (v5 split fixed)') or a
    RefSeq rebuild ('rebuilt', except the 4 flagged as possibly mis-spliced) replaces its v5 pieces when its projection is
    clean (Liftoff coverage and identity >= 0.95, valid ORF, same protein as in v6) and overlaps no other protein-coding
    gene. It replaces the pieces its projection covers; a listed piece it does not cover stays a gene of its own. The
    merged gene keeps the ID of the piece holding the start codon. When it covers only one of several listed pieces, it
    replaces that piece's model if it is >= 10 % longer or the v5 model is disrupted on the corrected sequence.
    Release 2 rejects a merge when
      - the audit of release 1 found it false or not a split gene (data/merge_review.tsv), or it shares two or more
        pieces with such a merge;
      - its audit tier is D, C or B2 (two or more lines of evidence against it, or evidence against it and none for
        it) and the manual review did not confirm it. Tiers A0 (no independent support, nothing against) and B1 (one
        line against) are accepted and carry that tier in merge_support;
      - the independent review of release 2 found that it joins different genes (data/merge_exclusions_release2.tsv);
      - the pieces look like tandem copies of one gene instead of parts of it (tandem_copies(): one copy swallowed
        by the other, or two near-identical copies joined end to end);
      - the merged protein is shorter than the protein of one of its pieces.
    Every accepted merge carries merge_support (the evidence tier) and the curated names of all its pieces.
 2b. Splits that v6 does not resolve: a group of r1.9 genes that one RefSeq mRNA spans and that Mt4.0 has as one gene
    (data/refseq_split_candidates.tsv) is merged with the RefSeq model when that model has a valid ORF on the corrected
    sequence, its protein is the RefSeq protein (similarity >= 0.97), and the tandem-copy guard passes.
 3. v5 models whose CDS is disrupted on the corrected sequence (or invalid in v5 already) are replaced by their v6
    model when it projects cleanly, else by the RefSeq model of the locus when that is valid on the corrected sequence
    (RefSeq writes a repaired frameshift as two CDS segments 1-2 bp apart; such a model is valid here only when the
    correction removed the need for the repair), else by a CDS re-fitted on the corrected sequence by protein-to-genome
    alignment (C5b; the r1.9 exons outside the new CDS stay as UTRs). The gene keeps its v5 ID.
    If none of these applies, the correction may have healed a split gene: when the CDS of the 5' gene of two adjacent
    genes, read on without an intron into the CDS of the 3' gene, is one complete open reading frame on the corrected
    sequence (start codon to stop codon), the two are merged, provided the partner is protein-coding by the v6
    assessment or by independent evidence and the merge guards of rule 2 pass (gene_source r1.9_merged_readthrough).
    Without a valid replacement the gene stays, as a pseudogene (no CDS) with a flag that names the evidence of the
    corrections in its CDS, the replacement models that were tried and why each failed.
 4. Isoforms: transcript-supported v6 transcripts (EviAnn Evidence=complete/transcript_only) of the matching v6 gene are
    added to unchanged v5 genes when they project cleanly, overlap only that gene, add a new intron chain or extend the
    3' end by >= 200 bp, and - new in release 2 - their protein is >= 98 % similar to their v6 protein and their CDS
    shares at least 30 bp with the gene's own CDS in the same reading frame.
 5. New genes: v6-only genes that hold up (protein-coding: transcript evidence, an identical RefSeq model, or homology
    plus a protein domain; not rDNA-array, organelle-derived, transposon-derived or extra copies of collapsed v5 genes;
    plus v6 lncRNAs and transcribed lncRNA candidates), when they project cleanly to the place the whole-genome
    alignment predicts and do not overlap an existing gene on the same strand (a UTR-level overlap of < 20 % of either
    gene is allowed). A v5 'ncRNA' gene overlapped by such a coding gene is re-annotated with the coding model instead.
    IDs: MtrunA17c_<Chr>g<number>; a gene that was new in release 1 keeps its release-1 ID
    (data/release1_new_gene_ids.tsv), further genes get the next free numbers.
 5b. Coding models entered by hand (data/manual_models.tsv).
 6. Classes of the r1.9 protein-coding genes. The v6 assessment of the gene (protein_coding, pseudogene, gene_fragment,
    transposable_element, unsupported_orf, lncRNA_candidate; with several v6 counterparts a fixed precedence decides) is
    the starting point. A gene whose ORF is intact on the corrected sequence stays protein_coding when
      - the INRAE curator created the model, or the gene has a curated name;
      - a pseudogene call rested on a v6-specific base or on the gene's own protein as the template;
      - independent evidence says it codes: an intact RefSeq model in the same frame, or a full-length homolog in at
        least two of soybean, chickpea and common bean (coding_evidence()); for a 'transposable element' call this
        needs in addition that neither its domains nor the names are transposon-specific, or that RefSeq names it as a
        host gene and two legumes have it;
      - the v6 assessment was made on a different ORF shorter than 60 % of the r1.9 protein.
    Organelle-genome genes are not assessed through their nuclear copies (kept). An 'unsupported ORF' shorter than
    100 aa that is transcribed on its own strand becomes lncRNA_candidate. A gene that loses its ORF on the corrected
    sequence and gets no replacement model is a pseudogene, whatever the v6 assessment.
 7. Label corrections (data/label_fixes.tsv) are applied to r1.9 genes that keep their model.
Outputs in <out_dir>: <name>.gff3, genes.tsv, id_map.tsv, gene2go.tsv, assembly_log.tsv, summary.txt.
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
# ---- release 2: evidence from the audit and prior work (pipeline/v5c/data/README.md)
NAME = CFG.get("name", "MtrunA17r5.0c2")
IND = {r["gene_id"]: r for r in tsv(CFG["independent_evidence"])}          # NCBI model, legume homologs, transcript evidence
MREV = {r["pieces"]: r for r in tsv(CFG["merge_review"])}                  # audit of the release-1 merges
FALSE_GROUPS = [set(k.split(";")) for k, r in MREV.items() if r["audit_verdict"] in ("FALSE", "NOT_A_SPLIT")]
EXCL = [(set(r["r19_genes"].split(";")), r["verdict"], r["reason"]) for r in tsv(CFG["merge_exclusions"])] \
    if CFG.get("merge_exclusions") else []                                 # merges the review of release 2 found wrong


def merge_bar(pieces):
    """why these r1.9 genes may not be merged ('' when they may): two or more of them belong to a merge that the audit
    of release 1 found false or not a split gene, or to one that the review of release 2 found to join different genes"""
    ps = set(pieces)
    if any(len(ps & grp) >= 2 and grp != ps for grp in FALSE_GROUPS):      # the same group has its own message below
        return "audit: two or more of the pieces belong to a merge found false or not a split gene"
    for grp, verdict, why in EXCL:
        if len(ps & grp) >= 2:
            return "review of release 2: " + ("different genes" if verdict == "FALSE" else "probably different genes") + f" ({why})"
    return ""

CURATOR = {r["gene_id"]: r for r in tsv(CFG["curator_models"])}            # models created by the INRAE curator
OLDNEW = {r["v6_gene_id"]: r["release1_gene_id"] for r in tsv(CFG["release1_new_gene_ids"])}
SPLITCAND = tsv(CFG["refseq_split_candidates"])
LABFIX = collections.defaultdict(dict)
for r in tsv(CFG["label_fixes"]):
    LABFIX[r["gene_id"]][r["field"]] = (r["value"], r["reason"])
MANUAL = tsv(CFG["manual_models"])
REFIT = {r["gene_id"]: r for r in tsv(CFG["refit_models"])} if CFG.get("refit_models") else {}   # C5b
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import EditMap  # noqa: E402
EMAP = EditMap(CFG["edits"])


def coding_evidence(gid):
    """independent evidence that an r1.9 gene encodes a protein: an intact NCBI RefSeq model in the same reading frame
    (not one that NCBI itself had to repair), or a full-length homolog in at least two of soybean, chickpea and common
    bean. Returns a text ('' when there is none)."""
    r = IND.get(gid)
    if not r:
        return ""
    ev = []
    if float(r["ncbi_cds_in_frame_fraction"] or 0) >= 0.5 and r["ncbi_low_quality"] != "True" and r["ncbi_category"].startswith("NCBI coding ("):
        ev.append(f"RefSeq models an intact protein in the same frame ({r['ncbi_protein']}, {r['ncbi_product']}"
                  + (f", {r['ncbi_protein_aa']} aa" if r["ncbi_protein_aa"] else "") + ")")
    if int(r["legumes_with_full_length_homolog"] or 0) >= 2:
        ev.append(f"full-length homolog in {r['legumes_with_full_length_homolog']} of 3 other legumes")
    return "; ".join(ev)


def transcript_evidence(gid):
    """'own strand' (expressed in the stranded libraries of the MtExpress atlas, or INRAE transcript evidence (UTRs), or
    an NCBI lncRNA model; and not antisense to an NCBI coding gene), 'antisense only', 'none', or '' (not assessed)"""
    r = IND.get(gid)
    if not r:
        return ""
    anti = r["antisense_to_ncbi_gene"] == "True"
    own = ((r["atlas_expressed_own_strand"] == "True" or r["inrae_utr"] in ("both", "one")) and not anti) \
        or r["ncbi_category"].startswith(("NCBI lncRNA", "NCBI coding (identical", "NCBI coding (same-frame"))
    return "own strand" if own else "antisense only" if anti else "none"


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

R19TYPE = {gid: (g.txs[0].type if g.txs else "") for gid, g in R19.items()}     # the published biotype, before any change
R19PROT = {gid: (CHK[gid]["v5_protein"] if gid in CHK else "") for gid in R19}
final = dict(R19)      # gene_id -> Gene
for g in final.values():
    g.cls = ""
    g.change = []

# ---------------------------------------------------------------- 1. masked contigs
removed = {}
masked_genes = sorted(gid for gid in final if final[gid].seqid in MASKED)
for gid in masked_genes:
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


# the chromosomal copy of each gene on a masked contig: the r1.9 gene at the place where its v6 counterpart projects.
# v6 genes that were linked to the masked copy only are linked to the chromosomal gene.
EXTRA_V6, ALIAS = collections.defaultdict(list), {}
for gid in masked_genes:
    twins = []
    for g6id in [x for x in MAP.get(gid, {}).get("v6_gene_ids", "").split(";") if x]:
        g6 = L6.get(g6id)
        if g6 is None or g6.seqid in MASKED:
            continue
        s, e = g6.span()
        for o in sorted(neighbours(g6.seqid, g6.strand, s, e)):
            og = final[o]
            if og.origin == "r1.9" and ovl(og.cds_iv() or og.exon_iv(), g6.cds_iv() or g6.exon_iv()) > 0:
                twins.append(o)
                if g6id not in MAP.get(o, {}).get("v6_gene_ids", "").split(";") and g6id not in EXTRA_V6[o]:
                    EXTRA_V6[o].append(g6id)
    twins = sorted(set(twins))
    if twins:
        ALIAS[gid] = twins[0]
    removed[gid] = ("removed: on a masked redundant contig (duplicate of chromosome sequence)", ";".join(twins))
    log(gid, "mask", "removed", ";".join(twins))


def similar(a, b):
    """rough identity of two proteins (difflib ratio: 2 x matches / total length); 0 when one is missing"""
    import difflib
    if not a or not b:
        return 0.0
    return difflib.SequenceMatcher(None, a, b, autojunk=False).ratio()


def tandem_copies(piece_ids, merged_prot):
    """Do the 'pieces' look like full-length copies of the same gene instead of parts of one gene? True when
      - the merged protein is no longer than 1.15 x the longest piece although a second piece is at least 60 % as long
        as the merged protein, and the two longest pieces are similar to each other (one copy swallowed the other); or
      - the two longest pieces are near-identical and of similar length (similarity >= 0.7, the shorter at least 70 % as
        long as the longer): two copies joined end to end.
    Returns (bool, text)."""
    ps = sorted((R19PROT.get(p, "") for p in piece_ids), key=len, reverse=True)
    if len(ps) < 2 or not ps[1] or not merged_prot:
        return False, ""
    m = len(merged_prot)
    sim = similar(ps[0], ps[1])
    if (m <= 1.15 * len(ps[0]) and len(ps[1]) >= 0.6 * m and sim >= 0.4) or (sim >= 0.7 and len(ps[1]) >= 0.7 * len(ps[0])):
        return True, (f"the pieces look like copies of one gene, not parts of it: merged protein {m} aa, pieces "
                      f"{';'.join(str(len(x)) for x in ps)} aa, similarity of the two longest {sim:.2f}")
    return False, ""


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
    # a piece on a masked contig stands for its chromosomal copy
    pieces = list(dict.fromkeys(ALIAS.get(p, p) for p in r["v5_gene_ids"].split(";") if p))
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
        elif len(inside) == 1:
            # one r1.9 gene only: one of several listed pieces, a v6 model rebuilt for a single v5 gene, or pieces on a
            # masked contig that stand for one chromosomal gene. This is a replacement, not a merge. It is accepted
            # when the v6 model is clearly longer (the v5 model is truncated) or the v5 model does not survive the
            # corrected sequence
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
    rev = None
    if ok and len(inside) >= 2 and merge_bar(inside):
        ok, why = False, merge_bar(inside)
    if ok and len(inside) >= 2:
        # release 2: the audit of the release-1 merges, and a guard against fusing tandem copies of a gene
        rev = MREV.get(";".join(sorted(inside)))
        if rev and (rev["audit_verdict"] in ("FALSE", "NOT_A_SPLIT") or
                    (rev["evidence_tier"][:2] in ("D:", "C:", "B2") and rev["manual_verdict"] not in ("TRUE", "PLAUSIBLE", "OK_REDUNDANT"))):
            ok = False
            why = "audit: " + ({"FALSE": "false merge", "NOT_A_SPLIT": "not a split gene"}.get(rev["audit_verdict"])
                               or "contradicted by independent evidence and not confirmed") + f" [{rev['evidence_tier']}]"
        else:
            rept = next(t for t in g6.txs if t.id == r["representative_transcript"])
            mp = protein(g6.seqid, rept.cds, g6.strand)
            bad, txt = tandem_copies(inside, mp)
            longest = max(len(R19PROT.get(q, "").rstrip("*")) for q in inside)
            if bad:
                ok, why = False, txt
            elif len(mp) < longest:
                ok, why = False, f"the merged protein ({len(mp)} aa) is shorter than one of its pieces ({longest} aa)"
    if not ok:
        n_merge["rejected: " + re.sub(r"[0-9.]+", "#", why.split(" [")[0].split(": merged protein")[0].split(" (")[0])] += 1
        log(g6id, "merge", "rejected", why)
        continue
    left_out = [p for p in pieces if p not in inside]
    if len(inside) == 1:
        g = final[inside[0]]
        g.txs = make_txs(g.id, g6)
        g.origin, g.v6 = "adopted", g6id
        g.change.append("model replaced by the longer v6 model (v5 model truncated)"
                        if CHK.get(g.id, {}).get("status") not in ("disrupted", "invalid_both")
                        else "model replaced by the v6 model (v5 model disrupted by a sequence correction)")
        claimed[g.id] = g6id
        add_index(g)
        n_merge["accepted: one piece covered (model replaced)"] += 1
        log(g.id, "merge", "accepted", f"{g6id} replaces the model of {g.id}"
            + (f"; pieces not covered: {';'.join(left_out)}" if left_out else ""))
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
    ng.merge_support = rev["evidence_tier"] if rev else "not assessed in the audit (new in release 2)"
    for p in live:
        claimed[p] = g6id
        if p != mid:
            removed[p] = (f"merged into {mid}", mid)
        del final[p]
    final[mid] = ng
    add_index(ng)
    n_merge["accepted" + (" (some listed pieces not covered)" if left_out else "")] += 1
    log(mid, "merge", "accepted", f"{g6id} <- {';'.join(live)}" + (f"; pieces not covered: {';'.join(left_out)}" if left_out else ""))

# ---------------------------------------------------------------- RefSeq models on the corrected genome (release 2)
def load_refseq():
    """NCBI RefSeq mRNAs of the v5 assembly, lifted to the corrected genome. Gnomon models that repair a frameshift are
    written as two CDS segments around the repaired base; after lifting, segments at most 2 bp apart are joined, so a
    model whose repair matches a correction made here becomes a normal CDS."""
    acc = {}
    for l in open(CFG["refseq_assembly_report"]):
        if not l.startswith("#"):
            f = l.rstrip("\n").split("\t")
            acc[f[6]] = f[0]
    tx = {}
    for l in gzip.open(CFG["refseq_gff"], "rt"):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or acc.get(f[0]) not in G or f[2] not in ("mRNA", "exon", "CDS"):
            continue
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        if f[2] == "mRNA":
            tx[a["ID"]] = dict(id=a.get("transcript_id", a["ID"]), seq=acc[f[0]], strand=f[6],
                               product=a.get("product", "").replace("%2C", ",").replace("%25", "%"), exons=[], cds=[], prot="")
        elif a.get("Parent") in tx:
            tx[a["Parent"]]["exons" if f[2] == "exon" else "cds"].append((int(f[3]), int(f[4])))
            if f[2] == "CDS":
                tx[a["Parent"]]["prot"] = a.get("protein_id", "")
    return {k: v for k, v in tx.items() if v["cds"]}


def lift_segments(seqid, segs):
    out = []
    for a, b in sorted(segs):
        s, e = EMAP.feature(seqid, a - 1, b)
        if e > s:
            if out and s + 1 - out[-1][1] - 1 < 10:      # no real intron is this short: a leftover of a frameshift repair
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s + 1, e])
    return [tuple(x) for x in out]


RS = load_refseq()
RSPROT = read_fasta(CFG["refseq_proteins"])
RS_BY_PROT = collections.defaultdict(list)
RS_IDX = collections.defaultdict(list)
for k, t in RS.items():
    t["lcds"] = lift_segments(t["seq"], t["cds"])
    if t["lcds"]:
        RS_BY_PROT[t["prot"]].append(k)
        RS_IDX[(t["seq"], t["strand"])].append((t["lcds"][0][0], t["lcds"][-1][1], k))
for k in RS_IDX:
    RS_IDX[k].sort()
RS_START = {k: [x[0] for x in v] for k, v in RS_IDX.items()}
RS_LONGEST = max(x[1] - x[0] for v in RS_IDX.values() for x in v) + 1


def refseq_model(k):
    """the RefSeq model k on the corrected genome: ((exons, cds, protein), '') when its CDS is a valid ORF there and
    encodes the RefSeq protein (similarity >= 0.97); else (None, reason)"""
    t = RS[k]
    cds = t["lcds"]
    cs = cds_seq(t["seq"], cds, t["strand"])
    if orf_status(cs) != "ok":
        return None, f"RefSeq CDS is not a valid ORF on the corrected sequence ({orf_status(cs)})"
    p, ref = translate(cs).rstrip("*"), RSPROT.get(t["prot"], "")
    # Gnomon writes a repaired frameshift by skipping two genomic bases, so its protein can lack one residue per repair:
    # compare by alignment, not position by position
    same = 1.0 if p == ref else similar(p, ref)
    if same < 0.97:
        return None, f"protein differs from the RefSeq protein ({same:.2f})"
    exons = lift_segments(t["seq"], t["exons"])
    return (exons, cds, p), ""


def refseq_at(seqid, strand, cds_iv):
    """RefSeq mRNAs whose lifted CDS overlaps the given CDS intervals, best overlap first"""
    v, starts = RS_IDX.get((seqid, strand), []), RS_START.get((seqid, strand), [])
    lo, hi = cds_iv[0][0], cds_iv[-1][1]
    i = bisect.bisect_left(starts, lo - RS_LONGEST)
    out = []
    while i < len(v) and v[i][0] <= hi:
        if v[i][1] >= lo:
            x = ovl(merge(RS[v[i][2]]["lcds"]), cds_iv)
            if x:
                out.append((x, v[i][2]))
        i += 1
    return [k for x, k in sorted(out, reverse=True)]


def refseq_tx(gid, k, model):
    exons, cds, p = model
    t = RS[k]
    return Tx(f"{gid}.1", "mRNA", exons, cds, {"source_transcript": t["id"], "evidence": "RefSeq model", "refseq_protein": t["prot"],
                                              "refseq_product": t["product"]}, "refseq")


# ---------------------------------------------------------------- 2b. split genes that RefSeq and Mt4.0 have as one gene
# groups of r1.9 genes spanned by one RefSeq mRNA where Mt4.0 also has one gene, not merged by a v6 model above
for r in SPLITCAND:
    pieces = list(dict.fromkeys(ALIAS.get(p, p) for p in r["r19_genes"].split(";") if p))
    if len(pieces) < 2 or not all(p in final and final[p].origin == "r1.9" and R19TYPE.get(p) == "mRNA" for p in pieces):
        continue
    key = ";".join(sorted(pieces))
    rev = MREV.get(key)
    if rev and (rev["audit_verdict"] in ("FALSE", "NOT_A_SPLIT") or rev["evidence_tier"][:2] in ("D:", "C:", "B2")):
        log(key, "merge_refseq", "rejected", "audit of the release-1 merge of these pieces: " + (rev["audit_verdict"] or rev["evidence_tier"]))
        continue
    if merge_bar(pieces):
        n_merge["RefSeq/Mt4.0 candidate not merged"] += 1
        log(key, "merge_refseq", "rejected", merge_bar(pieces))
        continue
    done, why = False, "no RefSeq model for these proteins"
    for prot in r["refseq_proteins"].split(","):
        for k in RS_BY_PROT.get(prot, []):
            t = RS[k]
            model, why = refseq_model(k)
            if not model:
                continue
            exons, cds, p = model
            if not all(final[q].seqid == t["seq"] and final[q].strand == t["strand"] and ovl(final[q].cds_iv(), merge(cds)) > 0 for q in pieces):
                why = "the RefSeq CDS does not overlap every piece"
                continue
            bad, why = tandem_copies(pieces, p)
            if bad:
                continue
            longest = max(len(R19PROT.get(q, "").rstrip("*")) for q in pieces)
            if len(p) < longest:
                why = f"the merged protein ({len(p)} aa) is shorter than one of its pieces ({longest} aa)"
                continue
            clash = [o for o in sorted(neighbours(t["seq"], t["strand"], exons[0][0], exons[-1][1]))
                     if o not in pieces and final[o].cds_iv() and ovl(final[o].cds_iv(), merge(cds)) > 0]
            if clash:
                why = f"overlaps the CDS of {clash[0]}"
                continue
            start = cds[0][0] if t["strand"] == "+" else cds[-1][1]
            holder = [q for q in pieces if any(a <= start <= b for a, b in final[q].cds_iv())]
            mid = holder[0] if holder else sorted(pieces, key=lambda q: final[q].span()[0] if t["strand"] == "+" else -final[q].span()[1])[0]
            ng = Gene(mid, t["seq"], t["strand"], dict(final[mid].attrs), "rs_merged")
            ng.gtype, ng.cls, ng.extra, ng.v6 = "gene", "protein_coding", [], ""
            ng.txs = [refseq_tx(mid, k, model)]
            ng.change = ["merged split gene (RefSeq model; Mt4.0 has one gene)"]
            ng.merged_from = pieces
            ng.merge_support = "RefSeq and Mt4.0 have one gene (" + r["mt4_gene"] + ")"
            for q in pieces:
                claimed[q] = k
                if q != mid:
                    removed[q] = (f"merged into {mid}", mid)
                del final[q]
            final[mid] = ng
            add_index(ng)
            n_merge["accepted (RefSeq model; Mt4.0 has one gene)"] += 1
            log(mid, "merge_refseq", "accepted", f"{t['id']} / {t['prot']} <- {';'.join(pieces)}")
            done = True
            break
        if done:
            break
    if not done:
        n_merge["RefSeq/Mt4.0 candidate not merged"] += 1
        log(key, "merge_refseq", "rejected", why)

# ---------------------------------------------------------------- 3. disrupted / invalid v5 models
v6_by_v5 = collections.defaultdict(list)
for g6id, r in V6T.items():
    for p in r["v5_gene_ids"].split(";"):
        if p:
            v6_by_v5[p].append(g6id)
for gid, xs in EXTRA_V6.items():         # the chromosomal twin of a masked-contig gene inherits its v6 counterpart
    for x in xs:
        if x not in v6_by_v5[gid]:
            v6_by_v5[gid].append(x)
MAXGAP = 500                             # largest distance between two CDS that are read as one (bp)


def read_through(up, dn):
    """two adjacent genes of one strand read as one: the CDS of the 5' gene `up` continued, without an intron, into the
    CDS of the 3' gene `dn`. -> (exons, cds, protein) when that is one complete open reading frame on the corrected
    sequence (start codon, no internal stop, stop codon); else None"""
    a, b = (up.txs[0], dn.txs[0]) if up.strand == "+" else (dn.txs[0], up.txs[0])       # a lies left of b
    if not a.cds or not b.cds or a.cds[-1][1] >= b.cds[0][0] or b.cds[0][0] - a.cds[-1][1] - 1 > MAXGAP:
        return None
    cds = a.cds[:-1] + [(a.cds[-1][0], b.cds[0][1])] + b.cds[1:]
    nt = cds_seq(up.seqid, cds, up.strand)
    if orf_status(nt) != "ok" or nt[:3] != "ATG" or nt[-3:] not in ("TAA", "TAG", "TGA"):
        return None
    ea = next((e for e in a.exons if e[0] <= a.cds[-1][1] <= e[1]), None)
    eb = next((e for e in b.exons if e[0] <= b.cds[0][0] <= e[1]), None)
    if ea is None or eb is None:
        return None
    exons = [e for e in a.exons if e[1] < ea[0]] + [(ea[0], eb[1])] + [e for e in b.exons if e[0] > eb[1]]
    return exons, cds, translate(nt).rstrip("*")


def partner_coding(o):
    """is the r1.9 gene o protein-coding by evidence other than its own model? -> text or ''"""
    if "protein_coding" in MAP.get(o, {}).get("v6_classes", "").split(";"):
        return f"{o} is protein-coding by the v6 assessment"
    if coding_evidence(o):
        return f"{o}: " + coding_evidence(o)
    if V5T.get(o, {}).get("curated_name", "").strip():
        return f"{o} is a curated gene ({V5T[o]['curated_name'].strip()})"
    return ""


n_adopt = collections.Counter()
for gid, g in list(final.items()):
    if final.get(gid) is not g or g.origin != "r1.9" or gid not in CHK or CHK[gid]["status"] not in ("disrupted", "invalid_both"):
        continue
    cands = [x for x in v6_by_v5.get(gid, []) if V6T[x]["gene_class"] == "protein_coding"
             and V6T[x]["relation_to_v5"] in ("same", "modified", "v5 model (lifted)", "rebuilt", "merged (v5 split fixed)")]
    done, tried = False, []
    for g6id in cands:
        ok, why = lift_ok(g6id)
        g6 = L6.get(g6id)
        if ok and (g6.seqid != g.seqid or g6.strand != g.strand or ovl(g6.cds_iv(), g.cds_iv() or g.exon_iv()) == 0):
            ok, why = False, "projection does not overlap the v5 gene"
        pieces = []
        if ok:
            s, e = g6.span()
            clash = [o for o in sorted(neighbours(g6.seqid, g6.strand, s, e))
                     if o != gid and final[o].cds_iv() and ovl(final[o].cds_iv(), g6.cds_iv()) > 0]
            # pieces of one split gene (second build of release 2): every gene the projected model runs into is an r1.9
            # gene that loses its own reading frame on the corrected sequence and has this same v6 gene as counterpart
            same = [o for o in clash if final[o].origin == "r1.9" and R19TYPE.get(o) == "mRNA"
                    and CHK.get(o, {}).get("status") in ("disrupted", "invalid_both") and g6id in v6_by_v5.get(o, [])]
            if len(same) < len(clash):
                ok, why = False, f"overlaps the CDS of {[o for o in clash if o not in same][0]}"
            elif clash:
                pieces = sorted([gid] + same, key=lambda q: final[q].span()[0])
                rept = next(t for t in g6.txs if t.id == V6T[g6id]["representative_transcript"])
                mp = protein(g6.seqid, rept.cds, g6.strand)
                bad, txt = tandem_copies(pieces, mp)
                longest = max(len(R19PROT.get(q, "").rstrip("*")) for q in pieces)
                rev = MREV.get(";".join(sorted(pieces)))
                if merge_bar(pieces):
                    ok, why = False, merge_bar(pieces)
                elif rev and rev["audit_verdict"] in ("FALSE", "NOT_A_SPLIT"):
                    ok, why = False, "audit of the release-1 merge of these pieces: " + rev["audit_verdict"]
                elif bad:
                    ok, why = False, txt
                elif len(mp) < longest:
                    ok, why = False, f"the merged protein ({len(mp)} aa) is shorter than one of its pieces ({longest} aa)"
        if ok and pieces:
            start = rept.cds[0][0] if g6.strand == "+" else rept.cds[-1][1]
            holder = [q for q in pieces if any(a <= start <= b for a, b in final[q].cds_iv())]
            mid = holder[0] if holder else sorted(pieces, key=lambda q: final[q].span()[0] if g6.strand == "+" else -final[q].span()[1])[0]
            ng = Gene(mid, g6.seqid, g6.strand, dict(final[mid].attrs), "merged")
            ng.gtype, ng.cls, ng.extra = "gene", "protein_coding", []
            ng.txs = make_txs(mid, g6)
            ng.v6 = g6id
            ng.change = ["merged split gene (every piece loses its reading frame on the corrected sequence; one v6 model covers them)"]
            ng.merged_from = pieces
            ng.merge_support = ("the pieces share one v6 model that is intact on the corrected sequence, and each piece loses its own "
                                "reading frame there")
            for q in pieces:
                if q != mid:
                    removed[q] = (f"merged into {mid}", mid)
                del final[q]
            final[mid] = ng
            add_index(ng)
            n_adopt["pieces merged (one v6 model over pieces that all lose their reading frame)"] += 1
            log(mid, "adopt", "accepted", f"{g6id} <- {';'.join(pieces)} (merged: every piece is disrupted)")
            done = True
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
        tried.append(f"v6 model {g6id}: {why}")
    if final.get(gid) is not g:
        continue                                   # merged with the other pieces above
    if not done and g.cds_iv():
        # release 2: the NCBI RefSeq model of the locus, when it is a valid ORF on the corrected sequence and encodes
        # the RefSeq protein (Gnomon often repaired the same frameshift)
        for k in refseq_at(g.seqid, g.strand, g.cds_iv()):
            model, why = refseq_model(k)
            if model:
                exons, cds, p = model
                clash = [o for o in sorted(neighbours(g.seqid, g.strand, exons[0][0], exons[-1][1]))
                         if o != gid and final[o].cds_iv() and ovl(final[o].cds_iv(), merge(cds)) > 0]
                if clash:
                    model, why = None, f"overlaps the CDS of {clash[0]}"
            if model:
                g.txs = [refseq_tx(gid, k, model)]
                g.origin, g.v6 = "rs_adopted", ""
                g.change.append("model replaced by the RefSeq model (v5 model disrupted by a sequence correction)"
                                if CHK[gid]["status"] == "disrupted" else "model replaced by the RefSeq model (v5 CDS invalid)")
                add_index(g)
                n_adopt["adopted (RefSeq model)"] += 1
                log(gid, "adopt_refseq", "accepted", f"{RS[k]['id']} / {RS[k]['prot']}")
                done = True
                break
            log(gid, "adopt_refseq", "rejected", f"{RS[k]['id']}: {why}")
            tried.append(f"RefSeq model {RS[k]['id']}: " + (why.replace("RefSeq CDS is not", "not").replace("overlaps", "intact on the corrected sequence, but overlaps")))
    if not done and gid in REFIT:
        # release 2: the CDS re-fitted on the corrected sequence by protein-to-genome alignment (C5b). The transcript
        # keeps the r1.9 exons outside the new CDS span (its UTRs).
        rf = REFIT[gid]
        cds = sorted(tuple(map(int, x.split("-"))) for x in rf["cds"].split(","))
        cs = cds_seq(g.seqid, cds, g.strand)
        why, pieces = "", []
        if rf["seqid"] != g.seqid or rf["strand"] != g.strand or orf_status(cs) != "ok" or cs[:3] != "ATG":
            why = "the re-fitted CDS is not a complete ORF on this genome"
        else:
            clash = [o for o in sorted(neighbours(g.seqid, g.strand, cds[0][0], cds[-1][1]))
                     if o != gid and final[o].cds_iv() and ovl(final[o].cds_iv(), cds) > 0]
            if clash:
                # pieces of one split gene: every gene the new CDS runs into is itself disrupted and its own re-fit
                # is this same CDS (from a RefSeq or v6 protein)
                same = [o for o in clash if o in REFIT and REFIT[o]["cds"] == rf["cds"] and final[o].origin == "r1.9" and R19TYPE.get(o) == "mRNA"]
                pieces = sorted([gid] + same, key=lambda q: final[q].span()[0])
                rf = max((REFIT[q] for q in pieces), key=lambda r: (float(r["identity"]) * float(r["coverage"]), r["template_kind"] == "refseq"))
                if rf["template_kind"] == "r1.9":
                    same = []
                rev = MREV.get(";".join(sorted(pieces)))
                bad, txt = tandem_copies(pieces, rf["protein"])
                if len(same) != len(clash):
                    why, pieces = f"overlaps the CDS of {[o for o in clash if o not in same][0]}", []
                elif bad:
                    why, pieces = txt, []
                elif rev and rev["audit_verdict"] in ("FALSE", "NOT_A_SPLIT"):
                    why, pieces = "audit of the release-1 merge of these pieces: " + rev["audit_verdict"], []
        if not why and pieces:
            start = cds[0][0] if g.strand == "+" else cds[-1][1]
            holder = [q for q in pieces if any(a <= start <= b for a, b in final[q].cds_iv())]
            mid = holder[0] if holder else (pieces[0] if g.strand == "+" else pieces[-1])
            lo, hi = cds[0][0], cds[-1][1]
            allex = [x for q in pieces for x in final[q].txs[0].exons]
            ex = merge([(a, min(b, lo - 1)) for a, b in allex if a < lo] + cds + [(max(a, hi + 1), b) for a, b in allex if b > hi])
            if rf["template_kind"] == "refseq":
                ng = Gene(mid, g.seqid, g.strand, dict(final[mid].attrs), "rs_merged")
                ng.v6 = ""
                ng.txs = [Tx(f"{mid}.1", "mRNA", ex, cds, {"source_transcript": rf["template"], "refseq_protein": rf["template"],
                                                            "evidence": "RefSeq protein aligned to the corrected sequence",
                                                            "refseq_product": IND.get(gid, {}).get("ncbi_product", "")}, "refseq")]
            else:
                ng = Gene(mid, g.seqid, g.strand, dict(final[mid].attrs), "merged")
                ng.v6 = rf["template"].rsplit(".", 1)[0]
                ng.txs = [Tx(f"{mid}.1", "mRNA", ex, cds, {"source_transcript": rf["template"],
                                                            "evidence": "v6 protein aligned to the corrected sequence"}, "v6")]
            ng.gtype, ng.cls, ng.extra = "gene", "protein_coding", []
            ng.change = ["merged split gene (every piece loses its reading frame on the corrected sequence; CDS from the "
                         + ("RefSeq" if rf["template_kind"] == "refseq" else "v6") + " protein aligned to the corrected sequence)"]
            ng.merged_from = pieces
            ng.merge_support = f"the pieces re-fit to one protein on the corrected sequence ({rf['template']}, identity {float(rf['identity']):.3f})"
            for q in pieces:
                if q != mid:
                    removed[q] = (f"merged into {mid}", mid)
                del final[q]
            final[mid] = ng
            add_index(ng)
            n_adopt["pieces merged (re-fitted to one protein)"] += 1
            log(mid, "refit", "accepted", f"merged {';'.join(pieces)}: {rf['template_kind']} {rf['template']}")
            continue
        if not why:
            old = g.txs[0]
            lo, hi = cds[0][0], cds[-1][1]
            ex = merge([(a, min(b, lo - 1)) for a, b in old.exons if a < lo] + cds + [(max(a, hi + 1), b) for a, b in old.exons if b > hi])
            g.txs = [Tx(old.id, "mRNA", ex, cds, dict(old.attrs), "r1.9")]
            g.refit = rf
            tname = {"refseq": "the RefSeq protein " + rf["template"], "v6": "the v6 protein " + rf["template"],
                     "r1.9": "the gene's own r1.9 protein"}[rf["template_kind"]]
            g.refit_text = (f"CDS re-fitted to the corrected sequence by aligning {tname} (identity {float(rf['identity']):.3f}, "
                            f"coverage {float(rf['coverage']):.2f}; {rf['protein_aa']} aa, r1.9 model {rf['r19_protein_aa']} aa"
                            + (f"; {rf['adjusted']}" if rf.get("adjusted") else "") + ")")
            g.change.append("CDS re-fitted to the corrected sequence (v5 CDS disrupted by a sequence correction)"
                            if CHK[gid]["status"] == "disrupted" else "CDS re-fitted (v5 CDS invalid)")
            add_index(g)
            n_adopt["CDS re-fitted (protein-to-genome alignment)"] += 1
            log(gid, "refit", "accepted", f"{rf['template_kind']} {rf['template']}")
            done = True
        else:
            log(gid, "refit", "rejected", why)
            tried.append(f"re-fitted CDS: {why}")
    det = [x.rsplit(":", 1)[1] for x in CHK[gid].get("corrections_in_cds_detail", "").split("; ") if x]
    lv = collections.Counter(det)
    corr_text = ("corrections in the CDS: " + ", ".join(f"{n} supported by {k}" for k, n in sorted(lv.items()))) if det else ""
    if not done and g.cds_iv() and CHK[gid]["status"] == "disrupted":
        # release 2 (review): did the correction heal a split gene? This CDS and that of the adjacent gene, read as one
        cand = []
        s, e = g.span()
        for o in sorted(neighbours(g.seqid, g.strand, s - 2000, e + 2000)):
            og = final[o]
            if o == gid or og.origin != "r1.9" or R19TYPE.get(o) != "mRNA" or not og.cds_iv():
                continue
            up, dn = (g, og) if (g.span()[0] < og.span()[0]) == (g.strand == "+") else (og, g)
            rt = read_through(up, dn)
            if rt:
                cand.append((len(rt[2]), o, up, dn, rt))
        if cand:
            n_aa, o, up, dn, (exons, cds, prot) = max(cand, key=lambda x: (x[0], x[1]))
            pieces = [up.id, dn.id]
            pev = partner_coding(o)
            note = merge_bar(pieces) or (tandem_copies(pieces, prot)[1] if tandem_copies(pieces, prot)[0] else "") or \
                ("" if pev else f"{o} is not protein-coding by the v6 assessment or by independent evidence")
            if not note:
                mid = up.id
                old = final[mid].txs[0]
                ng = Gene(mid, g.seqid, g.strand, dict(final[mid].attrs), "rt_merged")
                ng.gtype, ng.cls, ng.extra, ng.v6 = "gene", "protein_coding", [], ""
                ng.txs = [Tx(old.id, "mRNA", exons, cds, dict(old.attrs), "r1.9")]
                ng.change = ["merged split gene (a sequence correction joins the reading frames of the pieces)"]
                ng.merged_from = pieces
                ng.merge_support = (f"the pieces form one open reading frame on the corrected sequence ({n_aa} aa; {corr_text}); " + pev)
                for q in pieces:
                    claimed[q] = "read-through"
                    if q != mid:
                        removed[q] = (f"merged into {mid}", mid)
                    del final[q]
                final[mid] = ng
                add_index(ng)
                n_adopt["pieces merged (one reading frame on the corrected sequence)"] += 1
                log(mid, "read_through", "accepted", f"{';'.join(pieces)}: {n_aa} aa")
                continue
            tried.append(f"one open reading frame of {n_aa} aa with the adjacent gene {o}; not merged: {note}")
            log(gid, "read_through", "rejected", f"{o}: {note}")
    if not done:
        g.corr_text = corr_text
        g.flags.append("CDS disrupted by sequence correction; no valid replacement model" if CHK[gid]["status"] == "disrupted"
                       else "CDS invalid (frameshift or internal stop) in v5 and on the corrected sequence")
        g.change.append("CDS disrupted by sequence correction (kept as non-coding)" if CHK[gid]["status"] == "disrupted" else "")
        g.disrupted = True
        g.tried = "; ".join(dict.fromkeys(tried))
        n_adopt["no replacement"] += 1

# ---------------------------------------------------------------- 4. isoforms
def frame_map(cds, strand):
    """genome position -> codon position (0, 1, 2) for every base of a CDS"""
    d, off = {}, 0
    for a, b in (sorted(cds) if strand == "+" else sorted(cds, reverse=True)):
        for q in (range(a, b + 1) if strand == "+" else range(b, a - 1, -1)):
            d[q] = off % 3
            off += 1
    return d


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
    own_frames = frame_map(g.txs[0].cds, g.strand)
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
            fr = frame_map(t.cds, g.strand)
            if sum(1 for q, ph in own_frames.items() if fr.get(q) == ph) < 30:
                n_iso["rejected: CDS not in the reading frame of the gene"] += 1
                continue
            ref6 = V6PROT.get(t.id, "").rstrip("*.")
            if ref6:
                p6 = protein(g.seqid, t.cds, g.strand)
                if p6 != ref6 and sum(x == y for x, y in zip(p6, ref6)) / max(len(p6), len(ref6)) < 0.98:
                    n_iso["rejected: protein differs from the v6 protein"] += 1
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
                     and not (og.cds_iv() and ovl(og.cds_iv(), cds6 or ex6)))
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
# IDs for new genes: a gene that release 1 already had keeps its ID (MtrunA17c_<Chr>g<number>, numbered in steps of 10
# in position order); genes that are new in release 2 get the next free numbers of their sequence
per_seq = collections.defaultdict(list)
for k in [k for k in final if k.startswith("__new_")]:
    per_seq[final[k].seqid].append(k)
used = set(OLDNEW.values())
for seq, ks in per_seq.items():
    tag = seq.replace("MtrunA17", "")
    nxt = max([int(x.rsplit("g", 1)[1]) for x in used if x.startswith(f"MtrunA17c_{tag}g")] or [0])
    for k in sorted(ks, key=lambda k: final[k].span()[0]):
        g = final.pop(k)
        old = OLDNEW.get(g.v6, "")
        if old and old.startswith(f"MtrunA17c_{tag}g") and old not in final:
            g.id = old
        else:
            nxt += 10
            g.id = f"MtrunA17c_{tag}g{nxt:06d}"
            g.change.append("not in release 1")
        for j, t in enumerate(g.txs, 1):
            t.id = f"{g.id}.{j}"
        final[g.id] = g

# ---------------------------------------------------------------- 5b. coding models entered by hand (data/manual_models.tsv)
for r in MANUAL:
    gid = r["gene_id"]
    g = final.get(gid)
    if g is None or g.origin != "r1.9":
        log(gid, "manual", "skipped", "gene not present as an r1.9 model")
        continue
    cds = []
    for seg in r["cds_v5"].split(","):
        a, b = seg.split("-")
        s_, e_ = EMAP.feature(g.seqid, int(a) - 1, int(b))
        cds.append((s_ + 1, e_))
    pr = protein(g.seqid, cds, g.strand)
    if orf_status(cds_seq(g.seqid, cds, g.strand)) != "ok" or pr != r["protein"]:
        log(gid, "manual", "rejected", "the CDS does not encode the expected protein on the corrected sequence")
        continue
    t = g.txs[0]
    t.type, t.cds = "mRNA", sorted(cds)
    g.manual = r
    g.change.append(r["change"])
    log(gid, "manual", "accepted", r["note"])

# ---------------------------------------------------------------- 6. classes and labels
CODING_FIX = re.compile(r"lifted v\d CDS has a frameshift or in-frame stop codon on v\d")
# transposon domains and names as in pipeline/t2t/T7_assemble.py, minus the false triggers found by the audit
TE_PFAM = {"RVT_1", "RVT_2", "RVT_3", "zf-RVT", "Retrotran_gag_2", "Retrotran_gag_3", "Retrotrans_gag", "MULE", "Pol_BBD",
           "SH3_retrovirus", "RVP_2", "RT_RNaseH", "RT_RNaseH_2", "Transposase_21", "Transposase_23", "Transposase_24",
           "Transposase_28", "gag_pre-integrs", "rve", "Integrase_H2C2", "hAT-like_RNase-H", "Ty3_capsid", "gag-asp_proteas",
           "Plant_tran", "Transposase_mut", "DBD_Tnp_Mut", "Retrotransp-rel", "UBN2", "UBN2_2", "UBN2_3", "DUF4216", "DUF4218",
           "Transpos_assoc", "Helitron_like_N", "Tnp_P_element", "DDE_Tnp_1", "DDE_Tnp_1_7", "Transposase_1", "HTH_Tnp_Tc5",
           "PEG10_N-capsid", "Dimer_Tnp_hAT", "DDE_Tnp_4", "Exo_endo_phos_2"}          # without RNase_H2-Ydr279 (RNase H2 subunit B)
TE_DESC = re.compile(r"transpos|retrotranspos|retrovirus-related|gag-pol|\bgag\b|polyprotein|reverse transcriptase|"
                     r"RNA-directed DNA polymerase|integrase|\bTy3\b|\bTy1\b|copia|gypsy|LINE-1|\bMULE\b|helitron|"
                     r"En/Spm|CACTA|hAT family|\bhAT\b|MuDR|Mutator|\bzf-RVT\b|non-LTR|TY3-I", re.I)
NOT_TE = re.compile(r"telomerase|polyprotein of EF-Ts|EF-Ts|ribonuclease H2 subunit", re.I)   # host genes the names above catch
PRECEDENCE = ["pseudogene", "gene_fragment", "transposable_element", "lncRNA_candidate", "unsupported_orf"]
n_cls = collections.Counter()
n_rule = collections.Counter()


def v5_label(v5r, g):
    return dict(description=v5r.get("corrected_description", g.attrs.get("description", "")), confidence=v5r.get("confidence", ""),
                dna_binding_tf=v5r.get("dna_binding_tf", ""), tf_family=v5r.get("tf_family", ""),
                dapseq_recommendation=g.attrs.get("dapseq_recommendation", ""), tf_dapseq_caveat=v5r.get("tf_dapseq_caveat", ""),
                curated_name=v5r.get("curated_name", ""), gene_model_flag=v5r.get("gene_model_flag", ""),
                best_swissprot=v5r.get("best_swissprot", ""), best_arabidopsis=v5r.get("best_arabidopsis", ""),
                ncbi_refseq=v5r.get("ncbi_refseq", ""), panther=v5r.get("panther", ""), interpro_family=v5r.get("interpro_family", ""),
                pfam_architecture=v5r.get("pfam_architecture", ""), mt4_gene_ids=v5r.get("mt4_gene_ids", ""),
                review_status=v5r.get("review_status", ""), review_rationale=v5r.get("review_rationale", ""), label_source="v5 (this project)")


for gid, g in final.items():
    v5r, m = V5T.get(gid, {}), MAP.get(gid, {})
    g.tev, g.cev, g.v6cls_raw = transcript_evidence(gid) if g.origin != "new" else "", "", ""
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
        if g.origin == "merged":
            # the kept ID keeps its own curated name; the names of the other pieces are listed with it
            names = [V5T.get(q, {}).get("curated_name", "") for q in g.merged_from]
            own = V5T.get(gid, {}).get("curated_name", "")
            others = [x for x in dict.fromkeys(names) if x and x != own]
            if own:
                lab["curated_name"] = own
            elif others:
                lab["curated_name"] = others[0]
            g.piece_names = ";".join(x for x in dict.fromkeys(names) if x)
        g.label = lab
        if g.origin != "new":
            g.cls = "protein_coding"
        continue
    if g.origin == "rt_merged":          # description of the piece with the longest protein; the kept ID keeps its name
        src = max(g.merged_from, key=lambda q: len(R19PROT.get(q, "")))
        lab = v5_label(V5T.get(src, {}), g)
        lab["curated_name"] = V5T.get(gid, {}).get("curated_name", "") or lab["curated_name"]
        lab["gene_model_flag"] = ""
        lab["label_source"] = "v5 (this project); description of the piece with the longest protein"
        g.piece_names = ";".join(x for x in dict.fromkeys(V5T.get(q, {}).get("curated_name", "").strip() for q in g.merged_from) if x)
        g.label, g.cls = lab, "protein_coding"
        continue
    if g.origin in ("rs_merged", "rs_adopted"):
        src = gid
        if g.origin == "rs_merged":      # description of the piece with the longest protein
            src = max(g.merged_from, key=lambda q: len(R19PROT.get(q, "")))
            g.piece_names = ";".join(x for x in dict.fromkeys(V5T.get(q, {}).get("curated_name", "").strip() for q in g.merged_from) if x)
        lab = v5_label(V5T.get(src, {}), g)
        t0 = g.txs[0]
        lab["curated_name"] = V5T.get(gid, {}).get("curated_name", "") or lab["curated_name"]
        lab["ncbi_refseq"] = f"{t0.attrs['refseq_protein']} | {t0.attrs['refseq_product']} | model adopted"
        lab["gene_model_flag"] = ""
        lab["label_source"] = "v5 (this project); model from NCBI RefSeq"
        g.label, g.cls = lab, "protein_coding"
        continue
    lab = v5_label(v5r, g)
    g.label = lab
    ttype = g.txs[0].type if g.txs else ""
    if getattr(g, "manual", None):
        lab["description"], lab["confidence"] = g.manual["description"], "Medium"
        lab["review_rationale"] = g.manual["note"]
        g.flags.append(g.manual["flag"])
        g.cls = "protein_coding"
        continue
    if ttype != "mRNA":
        g.cls = "ncRNA"
        continue
    st = m.get("status", "")
    v6ids = [x for x in m.get("v6_gene_ids", "").split(";") if x] + EXTRA_V6.get(gid, [])
    v6cls = [c for c in m.get("v6_classes", "").split(";") if c] or [V6T[x]["gene_class"] for x in EXTRA_V6.get(gid, []) if x in V6T]
    g.v6cls_raw = ";".join(v6cls)
    if g.seqid in ("MtrunA17CP", "MtrunA17MT") or st.startswith("organelle"):
        cls = "protein_coding"        # v6 has no organelle genomes: organelle genes are not assessed through their nuclear copies
    elif not v6cls:
        cls = "protein_coding"
        g.flags.append("no v6 counterpart (" + (st or "not assessed") + "); r1.9 biotype kept")
    elif "protein_coding" in v6cls:
        cls = "protein_coding"
    else:
        real = [c for c in v6cls if c not in ("partial_model", "readthrough")]
        if not real:
            cls = "protein_coding"
            g.flags.append(f"v6 counterpart is a {v6cls[0].replace('_', ' ')}")
        else:                          # several v6 counterparts with different classes: fixed precedence, not their order
            cls = min(real, key=lambda c: PRECEDENCE.index(c) if c in PRECEDENCE else len(PRECEDENCE))
    v6call = cls
    refit = getattr(g, "refit", None)
    intact = (CHK.get(gid, {}).get("new_orf") == "ok" or bool(refit)) and not getattr(g, "disrupted", False)
    if refit:
        g.flags.append(g.refit_text)
    g.cev = cev = coding_evidence(gid)
    if cls != "protein_coding" and intact:
        reasons = " ".join(V6T[x]["class_reason"] for x in v6ids if x in V6T)
        aa5 = len(R19PROT.get(gid, ""))
        aa6 = max([int(V6T[x]["protein_length"] or 0) for x in v6ids if x in V6T] or [0])
        rel6 = {V6T[x]["relation_to_v5"] for x in v6ids if x in V6T}
        ind = IND.get(gid, {})
        nice = cls.replace("_", " ")
        keep = ""
        if gid in CURATOR:
            keep = f"model created by the INRAE curator ({CURATOR[gid]['release']}); this project's assessment: {nice}"
        elif lab["curated_name"]:
            keep = f"v6 assessment: {nice}; kept protein_coding (curated gene with an intact ORF)"
        elif cls == "pseudogene" and refit:
            # the v6 call was made with the r1.9 CDS, which does not fit the true sequence; the re-fitted CDS does.
            # Coding needs support beyond the gene's own model: a RefSeq or v6 template, independent coding evidence,
            # a homolog or a protein domain
            sup = cev or (refit["template_kind"] in ("refseq", "v6") and "re-fitted from another annotation's protein") \
                or ((lab["best_swissprot"] or lab["best_arabidopsis"] or lab["pfam_architecture"]) and "homolog or protein domain")
            if sup:
                keep = "v6 assessment: pseudogene, made with the r1.9 CDS; the re-fitted CDS is intact; " + str(sup)
        elif cls == "pseudogene" and (CODING_FIX.search(reasons) or f"homolog {gid} " in reasons):
            keep = "v6 pseudogene call rested on a v6-specific base or on this gene's own protein; ORF intact on the corrected sequence"
        elif cls == "transposable_element":
            doms = {x.split("(")[0].strip() for x in lab["pfam_architecture"].split(";") if x.strip()}
            names = lab["description"] + " " + ind.get("ncbi_product", "")
            if NOT_TE.search(names):
                keep = "v6 assessment: transposable element, from a domain or name shared with transposons; this is a host gene"
            elif cev and not TE_DESC.search(ind.get("ncbi_product", "")) and ind.get("ncbi_product", "") \
                    and int(ind.get("legumes_with_full_length_homolog") or 0) >= 2:
                keep = "v6 assessment: transposable element; kept protein_coding: transposon-derived gene conserved in other legumes; " + cev
            elif cev and not (doms & TE_PFAM) and not TE_DESC.search(names):
                keep = "v6 assessment: transposable element (from homolog names only); kept protein_coding: " + cev
        elif cev:
            keep = f"v6 assessment: {nice}; kept protein_coding: {cev}"
        elif "modified" in rel6 and aa5 and aa6 and aa6 < 0.6 * aa5:
            keep = f"v6 assessment ({nice}) was made on a different, shorter ORF ({aa6} aa; r1.9 model {aa5} aa); r1.9 biotype kept"
        if keep:
            g.flags.append(keep)
            n_rule[keep.split(";")[0].split(":")[0][:60] + " -> protein_coding"] += 1
            cls = "protein_coding"
        elif cls == "unsupported_orf" and g.tev == "own strand" and aa5 < 100:
            cls = "lncRNA_candidate"
            g.flags.append(f"transcribed locus with an ORF of {aa5} aa and no evidence of coding")
            n_rule["unsupported ORF, transcribed, < 100 aa -> lncRNA_candidate"] += 1
    if getattr(g, "disrupted", False):
        # the r1.9 ORF does not survive the corrected sequence and neither a v6 nor a RefSeq model replaces it
        # (cev was established on the published sequence: it says what supported the r1.9 model there)
        g.flags.append(f"ORF disrupted on the corrected sequence; no valid replacement model (v6 assessment: {v6call.replace('_', ' ')})"
                       + (f"; {g.corr_text}" if getattr(g, "corr_text", "") else "")
                       + (f"; replacement models tried: {g.tried}" if getattr(g, "tried", "") else "")
                       + (f"; coding evidence for the r1.9 model on the published sequence: {cev}" if cev else ""))
        cls = "pseudogene"
    if gid in CURATOR and not any("INRAE curator" in x for x in g.flags):
        g.flags.append(f"model created by the INRAE curator ({CURATOR[gid]['release']})")
    g.cls = cls
    n_cls[cls] += 1
    if cls != "protein_coding":
        g.change.append(f"reclassified: {cls.replace('_', ' ')}")
        if lab["dna_binding_tf"] == "yes" or lab["dapseq_recommendation"]:
            lab["dapseq_recommendation"] = dapseq(cls, lab["description"], lab["dna_binding_tf"], "", "", False,
                                                  g.attrs.get("inrae_product", "")) or lab["dapseq_recommendation"]
            lab["dna_binding_tf"], lab["tf_family"] = "no", ""
# label corrections from the audit and from the expert review of the v6 gene set (data/label_fixes.tsv)
n_fix = 0
for gid, fx in LABFIX.items():
    g = final.get(gid)
    if g is None or g.origin != "r1.9":
        continue
    why = []
    for field, (value, reason) in fx.items():
        if field != "description" and g.cls != "protein_coding":
            continue                                  # TF fields only for genes that stay protein-coding
        if g.label.get(field) != value:
            g.label[field] = value
            why.append(reason)
    if why:
        n_fix += 1
        g.label["review_rationale"] = (g.label["review_rationale"] + " | " if g.label["review_rationale"] else "") + "release 2: " + "; ".join(dict.fromkeys(why))

# ---------------------------------------------------------------- write GFF3, tables
R19BT = {"mRNA": "protein_coding", "ncRNA": "ncRNA", "tRNA": "tRNA", "rRNA": "rRNA", "pre_miRNA": "miRNA"}
GTYPE = {"protein_coding": "gene", "pseudogene": "pseudogene", "transposable_element": "transposable_element_gene",
         "lncRNA": "ncRNA_gene", "ncRNA": "ncRNA_gene"}
SRC = {"r1.9": "INRAE_r1.9", "merged": "v5c_v6model", "adopted": "v5c_v6model", "new": "v5c_v6model",
       "rs_merged": "v5c_refseqmodel", "rs_adopted": "v5c_refseqmodel", "rt_merged": "INRAE_r1.9"}
GSRC = {"r1.9": "r1.9", "merged": "r1.9_merged_v6model", "adopted": "r1.9_v6model", "new": "new_from_v6",
        "rs_merged": "r1.9_merged_refseqmodel", "rs_adopted": "r1.9_refseqmodel", "rt_merged": "r1.9_merged_readthrough"}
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
    lab["curated_name"] = lab["curated_name"].strip()
    name = lab["curated_name"] or next((t.attrs.get("Name", "").split("|")[0] for t in g.txs if "|" in t.attrs.get("Name", "")), "") or gid
    gtype = GTYPE.get(cls, "gene")
    merged_from = ";".join(getattr(g, "merged_from", []))
    v6ids = getattr(g, "v6", "") or ";".join([x for x in MAP.get(gid, {}).get("v6_gene_ids", "").split(";") if x] + EXTRA_V6.get(gid, []))
    if cls == "protein_coding" and g.origin != "r1.9" and g.txs and g.txs[0].cds:
        # a model taken from v6 or RefSeq that is partial in its source stays partial here: say so
        cs0 = cds_seq(g.seqid, g.txs[0].cds, g.strand)
        part = [w for w, bad in (("start", cs0[:3] != "ATG"), ("stop", cs0[-3:] not in ("TAA", "TAG", "TGA"))) if bad]
        if part:
            g.flags.append("CDS without a " + " or ".join(part) + " codon (partial model, as in its source)")
    gattrs = {"ID": gid, "Name": name, "description": lab["description"], "gene_class": cls,
              "r19_biotype": "" if g.origin == "new" else R19BT.get(R19TYPE.get(gid, "mRNA"), "protein_coding"),
              "gene_source": "r1.9_cds_refit" if getattr(g, "refit", None) else GSRC[g.origin],
              "confidence": lab["confidence"], "dna_binding_tf": lab["dna_binding_tf"], "tf_family": lab["tf_family"],
              "dapseq_recommendation": lab["dapseq_recommendation"], "curated_name": lab["curated_name"],
              "gene_model_flag": "; ".join(x for x in [lab["gene_model_flag"]] + g.flags if x),
              "change": "; ".join(x for x in g.change if x), "merged_from": merged_from,
              "merge_support": getattr(g, "merge_support", ""), "merged_curated_names": getattr(g, "piece_names", ""),
              "v6_gene_ids": v6ids, "mt4_gene_ids": lab["mt4_gene_ids"]}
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
            if getattr(g, "manual", None):
                ta["product"] = lab["description"]
                ta["evidence"] = "CDS added in this work"
            if getattr(g, "refit", None):
                ta["evidence"] = "CDS re-fitted in this work (template: " + g.refit["template_kind"] + " " + g.refit["template"] + ")"
            if g.origin == "rt_merged":
                ta["evidence"] = "CDS of two adjacent r1.9 models read as one in this work"
        elif t.origin == "refseq":
            ta["product"] = lab["description"] if keep_cds else ""
            ta["source_transcript"] = "RefSeq " + t.attrs.get("source_transcript", "")
            ta["evidence"] = "RefSeq model " + t.attrs.get("refseq_protein", "")
        else:
            ta["product"] = lab["description"] if keep_cds else ""
            ta["source_transcript"] = "v6 " + t.attrs.get("source_transcript", "")
            ta["evidence"] = t.attrs.get("evidence", "")
        gff.append([g.seqid, "INRAE_r1.9" if t.origin == "r1.9" else "v5c_refseqmodel" if t.origin == "refseq" else "v5c_v6model", ttype,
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
                         merged_from=merged_from, merge_support=getattr(g, "merge_support", ""),
                         merged_curated_names=getattr(g, "piece_names", ""), v6_gene_ids=v6ids,
                         v6_classes=getattr(g, "v6cls_raw", "") or MAP.get(gid, {}).get("v6_classes", ""),
                         transcript_evidence=getattr(g, "tev", "") if R19TYPE.get(gid) == "mRNA" else "",
                         independent_coding_evidence=getattr(g, "cev", ""),
                         inrae_curator_model=CURATOR[gid]["release"] if gid in CURATOR else "",
                         best_swissprot=lab["best_swissprot"], best_arabidopsis=lab["best_arabidopsis"], ncbi_refseq=lab["ncbi_refseq"],
                         panther=lab["panther"], interpro_family=lab["interpro_family"], pfam_architecture=lab["pfam_architecture"],
                         mt4_gene_ids=lab["mt4_gene_ids"], ensembl_gene_id=V5T.get(gid, {}).get("ensembl_gene_id", ""),
                         genbank_protein=V5T.get(gid, {}).get("genbank_protein", ""),
                         r19_description=V5T.get(gid, {}).get("original_description", ""), review_status=lab["review_status"],
                         review_rationale=lab["review_rationale"], label_source=lab["label_source"],
                         corrections_in_cds=CHK.get(gid, {}).get("corrections_in_cds", "") if g.origin == "r1.9" else "",
                         chr=g.seqid, start=s, end=e, strand=g.strand, n_transcripts=len(g.txs), representative_transcript=rep.id,
                         protein_length=len(prot), go_ids=",".join(sorted(go))))
with open(os.path.join(OUT, f"{NAME}.gff3"), "w") as fo:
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
        ("classes of r1.9 protein-coding genes", dict(n_cls)), ("class rules of release 2", dict(n_rule)),
        ("label corrections applied", n_fix), ("final genes", len(final)),
        ("final classes", dict(collections.Counter(g.cls for g in final.values()))),
        ("final origins", dict(collections.Counter(g.origin for g in final.values()))), ("removed r1.9 genes", len(removed))]
with open(os.path.join(OUT, "summary.txt"), "w") as fo:
    for k, v in summ:
        fo.write(f"{k}: {v}\n")
        print(f"{k}: {v}")
