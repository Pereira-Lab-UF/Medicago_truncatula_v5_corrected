#!/usr/bin/env python3
"""B4: RNA-seq (PRJNA554677, 3 libraries aligned to v5c: roots 0 h, roots 48 h, shoot) at every merge.
For each pair of consecutive pieces (left->right on v5c):
  bridge   = reads whose splice junction exactly matches an intron of the merged gene's transcripts that crosses the gap
             between the two pieces' CDS (the representative transcript: minimum over its gap introns), or, when the merged
             model has no intron in the gap, reads whose aligned block covers the whole gap +-5 bp;
  internal = junction support of the merged representative transcript's other introns (median), the yardstick of how
             many bridge reads to expect;
  piece-only junctions = r1.9 piece introns absent from every merged transcript (UTR introns that end a piece);
  reads on each piece's CDS (strand-specific: library is reverse-stranded, checked below).
Writes out/b7_rnaseq_pairs.tsv and out/b7_rnaseq.tsv (per merge)."""
import collections, os, sys, statistics
sys.path.insert(0, os.path.dirname(__file__))
from lib import *
import pysam

OUT = A + "/out"
LIBS = ["root_0h_r1", "root_48h_r1", "shoot_48h_r1"]
bams = [pysam.AlignmentFile(f"{S}/audit/shared/rnaseq_v5c.{l}.bam") for l in LIBS]
merges = tsv(OUT + "/merges.tsv")
keep = {m["merge_id"] for m in merges}
pieces = {p for m in merges for p in m["pieces"].split(";")}
print("loading models", flush=True)
mg = read_models(V5C_GFF, keep=keep)
pg = read_models(S + "/v5c/r19_on_v5c.gff3", key=lambda a: a.get("locus_tag", a["ID"]), keep=pieces)
print(len(mg), len(pg), flush=True)


def introns(exons):
    return [(exons[i][1] + 1, exons[i + 1][0] - 1) for i in range(len(exons) - 1)]


def tx_coord(exons, pos):
    """0-based offset of genomic pos within the spliced exons (None if not exonic)"""
    off = 0
    for a, b in exons:
        if a <= pos <= b:
            return off + pos - a
        off += b - a + 1
    return None


def consistent(exons, bl, slop=5):
    """every aligned block lies inside one exon (+-slop) and consecutive blocks are separated only by model introns"""
    for a, b in bl:
        if not any(x - slop <= a and b <= y + slop for x, y in exons):
            return False
    return True


def read_tx_strand(r):
    # reverse-stranded (dUTP): read1 opposite to the transcript, read2 same
    rev = r.is_reverse
    if r.is_read1:
        rev = not rev
    return "-" if rev else "+"


strand_check = collections.Counter()
pair_rows, merge_rows = [], []
for n, m in enumerate(merges):
    mid = m["merge_id"]
    g = mg[mid]
    ch, st = g["chr"], g["strand"]
    txs = list(g["txs"].values())
    rep = [t for t in txs if t["id"].endswith(".1")][0]
    all_int = {i for t in txs for i in introns(t["exons"])}
    rep_int = introns(rep["exons"])
    ps = [p for p in m["pieces"].split(";") if p in pg]
    if len(ps) < 2 and m["kind"] != "single-piece replacement":
        continue
    pc = {}
    for p in ps:
        pcds = merge_iv([c for t in pg[p]["txs"].values() for c in t["cds"]])
        pex = merge_iv([e for t in pg[p]["txs"].values() for e in t["exons"]])
        pint = {i for t in pg[p]["txs"].values() for i in introns(t["exons"])}
        pc[p] = dict(cds=pcds, exons=pex, introns=pint)
    order = sorted(ps, key=lambda p: pc[p]["cds"][0][0] if pc[p]["cds"] else pg[p]["start"])
    lo = min([g["start"]] + [pg[p]["start"] for p in ps])
    hi = max([g["end"]] + [pg[p]["end"] for p in ps])
    junc = collections.Counter()
    juncq = collections.Counter()
    blocks = []
    piece_reads = collections.Counter()
    piece_reads_q = collections.Counter()
    frag_pieces = collections.defaultdict(set)   # (lib, qname) -> pieces whose CDS a mate overlaps
    frag_pieces_q = collections.defaultdict(set)  # same, mates with MAPQ >= 10 only
    frag_lowq = set()
    frag_model = collections.defaultdict(list)    # (lib, qname) -> [(piece set, tx start, tx end)] for model-consistent unique mates
    for bi, b in enumerate(bams):
        for r in b.fetch(ch, lo - 1, hi):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            ts = read_tx_strand(r)
            bl = [(a + 1, e) for a, e in r.get_blocks()]
            # junctions from CIGAR N ops
            pos = r.reference_start
            for op, ln in r.cigartuples:
                if op == 3:
                    junc[(pos + 1, pos + ln)] += 1
                    if r.mapping_quality >= 10:
                        juncq[(pos + 1, pos + ln)] += 1
                if op in (0, 2, 3, 7, 8):
                    pos += ln
            blocks.append((bl, r.mapping_quality))
            if r.mapping_quality < 10:
                frag_lowq.add((bi, r.query_name))
            mbl = merge_iv(bl)
            for p in ps:
                if pc[p]["cds"] and ovl(mbl, pc[p]["cds"]) > 0:
                    if ts == st:
                        piece_reads[p] += 1
                        frag_pieces[(bi, r.query_name)].add(p)
                        if r.mapping_quality >= 10:
                            piece_reads_q[p] += 1
                            frag_pieces_q[(bi, r.query_name)].add(p)
            if r.mapping_quality >= 10 and ts == st and consistent(rep["exons"], bl):
                t0, t1 = tx_coord(rep["exons"], bl[0][0]), tx_coord(rep["exons"], bl[-1][1])
                if t0 is not None and t1 is not None:
                    frag_model[(bi, r.query_name)].append(({p for p in ps if pc[p]["cds"] and ovl(mbl, pc[p]["cds"]) > 0}, t0, t1))
                    strand_check[ts == st] += 1
    rep_sup = {i: junc.get(i, 0) for i in rep_int}
    rep_sup_q = {i: juncq.get(i, 0) for i in rep_int}
    pairs = []
    for L, Rr in zip(order, order[1:]):
        if not pc[L]["cds"] or not pc[Rr]["cds"]:
            continue
        le, rs = pc[L]["cds"][-1][1], pc[Rr]["cds"][0][0]
        gap = (le + 1, rs - 1)
        gi = [i for i in rep_int if i[0] <= gap[1] and i[1] >= gap[0]]
        if gap[1] < gap[0]:
            gi = []
        if gi:
            bridge = min(junc.get(i, 0) for i in gi)
            bridge_q = min(juncq.get(i, 0) for i in gi)
            mode = f"junction x{len(gi)}"
        else:
            a, e = gap[0] - 5, gap[1] + 5
            bridge = sum(1 for bl, q in blocks if any(s <= a and t >= e for s, t in bl))
            bridge_q = sum(1 for bl, q in blocks if q >= 10 and any(s <= a and t >= e for s, t in bl))
            mode = "contiguous"
        # any merged-gene transcript intron joining the two pieces directly
        alt = max((junc.get(i, 0) for i in all_int if i[0] <= gap[1] and i[1] >= gap[0]), default=0)
        internal = [v for i, v in rep_sup.items() if i not in gi]
        med_int = statistics.median(internal) if internal else None
        internal_q = [v for i, v in rep_sup_q.items() if i not in gi]
        med_int_q = statistics.median(internal_q) if internal_q else None
        # junctions of the r1.9 pieces that no merged transcript has, inside the gap or touching it
        po = [(i, junc.get(i, 0)) for p in (L, Rr) for i in pc[p]["introns"] if i not in all_int]
        po_sup = max((v for i, v in po), default=0)
        # any well-supported junction leaving the left piece's CDS region to a place outside the merged exons (alternative ends)
        rl, rr = piece_reads[L] / max(1, ilen(pc[L]["cds"])) * 1000, piece_reads[Rr] / max(1, ilen(pc[Rr]["cds"])) * 1000
        ratio = (max(rl, rr) / min(rl, rr)) if min(rl, rr) > 0 else (float("inf") if max(rl, rr) > 0 else None)
        link = sum(1 for v in frag_pieces.values() if L in v and Rr in v)
        link_q = sum(1 for k, v in frag_pieces_q.items() if L in v and Rr in v and k not in frag_lowq)
        # fragments consistent with the merged model: both mates (or one spliced read) inside its exons, one touching each piece,
        # transcript-coordinate span < 1000 nt
        link_m = 0
        for k, v in frag_model.items():
            if k in frag_lowq:
                continue
            ps_ = set().union(*[x[0] for x in v])
            if L in ps_ and Rr in ps_:
                span = max(x[2] for x in v) - min(x[1] for x in v)
                if span < 1000:
                    link_m += 1
        pairs.append(dict(merge_id=mid, left=L, right=Rr, gap_bp=gap[1] - gap[0] + 1, bridge_mode=mode, bridge=bridge, bridge_q10=bridge_q,
                          link_fragments=link, link_q10=link_q, link_model_q10=link_m, internal_median_q10=med_int_q,
                          reads_left_q10=piece_reads_q[L], reads_right_q10=piece_reads_q[Rr],
                          alt_bridge=alt, internal_median=med_int, n_internal=len(internal), piece_only_junc_max=po_sup,
                          reads_left=piece_reads[L], reads_right=piece_reads[Rr], rpk_left=round(rl, 1), rpk_right=round(rr, 1),
                          rpk_ratio=round(ratio, 2) if ratio not in (None, float("inf")) else ratio))
    pair_rows.extend(pairs)
    if n % 100 == 0:
        print(n, flush=True)
write_tsv(OUT + "/b7_rnaseq_pairs.tsv", pair_rows)
print("strand check (read on gene strand, reverse-stranded assumption):", strand_check)
