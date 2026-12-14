#!/usr/bin/env python3
"""NCBI comparison, step 2: what the NCBI RefSeq annotation of the published assembly already does about the issues
that this release corrects.

NCBI does not change a submitted genome sequence (step 1 shows that it is the published one). Its annotation pipeline
can work around a sequence error in a coding region: the transcript and protein records get the base that the genome
lacks ("inserted 1 base in 1 codon"), lose a base that the genome has in excess ("deleted ..."), or read through a stop
codon ("substituted 1 base at 1 genomic stop codon"). Such models are named "LOW QUALITY PROTEIN". This script
measures how far that goes, and what NCBI's gene set already has of the annotation changes made here.

 a. NCBI's model repairs: every inserted or deleted base (from the Gap attribute of the cDNA_match features) and every
    substituted stop codon (transl_except), compared with the v5/v6 differences of this release and their decisions.
 b. The corrections of this release that lie in coding sequence, and how many of them NCBI's models work around.
 c. Every RefSeq mRNA on the corrected genome: does its CDS still encode the RefSeq protein; does a repaired model
    become a plain one (the correction and NCBI's repair are the same change); does a plain model break (it was fitted
    around the error)?
 d. Split genes merged here: does one RefSeq model already span the pieces?
 e. Genes added here: is there a RefSeq gene at the locus, and a coding one in the same frame?
 f. Classes: how NCBI annotates the r1.9 protein-coding genes that are reclassified here.
 g. Isoforms added here: does RefSeq have a transcript with the same introns?
 h. Names: RefSeq product names of the genes whose INRAE name claims a transcription factor and that are not
    DNA-binding TFs by this project's review.
 i. The unplaced contigs masked here, and the older Mt4.0 assembly at the corrected sites.

Usage: N2_annotation_overlap.py <config.tsv> ; keys:
  refseq_gff, refseq_assembly_report, refseq_proteins, v5_genome, corrected_genome, edits, differences, gff (release 2,
  corrected coordinates), gff_orig (release 2, published coordinates), genes (gene table of the assembly step),
  r19_gff (published coordinates), independent_evidence, masked_bed, out_dir
Outputs in out_dir: ncbi_model_repairs.tsv, ncbi_models_on_corrected_genome.tsv, ncbi_split_genes.tsv,
  ncbi_new_genes.tsv, ncbi_classes.tsv, ncbi_numbers.tsv (key, value: read by C8b_readme.py)
"""
import bisect
import collections
import csv
import difflib
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from v5c_lib import EditMap, orf_status, rc, read_fasta, translate  # noqa: E402

CFG = dict(l.rstrip("\n").split("\t")[:2] for l in open(sys.argv[1]) if l.strip() and not l.startswith("#"))
OUT = CFG["out_dir"]
os.makedirs(OUT, exist_ok=True)
N = collections.OrderedDict()
WINDOW = 6            # an NCBI model repair and a difference of this release are "the same site" within this distance


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def attrs(s):
    d = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v.replace("%2C", ",").replace("%3B", ";").replace("%25", "%").replace("%3D", "=")
    return d


def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [tuple(x) for x in out]


def ovl(a, b):
    """bases shared by two sorted lists of closed intervals"""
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


class Index:
    """closed intervals with a payload, per (sequence, strand); query by overlap"""

    def __init__(self):
        self.d = collections.defaultdict(list)
        self.ready = False

    def add(self, key, a, b, x):
        self.d[key].append((a, b, x))

    def query(self, key, a, b):
        if not self.ready:
            self.mx = {}
            for k, v in self.d.items():
                v.sort()
                self.mx[k] = max(y[1] - y[0] for y in v) if v else 0
            self.starts = {k: [y[0] for y in v] for k, v in self.d.items()}
            self.ready = True
        v = self.d.get(key)
        if not v:
            return []
        i = bisect.bisect_left(self.starts[key], a - self.mx[key])
        out = []
        while i < len(v) and v[i][0] <= b:
            if v[i][1] >= a:
                out.append(v[i][2])
            i += 1
        return out


def frames(cds, strand):
    """position -> codon phase (0, 1, 2) for every base of a CDS given as closed intervals"""
    d, off = {}, 0
    segs = sorted(cds) if strand == "+" else sorted(cds, reverse=True)
    for a, b in segs:
        rng = range(a, b + 1) if strand == "+" else range(b, a - 1, -1)
        for p in rng:
            d[p] = off % 3
            off += 1
    return d


# ---------------------------------------------------------------- RefSeq annotation (published coordinates)
acc2name = {}
for line in open(CFG["refseq_assembly_report"]):
    if not line.startswith("#"):
        f = line.rstrip("\n").split("\t")
        acc2name[f[6]] = {"MT": "MtrunA17MT", "Pltd": "MtrunA17CP"}.get(f[0], f[0])
RG, RT, EVENTS, STOPS = {}, {}, [], []
TX_TYPES = {"mRNA", "lnc_RNA", "transcript", "rRNA", "snoRNA", "tRNA", "snRNA"}
for line in opn(CFG["refseq_gff"]):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[0] not in acc2name:
        continue
    seq, typ, a, b, strand = acc2name[f[0]], f[2], int(f[3]), int(f[4]), f[6]
    at = attrs(f[8])
    if typ in ("gene", "pseudogene"):
        RG[at["ID"]] = dict(id=at["ID"], name=at.get("Name", ""), seq=seq, start=a, end=b, strand=strand,
                            biotype=at.get("gene_biotype", ""), tx=[], desc=at.get("description", ""))
    elif typ in TX_TYPES:
        RT[at["ID"]] = dict(id=at.get("transcript_id", at["ID"]), gene=at.get("Parent", ""), type=typ, seq=seq, strand=strand,
                            exons=[], cds=[], product=at.get("product", ""), note=at.get("Note", ""), prot="", cds_note="",
                            stops=[])
        if at.get("Parent") in RG:
            RG[at["Parent"]]["tx"].append(at["ID"])
    elif typ == "exon":
        p = at.get("Parent", "")
        if p in RT:
            RT[p]["exons"].append((a, b))
        elif p in RG:                       # exons of a pseudogene without a transcript feature
            RG[p].setdefault("exons", []).append((a, b))
    elif typ == "CDS":
        p = at.get("Parent", "")
        if p in RT:
            t = RT[p]
            t["cds"].append((a, b))
            t["prot"] = at.get("protein_id", "")
            t["cds_note"] = at.get("Note", "")
            t["cds_product"] = at.get("product", "")
            if "transl_except" in at and not t["stops"]:
                for m in re.finditer(r"pos:(complement\()?(\d+)\.\.(\d+)\)?,aa:(\w+)", at["transl_except"]):
                    t["stops"].append((int(m.group(2)), int(m.group(3)), m.group(4)))
    elif typ == "cDNA_match" and "Gap" in at:
        tid = at["Target"].split()[0]
        g = b if strand == "-" else a
        for op in at["Gap"].split():
            k, n = op[0], int(op[1:])
            if k == "M":
                g += -n if strand == "-" else n
            elif k == "D":                  # genome bases that the transcript does not have
                lo, hi = (g - n + 1, g) if strand == "-" else (g, g + n - 1)
                EVENTS.append(dict(seq=seq, lo=lo, hi=hi, kind="deleted", n=n, tx=tid))
                g += -n if strand == "-" else n
            elif k == "I":                  # transcript bases that the genome does not have: between lo and lo + 1
                lo = g if strand == "-" else g - 1
                EVENTS.append(dict(seq=seq, lo=lo, hi=lo, kind="inserted", n=n, tx=tid))
TXID = {t["id"]: k for k, t in RT.items()}
for t in RT.values():
    t["exons"].sort()
    t["cds"].sort()
N["ncbi_genes"] = len(RG)
N["ncbi_genes_pc"] = sum(g["biotype"] == "protein_coding" for g in RG.values())
N["ncbi_genes_pseudo"] = sum(g["biotype"] in ("pseudogene", "transcribed_pseudogene") for g in RG.values())
N["ncbi_genes_lnc"] = sum(g["biotype"] == "lncRNA" for g in RG.values())
N["ncbi_mrna"] = sum(t["type"] == "mRNA" for t in RT.values())
N["ncbi_pc_multi_tx"] = sum(g["biotype"] == "protein_coding" and len(g["tx"]) > 1 for g in RG.values())
rep_tx = {e["tx"] for e in EVENTS}
N["ncbi_repair_tx"] = len(rep_tx)
N["ncbi_repair_genes"] = len({RT[TXID[t]]["gene"] for t in rep_tx if t in TXID})
N["ncbi_events_ins"] = sum(e["kind"] == "inserted" for e in EVENTS)
N["ncbi_events_del"] = sum(e["kind"] == "deleted" for e in EVENTS)
stop_tx = [t for t in RT.values() if "genomic stop codon" in t["cds_note"]]
N["ncbi_stop_tx"] = len(stop_tx)
N["ncbi_stop_genes"] = len({t["gene"] for t in stop_tx})
N["ncbi_lowq_genes"] = len({t["gene"] for t in RT.values() if t.get("cds_product", "").startswith("LOW QUALITY PROTEIN")})
N["ncbi_any_repair_genes"] = len({RT[TXID[t]]["gene"] for t in rep_tx if t in TXID} | {t["gene"] for t in stop_tx})

# ---------------------------------------------------------------- the differences of this release (published coordinates)
DIFF = list(csv.DictReader(open(CFG["differences"]), delimiter="\t"))
KIND = {"insertion in v6": "inserted", "deletion in v6": "deleted", "INS": "inserted", "DEL": "deleted"}
by_seq = collections.defaultdict(list)
for i, r in enumerate(DIFF):
    p, n = int(r["v5_pos_1based"]), int(r["len"])
    k = KIND.get(r["type"], "snv")
    # the stretch over which the same change can be written: the homopolymer run or the tandem copies after the position
    span = max(int(r.get("homopolymer_run") or 0), int(float(r.get("tandem_copies") or 0)) * n) if k != "snv" else 0
    r["_k"], r["_lo"], r["_hi"] = k, p, p + max(span, n if k == "deleted" else 0)
    by_seq[(r["v5_seq"], k)].append((p, i))
for v in by_seq.values():
    v.sort()
corr = [r for r in DIFF if r["decision"] == "corrected"]
N["corr_all"] = len(corr)


def nearest(seq, kind, lo, hi):
    """the difference of this release of that kind closest to [lo, hi]: (distance, row)"""
    v = by_seq.get((seq, kind), [])
    j = bisect.bisect_left(v, (lo, -1))
    best = (10 ** 9, None)
    for x in v[max(0, j - 40):j + 40]:
        r = DIFF[x[1]]
        d = 0 if (r["_lo"] <= hi and r["_hi"] >= lo) else min(abs(r["_lo"] - hi), abs(lo - r["_hi"]))
        if d < best[0]:
            best = (d, r)
    return best


# ---------------------------------------------------------------- a. NCBI's model repairs against the differences
rows = []
for e in EVENTS:
    d, r = nearest(e["seq"], e["kind"], e["lo"], e["hi"])
    t = RT.get(TXID.get(e["tx"]), {})
    same = r is not None and d <= WINDOW
    rows.append(dict(sequence=e["seq"], v5_position=e["lo"], ncbi_change=f"{e['kind']} {e['n']} bp in the model", transcript=e["tx"],
                     gene=RG.get(t.get("gene"), {}).get("name", ""), product=t.get("cds_product", "") or t.get("product", ""),
                     difference_of_this_release=(f"{r['v5_seq']}:{r['v5_pos_1based']} {r['type']} {r['len']} bp" if same else ""),
                     distance_bp=d if same else "", decision=r["decision"] if same else "not a v5/v6 difference",
                     evidence=(r["evidence"] or "unresolved") if same else "",
                     nearest_difference_of_that_kind_bp=d if r is not None and d < 10 ** 8 else ""))
for t in stop_tx:
    for lo, hi, aa in t["stops"]:
        d, r = nearest(t["seq"], "snv", lo, hi)
        same = r is not None and d == 0
        rows.append(dict(sequence=t["seq"], v5_position=lo, ncbi_change="stop codon read through in the model", transcript=t["id"],
                         gene=RG.get(t["gene"], {}).get("name", ""), product=t.get("cds_product", "") or t["product"],
                         difference_of_this_release=(f"{r['v5_seq']}:{r['v5_pos_1based']} {r['type']}" if same else ""),
                         distance_bp=d if same else "", decision=r["decision"] if same else "not a v5/v6 difference",
                         evidence=(r["evidence"] or "unresolved") if same else "",
                         nearest_difference_of_that_kind_bp=d if r is not None and d < 10 ** 8 else ""))
cols = ["sequence", "v5_position", "ncbi_change", "transcript", "gene", "product", "difference_of_this_release", "distance_bp",
        "decision", "evidence", "nearest_difference_of_that_kind_bp"]
with open(os.path.join(OUT, "ncbi_model_repairs.tsv"), "w") as fo:
    fo.write("# every base that NCBI's RefSeq models insert, delete or read through relative to the published genome sequence,\n"
             f"# and the v5/v6 difference of this release at the same site (same kind of change, within {WINDOW} bp), if any\n")
    fo.write("\t".join(cols) + "\n")
    for r in sorted(rows, key=lambda x: (x["sequence"], x["v5_position"])):
        fo.write("\t".join(str(r[c]) for c in cols) + "\n")
# count sites, not transcripts (isoforms repeat the same repair)
site = {}
for r in rows:
    site[(r["sequence"], r["v5_position"], r["ncbi_change"].split(" in the model")[0])] = r
for kind, key in (("inserted", "ins"), ("deleted", "del"), ("stop codon", "stop")):
    s = [r for k, r in site.items() if k[2].startswith(kind)]
    N[f"ncbi_sites_{key}"] = len(s)
    N[f"ncbi_sites_{key}_corrected"] = sum(r["decision"] == "corrected" for r in s)
    N[f"ncbi_sites_{key}_kept"] = sum(r["decision"] == "kept as v5" for r in s)
    N[f"ncbi_sites_{key}_nodiff"] = sum(r["decision"] == "not a v5/v6 difference" for r in s)
    N[f"ncbi_sites_{key}_kept_unres"] = sum(r["decision"] == "kept as v5" and r["evidence"] == "unresolved" for r in s)
    N[f"ncbi_sites_{key}_kept_ev"] = sum(r["decision"] == "kept as v5" and r["evidence"] != "unresolved" for r in s)
N["ncbi_sites_all"] = len(site)
N["ncbi_sites_all_corrected"] = sum(r["decision"] == "corrected" for r in site.values())
N["ncbi_sites_all_kept"] = sum(r["decision"] == "kept as v5" for r in site.values())
N["ncbi_sites_all_nodiff"] = sum(r["decision"] == "not a v5/v6 difference" for r in site.values())
indel_sites = [r for k, r in site.items() if not k[2].startswith("stop")]
N["ncbi_sites_indel"] = len(indel_sites)
N["ncbi_sites_indel_corrected"] = sum(r["decision"] == "corrected" for r in indel_sites)
N["ncbi_sites_indel_nodiff"] = sum(r["decision"] == "not a v5/v6 difference" for r in indel_sites)
N["ncbi_sites_indel_near"] = sum(r["decision"] == "not a v5/v6 difference" and r["nearest_difference_of_that_kind_bp"] != ""
                                 and int(r["nearest_difference_of_that_kind_bp"]) <= 50 for r in indel_sites)
N["ncbi_sites_indel_kept_ev"] = sum(r["decision"] == "kept as v5" and r["evidence"] != "unresolved" for r in indel_sites)
N["ncbi_sites_indel_kept_unres"] = sum(r["decision"] == "kept as v5" and r["evidence"] == "unresolved" for r in indel_sites)
N["ncbi_sites_indel_corrected_pct"] = f"{100 * N['ncbi_sites_indel_corrected'] / max(1, len(indel_sites)):.0f}"
N["ncbi_sites_indel_nodiff_pct"] = f"{100 * N['ncbi_sites_indel_nodiff'] / max(1, len(indel_sites)):.0f}"
repaired_diff = {r["difference_of_this_release"] for r in rows if r["difference_of_this_release"]}

# ---------------------------------------------------------------- b. the corrections in coding sequence
cds_idx, exon_idx, r19_idx = Index(), Index(), Index()
for k, t in RT.items():
    for a, b in t["cds"]:
        cds_idx.add(t["seq"], a, b, k)
    for a, b in t["exons"]:
        exon_idx.add(t["seq"], a, b, k)
R19 = collections.defaultdict(lambda: dict(cds=[], exons=[]))
r19_gene_of, r19_loc, r19_tag = {}, {}, {}
for line in opn(CFG["r19_gff"]):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    at = attrs(f[8])
    if f[2] == "gene":                      # the gene ID used in this project is the locus tag
        r19_tag[at["ID"]] = at.get("locus_tag", at["ID"])
        r19_loc[r19_tag[at["ID"]]] = (f[0], f[6], int(f[3]), int(f[4]))
    elif f[2] in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA"):
        r19_gene_of[at["ID"]] = r19_tag.get(at.get("Parent", ""), "")
    elif f[2] in ("CDS", "exon"):
        g = r19_gene_of.get(at.get("Parent", ""))
        if g:
            R19[g]["cds" if f[2] == "CDS" else "exons"].append((int(f[3]), int(f[4])))
            if f[2] == "CDS":
                r19_idx.add(f[0], int(f[3]), int(f[4]), g)
c = collections.Counter()
in_cds_rows = []
for r in corr:
    p = int(r["v5_pos_1based"])
    hit_n = cds_idx.query(r["v5_seq"], p, p)
    hit_r = r19_idx.query(r["v5_seq"], p, p)
    hit_e = exon_idx.query(r["v5_seq"], p, p)
    c["all", r["_k"]] += 1
    if hit_e:
        c["ncbi_exon", r["_k"]] += 1
    if hit_r:
        c["r19_cds", r["_k"]] += 1
    if hit_n:
        c["ncbi_cds", r["_k"]] += 1
        key = f"{r['v5_seq']}:{r['v5_pos_1based']} {r['type']} {r['len']} bp" if r["_k"] != "snv" else f"{r['v5_seq']}:{r['v5_pos_1based']} {r['type']}"
        rep = key in repaired_diff
        if rep:
            c["ncbi_cds_repaired", r["_k"]] += 1
        in_cds_rows.append((r, rep, sorted({RG.get(RT[k]["gene"], {}).get("name", "") for k in hit_n})))
for grp in ("ncbi_cds", "ncbi_cds_repaired", "r19_cds", "ncbi_exon"):
    N[f"corr_{grp}"] = sum(v for (g, k), v in c.items() if g == grp)
    N[f"corr_{grp}_indel"] = sum(v for (g, k), v in c.items() if g == grp and k != "snv")
    N[f"corr_{grp}_snv"] = c[grp, "snv"]
N["corr_indel"] = c["all", "inserted"] + c["all", "deleted"]
N["corr_ncbi_cds_pct"] = f"{100 * N['corr_ncbi_cds'] / len(corr):.1f}"
N["corr_not_touched_pct"] = f"{100 * (len(corr) - N['corr_ncbi_cds_repaired']) / len(corr):.1f}"
N["corr_ncbi_cds_indel_unrepaired"] = N["corr_ncbi_cds_indel"] - N["corr_ncbi_cds_repaired_indel"]
N["corr_outside_ncbi_cds"] = len(corr) - N["corr_ncbi_cds"]
N["corr_outside_ncbi_exon"] = len(corr) - N["corr_ncbi_exon"]
N["corr_outside_ncbi_cds_pct"] = f"{100 * (len(corr) - N['corr_ncbi_cds']) / len(corr):.1f}"

# ---------------------------------------------------------------- c. every RefSeq mRNA on the corrected genome
V5 = read_fasta(CFG["v5_genome"])
NEW = read_fasta(CFG["corrected_genome"])
EMAP = EditMap(CFG["edits"])
RSPROT = read_fasta(CFG["refseq_proteins"])
MASKED = {l.split("\t")[0] for l in open(CFG["masked_bed"])}


def cds_seq(genome, seq, segs, strand):
    s = "".join(genome[seq][a - 1:b] for a, b in sorted(segs)).upper()
    return rc(s) if strand == "-" else s


def lift(seq, segs, join):
    out = []
    for a, b in sorted(segs):
        s, e = EMAP.feature(seq, a - 1, b)
        if e > s:
            if join and out and s + 1 - out[-1][1] - 1 < 10:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s + 1, e])
    return [tuple(x) for x in out]


def same_protein(nt, prot, repaired=False):
    """does the CDS encode the RefSeq protein? Exactly, for a plain model. For a model that NCBI repaired, the protein
    has X at a repaired codon and the repair need not sit at the base that is wrong, so a few residues around it can
    differ: there the two proteins must be at least 97 % similar (as in C6_assemble.py)."""
    if orf_status(nt) != "ok":
        return False
    p = translate(nt).rstrip("*")
    if p == prot:
        return True
    if not repaired or not prot:
        return False
    return difflib.SequenceMatcher(None, p, prot, autojunk=False).ratio() >= 0.97


stat = collections.Counter()
mrows = []
gene_cat = collections.defaultdict(set)
for k, t in RT.items():
    if t["type"] != "mRNA" or not t["cds"] or t["seq"] in MASKED or t["seq"] in ("MtrunA17CP", "MtrunA17MT"):
        continue
    prot = RSPROT.get(t["prot"], "")
    repaired = t["id"] in rep_tx or "genomic stop codon" in t["cds_note"]
    v5nt = cds_seq(V5, t["seq"], t["cds"], t["strand"])
    plain = cds_seq(NEW, t["seq"], lift(t["seq"], t["cds"], False), t["strand"])
    joined = cds_seq(NEW, t["seq"], lift(t["seq"], t["cds"], True), t["strand"])
    on_new_plain, on_new_joined = same_protein(plain, prot), same_protein(joined, prot, repaired)
    changed = v5nt != plain
    if repaired:
        # a repaired model needs no repair any more when the corrected genome itself, read without skipping or adding a
        # base (segments joined), encodes NCBI's protein
        cat = "repaired by NCBI; the corrected genome encodes NCBI's protein without a repair" if on_new_joined \
            else "repaired by NCBI; still needs the repair on the corrected genome"
    elif not changed:
        cat = "no correction in the CDS"
    elif on_new_plain or on_new_joined:
        cat = "correction in the CDS; same protein"
    elif orf_status(plain) == "ok" or orf_status(joined) == "ok":
        cat = "correction in the CDS; protein changed, reading frame intact"
    else:
        cat = "correction in the CDS; the model loses its reading frame (it was fitted around the error)"
    stat[cat] += 1
    gene_cat[cat].add(t["gene"])
    if cat != "no correction in the CDS":
        mrows.append((t["seq"], t["cds"][0][0], t["id"], RG.get(t["gene"], {}).get("name", ""), t["prot"], t["product"], cat,
                      t["note"].replace("The sequence of the model RefSeq transcript was modified relative to this genomic sequence to represent the inferred CDS: ", "")))
with open(os.path.join(OUT, "ncbi_models_on_corrected_genome.tsv"), "w") as fo:
    fo.write("# RefSeq mRNAs whose CDS contains a correction of this release, or that NCBI repaired: what the corrected genome encodes\n")
    fo.write("sequence\tv5_cds_start\ttranscript\tgene\tprotein\tproduct\toutcome_on_the_corrected_genome\tncbi_repair\n")
    for r in sorted(mrows):
        fo.write("\t".join(str(x) for x in r) + "\n")
KEYS = {"no correction in the CDS": "m_untouched", "correction in the CDS; same protein": "m_same",
        "correction in the CDS; protein changed, reading frame intact": "m_changed",
        "correction in the CDS; the model loses its reading frame (it was fitted around the error)": "m_broken",
        "repaired by NCBI; the corrected genome encodes NCBI's protein without a repair": "m_rep_fixed",
        "repaired by NCBI; still needs the repair on the corrected genome": "m_rep_still"}
for cat, key in KEYS.items():
    N[key] = stat[cat]
    N[key + "_genes"] = len(gene_cat[cat])
N["m_all"] = sum(stat.values())
N["m_rep_all"] = stat["repaired by NCBI; the corrected genome encodes NCBI's protein without a repair"] + \
    stat["repaired by NCBI; still needs the repair on the corrected genome"]
N["m_rep_all_genes"] = len(gene_cat["repaired by NCBI; the corrected genome encodes NCBI's protein without a repair"] |
                           gene_cat["repaired by NCBI; still needs the repair on the corrected genome"])
del V5, NEW

# ---------------------------------------------------------------- release-2 annotation
GENES = {r["gene_id"]: r for r in csv.DictReader(open(CFG["genes"]), delimiter="\t")}


def load_models(path):
    """gene -> transcripts {id: {exons, cds, strand, seq, attrs}} from a release-2 GFF3"""
    tx, gene_of = {}, {}
    for line in opn(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        at = attrs(f[8])
        if "Parent" in at and f[2] not in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR", "miRNA"):
            tx[at["ID"]] = dict(gene=at["Parent"], seq=f[0], strand=f[6], exons=[], cds=[], src=at.get("source_transcript", ""))
        elif f[2] in ("exon", "CDS") and at.get("Parent") in tx:
            tx[at["Parent"]]["exons" if f[2] == "exon" else "cds"].append((int(f[3]), int(f[4])))
    for t in tx.values():
        t["exons"].sort()
        t["cds"].sort()
    return tx


ORIG = load_models(CFG["gff_orig"])
by_gene = collections.defaultdict(list)
for k, t in ORIG.items():
    by_gene[t["gene"]].append(k)
# RefSeq genes and transcripts by strand
gidx, tidx = Index(), Index()
for k, g in RG.items():
    gidx.add((g["seq"], g["strand"]), g["start"], g["end"], k)
for k, t in RT.items():
    if t["exons"]:
        tidx.add((t["seq"], t["strand"]), t["exons"][0][0], t["exons"][-1][1], k)

# ---------------------------------------------------------------- d. split genes
srows, sc = [], collections.Counter()
for gid, g in GENES.items():
    pieces = [p for p in g["merged_from"].split(";") if p]
    if len(pieces) < 2:
        continue
    seq, strand = r19_loc[pieces[0]][0], r19_loc[pieces[0]][1]
    lo, hi = min(r19_loc[p][2] for p in pieces), max(r19_loc[p][3] for p in pieces)
    pc = {p: merge(R19[p]["cds"]) for p in pieces}
    best, best_tx, covering, pseudo = 0, "", collections.defaultdict(set), ""
    for k in tidx.query((seq, strand), lo, hi):
        t = RT[k]
        seg = merge(t["cds"]) if t["cds"] else []
        if not seg:
            continue
        hit = [p for p in pieces if ovl(pc[p], seg) >= min(30, sum(b - a + 1 for a, b in pc[p]))]
        for p in hit:
            covering[p].add(t["gene"])
        if len(hit) > best:
            best, best_tx = len(hit), t["id"]
    for k in gidx.query((seq, strand), lo, hi):
        if RG[k]["biotype"] in ("pseudogene", "transcribed_pseudogene"):
            ex = merge(RG[k].get("exons", []) + [x for tk in RG[k]["tx"] for x in RT[tk]["exons"]])
            if sum(ovl(pc[p], ex) > 0 for p in pieces) >= 2:
                pseudo = RG[k]["name"]
    if best == len(pieces):
        cat = "one RefSeq model spans all the pieces"
    elif best >= 2:
        cat = "one RefSeq model spans several of the pieces, not all"
    elif pseudo:
        cat = "a RefSeq pseudogene spans the pieces"
    elif sum(bool(v) for v in covering.values()) >= 2:
        cat = "RefSeq also has separate coding genes for the pieces"
    elif any(covering.values()):
        cat = "RefSeq has a coding gene for one piece only"
    else:
        cat = "RefSeq has no coding gene at the pieces"
    sc[cat] += 1
    srows.append((gid, g["gene_source"], len(pieces), ";".join(pieces), cat, best_tx or pseudo, g["merge_support"]))
with open(os.path.join(OUT, "ncbi_split_genes.tsv"), "w") as fo:
    fo.write("# the split genes merged in this release: what NCBI RefSeq has at the pieces (published coordinates; a model\n"
             "# 'spans' a piece when its CDS shares at least 30 bp with the CDS of the piece on the same strand)\n")
    fo.write("gene_id\tgene_source\tpieces\tr19_genes\trefseq\trefseq_model\tmerge_support\n")
    for r in sorted(srows):
        fo.write("\t".join(str(x) for x in r) + "\n")
SK = {"one RefSeq model spans all the pieces": "s_all", "one RefSeq model spans several of the pieces, not all": "s_some",
      "a RefSeq pseudogene spans the pieces": "s_pseudo", "RefSeq also has separate coding genes for the pieces": "s_split",
      "RefSeq has a coding gene for one piece only": "s_one", "RefSeq has no coding gene at the pieces": "s_none"}
for cat, key in SK.items():
    N[key] = sc[cat]
N["s_total"] = sum(sc.values())
N["s_all_pct"] = f"{100 * sc['one RefSeq model spans all the pieces'] / max(1, N['s_total']):.0f}"
N["s_not_pct"] = f"{100 * (N['s_total'] - N['s_all'] - N['s_some']) / max(1, N['s_total']):.0f}"
N["s_v6_total"] = sum(1 for r in srows if r[1] == "r1.9_merged_v6model")
N["s_v6_all"] = sum(1 for r in srows if r[1] == "r1.9_merged_v6model" and r[4] == "one RefSeq model spans all the pieces")

# ---------------------------------------------------------------- e. genes added here
nrows, nc = [], collections.Counter()
for gid, g in GENES.items():
    if g["gene_source"] != "new_from_v6":
        continue
    txs = [ORIG[k] for k in by_gene.get(gid, [])]
    if not txs:
        nc[g["gene_class"], "not on the published coordinates"] += 1
        continue
    seq, strand = txs[0]["seq"], txs[0]["strand"]
    ex = merge([x for t in txs for x in t["exons"]])
    cds = merge([x for t in txs for x in t["cds"]])
    lo, hi = ex[0][0], ex[-1][1]
    best = ("", "", 0.0, 0.0)          # gene, biotype, share of the exons covered, share of the CDS in the same frame
    for k in gidx.query((seq, strand), lo, hi):
        rg = RG[k]
        rex = merge(rg.get("exons", []) + [x for tk in rg["tx"] for x in RT[tk]["exons"]])
        cov = ovl(ex, rex) / sum(b - a + 1 for a, b in ex)
        inframe = 0.0
        if cds and rg["biotype"] == "protein_coding":
            for t in txs:
                if not t["cds"]:
                    continue
                fa = frames(t["cds"], strand)
                for tk in rg["tx"]:
                    if RT[tk]["cds"]:
                        fb = frames(RT[tk]["cds"], strand)
                        inframe = max(inframe, sum(1 for p, ph in fa.items() if fb.get(p) == ph) / len(fa))
        if (inframe, cov) > (best[3], best[2]):
            best = (rg["name"], rg["biotype"], cov, inframe)
    if g["gene_class"] == "protein_coding":
        cat = "RefSeq coding gene in the same reading frame" if best[1] == "protein_coding" and best[3] >= 0.5 else \
            "RefSeq coding gene, other frame or small overlap" if best[1] == "protein_coding" and best[2] > 0 else \
            f"RefSeq {'pseudogene' if 'pseudogene' in best[1] else 'non-coding gene'}" if best[2] > 0 else "no RefSeq gene on this strand"
    else:
        cat = "RefSeq lncRNA gene" if best[1] == "lncRNA" and best[2] > 0 else \
            f"RefSeq {best[1].replace('_', ' ')} gene" if best[2] > 0 else "no RefSeq gene on this strand"
    nc[g["gene_class"], cat] += 1
    nrows.append((gid, g["gene_class"], seq, lo, hi, strand, cat, best[0], f"{best[2]:.2f}", f"{best[3]:.2f}"))
with open(os.path.join(OUT, "ncbi_new_genes.tsv"), "w") as fo:
    fo.write("# the genes added in this release: the NCBI RefSeq gene on the same strand, if any (published coordinates)\n")
    fo.write("gene_id\tgene_class\tsequence\tv5_start\tv5_end\tstrand\trefseq\trefseq_gene\tshare_of_exons_covered\tshare_of_cds_in_the_same_frame\n")
    for r in sorted(nrows):
        fo.write("\t".join(str(x) for x in r) + "\n")
N["new_pc"] = sum(v for (c0, k), v in nc.items() if c0 == "protein_coding")
N["new_pc_same"] = nc["protein_coding", "RefSeq coding gene in the same reading frame"]
N["new_pc_other"] = nc["protein_coding", "RefSeq coding gene, other frame or small overlap"]
N["new_pc_noncoding"] = nc["protein_coding", "RefSeq pseudogene"] + nc["protein_coding", "RefSeq non-coding gene"]
N["new_pc_none"] = nc["protein_coding", "no RefSeq gene on this strand"] + nc["protein_coding", "not on the published coordinates"]
N["new_pc_same_pct"] = f"{100 * N['new_pc_same'] / max(1, N['new_pc']):.0f}"
N["new_lnc"] = sum(v for (c0, k), v in nc.items() if c0 != "protein_coding")
N["new_lnc_same"] = sum(v for (c0, k), v in nc.items() if c0 != "protein_coding" and k == "RefSeq lncRNA gene")
N["new_lnc_none"] = sum(v for (c0, k), v in nc.items() if c0 != "protein_coding" and k.startswith("no RefSeq"))
N["new_lnc_other"] = N["new_lnc"] - N["new_lnc_same"] - N["new_lnc_none"]

# ---------------------------------------------------------------- f. classes
IND = {r["gene_id"]: r for r in csv.DictReader(opn(CFG["independent_evidence"]), delimiter="\t")}
kept_as = {}
for gid, g in GENES.items():
    for p in [x for x in g["merged_from"].split(";") if x] or [gid]:
        kept_as[p] = g["gene_class"]


def ncbi_group(c0):
    return ("coding, same reading frame" if c0.startswith("NCBI coding (identical") or c0.startswith("NCBI coding (same-frame") else
            "coding, other frame or partly" if c0.startswith("NCBI coding (partial") or c0.startswith("NCBI coding (other") else
            "pseudogene" if c0 == "NCBI pseudogene" else "lncRNA or other non-coding RNA" if c0.startswith("NCBI lncRNA") else
            "no gene on this strand")


ct = collections.Counter()
for gid, r in IND.items():
    cls = kept_as.get(gid, "removed (masked contig)")
    ct[cls, ncbi_group(r["ncbi_category"])] += 1
GROUPS = ["coding, same reading frame", "coding, other frame or partly", "pseudogene", "lncRNA or other non-coding RNA",
          "no gene on this strand"]
CLS = ["protein_coding", "lncRNA_candidate", "unsupported_orf", "pseudogene", "gene_fragment", "transposable_element"]
with open(os.path.join(OUT, "ncbi_classes.tsv"), "w") as fo:
    fo.write("# r1.9 protein-coding genes: their class in this release against what NCBI RefSeq annotates at the locus\n")
    fo.write("class_in_this_release\t" + "\t".join(GROUPS) + "\tall\n")
    for c0 in CLS + ["removed (masked contig)"]:
        fo.write(c0 + "\t" + "\t".join(str(ct[c0, g]) for g in GROUPS) + f"\t{sum(ct[c0, g] for g in GROUPS)}\n")
recl = [c0 for c0 in CLS if c0 != "protein_coding"]
N["cls_recl"] = sum(ct[c0, g] for c0 in recl for g in GROUPS)
N["cls_recl_coding"] = sum(ct[c0, "coding, same reading frame"] for c0 in recl)
N["cls_recl_partly"] = sum(ct[c0, "coding, other frame or partly"] for c0 in recl)
N["cls_recl_pseudo"] = sum(ct[c0, "pseudogene"] for c0 in recl)
N["cls_recl_nc"] = sum(ct[c0, "lncRNA or other non-coding RNA"] for c0 in recl)
N["cls_recl_none"] = sum(ct[c0, "no gene on this strand"] for c0 in recl)
N["cls_recl_notcoding_pct"] = f"{100 * (N['cls_recl'] - N['cls_recl_coding'] - N['cls_recl_partly']) / max(1, N['cls_recl']):.0f}"
N["cls_recl_coding_pct"] = f"{100 * N['cls_recl_coding'] / max(1, N['cls_recl']):.1f}"
N["cls_pc"] = sum(ct["protein_coding", g] for g in GROUPS)
N["cls_pc_coding"] = ct["protein_coding", "coding, same reading frame"]
N["cls_pc_coding_pct"] = f"{100 * N['cls_pc_coding'] / max(1, N['cls_pc']):.0f}"
N["cls_pc_notcoding"] = ct["protein_coding", "pseudogene"] + ct["protein_coding", "lncRNA or other non-coding RNA"] + ct["protein_coding", "no gene on this strand"]
N["table_ncbi_classes"] = "\n".join(
    "| " + c0 + " | " + " | ".join(f"{ct[c0, g]:,}" for g in GROUPS) + f" | {sum(ct[c0, g] for g in GROUPS):,} |" for c0 in CLS)

# ---------------------------------------------------------------- g. isoforms added here
ref_chains = set()
for t in RT.values():
    if len(t["exons"]) > 1:
        ref_chains.add((t["seq"], t["strand"], tuple((t["exons"][i][1], t["exons"][i + 1][0]) for i in range(len(t["exons"]) - 1))))
iso = collections.Counter()
for k, t in ORIG.items():
    g = GENES.get(t["gene"])
    if not g or g["gene_source"] != "r1.9" or not t["src"].startswith("v6"):
        continue
    if len(t["exons"]) < 2:
        iso["single exon"] += 1
        continue
    chain = (t["seq"], t["strand"], tuple((t["exons"][i][1], t["exons"][i + 1][0]) for i in range(len(t["exons"]) - 1)))
    iso["in RefSeq" if chain in ref_chains else "not in RefSeq"] += 1
N["iso_added"] = sum(iso.values())
N["iso_multi"] = iso["in RefSeq"] + iso["not in RefSeq"]
N["iso_in_refseq"] = iso["in RefSeq"]
N["iso_not_in_refseq"] = iso["not in RefSeq"]
N["iso_single"] = iso["single exon"]
N["iso_in_refseq_pct"] = f"{100 * iso['in RefSeq'] / max(1, N['iso_multi']):.0f}"

# ---------------------------------------------------------------- h. names
tf = [g for g in GENES.values() if re.search(r"transcription factor", g["r19_description"], re.I) and g["dna_binding_tf"] == "no"
      and g["gene_source"] == "r1.9"]
with_ncbi = [g for g in tf if " | " in g["ncbi_refseq"]]
ncbi_tf = [g for g in with_ncbi if re.search(r"transcription factor|transcriptional (activator|repressor|regulator)",
                                             g["ncbi_refseq"].split(" | ")[1], re.I)]
N["tf_inrae_not_tf"] = len(tf)
N["tf_with_ncbi"] = len(with_ncbi)
N["tf_ncbi_says_tf"] = len(ncbi_tf)
N["tf_ncbi_says_tf_pct"] = f"{100 * len(ncbi_tf) / max(1, len(with_ncbi)):.0f}"

# ---------------------------------------------------------------- i. masked contigs; Mt4.0
N["masked_contigs"] = len(MASKED)
N["masked_ncbi_genes"] = sum(g["seq"] in MASKED for g in RG.values())
N["masked_ncbi_pc"] = sum(g["seq"] in MASKED and g["biotype"] == "protein_coding" for g in RG.values())
mt = collections.Counter(r["mt4_allele"] for r in corr)
N["mt4_v6"] = mt["v6"] + mt["v6 present"]
N["mt4_v5"] = mt["v5"]
N["mt4_neither"] = mt["neither"]
N["mt4_untested"] = mt[""] + mt["both"]
N["mt4_v6_pct"] = f"{100 * N['mt4_v6'] / len(corr):.0f}"
N["mt4_tested"] = N["mt4_v6"] + N["mt4_v5"] + N["mt4_neither"]
N["mt4_v6_of_tested_pct"] = f"{100 * N['mt4_v6'] / max(1, N['mt4_tested']):.0f}"

with open(os.path.join(OUT, "ncbi_numbers.tsv"), "w") as fo:
    fo.write("key\tvalue\n")
    for k, v in N.items():
        fo.write(f"{k}\t{str(v).replace(chr(10), chr(92) + 'n')}\n")
for k, v in N.items():
    if not k.startswith("table_"):
        print(k, v, sep="\t")
