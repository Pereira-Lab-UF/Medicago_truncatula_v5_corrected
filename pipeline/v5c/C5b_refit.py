#!/usr/bin/env python3
"""v5c step 5b (release 2): re-fit the coding sequence of r1.9 genes that a sequence correction disrupts.

An r1.9 model was built on the published sequence. Where that sequence lacked a base inside a coding exon, the gene
finder could keep an open reading frame only by bending the model around the error (a short false intron, a shifted
boundary). On the corrected sequence such a model no longer translates, although the gene itself is intact.
For every r1.9 gene whose CDS is disrupted on the corrected sequence (C4: status 'disrupted' or 'invalid_both'),
protein templates are aligned to the corrected locus with miniprot (spliced protein-to-genome alignment):
  refseq  the NCBI RefSeq protein of the locus (for a model that NCBI repaired, this is the repaired translation)
  v6      the protein of the gene's protein-coding v6 counterpart
  r1.9    the gene's own r1.9 protein (it differs from the true protein only around the corrected base)
A candidate is valid when the alignment lies on the gene's strand and overlaps its CDS, covers >= 90 % of the template
at >= 90 % identity without frameshift or in-frame stop, and the aligned CDS is a complete ORF on the corrected
sequence (ATG ... stop). Two adjustments of the ends are allowed, without adding an intron; both are written in the
`adjusted` column:
  - the alignment ends without a stop codon (the template was cut short by the old frameshift): the CDS is extended to
    the next in-frame stop codon (inside the exon, or within 100 codons where the exon ends earlier);
  - the alignment does not start at an ATG: the CDS is extended upstream to the most distant in-frame ATG that no stop
    codon separates from it, else shortened to the first ATG within its first 5 %.
The model protein must then be >= 90 % similar to the template. The valid candidate with the highest identity x coverage
is written (ties: refseq, v6, r1.9).
C6 uses it when neither the projected v6 model nor the lifted RefSeq model replaces the disrupted model.

Usage: C5b_refit.py <r19_cds_check.tsv> <r19_on_corrected.gff3> <corrected.fa> <r19_independent_evidence.tsv.gz>
                    <refseq_proteins.faa.gz> <v5_to_v6.tsv> <v6_proteins.faa.gz> <miniprot> <out_dir> [threads=4]
Outputs in <out_dir>: refit_models.tsv (one row per gene with a valid candidate), refit_candidates.tsv (all)
"""
import collections
import csv
import difflib
import gzip
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v5c_lib import orf_status, rc, read_fasta, read_gff, translate  # noqa: E402

CHK, GFF, FA, IND, RSP, MAP, V6P, MP, OUT = sys.argv[1:10]
T = sys.argv[10] if len(sys.argv) > 10 else "4"
FLANK, MINCOV, MINID = 2000, 0.90, 0.90
os.makedirs(OUT, exist_ok=True)
csv.field_size_limit(10 ** 9)


def tsv(p):
    op = gzip.open if p.endswith(".gz") else open
    return list(csv.DictReader(op(p, "rt"), delimiter="\t"))


chk = {r["gene_id"]: r for r in tsv(CHK) if r["status"] in ("disrupted", "invalid_both")}
G = read_fasta(FA)
genes, cds, exons = {}, collections.defaultdict(list), collections.defaultdict(list)
tx_gene = {}
for f in read_gff(GFF):
    if f[2] == "gene":
        genes[f[8]["ID"]] = (f[8].get("locus_tag", f[8]["ID"]), f[0], f[3], f[4], f[6])
    elif f[2] == "mRNA":
        tx_gene[f[8]["ID"]] = genes[f[8]["Parent"]][0]
    elif f[2] == "CDS" and f[8].get("Parent") in tx_gene:
        cds[tx_gene[f[8]["Parent"]]].append((f[3], f[4]))
    elif f[2] == "exon" and f[8].get("Parent") in tx_gene:
        exons[tx_gene[f[8]["Parent"]]].append((f[3], f[4]))
loc = {v[0]: v[1:] for v in genes.values() if v[0] in chk}
ind = {r["gene_id"]: r for r in tsv(IND)}
rsp = read_fasta(RSP)
v6p = read_fasta(V6P)
v6of = {r["v5_gene_id"]: [x for x in r["v6_gene_ids"].split(";") if x] for r in tsv(MAP)}
v6by = collections.defaultdict(list)          # v6 gene -> proteins (the protein file is keyed by transcript or gene ID)
for k in v6p:
    v6by[k.rsplit(".", 1)[0]].append(k)
    v6by[k].append(k)
templates, regions = {}, {}
for gid, (seqid, s, e, strand) in loc.items():
    off = max(0, s - 1 - FLANK)
    regions[gid] = (seqid, off, G[seqid][off:min(len(G[seqid]), e + FLANK)])
    t = {}
    if chk[gid]["v5_protein"]:
        t[f"{gid}|r1.9|{gid}"] = chk[gid]["v5_protein"]
    xp = ind.get(gid, {}).get("ncbi_protein", "")
    if xp and xp in rsp:
        t[f"{gid}|refseq|{xp}"] = rsp[xp]
    for g6 in v6of.get(gid, []):
        for k in dict.fromkeys(v6by.get(g6, [])):
            t[f"{gid}|v6|{k}"] = v6p[k]
    templates.update({k: v.rstrip("*") for k, v in t.items() if v})
with open(os.path.join(OUT, "regions.fa"), "w") as fo:
    for gid, (seqid, off, seq) in regions.items():
        fo.write(f">{gid}\n{seq}\n")
with open(os.path.join(OUT, "templates.faa"), "w") as fo:
    for k, v in templates.items():
        fo.write(f">{k}\n{v}\n")
with open(os.path.join(OUT, "mp.gff"), "w") as fo:
    subprocess.run([MP, "-t", T, "--gff", "-p", "0.01", "--outs", "0.01", "-N", "50", "--outn", "50",
                    os.path.join(OUT, "regions.fa"), os.path.join(OUT, "templates.faa")], stdout=fo, stderr=subprocess.DEVNULL, check=True)


def attrs(col9):
    return dict(kv.split("=", 1) for kv in col9.strip().rstrip(";").split(";") if "=" in kv)


alns, paf = {}, None
for line in open(os.path.join(OUT, "mp.gff")):
    if line.startswith("##PAF"):
        f = line.rstrip("\n").split("\t")
        tags = dict((t.split(":", 2)[0], t.split(":", 2)[2]) for t in f[13:] if t.count(":") >= 2)
        paf = dict(q=f[1], qlen=int(f[2]), qs=int(f[3]), qe=int(f[4]), strand=f[5], t=f[6], fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)))
        continue
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = attrs(f[8])
    if f[2] == "mRNA":
        if paf["q"].split("|")[0] == f[0]:            # the template of this gene on this gene's region
            alns[a["ID"]] = dict(paf, identity=float(a.get("Identity", 0)), cds=[])
    elif f[2] == "CDS" and a.get("Parent") in alns:
        alns[a["Parent"]]["cds"].append((int(f[3]), int(f[4])))


def ovl(a, b):
    return sum(max(0, min(e1, e2) - max(s1, s2) + 1) for s1, e1 in a for s2, e2 in b)


ORDER = {"refseq": 0, "v6": 1, "r1.9": 2}
cands = collections.defaultdict(list)
for x in alns.values():
    gid, kind, tid = x["q"].split("|")
    seqid, s, e, strand = loc[gid]
    off = regions[gid][1]
    seg = sorted((a + off, b + off) for a, b in x["cds"])
    cov = (x["qe"] - x["qs"]) / x["qlen"]
    why = ""
    prot = ""
    adj = []
    if x["strand"] != strand:
        why = "other strand"
    elif not ovl(seg, cds[gid]):
        why = "does not overlap the r1.9 CDS"
    elif x["fs"] or x["st"]:
        why = f"{x['fs']} frameshift(s), {x['st']} in-frame stop(s)"
    elif cov < MINCOV or x["identity"] < MINID:
        why = "coverage or identity below 0.90"
    else:
        seq = G[seqid]

        def cdna(sg):
            c = "".join(seq[a - 1:b] for a, b in sg).upper()
            return rc(c) if strand == "-" else c

        def exon_limit(pos):
            """the r1.9 exon that holds genome position pos (1-based), or None"""
            return next(((a, b) for a, b in exons[gid] if a <= pos <= b), None)

        def grow(sg, n, end):
            """lengthen (n > 0) or shorten (n < 0) the CDS by n bases at its 3' end (end='stop') or 5' end (end='start')"""
            sg = list(sg)
            last = (end == "stop") == (strand == "+")          # change the highest coordinate?
            if last:
                sg[-1] = (sg[-1][0], sg[-1][1] + n)
            else:
                sg[0] = (sg[0][0] - n, sg[0][1])
            return sg
        c = cdna(seg)
        # --- stop codon: miniprot leaves it out of the CDS; extend to the next in-frame stop inside the r1.9 exon
        if translate(c[-3:]) != "*":
            edge = seg[-1][1] if strand == "+" else seg[0][0]
            ex = exon_limit(edge)
            room = ((ex[1] - edge) if strand == "+" else (edge - ex[0])) if ex else 3
            room = max(room, 300)                                # at least 100 codons (models without a 3' UTR end at the stop)
            for k in range(3, min(room, 900) + 1, 3):
                cc = cdna(grow(seg, k, "stop"))
                if translate(cc[-3:]) == "*":
                    seg = grow(seg, k, "stop")
                    if k > 3:
                        adj.append(f"extended to the next stop codon (+{k // 3 - 1} codons)")
                    break
            c = cdna(seg)
        # --- start codon
        if c[:3] != "ATG":
            edge = seg[0][0] if strand == "+" else seg[-1][1]
            ex = exon_limit(edge)
            room = ((edge - ex[0]) if strand == "+" else (ex[1] - edge)) if ex else 0
            best = 0
            for k in range(3, min(room, 300) + 1, 3):
                cod = cdna(grow(seg, k, "start"))[:3]
                if translate(cod) == "*":
                    break
                if cod == "ATG":
                    best = k
            if best:
                seg = grow(seg, best, "start")
                adj.append(f"start moved upstream to an in-frame ATG (+{best // 3} codons)")
            else:
                lim = max(30, int(0.05 * len(c)) // 3 * 3)
                for k in range(3, lim + 1, 3):
                    if c[k:k + 3] == "ATG" and seg[0][1] - seg[0][0] + 1 > k and seg[-1][1] - seg[-1][0] + 1 > k:
                        seg = grow(seg, -k, "start")
                        adj.append(f"start moved downstream to the first ATG (-{k // 3} codons)")
                        break
            c = cdna(seg)
        if orf_status(c) != "ok" or translate(c[-3:]) != "*":
            why = "aligned CDS is not a complete ORF (" + (orf_status(c) if orf_status(c) != "ok" else "no stop codon within reach") + ")"
        elif c[:3] != "ATG":
            why = "aligned CDS does not start with ATG"
        else:
            prot = translate(c).rstrip("*")
            if adj and difflib.SequenceMatcher(None, prot, templates[x["q"]], autojunk=False).ratio() < 0.9:
                why, prot = "after the adjustment the protein is < 90 % similar to the template", ""
    sim = difflib.SequenceMatcher(None, prot, chk[gid]["v5_protein"], autojunk=False).ratio() if prot else 0.0
    cands[gid].append(dict(gene_id=gid, template_kind=kind, template=tid, identity=x["identity"], coverage=round(cov, 4), seqid=seqid,
                           strand=strand, cds=",".join(f"{a}-{b}" for a, b in seg), protein=prot, protein_aa=len(prot),
                           r19_protein_aa=len(chk[gid]["v5_protein"]), similarity_to_r19_protein=round(sim, 4), adjusted="; ".join(adj),
                           rejected=why))
cols = ["gene_id", "template_kind", "template", "identity", "coverage", "seqid", "strand", "cds", "protein_aa", "r19_protein_aa",
        "similarity_to_r19_protein", "adjusted", "rejected", "protein"]
n = collections.Counter()
with open(os.path.join(OUT, "refit_candidates.tsv"), "w") as fa, open(os.path.join(OUT, "refit_models.tsv"), "w") as fm:
    fa.write("\t".join(cols) + "\n")
    fm.write("\t".join(cols) + "\n")
    for gid in sorted(loc):
        cs = sorted(cands.get(gid, []), key=lambda r: (bool(r["rejected"]), -r["identity"] * r["coverage"], ORDER[r["template_kind"]]))
        for r in cs:
            fa.write("\t".join(str(r[c]) for c in cols) + "\n")
        good = [r for r in cs if not r["rejected"]]
        if good:
            fm.write("\t".join(str(good[0][c]) for c in cols) + "\n")
            n["valid re-fit, template " + good[0]["template_kind"]] += 1
        else:
            n["no valid re-fit" + ("" if cs else " (no alignment on the locus)")] += 1
print(f"{len(loc)} genes with a CDS disrupted on the corrected sequence")
for k, v in sorted(n.items()):
    print(f"{v:6d} {k}")
