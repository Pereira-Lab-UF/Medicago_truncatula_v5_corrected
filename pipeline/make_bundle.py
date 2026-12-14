#!/usr/bin/env python3
"""Assemble a self-contained download bundle for downstream analysis (bulk RNA-seq, single-cell, enrichment,
orthology) of one genome version: genome, GFF3, three GTFs, transcript/CDS/protein FASTA, tx2gene, a per-gene
annotation table, gene-to-GO, the TF table and the v5/v6 map. The bundle README is pipeline/bundle_README_<v>.md.

Usage: make_bundle.py v5|v6 <results_dir> <genome.fa> <out_dir> [gffread] [v5_genome.fa]
  results_dir: this repository's results/ (v5 files at the top, v6 files in t2t/)
  genome.fa:   v5 MtrunA17r5.0-20161119-ANR.genome.fasta (INRAE r1.9 zip) or v6 A17_T2T.v6.0.fa (figshare 29665022 v3)
  v5_genome.fa (v6 only): adds the A17 chloroplast and mitochondrion (v5 MtrunA17CP / MtrunA17MT) and their v5 gene
               models as an add-on, since the v6 assembly has no organelle sequences

GTFs (all made by gff_to_gtf.py; overlaps resolved by gtf_resolve_overlaps.py):
  .all.gtf      every gene model
  .counting.gtf bulk RNA-seq: no same-strand exon overlaps between redundant models (v6 also drops the
                partial_model and readthrough classes); the dropped genes are listed in counting_gtf_excluded.tsv
  .scRNA.gtf    single-cell: the counting GTF restricted to protein_coding + lncRNA (v6) or protein_coding + ncRNA (v5)
"""
import collections
import csv
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys

VER, RES, GENOME, OUT = sys.argv[1:5]
GFFREAD = sys.argv[5] if len(sys.argv) > 5 else "gffread"
V5GENOME = sys.argv[6] if len(sys.argv) > 6 and VER == "v6" else ""
ORG, ORG_NAME = ("MtrunA17CP", "MtrunA17MT"), "organelles_A17_v5_CP_MT"
HERE = os.path.dirname(os.path.abspath(__file__))
csv.field_size_limit(10 ** 9)

if VER == "v5":
    PREFIX, NAME = "MtrunA17r5.0-ANR-EGN-r1.9", "MtrunA17r5.0-ANR_v5_bundle"
    GFFS = {"MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz": f"{RES}/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz"}
    GFF_ALL = GFFS["MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz"]
    TABLE = f"{RES}/MtrunA17r5.0-ANR_gene_descriptions"
    TF = f"{RES}/transcription_factors.tsv"
    GENOME_NAME, DROP, SC = "MtrunA17r5.0-20161119-ANR.genome", "", {"protein_coding", "ncRNA"}
else:
    PREFIX, NAME = "MtA17_T2T_v6.0", "MtA17_T2T_v6.0_bundle"
    GFFS = {f"{PREFIX}.gff3.gz": f"{RES}/t2t/{PREFIX}.gff3.gz", f"{PREFIX}.all.gff3.gz": f"{RES}/t2t/{PREFIX}.all.gff3.gz"}
    GFF_ALL = GFFS[f"{PREFIX}.all.gff3.gz"]
    TABLE = f"{RES}/t2t/{PREFIX}_gene_descriptions"
    TF = f"{RES}/t2t/transcription_factors.tsv"
    GENOME_NAME, DROP, SC = "A17_T2T.v6.0", "partial_model,readthrough", {"protein_coding", "lncRNA"}
V5GFF = f"{RES}/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz"
MAP = f"{RES}/t2t/v5_to_v6.tsv"

B = os.path.join(OUT, NAME)
for d in ("genome", "annotation", "sequences", "tables"):
    os.makedirs(os.path.join(B, d), exist_ok=True)
TMP = os.path.join(OUT, f"tmp_{VER}")
os.makedirs(TMP, exist_ok=True)


def run(*cmd):
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def attr(col9, key):
    m = re.search(key + r' "([^"]*)"', col9)
    return m.group(1) if m else ""


def gzip_to(src, dst):
    with open(src, "rb") as fi, gzip.open(dst, "wb", compresslevel=6) as fo:
        shutil.copyfileobj(fi, fo)


# --- genome
fa = os.path.join(B, "genome", GENOME_NAME + ".fa.gz")
if not os.path.exists(fa):
    gzip_to(GENOME, fa)
fai = GENOME + ".fai"
if not os.path.exists(fai):
    run("samtools", "faidx", GENOME)
with open(fai) as fi, open(os.path.join(B, "genome", GENOME_NAME + ".chrom.sizes"), "w") as fo:
    for line in fi:
        f = line.split("\t")
        fo.write(f"{f[0]}\t{f[1]}\n")
if V5GENOME:  # organelle add-on: the two sequences, plain for gffread and gzipped for the bundle
    org_fa = os.path.join(TMP, ORG_NAME + ".fa")
    keep = False
    with open(org_fa, "w") as fo:
        for line in open(V5GENOME):
            if line.startswith(">"):
                keep = line[1:].split()[0] in ORG
            if keep:
                fo.write(line)
    gzip_to(org_fa, os.path.join(B, "genome", ORG_NAME + ".fa.gz"))

# --- GFF3 and GTFs
A = os.path.join(B, "annotation")
for name, src in GFFS.items():
    shutil.copyfile(src, os.path.join(A, name))
gtf_all, gtf_cnt, gtf_sc = (os.path.join(A, f"{PREFIX}.{k}.gtf.gz") for k in ("all", "counting", "scRNA"))
excl = os.path.join(A, "counting_gtf_excluded.tsv")
run(sys.executable, os.path.join(HERE, "gff_to_gtf.py"), GFF_ALL, gtf_all)
run(sys.executable, os.path.join(HERE, "gtf_resolve_overlaps.py"), gtf_all, gtf_cnt, excl, "--drop", DROP)
gtf_org = os.path.join(A, ORG_NAME + ".gtf.gz")
if V5GENOME:
    run(sys.executable, os.path.join(HERE, "gff_to_gtf.py"), V5GFF, os.path.join(TMP, "v5.gtf.gz"))
    with gzip.open(gtf_org, "wt", compresslevel=9) as fo, open(os.path.join(TMP, "org.gtf"), "w") as fp:
        fo.write("#gtf-version 2.2\n#A17 chloroplast (MtrunA17CP) and mitochondrion (MtrunA17MT) genes of MtrunA17r5.0-ANR-EGN-r1.9\n")
        for line in gzip.open(os.path.join(TMP, "v5.gtf.gz"), "rt"):
            if line.split("\t", 1)[0] in ORG:
                fo.write(line)
                fp.write(line)
gene_bt, tx_gene, in_cnt, in_sc, org_genes = {}, {}, set(), set(), set()
for path in (gtf_all, gtf_org if V5GENOME else None):
    for line in gzip.open(path, "rt") if path else ():
        if not line.startswith("#"):
            f = line.split("\t")
            if f[2] == "transcript":
                g = attr(f[8], "gene_id")
                tx_gene[attr(f[8], "transcript_id")] = g
                gene_bt[g] = attr(f[8], "gene_biotype")
                if path == gtf_org:
                    org_genes.add(g)
with gzip.open(gtf_sc, "wt", compresslevel=9) as fs, open(os.path.join(TMP, "counting.gtf"), "w") as fc, \
        open(os.path.join(TMP, "coding.gtf"), "w") as fp:
    for line in gzip.open(gtf_cnt, "rt"):
        if line.startswith("#"):
            fs.write(line.replace("overlaps resolved", "overlaps resolved, " + " + ".join(sorted(SC)) + " only,"))
            continue
        fc.write(line)
        g, bt = attr(line, "gene_id"), attr(line, "gene_biotype")
        in_cnt.add(g)
        if bt in SC:
            fs.write(line)
            in_sc.add(g)
        if bt == "protein_coding":
            fp.write(line)

# --- sequences (gffread, from the counting GTF so that IDs and models match it)
Q = os.path.join(B, "sequences")
run(GFFREAD, os.path.join(TMP, "counting.gtf"), "-g", GENOME, "-w", os.path.join(TMP, "tx.fa"))
run(GFFREAD, os.path.join(TMP, "coding.gtf"), "-g", GENOME, "-x", os.path.join(TMP, "cds.fa"), "-y", os.path.join(TMP, "prot.fa"))


def read_fa(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def write_fa(path, seqs):
    with gzip.open(path, "wt", compresslevel=9) as fo:
        for k, s in seqs.items():
            fo.write(f">{k} gene={tx_gene.get(k, '')}\n")
            for i in range(0, len(s), 60):
                fo.write(s[i:i + 60] + "\n")


tx, cds, prot = (read_fa(os.path.join(TMP, x)) for x in ("tx.fa", "cds.fa", "prot.fa"))
if V5GENOME:
    run(GFFREAD, os.path.join(TMP, "org.gtf"), "-g", org_fa, "-w", os.path.join(TMP, "org_tx.fa"))
prot = {k: re.sub(r"[.*]$", "", v) for k, v in prot.items()}
internal_stops = sum(1 for v in prot.values() if "." in v or "*" in v)
rows = list(csv.DictReader(gzip.open(TABLE + ".tsv.gz", "rt"), delimiter="\t"))
primary = {}
if VER == "v6":
    for r in rows:
        if r["representative_transcript"] in prot:
            primary[r["gene_id"]] = r["representative_transcript"]
longest = {}
for t in prot:  # genes without a usable representative transcript: longest protein
    g = tx_gene[t]
    if g not in longest or len(prot[t]) > len(prot[longest[g]]):
        longest[g] = t
primary = {**longest, **primary}
write_fa(os.path.join(Q, f"{PREFIX}.transcripts.fa.gz"), tx)
write_fa(os.path.join(Q, f"{PREFIX}.cds.fa.gz"), cds)
write_fa(os.path.join(Q, f"{PREFIX}.proteins.faa.gz"), prot)
if VER == "v6":  # v5 r1.9 has one transcript per gene, so its protein file is already one protein per gene
    write_fa(os.path.join(Q, f"{PREFIX}.proteins.primary.faa.gz"), {t: prot[t] for t in sorted(primary.values())})
if V5GENOME:
    write_fa(os.path.join(Q, ORG_NAME + ".transcripts.fa.gz"), read_fa(os.path.join(TMP, "org_tx.fa")))

# --- GO: v5 from the INRAE functional annotation (Ontology_term of the v5 GFF); v6 copied from the v5 gene(s) a
# protein-coding v6 gene derives from (the label source: same, modified or merged model, or an identical protein)
v5go = collections.defaultdict(set)
for line in gzip.open(V5GFF, "rt"):
    if "\tmRNA\t" in line and "Ontology_term=" in line:
        lt = re.search(r"locus_tag=([^;\n]+)", line).group(1)
        v5go[lt].update(re.search(r"Ontology_term=([^;\n]+)", line).group(1).split(","))
go = {}
if VER == "v5":
    go = v5go
else:
    for r in rows:
        if r["gene_class"] != "protein_coding":
            continue
        m = re.search(r"identical protein at another locus \(([^)]+)\)", r["label_source"])
        src = [m.group(1)] if m else [x for x in r["v5_gene_ids"].split(";") if x]
        terms = set().union(*(v5go.get(x, set()) for x in src)) if src else set()
        if terms:
            go[r["gene_id"]] = terms
    go.update({g: v5go[g] for g in org_genes if g in v5go})
T = os.path.join(B, "tables")
with open(os.path.join(T, "gene2go.tsv"), "w") as fo, open(os.path.join(T, "gene2go.topgo.txt"), "w") as ft:
    fo.write("gene_id\tgo_id\n")
    for g in sorted(go):
        for t in sorted(go[g]):
            fo.write(f"{g}\t{t}\n")
        ft.write(f"{g}\t{', '.join(sorted(go[g]))}\n")

# --- tx2gene, per-gene annotation table, copies
with open(os.path.join(T, "tx2gene.tsv"), "w") as fo:
    fo.write("transcript_id\tgene_id\n")
    for t, g in tx_gene.items():
        fo.write(f"{t}\t{g}\n")
v6of = {}
for r in csv.DictReader(open(MAP), delimiter="\t"):
    v6of[r["v5_gene_id"]] = r
excl_reason = {r["gene_id"]: (r["reason"] + (f" ({r['kept_overlapping_gene']})" if r["kept_overlapping_gene"] else ""))
               for r in csv.DictReader(open(excl), delimiter="\t")}
gname = {}
for path in (gtf_all, gtf_org if V5GENOME else None):
    for line in gzip.open(path, "rt") if path else ():
        if "\tgene\t" in line:
            gname[attr(line, "gene_id")] = attr(line, "gene_name")
if V5GENOME:  # organelle genes: rows of the v5 table
    rows += [dict(r, n_transcripts="", model_source="v5 r1.9 (organelle add-on)", relation_to_v5="v5 organelle gene",
                  v5_gene_ids=r["gene_id"]) for r in csv.DictReader(gzip.open(f"{RES}/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz", "rt"),
                                                                    delimiter="\t") if r["gene_id"] in org_genes]


def ath(s):
    m = re.match(r"(AT[1-5CM]G\d{5})(?: \(([^)]*)\))?", s or "")
    return (m.group(1), m.group(2) or "") if m else ("", "")


cols = ["gene_id", "gene_name", "gene_biotype", "description", "confidence", "chr", "start", "end", "strand", "n_transcripts",
        "primary_transcript", "protein_length", "dna_binding_tf", "tf_family", "in_counting_gtf", "in_scRNA_gtf",
        "arabidopsis_best_hit", "arabidopsis_symbol", "n_go_terms"]
cols += (["model_source", "relation_to_v5", "v5_gene_ids", "mt4_gene_ids", "eviann_gene_id", "braker_gene_ids"] if VER == "v6"
         else ["v6_gene_ids", "v6_classes", "v6_status", "mt4_gene_ids", "ensembl_gene_id", "genbank_protein"])
ntx = collections.Counter(tx_gene.values())
with gzip.open(os.path.join(T, "gene_annotation.tsv.gz"), "wt") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        g = r["gene_id"]
        a, sym = ath(r["best_arabidopsis"])
        o = dict(gene_id=g, gene_name=gname.get(g, g), gene_biotype=gene_bt.get(g, ""), description=r["corrected_description"],
                 confidence=r["confidence"], chr=r["chr"], start=r["start"], end=r["end"], strand=r["strand"], n_transcripts=ntx.get(g, 0),
                 primary_transcript=primary.get(g, ""), protein_length=len(prot[primary[g]]) if g in primary else "",
                 dna_binding_tf=r["dna_binding_tf"], tf_family=r["tf_family"],
                 in_counting_gtf="yes" if g in in_cnt else f"organelle add-on ({ORG_NAME}.gtf.gz)" if g in org_genes
                 else "no: " + excl_reason.get(g, "r1.6 gene, not in the r1.9 gene models" if r.get("release") == "r1.6_only" else "not in GTF"),
                 in_scRNA_gtf="yes" if g in in_sc else f"organelle add-on ({ORG_NAME}.gtf.gz)" if g in org_genes else "no", arabidopsis_best_hit=a, arabidopsis_symbol=sym, n_go_terms=len(go.get(g, ())))
        for c in cols:
            if c not in o:
                o[c] = r.get(c, "")
        if VER == "v5":
            m = v6of.get(g, {})
            o.update(v6_gene_ids=m.get("v6_gene_ids", ""), v6_classes=m.get("v6_classes", ""), v6_status=m.get("status", ""))
        w.writerow(o)
for src, dst in ((TABLE + ".tsv.gz", os.path.basename(TABLE) + ".tsv.gz"), (TABLE + ".xlsx", os.path.basename(TABLE) + ".xlsx"),
                 (TF, "transcription_factors.tsv"), (MAP, "v5_to_v6.tsv")):
    shutil.copyfile(src, os.path.join(T, dst))
shutil.copyfile(os.path.join(HERE, f"bundle_README_{VER}.md"), os.path.join(B, "README.md"))

# --- checksums and a summary for the README check
shutil.rmtree(TMP)
with open(os.path.join(B, "md5sums.txt"), "w") as fo:
    for root, _, files in sorted(os.walk(B)):
        for fn in sorted(files):
            p = os.path.join(root, fn)
            if fn != "md5sums.txt":
                h = hashlib.md5()
                with open(p, "rb") as fi:
                    for chunk in iter(lambda: fi.read(1 << 20), b""):
                        h.update(chunk)
                fo.write(f"{h.hexdigest()}  {os.path.relpath(p, B)}\n")
cnt_bt = collections.Counter(gene_bt[g] for g in in_cnt)
print(f"{NAME}: {len(gene_bt) - len(org_genes)} genes in .all.gtf, {len(org_genes)} in the organelle add-on, {len(in_cnt)} in .counting.gtf {dict(cnt_bt)}, {len(in_sc)} in .scRNA.gtf;"
      f" {len(tx)} transcripts, {len(prot)} proteins ({len(primary)} primary, {internal_stops} with internal stops);"
      f" {len(go)} genes with GO")
