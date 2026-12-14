#!/usr/bin/env python3
"""Convert the corrected GFF3 files (v5 r1.9 or A17 T2T v6.0) to GTF for RNA-seq / single-cell tools
(STAR, HISAT2, featureCounts, Cell Ranger, STARsolo, alevin).

Every transcript gets transcript and exon lines (transcripts without exon features, e.g. tRNA, rRNA
and miRNA precursors, get one exon spanning the transcript), plus CDS and UTR lines where present.
Mature miRNA features are left out. Attributes: gene_id, transcript_id, gene_name (curated gene
symbol, else the INRAE symbol of a "symbol|ID" transcript Name, e.g. psbA for chloroplast genes, else gene_id),
gene_biotype, transcript_biotype.

  v5:  gene_id = locus tag (MtrunA17_Chr1g0146101), transcript_id = <locus tag>.1 (r1.9 has one
       transcript per gene); gene_biotype = protein_coding / ncRNA / tRNA / rRNA / miRNA
  v6:  gene_id = MtA17v6_ChrNg..., transcript_id = <gene_id>.N; gene_source = EviAnn / rebuilt / v5_liftoff;
       gene_biotype = gene_class
       (protein_coding, lncRNA, pseudogene, transposable_element, gene_fragment, unsupported_orf,
       lncRNA_candidate, readthrough, partial_model) or the RNA type of non-coding RNA genes

Usage: gff_to_gtf.py <in.gff3[.gz]> <out.gtf.gz> [classes]
  classes: optional comma-separated gene_biotype values to keep (default: all)
"""
import collections
import gzip
import re
import sys
from urllib.parse import unquote

GFF, OUT = sys.argv[1:3]
KEEP = set(sys.argv[3].split(",")) if len(sys.argv) > 3 else None
TX = {"mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"}
GENE = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
SUB = {"exon": "exon", "CDS": "CDS", "five_prime_UTR": "five_prime_utr", "three_prime_UTR": "three_prime_utr"}
RNA_BIOTYPE = {"mRNA": "protein_coding", "ncRNA": "ncRNA", "tRNA": "tRNA", "rRNA": "rRNA", "pre_miRNA": "miRNA",
               "lnc_RNA": "lncRNA", "pseudogenic_transcript": "pseudogene"}


def attrs(col9):
    return {k: unquote(v) for k, v in (kv.split("=", 1) for kv in col9.strip().rstrip(";").split(";") if "=" in kv)}


def safe(v):
    return re.sub(r'[";\t]', "_", v).strip()


op = gzip.open if GFF.endswith(".gz") else open
genes, txs, subs = {}, {}, collections.defaultdict(list)
order = []
for line in op(GFF, "rt"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = attrs(f[8])
    if f[2] in GENE:
        genes[a["ID"]] = (f, a)
        order.append(a["ID"])
    elif f[2] in TX and a.get("Parent") in genes:
        txs[a["ID"]] = (f, a)
    elif f[2] in SUB:
        for p in a.get("Parent", "").split(","):
            subs[p].append((SUB[f[2]], f))

by_gene = collections.defaultdict(list)
for tid, (f, a) in txs.items():
    by_gene[a["Parent"]].append(tid)

n_genes = n_tx = 0
with gzip.open(OUT, "wt", compresslevel=9) as fo:
    fo.write(f"#gtf-version 2.2\n#converted from {GFF.split('/')[-1]} by gff_to_gtf.py\n")
    for gid in order:
        gf, ga = genes[gid]
        v6 = "gene_class" in ga
        gene_id = ga["ID"] if v6 else ga.get("locus_tag", gid)
        tlist = by_gene.get(gid, [])
        if not tlist:
            continue
        if v6:
            biotype = ga["gene_class"]
            if biotype == "ncRNA":
                biotype = RNA_BIOTYPE.get(txs[tlist[0]][0][2], "ncRNA")
        else:
            biotype = RNA_BIOTYPE.get(txs[tlist[0]][0][2], "ncRNA")
        if KEEP and biotype not in KEEP:
            continue
        sym = [txs[t][1]["Name"].split("|")[0] for t in tlist if "|" in txs[t][1].get("Name", "")]  # INRAE "symbol|ID" names
        name = safe((ga.get("curated_name") or "").split("|")[0] or (sym[0] if sym else "")) or gene_id
        common = f'gene_id "{gene_id}"; gene_name "{name}"; gene_biotype "{biotype}";'
        if "gene_source" in ga:  # v5c: r1.9 / r1.9_merged_v6model / r1.9_v6model / new_from_v6
            common += f' gene_source "{safe(ga["gene_source"])}";'
        elif v6:  # where the model comes from: EviAnn, rebuilt (miniprot from RefSeq) or v5 (Liftoff)
            src = ga.get("model_source", "")
            common += f' gene_source "{"rebuilt" if src.startswith("miniprot") else "v5_liftoff" if src.startswith("v5") else "EviAnn"}";'
        bounds = {}  # transcript bounds from its exons (one r1.9 mRNA extends past its only exon)
        for t in tlist:
            ex = [(int(cf[3]), int(cf[4])) for k, cf in subs.get(t, []) if k == "exon"]
            bounds[t] = (min(x[0] for x in ex), max(x[1] for x in ex)) if ex else (int(txs[t][0][3]), int(txs[t][0][4]))
        lo = min(b[0] for b in bounds.values())
        hi = max(b[1] for b in bounds.values())
        fo.write("\t".join([gf[0], gf[1], "gene", str(lo), str(hi), ".", gf[6], ".", common]) + "\n")
        n_genes += 1
        for i, tid in enumerate(tlist, 1):
            tf, ta = txs[tid]
            t_id = tid if v6 else f"{gene_id}.{i}"
            tb = biotype if (v6 and tf[2] == "mRNA") else RNA_BIOTYPE.get(tf[2], "ncRNA")
            ta_txt = f'{common} transcript_id "{t_id}"; transcript_biotype "{tb}";'
            fo.write("\t".join([tf[0], tf[1], "transcript", str(bounds[tid][0]), str(bounds[tid][1]), ".", tf[6], ".", ta_txt]) + "\n")
            n_tx += 1
            children = sorted(subs.get(tid, []), key=lambda x: (int(x[1][3]), x[0]))
            if not any(k == "exon" for k, _ in children):
                children = [("exon", tf)] + children
            for k, cf in children:
                fo.write("\t".join([cf[0], cf[1], k, cf[3], cf[4], ".", cf[6], cf[7] if k == "CDS" else ".", ta_txt]) + "\n")
print(f"{n_genes} genes, {n_tx} transcripts -> {OUT}")
