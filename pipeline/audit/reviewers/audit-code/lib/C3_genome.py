#!/usr/bin/env python3
"""v5c step 3: build the corrected genome.

Applies corrections.tsv to the v5 genome (SNVs in place; insertions left-normalised, i.e. placed at the leftmost
equivalent slot of their homopolymer/tandem repeat) and hard-masks the redundant unplaced contigs. Sequence names and
order are those of v5.

Outputs in <out_dir>:
  MtrunA17r5.0c.genome.fa          corrected genome
  corrections.vcf                  every applied change, in v5 coordinates (anchor-base VCF 4.2)
  insertions.tsv                   tname, slot_left, slot_right, len, seq: canonical slot and the rightmost equivalent slot
                                   (used for gene-aware lifting, C4)
  v5_to_v5c.chain, v5c_to_v5.chain UCSC chain files (CrossMap / liftOver) for any v5 coordinate data
  masked_regions.bed               masked contigs
Usage: C3_genome.py <v5.fa> <corrections.tsv> <redundant_contigs.tsv> <out_dir>
"""
import collections
import csv
import os
import sys

V5, CORR, RED, OUT = sys.argv[1:5]


def read_fasta(path):
    seqs, order, name, buf = {}, [], None, []
    for line in open(path):
        if line[0] == ">":
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
            order.append(name)
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf)
    return seqs, order


seqs, order = read_fasta(V5)
mask = [r["contig"] for r in csv.DictReader(open(RED), delimiter="\t") if r["mask"] == "True"]
corr = collections.defaultdict(list)
for r in csv.DictReader(open(CORR), delimiter="\t"):
    corr[r["tname"]].append(r)

vcf = open(os.path.join(OUT, "corrections.vcf"), "w")
vcf.write("##fileformat=VCFv4.2\n##source=MtrunA17r5.0c pipeline/v5c/C3_genome.py\n"
          "##reference=MtrunA17r5.0-20161119-ANR.genome.fasta\n")
for n in order:
    vcf.write(f"##contig=<ID={n},length={len(seqs[n])}>\n")
vcf.write('##INFO=<ID=CLASS,Number=1,Type=String,Description="Correction class">\n'
          '##INFO=<ID=SLOTR,Number=1,Type=Integer,Description="Rightmost equivalent 0-based insertion slot (insertions)">\n'
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
ins_out = open(os.path.join(OUT, "insertions.tsv"), "w")
ins_out.write("tname\tslot_left\tslot_right\tlen\tseq\tcorrection_class\n")
chains = {"v5_to_v5c": [], "v5c_to_v5": []}
new = {}
stats = collections.Counter()
for name in order:
    s = list(seqs[name].upper())
    if name in mask:
        new[name] = "N" * len(s)
        stats["masked_bp"] += len(s)
        for k in chains:  # identity chain: coordinates are unchanged
            chains[k].append(f"chain {len(s)} {name} {len(s)} + 0 {len(s)} {name} {len(s)} + 0 {len(s)} {len(chains[k]) + 1}\n{len(s)}\n")
        continue
    rs = corr.get(name, [])
    for r in rs:  # SNVs first (no coordinate change)
        if r["type"] == "SNV":
            p = int(r["tpos"])
            assert s[p] == r["ref"], (name, p)
            s[p] = r["alt"]
            stats["snv"] += 1
            vcf.write(f"{name}\t{p + 1}\t.\t{r['ref']}\t{r['alt']}\t.\tPASS\tCLASS={r['correction_class'].replace(' ', '_')}\n")
    seq = "".join(s)
    ins = []
    for r in rs:
        if r["type"] != "INS":
            continue
        p, x = int(r["tpos"]), r["alt"]
        pl, xl = p, x
        while pl > 0 and seq[pl - 1] == xl[-1]:
            xl = xl[-1] + xl[:-1]
            pl -= 1
        pr, xr = p, x
        while pr < len(seq) and seq[pr] == xr[0]:
            xr = xr[1:] + xr[0]
            pr += 1
        ins.append((pl, pr, xl, r["correction_class"]))
    ins.sort()
    merged = []
    for pl, pr, x, c in ins:  # two insertions normalised to the same slot: concatenate
        if merged and merged[-1][0] == pl:
            merged[-1] = (pl, max(pr, merged[-1][1]), merged[-1][2] + x, merged[-1][3])
            stats["merged_slots"] += 1
        else:
            merged.append((pl, pr, x, c))
    out, prev = [], 0
    blocks = []  # (v5 block size, inserted length)
    for pl, pr, x, c in merged:
        out.append(seq[prev:pl])
        out.append(x)
        blocks.append((pl - prev, len(x)))
        prev = pl
        stats["ins"] += 1
        stats["ins_bp"] += len(x)
        ins_out.write(f"{name}\t{pl}\t{pr}\t{len(x)}\t{x}\t{c}\n")
        if pl > 0:
            vcf.write(f"{name}\t{pl}\t.\t{seq[pl - 1]}\t{seq[pl - 1] + x}\t.\tPASS\tCLASS={c.replace(' ', '_')};SLOTR={pr}\n")
        else:
            vcf.write(f"{name}\t1\t.\t{seq[0]}\t{x + seq[0]}\t.\tPASS\tCLASS={c.replace(' ', '_')};SLOTR={pr}\n")
    out.append(seq[prev:])
    new[name] = "".join(out)
    blocks.append((len(seq) - prev, 0))
    # chains: t = first assembly, q = second
    L5, L5c = len(seq), len(new[name])
    bl = [(sz, gap) for sz, gap in blocks]
    # a zero-size first block (insertion at slot 0) becomes a query start offset
    q_off = 0
    if bl and bl[0][0] == 0:
        q_off = bl[0][1]
        bl = bl[1:]
    lines5 = []
    for i, (sz, gap) in enumerate(bl):
        last = i == len(bl) - 1
        if last:
            lines5.append(f"{sz}")
        else:
            lines5.append(f"{sz}\t0\t{gap}")
    q_end_trim = 0
    if bl and bl[-1][0] == 0 and len(bl) > 1:  # insertion at the very end: drop the empty last block
        q_end_trim = blocks[-2][1]
    score = L5
    chains["v5_to_v5c"].append(f"chain {score} {name} {L5} + 0 {L5} {name} {L5c} + {q_off} {L5c - q_end_trim} {len(chains['v5_to_v5c']) + 1}\n"
                               + "\n".join(lines5) + "\n")
    lines5c = [l if "\t" not in l else "\t".join([l.split("\t")[0], l.split("\t")[2], "0"]) for l in lines5]
    chains["v5c_to_v5"].append(f"chain {score} {name} {L5c} + {q_off} {L5c - q_end_trim} {name} {L5} + 0 {L5} {len(chains['v5c_to_v5']) + 1}\n"
                               + "\n".join(lines5c) + "\n")
vcf.close()
ins_out.close()
for k, v in chains.items():
    with open(os.path.join(OUT, f"{k}.chain"), "w") as fo:
        fo.write("\n".join(v) + "\n")
with open(os.path.join(OUT, "MtrunA17r5.0c.genome.fa"), "w") as fo:
    for name in order:
        x = new[name]
        fo.write(f">{name}\n")
        for i in range(0, len(x), 60):
            fo.write(x[i:i + 60] + "\n")
with open(os.path.join(OUT, "masked_regions.bed"), "w") as fo:
    for name in mask:
        fo.write(f"{name}\t0\t{len(seqs[name])}\tredundant duplicate of v5 chromosome sequence\n")
with open(os.path.join(OUT, "genome_summary.tsv"), "w") as fo:
    fo.write("sequence\tv5_length\tv5c_length\tinserted_bp\n")
    for name in order:
        fo.write(f"{name}\t{len(seqs[name])}\t{len(new[name])}\t{len(new[name]) - len(seqs[name])}\n")
print(dict(stats), "masked contigs:", len(mask))
