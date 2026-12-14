#!/usr/bin/env python3
"""Check that the counting GTF of a bundle stops redundant models from taking reads (featureCounts ambiguity).

Simulates 20 sense-strand 100-bp reads from the primary transcript of 2,000 random protein-coding genes plus every gene
kept over a dropped overlapping model, aligns them with minimap2 (splice:sr) and counts them with featureCounts against
the all, counting and scRNA GTFs. Prints, per group, the share of reads assigned to their gene of origin.

Usage: simulate_counting_test.py <bundle_dir> <genome.fa> <work_dir> <minimap2> <featureCounts>
"""
import collections
import csv
import glob
import gzip
import os
import random
import subprocess
import sys

BUNDLE, GENOME, WORK, MM2, FC = sys.argv[1:6]
os.makedirs(WORK, exist_ok=True)
random.seed(7)
seqs, name = {}, None
for line in gzip.open(glob.glob(f"{BUNDLE}/sequences/*.transcripts.fa.gz")[0], "rt"):
    if line[0] == ">":
        name = line[1:].split()[0]
        seqs[name] = []
    else:
        seqs[name].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
ann = {r["gene_id"]: r for r in csv.DictReader(gzip.open(f"{BUNDLE}/tables/gene_annotation.tsv.gz", "rt"), delimiter="\t")}
pc = [g for g, r in ann.items() if r["gene_biotype"] == "protein_coding" and r["in_counting_gtf"] == "yes" and r["primary_transcript"] in seqs]
kept = {r["kept_overlapping_gene"] for r in csv.DictReader(open(f"{BUNDLE}/annotation/counting_gtf_excluded.tsv"), delimiter="\t")}
kept = {g for g in kept if g in ann and ann[g]["primary_transcript"] in seqs}
truth = {}
with open(f"{WORK}/reads.fa", "w") as fo:
    for g in sorted(set(random.sample(pc, 2000)) | kept):
        s = seqs[ann[g]["primary_transcript"]]
        if len(s) < 150:
            continue
        truth[g] = "genes kept over a dropped model" if g in kept else "random genes"
        for i in range(20):
            p = random.randrange(0, len(s) - 100)
            fo.write(f">{g}_{i}\n{s[p:p + 100]}\n")
with open(f"{WORK}/aln.sam", "w") as fo:
    subprocess.run([MM2, "-ax", "splice:sr", "-t", "4", "--secondary=no", GENOME, f"{WORK}/reads.fa"], stdout=fo,
                   stderr=subprocess.DEVNULL, check=True)
for gtf in sorted(glob.glob(f"{BUNDLE}/annotation/*.gtf.gz")):
    if "organelles" in gtf:
        continue
    subprocess.run([FC, "-s", "1", "-t", "exon", "-g", "gene_id", "-R", "CORE", "-a", gtf, "-o", f"{WORK}/fc.txt", "aln.sam"],
                   cwd=WORK, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    c = collections.Counter()
    for line in open(f"{WORK}/aln.sam.featureCounts"):
        read, status, _, target = (line.rstrip("\n").split("\t") + ["", ""])[:4]
        g = read.rsplit("_", 1)[0]
        c[(truth[g], "right gene" if status == "Assigned" and target == g else "other gene" if status == "Assigned" else status)] += 1
    for grp in sorted(set(truth.values())):
        tot = sum(v for (a, _), v in c.items() if a == grp)
        print(os.path.basename(gtf), f"{grp} ({tot // 20} genes):",
              ", ".join(f"{b} {100 * v / tot:.1f}%" for (a, b), v in sorted(c.items()) if a == grp))
