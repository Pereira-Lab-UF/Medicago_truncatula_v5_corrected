#!/usr/bin/env python3
"""Scan every v5 protein against the current Pfam-A library (gathering thresholds).

Usage: 03_pfam_scan.py <Pfam-A.hmm.gz> <proteins.faa> <out.tsv> [threads]
Output columns: gene_id, pfam_acc, pfam_name, pfam_desc, ali_from, ali_to, env_from,
env_to, hmm_from, hmm_to, hmm_len, dom_score, dom_ievalue
"""
import gzip
import sys

import pyhmmer

hmm_path, faa, out = sys.argv[1:4]
threads = int(sys.argv[4]) if len(sys.argv) > 4 else 4

alphabet = pyhmmer.easel.Alphabet.amino()
with pyhmmer.easel.SequenceFile(faa, digital=True, alphabet=alphabet) as sf:
    seqs = sf.read_block()

with gzip.open(hmm_path, "rb") as fh, pyhmmer.plan7.HMMFile(fh) as hf:
    hmms = list(hf)

with open(out, "w") as fo:
    fo.write("gene_id\tpfam_acc\tpfam_name\tpfam_desc\tali_from\tali_to\tenv_from\tenv_to\thmm_from\thmm_to\thmm_len\tdom_score\tdom_ievalue\n")
    for top in pyhmmer.hmmsearch(hmms, seqs, cpus=threads, bit_cutoffs="gathering"):
        q = top.query
        acc = (q.accession or b"").decode() if isinstance(q.accession, bytes) else (q.accession or "")
        name = q.name.decode() if isinstance(q.name, bytes) else q.name
        desc = (q.description or b"").decode() if isinstance(q.description, bytes) else (q.description or "")
        for hit in top:
            if not hit.included:
                continue
            sid = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
            for d in hit.domains:
                if not d.included:
                    continue
                a = d.alignment
                fo.write(f"{sid}\t{acc}\t{name}\t{desc}\t{a.target_from}\t{a.target_to}\t{d.env_from}\t{d.env_to}\t"
                         f"{a.hmm_from}\t{a.hmm_to}\t{q.M}\t{d.score:.1f}\t{d.i_evalue:.2e}\n")
