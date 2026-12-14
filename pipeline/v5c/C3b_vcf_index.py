#!/usr/bin/env python3
"""v5c step 3b (release 2): compress the corrections VCF with BGZF and index it with tabix, so that bcftools, tabix and
IGV can read it. Needs pysam (tools/venv_de). The VCF from C3 is already sorted by position.
Usage: C3b_vcf_index.py <corrections.vcf>   -> <corrections.vcf>.gz and .gz.tbi
"""
import sys

import pysam

src = sys.argv[1]
pysam.tabix_compress(src, src + ".gz", force=True)
pysam.tabix_index(src + ".gz", preset="vcf", force=True)
n = sum(1 for _ in pysam.VariantFile(src + ".gz"))
print(f"{src}.gz: BGZF, tabix-indexed, {n} records read back with htslib")
