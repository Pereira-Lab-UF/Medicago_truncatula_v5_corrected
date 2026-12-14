#!/usr/bin/env python3
"""Compact cards for calibration: every merge in automated category C, a random 20 of B1/B2 not in the main sample (seed 7)."""
import csv, os, random, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *
import importlib.util
spec = importlib.util.spec_from_file_location("c1", os.path.join(os.path.dirname(__file__), "c1_cards.py"))
OUT = A + "/out"
E = {r["merge_id"]: r for r in tsv(OUT + "/merge_evidence.tsv")}
samp = {r["merge_id"] for r in tsv(OUT + "/sample_ids.tsv")}
C = sorted(m for m, e in E.items() if e["category"].startswith("C"))
B = sorted(m for m, e in E.items() if e["category"][:2] in ("B1", "B2") and m not in samp)
random.seed(7)
Bs = sorted(random.sample(B, 20))
open(OUT + "/calib_ids.tsv", "w").write("set\tmerge_id\n" + "".join(f"C\t{m}\n" for m in C) + "".join(f"B\t{m}\n" for m in Bs))
print(len(C), len(B), len(Bs))
