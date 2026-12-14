"""C1 v6 coordinates (strand arithmetic for '-' alignments): v6 bases at v6_pos must equal the event's v6 allele
(SNV: alt or its complement; INS: alt or its reverse complement). Also the published differences table (1-based)."""
import csv, collections, sys, gzip
sys.path.insert(0, "lib")
import pysam
from agff import rc
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
v6 = pysam.FastaFile("ref/v6.fa"); v5 = pysam.FastaFile("ref/v5.fa")
res = collections.Counter(); ex = []
for r in csv.DictReader(open(S + "/v5c/events.tsv"), delimiter="\t"):
    p, n, st = int(r["v6_pos"]), int(r["len"]), r["v6_strand"]
    if r["type"] == "SNV":
        b = v6.fetch(r["v6_seq"], p, p + 1).upper(); exp = r["alt"] if st == "+" else rc(r["alt"])
    elif r["type"] == "INS":
        b = v6.fetch(r["v6_seq"], p, p + n).upper(); exp = r["alt"] if st == "+" else rc(r["alt"])
    else:
        # deletion: v5 bases at tpos must equal ref
        b = v5.fetch(r["tname"], int(r["tpos"]), int(r["tpos"]) + n).upper(); exp = r["ref"]
    ok = b == exp
    res[(r["type"], st, ok)] += 1
    if not ok and len(ex) < 5: ex.append((r["tname"], r["tpos"], r["type"], st, r["v6_seq"], p, b[:10], exp[:10]))
print(dict(res)); print(ex)
# the public table uses 1-based positions: spot-check the same identity there
res2 = collections.Counter()
for r in csv.DictReader(gzip.open(S + "/v5c/bundle/MtrunA17r5.0c_bundle/evidence/v5_v6_differences_with_decisions.tsv.gz", "rt"), delimiter="\t"):
    if r["type"] != "SNV": continue
    p = int(r["v6_pos_1based"]) - 1
    b = v6.fetch(r["v6_seq"], p, p + 1).upper()
    exp = r["v6_bases_v5_strand"] if r["v6_strand"] == "+" else rc(r["v6_bases_v5_strand"])
    v5b = v5.fetch(r["v5_seq"], int(r["v5_pos_1based"]) - 1, int(r["v5_pos_1based"])).upper()
    res2[("v6 base ok", b == exp, "v5 base ok", v5b == r["v5_bases"])] += 1
print("differences table SNVs:", dict(res2))
