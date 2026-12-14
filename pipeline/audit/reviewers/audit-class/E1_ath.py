#!/usr/bin/env python3
"""E(i): Arabidopsis reference proteome (UniProt UP000006548, 39,272 proteins incl. isoforms) coverage by
(a) all r1.9 proteins and (b) the v5c protein-coding set (32,888 primary proteins). DIAMOND --more-sensitive, e<=1e-5, k=5.
'Good hit' = e <= 1e-10, >= 30 % identity, >= 50 % of the Arabidopsis protein covered. Counted per Arabidopsis gene (GN=)
to avoid isoform inflation. Lists Arabidopsis genes with a good hit only among reclassified r1.9 genes."""
import collections, gzip, re, sys
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S
gn, desc = {}, {}
for line in gzip.open(S + "/src/uniprot/ath.fasta.gz", "rt"):
    if line[0] == ">":
        k = line[1:].split()[0]
        m = re.search(r"GN=(\S+)", line); gn[k] = m.group(1) if m else k
        m = re.search(r" (.*?) OS=", line); desc[k] = m.group(1) if m else ""
def good(path, thr_cov=0.5):
    out = collections.defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if float(f[10]) > 1e-10 or float(f[2]) < 30:
            continue
        qcov = (int(f[7]) - int(f[6]) + 1) / int(f[12])
        if qcov >= thr_cov:
            out[f[0]].append((f[1], float(f[11]), float(f[2]), qcov))
    return out
r19 = good(A + "/data/ath_vs_r19.tsv")
v5c = good(A + "/data/ath_vs_v5c.tsv")
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
fate = B.fate.to_dict()
genes_all = set(gn.values())
def by_gene(h):
    s = collections.defaultdict(list)
    for q, hits in h.items():
        s[gn[q]] += hits
    return s
G19, G5c = by_gene(r19), by_gene(v5c)
print("Arabidopsis genes (GN):", len(genes_all))
print("with a good hit in all r1.9 proteins:", len(G19), "| in v5c protein-coding:", len(G5c))
# r1.9 genes that are retained (protein_coding incl. merged pieces) vs reclassified
rc = {"unsupported_orf", "pseudogene", "pseudogene_disrupted", "gene_fragment", "transposable_element", "lncRNA_candidate", "lncRNA"}
only_rc = [a for a, hits in G19.items() if a not in G5c and all(fate.get(t[0], "") in rc for t in hits)]
lost_other = [a for a in G19 if a not in G5c and a not in only_rc]
gained = [a for a in G5c if a not in G19]
print("good hit in r1.9 but not in v5c, and r1.9 hits only in reclassified genes:", len(only_rc))
print("good hit in r1.9 but not in v5c, other reasons (removed/merged/model changes):", len(lost_other))
print("good hit in v5c but not in r1.9 (merged/new/rebuilt models):", len(gained))
rows = []
for a in only_rc:
    hits = sorted(G19[a], key=lambda t: -t[1])
    acc = next(k for k, v in gn.items() if v == a)
    t = hits[0]
    rows.append(dict(ath_gene=a, ath_desc=desc[acc][:60], best_r19=t[0], r19_class=fate.get(t[0], ""), pid=t[2], ath_cov=round(t[3], 2), n_r19_hits=len(hits)))
d = pd.DataFrame(rows).sort_values(["r19_class", "pid"], ascending=[True, False])
d.to_csv(A + "/out/E1_ath_only_in_reclassified.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(d.r19_class.value_counts().to_string())
print(d.head(60).to_string(index=False))
