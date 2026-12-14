#!/usr/bin/env python3
"""E(ii): BUSCO-style completeness (embryophyta_odb10, 1,614 BUSCOs) from hmmsearch --domtblout, scored the BUSCO v5 way:
a hit counts when its full-sequence score >= the lineage score cut-off; it is Complete when the matched protein length
(union of envelope coordinates) >= mean - 2 sd of the lineage length cut-off, otherwise Fragmented. Complete hits in >1
protein = Duplicated. Sets: r1.9 (all 44,594 proteins) vs v5c protein-coding (32,888 primary proteins)."""
import collections, sys
import pandas as pd
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, merge_iv
L = A + "/dl/busco/embryophyta_odb10"
cut = {l.split()[0]: float(l.split()[1]) for l in open(L + "/scores_cutoff")}
lens = {l.split()[0]: (float(l.split()[2]), float(l.split()[3])) for l in open(L + "/lengths_cutoff")}
hits = collections.defaultdict(lambda: collections.defaultdict(list))  # busco -> protein -> [(env_from, env_to)]
score = {}
for line in open(A + "/data/busco.domtbl"):
    if line.startswith("#"):
        continue
    f = line.split()
    prot, q, full = f[0], f[3], float(f[7])
    score[(q, prot)] = full
    hits[q][prot].append((int(f[19]), int(f[20])))
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
fate = B.fate.to_dict()
def status(prefix, keep=None):
    res = {}
    for b in cut:
        comp, frag = [], []
        for p, iv in hits.get(b, {}).items():
            if not p.startswith(prefix) or score[(b, p)] < cut[b]:
                continue
            gid = p.split("|", 1)[1]
            if keep is not None and not keep(gid):
                continue
            ml = sum(e - s + 1 for s, e in merge_iv(iv))
            sd, mean = lens[b]
            sd = sd or 1
            (comp if ml >= mean - 2 * sd else frag).append(gid)
        res[b] = ("D" if len(comp) > 1 else "S" if comp else "F" if frag else "M", comp, frag)
    return res
r19 = status("r19|")
v5c = status("v5c|")
r19pc = status("r19|", keep=lambda g: fate.get(g, "").startswith("protein_coding") or fate.get(g, "") == "merged_into_other")
def summ(name, res):
    c = collections.Counter(v[0] for v in res.values()); n = len(res)
    C = c["S"] + c["D"]
    print(f"{name:42s} C {C} ({C/n:.1%}) [S {c['S']}, D {c['D']}], F {c['F']} ({c['F']/n:.1%}), M {c['M']} ({c['M']/n:.1%}), n={n}")
summ("r1.9, all coding genes", r19)
summ("r1.9, only genes v5c keeps protein-coding", r19pc)
summ("v5c protein-coding set", v5c)
lost = [b for b in cut if r19[b][0] in "SD" and v5c[b][0] not in "SD"]
gained = [b for b in cut if v5c[b][0] in "SD" and r19[b][0] not in "SD"]
print("\ncomplete in r1.9 but not in v5c:", len(lost), "| complete in v5c but not in r1.9:", len(gained))
rows = []
for b in lost:
    rows.append(dict(busco=b, r19_status=r19[b][0], v5c_status=v5c[b][0], r19_complete_genes=";".join(r19[b][1]),
                     v5c_classes_of_those=";".join(fate.get(g, "?") for g in r19[b][1]), v5c_fragment_hits=";".join(v5c[b][2])))
d = pd.DataFrame(rows)
d.to_csv(A + "/out/E2_busco_lost.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
print(d.to_string(index=False))
