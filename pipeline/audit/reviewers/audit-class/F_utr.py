#!/usr/bin/env python3
"""Coordinator's UTR point, re-derived independently.
UTR features of each r1.9 mRNA (raw INRAE GFF3) as a proxy for INRAE/EuGene transcript evidence; cross-tab with v5c class,
expression (featureCounts 7 libs; own-strand BAM counts), NCBI context; then: what the project's own rules would give if
this transcript evidence were counted (unsupported_orf, gene_fragment, TE-by-homolog-name)."""
import collections, sys
import pandas as pd, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, R19_GFF, attrs, wilson

utr = collections.defaultdict(lambda: [0, 0, 0, 0])  # n5, n3, len5, len3 per mRNA
tx2g, src = {}, {}
with open(R19_GFF) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        if f[2] == "mRNA":
            a = attrs(f[8]); tx2g[a["ID"]] = a.get("locus_tag"); src[a.get("locus_tag")] = f[1]
        elif f[2] in ("five_prime_UTR", "three_prime_UTR"):
            a = attrs(f[8])
            for p in a.get("Parent", "").split(","):
                if p in tx2g:
                    u = utr[tx2g[p]]
                    if f[2] == "five_prime_UTR":
                        u[0] += 1; u[2] += int(f[4]) - int(f[3]) + 1
                    else:
                        u[1] += 1; u[3] += int(f[4]) - int(f[3]) + 1
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
E = pd.read_csv(A + "/out/C_expr_per_gene.tsv", sep="\t", keep_default_na=False, index_col=0)
F = pd.read_csv(A + "/out/F_decider.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
C = pd.read_csv(A + "/out/C_bam_counts.tsv", sep="\t", keep_default_na=False)
C = C[C.kind == "gene"].set_index("id")
AS = pd.read_csv(A + "/out/C_antisense.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
d = pd.DataFrame(index=B.index)
d["fate"] = B.fate
d["source"] = [src.get(g, "") for g in d.index]
d["n5"] = [utr[g][0] if g in utr else 0 for g in d.index]
d["n3"] = [utr[g][1] if g in utr else 0 for g in d.index]
d["len5"] = [utr[g][2] if g in utr else 0 for g in d.index]
d["len3"] = [utr[g][3] if g in utr else 0 for g in d.index]
d["utr"] = np.where((d.n5 > 0) & (d.n3 > 0), "both", np.where((d.n5 > 0) | (d.n3 > 0), "one", "none"))
d["reads7"] = pd.to_numeric(E.reads_total.reindex(d.index), errors="coerce").fillna(0)
d["aa"] = B.aa
d["ncbi_cat"] = B.ncbi_cat
d["dec_aa"] = pd.to_numeric(F.v6_aa.reindex(d.index), errors="coerce")
d["relation"] = F.relation.reindex(d.index)
d["coding_evidence"] = F.coding_evidence.reindex(d.index)
d["class_reason"] = F.class_reason.reindex(d.index)
d.to_csv(A + "/out/F_utr_per_gene.tsv", sep="\t")

keep = ["protein_coding", "protein_coding(r1.9_v6model)", "unsupported_orf", "pseudogene", "pseudogene_disrupted", "gene_fragment",
        "transposable_element", "lncRNA_candidate"]
x = d[d.fate.isin(keep)].copy()
x["cls"] = x.fate.replace({"protein_coding(r1.9_v6model)": "protein_coding", "pseudogene_disrupted": "pseudogene"})
print("== (2) re-derivation: UTR status and expression (>=10 reads, 7 libraries) per v5c class")
rows = []
for c in ["protein_coding", "unsupported_orf", "pseudogene", "gene_fragment", "transposable_element", "lncRNA_candidate"]:
    y = x[x.cls == c]
    b, n, o = y[y.utr == "both"], y[y.utr == "none"], y[y.utr == "one"]
    rows.append(dict(cls=c, genes=len(y), both=f"{len(b)/len(y):.1%}", one=f"{len(o)/len(y):.1%}", none=f"{len(n)/len(y):.1%}",
                     any_utr=f"{(len(b)+len(o))/len(y):.1%}", ge10_both=f"{(b.reads7 >= 10).mean():.1%}" if len(b) else "-",
                     ge10_one=f"{(o.reads7 >= 10).mean():.1%}" if len(o) else "-", ge10_none=f"{(n.reads7 >= 10).mean():.1%}" if len(n) else "-"))
pd.set_option("display.width", 250)
print(pd.DataFrame(rows).to_string(index=False))

u = x[x.cls == "unsupported_orf"]
print("\n== unsupported_orf by ORF length (r1.9 protein) and UTR status")
u = u.assign(L=np.where(u.aa < 100, "<100 aa", ">=100 aa"))
print(pd.crosstab(u.L, u.utr, margins=True).to_string())
print("\n== unsupported_orf: UTR status by NCBI context (strand-ambiguity check)")
print(pd.crosstab(u.ncbi_cat, u.utr, margins=True).to_string())
anti = u[u.ncbi_cat == "NCBI coding opposite strand only"].join(AS[["sense", "anti"]], how="left")
w = anti[(anti.utr != "none") & ((anti.sense + anti.anti) >= 10)]
print(f"antisense unsupported ORFs with a UTR and >=10 fragments on either strand: {len(w)}; own-strand share median "
      f"{(w.sense / (w.sense + w.anti)).median():.3f}; share < 0.2: {int(((w.sense / (w.sense + w.anti)) < 0.2).sum())}")

# (3) simulation of the project's rules with INRAE transcript evidence (UTR present) counted as 'transcript'
print("\n== (3) what the project's own T7 rules would give with INRAE transcript evidence (any UTR) counted")
sim = []
for g, r in x[x.cls.isin(["unsupported_orf", "gene_fragment", "transposable_element"])].iterrows():
    if r.utr == "none":
        sim.append((g, r.cls, r.cls, "no UTR: unchanged")); continue
    if r.cls == "unsupported_orf":
        # support becomes ['transcript'] only; lncRNA_candidate if ORF < 100 aa (no paralog by construction), else protein_coding
        for L, lab in ((r.aa, "r1.9 ORF length"),):
            sim.append((g, r.cls, "lncRNA_candidate" if L < 100 else "protein_coding", lab))
    elif r.cls == "gene_fragment":
        reason = r.class_reason
        if reason.startswith("no transcript evidence"):
            sim.append((g, r.cls, "protein_coding", "fragment rule needs no transcript; has homology so protein_coding"))
        else:  # 'protein-only model with no v5 counterpart' variant (relation new) - not applicable to r1.9 genes, keep
            sim.append((g, r.cls, r.cls, "other fragment rule: " + reason[:40]))
    elif r.cls == "transposable_element":
        if r.class_reason == "transposon-related homolog names":
            sim.append((g, r.cls, "protein_coding", "TE-by-homolog-name needs no transcript"))
        else:
            sim.append((g, r.cls, r.cls, "TE by domain or own description: unchanged"))
s = pd.DataFrame(sim, columns=["gene_id", "cls", "would_be", "why"])
print(pd.crosstab(s.cls, s.would_be, margins=True).to_string())
s.to_csv(A + "/out/F_utr_rule_simulation.tsv", sep="\t", index=False)
# robustness: require UTR AND own-strand expression in our libraries (>=10 reads) / or NCBI non-nothing
s = s.join(x[["utr", "reads7", "ncbi_cat", "aa"]], on="gene_id")
print("\nSame, counting only genes whose UTR evidence is not antisense-only (NCBI category != 'opposite strand only'):")
t = s[s.ncbi_cat != "NCBI coding opposite strand only"]
print(pd.crosstab(t.cls, t.would_be, margins=True).to_string())
# UTR length distribution: ab initio default-length UTRs would show spikes
print("\n5'UTR length mode check (top 5 lengths among genes with a 5'UTR):", d[d.len5 > 0].len5.value_counts().head(5).to_dict())
print("3'UTR length mode check:", d[d.len3 > 0].len3.value_counts().head(5).to_dict())
print("\nsource of models: ", d.source.value_counts().to_dict())
