#!/usr/bin/env python3
"""Test F: quantify specific rule problems found by reading T4/T5/T6/T7/C6."""
import collections, re, sys
import pandas as pd, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, S, R, GENE_TABLE
F = pd.read_csv(A + "/out/F_decider.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
gt = pd.read_csv(GENE_TABLE, sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
m = pd.read_csv(R + "/results/t2t/v5_to_v6.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("v5_gene_id")
v6 = pd.read_csv(S + "/t2t/out/v6_genes_reviewed.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
nc = F[F.v5c_class != "protein_coding"].copy()
print("== 1. organelle genes reclassified through nuclear v6 copies")
org = nc[nc.index.str.contains("_CPg|_MTg")]
print(org[["v5c_class", "decider", "relation", "class_reason"]].to_string())

print("\n== 2. pseudogene calls whose miniprot template is the gene's own r1.9 protein (disablement can only come from a v5/v6 difference)")
ps = nc[nc.v5c_class == "pseudogene"].copy()
ps["tmpl"] = ps.class_reason.str.extract(r"homolog (\S+) aligns")[0]
ps["tsrc"] = ps.class_reason.str.extract(r"^(\w+) homolog")[0]
own = ps[ps.tmpl == ps.index]
print("own-template pseudogene calls:", len(own), "| exempted by C6? (CODING_FIX only matches the Liftoff valid_ORF reason) -> no")
print(own[["relation", "class_reason"]].head(10).to_string())
ps["tid"] = ps.class_reason.str.extract(r"\((\d+)% identity\)")[0].astype(float)
ps["fs"] = ps.class_reason.str.extract(r"with (\d+) frameshift")[0].astype(float)
ps["stp"] = ps.class_reason.str.extract(r"and (\d+) in-frame stop")[0].astype(float)
print("\npseudogene reasons:", ps.class_reason.str.extract(r"^(\w+ homolog|the lifted v5 CDS)")[0].value_counts().to_dict())
print("template source:", ps.tsrc.value_counts().to_dict())
print("template identity quantiles:", ps.tid.quantile([.1, .25, .5, .75, .9]).to_dict())
print("templates < 60 % identity:", int((ps.tid < 60).sum()), "| exactly one disablement (1 frameshift or 1 stop):", int(((ps.fs + ps.stp) == 1).sum()))
lifted_invalid = ps.class_reason.str.startswith("the lifted v5 CDS")
print("pseudogene via 'lifted v5 CDS not a valid ORF on v6' (should be exempted when v5c ORF intact):", int(lifted_invalid.sum()))

print("\n== 3. TE class: reasons, non-TE Pfam domains in TE_PFAM, domesticated-transposase signatures")
te = nc[nc.v5c_class == "transposable_element"].copy()
te["reason"] = np.where(te.class_reason.str.startswith("transposon protein domains"), "TE Pfam domain",
                        np.where(te.class_reason == "transposon-related homolog names", "homolog names", "own description"))
print(te.reason.value_counts().to_dict())
pf = collections.defaultdict(set)
for line in open(S + "/work/pfam_domains.tsv"):
    f = line.split("\t")
    pf[f[0]].add(f[2])
te["pfam"] = [",".join(sorted(pf.get(g, ()))) for g in te.index]
def sig(p):
    s = set(p.split(","))
    if "Dimer_Tnp_hAT" in s and ("zf-BED" in s or "hAT-like_RNase-H" in s): return "hAT-derived ZBED (DAYSLEEPER/RICESLEEPER-like)"
    if "FAR1" in s: return "FAR1/FHY3 (MULE) TF family"
    if ("DDE_Tnp_4" in s or "Plant_tran" in s) and ("Myb_DNA-bind_3" in s or "Myb_DNA-bind_4" in s or "Myb_DNA-binding" in s): return "MYB + Harbinger DDE (L10-interacting MYB-like)"
    if "RNase_H2-Ydr279" in s: return "RNase H2 subunit B domain"
    if "Exo_endo_phos_2" in s and len(s) == 1: return "Exo_endo_phos_2 only"
    return ""
te["signature"] = te.pfam.map(sig)
print(te.signature.value_counts().to_dict())
named = B.reindex(te.index)
te["ncbi_product"] = named.ncbi_product
te["ncbi_cat"] = named.ncbi_cat
nonte_name = te[(te.ncbi_cat.str.contains("named")) & ~te.ncbi_product.str.contains("transpos|retrovir|Pol polyprotein|gag|reverse transcriptase|integrase", case=False)]
print("TE-class genes with a same-frame NCBI model carrying a non-TE name:", len(nonte_name))
print(nonte_name.ncbi_product.str.slice(0, 50).value_counts().head(20).to_string())
te.to_csv(A + "/out/F_te_audit.tsv", sep="\t")

print("\n== 4. C6 takes the FIRST listed v6 class when no v6 counterpart is protein_coding")
mm = m.reindex(nc.index)
multi = mm[mm.v6_classes.str.count(";") >= 1]
distinct = multi[multi.v6_classes.map(lambda s: len({c for c in s.split(";") if c}) > 1)]
print("reclassified r1.9 genes with >= 2 v6 counterparts:", len(multi), "| with >= 2 different v6 classes (order decides):", len(distinct))
print(distinct.v6_classes.value_counts().head(8).to_string())

print("\n== 5. class inherited from a v6 model with a DIFFERENT protein ('modified' relation): class computed on another ORF")
mod = nc[nc.relation == "modified"]
print("n =", len(mod), mod.v5c_class.value_counts().to_dict())

print("\n== 6. fragment rule: homolog identity threshold (documented >= 60 % for RefSeq / v5 homologs) and same-locus RefSeq models")
fr = nc[nc.v5c_class == "gene_fragment"].copy()
fr["hom"] = fr.class_reason.str.extract(r"homolog (\S+)$")[0]
fr["hsrc"] = np.select([fr.hom.str.startswith(("XP_", "NP_")), fr.hom.str.startswith("MtrunA17"), fr.hom.str.contains("_")],
                       ["RefSeq", "v5", "Swiss-Prot/Ath"], "other")
print("fragment homolog source:", fr.hsrc.value_counts().to_dict())
ge = pd.read_csv(S + "/t2t/work/gene_evidence.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
def pid_of(row):
    dec = row.decider
    if dec not in v6.index:
        return np.nan
    eid = v6.loc[dec, "eviann_gene_id"]
    return np.nan
bb = B.reindex(fr.index)
fr["same_locus_refseq"] = (fr.hom == bb.ncbi_prot) & (fr.hsrc == "RefSeq")
print("fragments whose 'homolog' is the NCBI RefSeq model of the SAME locus (in frame):", int(fr.same_locus_refseq.sum()))
x = fr[fr.same_locus_refseq]
print("   of these, NCBI model RNA-seq coverage >= 90 %:", int((pd.to_numeric(bb.loc[x.index, 'rnaseq_cov'], errors='coerce') >= 90).sum()),
      "; with intron support in >= 1 sample:", int((pd.to_numeric(bb.loc[x.index, 'intron_samples'], errors='coerce') >= 1).sum()))
fr.to_csv(A + "/out/F_fragment_audit.tsv", sep="\t")

print("\n== 7. lifted v5 models (no EviAnn model): transcript evidence is 'no' by construction")
print(nc[nc.relation == "v5 model (lifted)"].v5c_class.value_counts().to_dict())

print("\n== 8. review coverage of the 10,522 reclassified r1.9 genes (deciding v6 gene)")
print(nc.review.str.replace(r":.*", "", regex=True).value_counts().to_dict())
