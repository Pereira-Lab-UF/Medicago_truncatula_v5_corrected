"""Recompute the 3,458 / 1,383 numbers from the raw INRAE release and compare with the project's table.
Usage: a4_counts.py <INRAE FunctionalAnnotation dir> <project gene_descriptions.tsv.gz> <outdir>"""
import sys, collections, re, gzip
import pandas as pd
F, T, OUT = sys.argv[1:4]
s = pd.read_csv(F + "/annotation/MtrunA17r5.0-ANR-EGN-r1.9.summary.tsv", sep="\t", dtype=str).fillna("").set_index("LOCUS_TAG")
names = pd.read_csv(F + "/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gene_names.tsv", sep="\t", dtype=str).fillna("")
cur = set(names.locus_tag[names.geneProduct != ""])
itak = {}
for l in open(F + "/sources/iTAK/MtrunA17r5.0-ANR-EGN-r1.9.iTAK.tf_classification.txt"):
    f = l.rstrip("\n").split("\t"); itak[f[0]] = f[1:]
ptfc = collections.defaultdict(list)
for l in open(F + "/sources/PlantTFcat/MtrunA17r5.0-ANR-EGN-r1.9.PlantTFcat.tf.txt"):
    f = l.rstrip("\n").split("\t")
    if f[0] != "family": ptfc[f[3]].append((f[0], f[1]))
cols = ["gene_id", "verdict", "original_description_source", "original_description", "original_tf_label", "dna_binding_tf", "tf_family", "review_status", "release", "biotype"]
t = pd.read_csv(T, sep="\t", dtype=str, usecols=cols).fillna("").set_index("gene_id")
print("project table genes", len(t), "protein-coding", (t.biotype == "protein_coding").sum())
# --- my own strict definition: PRODUCT contains the regulator template '<TYPE> <FAM> family' (or 'transcription factor <FAM> family' etc.)
def strict_reg_name(g, r):
    if not r.REGULATOR: return False
    p = r.PRODUCT.lower()
    fam = r.REGULATOR.lower()
    return (fam + " family") in p
# --- project's rule (07_integrate.original_source) re-implemented
def proj_rule(g, r):
    p = r.PRODUCT.lower()
    if g in cur: return "cur"
    if re.fullmatch(r"\s*(putative|hypothetical) protein\s*", p): return "placeholder"
    if r.REGULATOR and r.REGULATOR.lower() in p: return "reg"
    return "other"
rows = []
for g, r in s.iterrows():
    rows.append(dict(gene_id=g, product=r.PRODUCT, regulator=r.REGULATOR, reg_type=r.REGULATOR_TYPE,
                     itak_family=itak.get(g, ["", ""])[0], itak_type=itak.get(g, ["", ""])[1],
                     ptfc=";".join(f"{a}[{b}]" for a, b in ptfc.get(g, [])),
                     curated=g in cur, proj_rule=proj_rule(g, r), strict=strict_reg_name(g, r),
                     claims_tf=bool(re.search("transcription factor", r.PRODUCT, re.I))))
d = pd.DataFrame(rows).set_index("gene_id")
print("my re-implementation of the project's source rule: reg =", (d.proj_rule == "reg").sum())
print("strict template '<FAM> family' in PRODUCT, not curated:", (d.strict & ~d.curated).sum(), " incl. curated:", d.strict.sum())
print("project table: TF/regulator source =", (t.original_description_source == "TF/regulator prediction (PlantTFcat/iTAK)").sum())
pr = d[d.proj_rule == "reg"]
print("  reg by project-rule but not strict template:", (~pr.strict).sum())
for g, r in pr[~pr.strict].head(20).iterrows(): print("     ", g, "|", r["product"], "|", r.regulator, "|", r.reg_type)
# join
j = d.join(t, how="left")
sel = j[(j.original_description_source == "TF/regulator prediction (PlantTFcat/iTAK)")]
print("\nverdicts among TF/regulator-source genes:"); print(sel.verdict.value_counts().to_string())
nt = sel[sel.verdict == "Discrepant: not a DNA-binding transcription factor"]
print("\nN 'not a DNA-binding TF' with TF/regulator source:", len(nt))
nt.to_csv(OUT + "/the_1383.tsv", sep="\t")
# what does 'transcription factor' in the product mean for these?
def tf_phrase(p):
    pl = p.lower()
    for k in ["transcription factor interactor and regulator", "response regulator and putative novel transcription factor",
              "response regulator and transcription factor", "transcription factor & chromatin remodeling &metalloenzymes",
              "putative transcription factor & chromatin remodeling", "transcription factor & chromatin remodeling",
              "transcription factor/ chromatin remodeling", "transcription factor and/or regulators", "transcription factor & lipid binding",
              "putative novel transcription factor"]:
        if k in pl: return k
    if "transcription factor" in pl: return "transcription factor (plain)"
    return "no 'transcription factor' string"
nt = nt.assign(tf_phrase=nt["product"].map(tf_phrase))
print("\nphrase containing 'transcription factor' in the published name of the 1,383:")
print(nt.tf_phrase.value_counts().to_string())
print("\nREGULATOR_TYPE (source-tool type) of the 1,383:"); print(nt.reg_type.value_counts().to_string())
print("\niTAK type of the 1,383:"); print(nt.itak_type.replace("", "(no iTAK call)").value_counts().to_string())
print("\nwho supplied the label (PlantTFcat call present?):", (nt.ptfc != "").sum(), "with PlantTFcat;", (nt.ptfc == "").sum(), "iTAK-only")
print("\nREGULATOR family of the 1,383:"); print(nt.regulator.value_counts().head(40).to_string())
