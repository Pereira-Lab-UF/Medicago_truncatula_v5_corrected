"""Draw the fixed-seed audit samples. Writes only gene IDs + published name (+ curated entry) so judging stays blind.
Usage: c0_samples.py <project tsv.gz> <INRAE dir> <out dir>"""
import sys, re
import pandas as pd
T, F, OUT = sys.argv[1:4]
SEED = 20261111
cols = ["gene_id", "verdict", "original_description_source", "original_description", "dna_binding_tf", "corrected_description", "biotype", "release"]
t = pd.read_csv(T, sep="\t", dtype=str, usecols=cols).fillna("")
pc = t[t.biotype == "protein_coding"]
claims = pc.original_description.str.contains("transcription factor", case=False)
plain_claim = pc.original_description.str.contains("transcription factor", case=False) & ~pc.original_description.str.contains("interactor and regulator", case=False)
frames = {
 "S1_notTF_1383": pc[(pc.original_description_source == "TF/regulator prediction (PlantTFcat/iTAK)") & (pc.verdict == "Discrepant: not a DNA-binding transcription factor")],
 "S2_TFlabel_confirmed": pc[claims & (pc.dna_binding_tf == "yes")],
 "S3_projectTF_not_published": pc[~claims & (pc.dna_binding_tf == "yes")],
 "S4_E2P2_unsupported": pc[(pc.original_description_source == "enzyme-function prediction (E2P2/EC)") & pc.verdict.isin(["Partially consistent", "Discrepant: description not supported by evidence"])],
 "S5_curated_contradicted": pc[pc.corrected_description.str.contains(r"\(curated name .* not supported\)", regex=True)],
}
n = {"S1_notTF_1383": 60, "S2_TFlabel_confirmed": 40, "S3_projectTF_not_published": 40, "S4_E2P2_unsupported": 40, "S5_curated_contradicted": None}
names = pd.read_csv(F + "/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gene_names.tsv", sep="\t", dtype=str).fillna("")
cur = names.groupby("locus_tag").agg(lambda s: " | ".join(x for x in s if x)).to_dict("index")
allg = []
for k, fr in frames.items():
    s = fr if n[k] is None else fr.sample(n=n[k], random_state=SEED)
    print(k, "frame", len(fr), "sample", len(s))
    with open(f"{OUT}/{k}.ids.tsv", "w") as fh:
        fh.write("gene_id\tpublished\tcurated_acronym\tcurated_product\tcurated_pmid\n")
        for _, r in s.sort_values("gene_id").iterrows():
            c = cur.get(r.gene_id, {})
            fh.write(f"{r.gene_id}\t{r.original_description}\t{c.get('acronym','')}\t{c.get('geneProduct','')}\t{c.get('genePublication','')}\n")
            allg.append(r.gene_id)
open(f"{OUT}/all_sample_ids.txt", "w").write("\n".join(sorted(set(allg))) + "\n")
print("unique sampled genes", len(set(allg)))
