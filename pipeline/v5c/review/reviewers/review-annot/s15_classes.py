import sys, collections, re
sys.path.insert(0, ".")
from rv_lib import tsv, fasta
D = sys.argv[1]; REPO = "/home/user/Medicago_truncatula_v5_fix_gene_description"
genes = {r["gene_id"]: r for r in tsv(D + "/v5c2/assembly/genes.tsv")}
MAP = {r["v5_gene_id"]: r for r in tsv(REPO + "/results/t2t/v5_to_v6.tsv")}
V6 = {r["gene_id"]: r for r in tsv(D + "/t2t/out/v6_genes_reviewed.tsv")}
IND = {r["gene_id"]: r for r in tsv(REPO + "/pipeline/v5c/data/r19_independent_evidence.tsv.gz")}
CUR = {r["gene_id"]: r for r in tsv(REPO + "/pipeline/v5c/data/inrae_curator_models.tsv")}
V5T = {r["gene_id"]: r for r in tsv(REPO + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz")}
CHK = {r["gene_id"]: r for r in tsv(D + "/v5c2/r19_cds_check.tsv")}
p5 = fasta("r19_v5.faa")
PREC = ["pseudogene", "gene_fragment", "transposable_element", "lncRNA_candidate", "unsupported_orf"]
TE_NAME = re.compile(r"transpos|retrotranspos|retrovirus-related|gag-pol|\bgag\b|polyprotein|reverse transcriptase|RNA-directed DNA polymerase|integrase|\bTy3\b|\bTy1\b|copia|gypsy|LINE-1|\bMULE\b|helitron|En/Spm|CACTA|hAT family|\bhAT\b|MuDR|Mutator|\bzf-RVT\b|non-LTR|TY3-I", re.I)
def cev(g):
    r = IND.get(g)
    if not r: return (False, False)
    rs = float(r["ncbi_cds_in_frame_fraction"] or 0) >= 0.5 and r["ncbi_low_quality"] != "True" and r["ncbi_category"].startswith("NCBI coding (")
    lg = int(r["legumes_with_full_length_homolog"] or 0) >= 2
    return (rs, lg)
def tev(g):
    r = IND.get(g)
    if not r: return ""
    anti = r["antisense_to_ncbi_gene"] == "True"
    own = ((r["atlas_expressed_own_strand"] == "True" or r["inrae_utr"] in ("both", "one")) and not anti) or r["ncbi_category"].startswith(("NCBI lncRNA", "NCBI coding (identical", "NCBI coding (same-frame"))
    return "own strand" if own else "antisense only" if anti else "none"
res = collections.Counter(); mism = []; base = {}
for g, r in genes.items():
    if r["r19_biotype"] != "protein_coding" or r["gene_source"] not in ("r1.9", "r1.9_cds_refit"): continue
    m = MAP.get(g, {}); st = m.get("status", "")
    disrupted = "CDS disrupted by sequence correction; no valid replacement model" in r["gene_model_flag"] or "CDS invalid (frameshift" in r["gene_model_flag"]
    refit = r["gene_source"] == "r1.9_cds_refit"
    v6ids = [x for x in r["v6_gene_ids"].split(";") if x]            # includes the counterparts inherited from masked twins
    own_ids = [x for x in m.get("v6_gene_ids", "").split(";") if x]
    v6cls = [c for c in m.get("v6_classes", "").split(";") if c] or [V6[x]["gene_class"] for x in v6ids if x in V6 and x not in own_ids]
    if r["chr"] in ("MtrunA17CP", "MtrunA17MT") or st.startswith("organelle"): cls = "protein_coding"; why = "organelle"
    elif not v6cls: cls = "protein_coding"; why = "no v6 counterpart"
    elif "protein_coding" in v6cls: cls = "protein_coding"; why = "v6 pc"
    else:
        real = [c for c in v6cls if c not in ("partial_model", "readthrough")]
        if not real: cls = "protein_coding"; why = "v6 partial/readthrough only"
        else: cls = min(real, key=lambda c: PREC.index(c) if c in PREC else 9); why = "v6 " + cls
    v6call = cls
    intact = (CHK.get(g, {}).get("new_orf") == "ok" or refit) and not disrupted
    rs, lg = cev(g)
    if cls != "protein_coding" and intact:
        aa5 = len(p5.get(g, "")); aa6 = max([int(V6[x]["protein_length"] or 0) for x in v6ids if x in V6] or [0])
        rel6 = {V6[x]["relation_to_v5"] for x in v6ids if x in V6}
        reasons = " ".join(V6[x]["class_reason"] for x in v6ids if x in V6)
        keep = ""
        if g in CUR: keep = "curator"
        elif V5T.get(g, {}).get("curated_name"): keep = "curated name"
        elif cls == "pseudogene" and refit: keep = "refit?"      # needs support; resolved below by comparing
        elif cls == "pseudogene" and (re.search(r"lifted v\d CDS has a frameshift or in-frame stop codon on v\d", reasons) or f"homolog {g} " in reasons): keep = "v6-specific base / own protein"
        elif cls == "transposable_element":
            ind = IND.get(g, {}); doms_names = r["description"] + " " + ind.get("ncbi_product", "")
            if re.search(r"telomerase|polyprotein of EF-Ts|EF-Ts|ribonuclease H2 subunit", doms_names, re.I): keep = "host gene name"
            elif (rs or lg) and ind.get("ncbi_product") and not TE_NAME.search(ind.get("ncbi_product", "")) and lg: keep = "TE but conserved host gene"
            elif (rs or lg) and not TE_NAME.search(doms_names): keep = "TE?names only (needs domain test)"
        elif rs or lg: keep = "coding evidence"
        elif "modified" in rel6 and aa5 and aa6 and aa6 < 0.6 * aa5: keep = "different shorter ORF"
        if keep: cls = "protein_coding"; why = keep
        elif cls == "unsupported_orf" and tev(g) == "own strand" and aa5 < 100: cls = "lncRNA_candidate"; why = "transcribed <100 aa"
    if disrupted: cls = "pseudogene"; why = "disrupted"
    base[g] = (v6call, cls, why, intact, rs, lg)
    ok = cls == r["gene_class"]
    res[(ok, why, v6call, r["gene_class"])] += 1
    if not ok: mism.append((g, v6call, cls, why, r["gene_class"], r["gene_model_flag"][:120]))
print("my class == genes.tsv:", sum(v for k, v in res.items() if k[0]), " differ:", sum(v for k, v in res.items() if not k[0]))
for k, v in sorted(res.items(), key=lambda kv: (kv[0][0], -kv[1])):
    if not k[0] or v > 0 and k[1] not in ("v6 pc",): print(v, k)
print("\nmismatches (first 30):")
for x in mism[:30]: print(*x, sep="\t")
import pickle; pickle.dump(base, open("s15_base.pkl", "wb"))
