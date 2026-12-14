"""Classify the 1,383 'not DNA-binding TF' genes from the raw INRAE InterProScan output (independent of the
project's Pfam 38.2 scan) and check membership in PlantTFDB's own M. truncatula list (Mt4.0 IDs mapped with the
INRAE correspondence table). Usage: b2_classify.py <scripts_dir> <out_dir> <S>"""
import sys, collections, re
sys.path.insert(0, sys.argv[1])
import pandas as pd, ipr_lib
OUT, S = sys.argv[2], sys.argv[3]
nt = pd.read_csv(OUT + "/the_1383.tsv", sep="\t", dtype=str).fillna("").set_index("gene_id")
ipr = ipr_lib.load_ipr(OUT + "/ipr87_compact.tsv.gz", set(nt.index))
mt4 = ipr_lib.load_mt4(S + "/src/inrae/20220812_CorrespondanceTables/JCVI-Mt4.0v2-gene.tsv")
ptdb = ipr_lib.load_planttfdb_mtr(S + "/src/planttfdb/Mtr_TF_list.txt.gz")

def has(A, *keys):
    return any(k in A for k in keys)
# --- accession groups (InterPro / Pfam / SMART / PROSITE as reported by INRAE's InterProScan 5 r87)
CLASSIC_C2H2 = ("PF00096", "PF13912", "PF13894", "PF12171", "SM00355", "PS50157", "PS00028", "IPR013087")
RING = ("IPR001841", "IPR018957", "IPR017907", "PF13639", "PF00097", "PF13923", "PF13920", "PF12678", "PF14634", "PF13445",
        "PF12861", "PF17123", "SM00184", "PS50089", "IPR011016", "PF12906", "SM00744", "IPR002867", "PF01485", "PF22191", "IPR044066")
SINA = ("IPR004162", "PF03145", "IPR013010", "PS51081", "PF21362", "PF21361")
U1 = ("IPR003604", "SM00451", "IPR013085", "PF06220", "PF12874", "IPR022755", "IPR000690", "PS50171")
HISTONE = ("IPR000558", "IPR000164", "IPR001951", "IPR002119", "PF00125", "PF16211", "PF15511")
TAF = ("PF02969", "PF04719", "PF03847", "PF02291", "PF03540", "PF07571", "PF07524", "PF10406", "PF02268", "PF04658")
NFY_CBF = ("PF00808", "IPR003958")
GRF_ZF = ("IPR010666", "PF06839", "PS51999")
WD40 = ("IPR001680", "PF00400", "SM00320", "PS50082", "PS50294", "IPR019775", "IPR017986")
STR_SYN = ("PF03088", "PF20067", "IPR018119")
TRANSPOSON = ("PF00078", "PF07727", "PF00665", "PF13456", "PF17917", "PF17919", "PF03732", "PF14223", "PF14244", "PF03108",
              "PF10551", "PF13963", "PF02992", "PF04827", "PF13976", "PF14111", "PF03004", "PF08284", "PF13961", "PF04937", "PF14392")
CHROMATIN = ("PF00176", "PF00856", "PF02373", "PF02375", "PF00628", "IPR001965", "IPR019787", "PF00439", "PF00385", "PF01388",
             "PF04433", "PF00850", "PF07496", "PF02791", "PF01426", "PF03366", "PF00855", "PF02178", "PF15612", "PF05964",
             "PF05965", "PF08711", "PF09011", "PF00505", "PF16627", "PF12165", "PF07533", "PF05066", "PF02182")
CO_REG = ("PF02309", "PF06200", "PF09425", "PF04844", "PF16136", "PF08337", "PF06203")
RNA = ("PF00076", "PF14259", "PF13893", "PF00270", "PF00271", "PF00013", "PF03114", "PF01805", "PF03129", "PF00098", "IPR001878",
       "PF13917", "PF16131", "PF03159", "PF17846", "PF08783", "PF04408", "PF09447", "PF00035", "PF02037")
KINASE = ("PF00069", "PF07714")
UBQ = ("PF00646", "PF12937", "PF13202", "PF04564", "PF00651", "PF00632", "PF00240", "SM00504")
CAT_WORDS = re.compile(r"synthase|transferase|kinase|hydrolase|oxidase|reductase|dehydrogenase|ligase|peptidase|protease|"
                       r"phosphatase|esterase|lyase|isomerase|polymerase|helicase|nuclease|topoisomerase|glycosyl|cellulose|"
                       r"methyltransferase|acetyltransferase|deaminase|carboxylase|mutase|epimerase|ATPase|transporter", re.I)

def classify(g, fam, hs):
    A = ipr_lib.accs(hs)
    pfn = " ".join(h["desc"] for h in hs if h["db"] in ("Pfam", "PANTHER"))
    tags = []
    if has(A, *CLASSIC_C2H2): tags.append("classicC2H2")
    if has(A, *RING): tags.append("RING")
    if has(A, *SINA): tags.append("SINA")
    if has(A, *U1): tags.append("U1")
    if has(A, *HISTONE): tags.append("histone")
    if has(A, *TAF) or re.search(r"TFIID|TAF\d|TBP-ASSOCIATED", pfn): tags.append("TAF")
    if has(A, *NFY_CBF): tags.append("CBF_NFY")
    if has(A, *GRF_ZF): tags.append("zfGRF")
    if has(A, *WD40): tags.append("WD40")
    if has(A, *STR_SYN) or re.search("STRICTOSIDINE", pfn): tags.append("strictosidine_synthase")
    if has(A, *TRANSPOSON) or re.search(r"POLYPROTEIN|TRANSPOSASE|RETROTRANSPOSON|GAG-POL|copia|MuDR|MULE", pfn, re.I): tags.append("transposon")
    if has(A, *CHROMATIN) or re.search(r"HISTONE-LYSINE|CHROMATIN|SWI/SNF|POLYCOMB|HISTONE DEACETYLASE|HISTONE ACETYL|BROMODOMAIN|DEMETHYLASE", pfn): tags.append("chromatin")
    if has(A, *CO_REG) or re.search(r"TOPLESS|LEUNIG|FLO8|AUX/IAA|AUXIN-RESPONSIVE PROTEIN IAA|JASMONATE ZIM|OVATE", pfn, re.I): tags.append("coregulator")
    if re.search(r"MEDIATOR", pfn): tags.append("mediator")
    if has(A, *RNA) or re.search(r"SPLICING|RNA-BINDING|RIBONUCLEOPROTEIN|EXORIBONUCLEASE|RNA HELICASE", pfn): tags.append("RNA")
    if has(A, *KINASE): tags.append("kinase")
    if has(A, *UBQ) or re.search(r"UBIQUITIN|E3 ", pfn): tags.append("ubiquitin")
    if CAT_WORDS.search(pfn): tags.append("enzyme_word")
    return tags

def bucket(fam, tags, hs):
    t = set(tags)
    if not hs: return "no InterProScan hit"
    if fam == "C2H2":
        if "SINA" in t: return "SINA E3 ligase"
        if "RING" in t: return "RING-type (E3 ligase) finger"
        if "U1" in t: return "U1-type/matrin finger (RNA-binding)"
        if "classicC2H2" in t: return "classic C2H2 finger present"
        return "other"
    if fam == "Hap3/NF-YB":
        if "histone" in t: return "core histone"
        if "TAF" in t: return "TFIID TAF (general TF)"
        if "CBF_NFY" in t: return "CBF/NF-Y histone fold, no histone (NC2/DPB/CHRAC/NF-Y?)"
        return "other"
    if fam == "WD40-like":
        if "strictosidine_synthase" in t: return "strictosidine-synthase-like propeller (not WD40)"
        if "coregulator" in t: return "WD40 co-repressor (TPL/LUG-type)"
        if "chromatin" in t: return "WD40 chromatin protein"
        if "WD40" in t: return "WD40 repeat protein, other"
        return "other / no WD40 repeat"
    if fam == "CCHC(Zn)":
        if "transposon" in t: return "transposon/retroelement"
        if "RNA" in t: return "RNA-binding/processing"
        return "other"
    if fam == "GRF":
        return "zf-GRF" if "zfGRF" in t else "other"
    return "other family"

rows = []
for g, r in nt.iterrows():
    hs = ipr.get(g, [])
    tags = classify(g, r.regulator, hs)
    m = sorted(mt4.get(g, []), key=lambda x: -(x[1] + x[2]))
    pt = sorted({ptdb[x[0]] for x in m if x[0] in ptdb})
    pt_best = ptdb.get(m[0][0], "") if m else ""
    rows.append(dict(gene_id=g, family=r.regulator, reg_type=r.reg_type, itak_type=r.itak_type, tags=",".join(tags),
                     bucket=bucket(r.regulator, tags, hs), mt4=";".join(x[0] for x in m), planttfdb_any=";".join(pt),
                     planttfdb_bestmap=pt_best, product=r["product"]))
d = pd.DataFrame(rows).set_index("gene_id")
d.to_csv(OUT + "/the_1383_classified.tsv", sep="\t")
for fam in ["C2H2", "WD40-like", "CCHC(Zn)", "Hap3/NF-YB", "GRF"]:
    sub = d[d.family == fam]
    print(f"\n{fam} (n={len(sub)}):"); print(sub.bucket.value_counts().to_string())
print("\nMapped to a Mt4.0v2 gene:", (d.mt4 != "").sum(), "of", len(d))
print("In PlantTFDB Mtr list via ANY mapped Mt4 gene:", (d.planttfdb_any != "").sum())
print("In PlantTFDB Mtr list via BEST mapped Mt4 gene:", (d.planttfdb_bestmap != "").sum())
x = d[d.planttfdb_any != ""]
print(pd.crosstab(x.family, x.planttfdb_any).to_string())
x.to_csv(OUT + "/the_1383_in_planttfdb.tsv", sep="\t")
