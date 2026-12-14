"""Test B: biological category of each of the 1,383 from the raw INRAE InterProScan r87 output (rule-based, independent
of the project's Pfam scan and review). Categories are ordered by priority. Usage: b5_biocat.py <scripts> <out>"""
import sys, re, collections
sys.path.insert(0, sys.argv[1])
import pandas as pd, ipr_lib
OUT = sys.argv[2]
nt = pd.read_csv(OUT + "/the_1383_classified.tsv", sep="\t", dtype=str).fillna("").set_index("gene_id")
ipr = ipr_lib.load_ipr(OUT + "/ipr87_compact.tsv.gz", set(nt.index))
P = lambda *a: set(a)
TRANSPOSON = P("PF00078", "PF07727", "PF00665", "PF13456", "PF17917", "PF17919", "PF03732", "PF14223", "PF14244", "PF03108", "PF10551",
               "PF13963", "PF02992", "PF04827", "PF13976", "PF14111", "PF03004", "PF08284", "PF13961", "PF04937", "PF14392", "PF05699",
               "PF13359", "PF04434", "PF10536", "PF02892", "PF14372", "PF14291", "PF00098_X")
HISTONE_IPR = P("IPR000558", "IPR000164", "IPR001951", "IPR002119")
GTF_RX = re.compile(r"TRANSCRIPTION INITIATION FACTOR|TFIID|TAF\d|TBP-ASSOCIATED|TATA|TFIIF|TFIIH|TFIIB|TFIIE|GENERAL TRANSCRIPTION FACTOR II|GENERAL TRANSCRIPTION FACTOR 3C|"
                    r"MEDIATOR|DNA-DIRECTED RNA POLYMERASE|RNA POLYMERASE II TRANSCRIPTIONAL COACTIVATOR|MULTIPROTEIN BRIDGING|"
                    r"ENDOTHELIAL DIFFERENTIATION-RELATED FACTOR|DOWN-REGULATOR OF TRANSCRIPTION|NEGATIVE COFACTOR 2|TRANSCRIPTION ELONGATION|"
                    r"SUPPRESSOR OF TY|DR1-ASSOCIATED|NC2", re.I)
GTF_PF = P("PF05793", "PF04056", "PF07975", "PF08567", "PF02969", "PF04719", "PF03847", "PF02291", "PF03540", "PF07571", "PF07524",
           "PF10406", "PF02268", "PF04658", "PF02229", "PF01096", "PF07500", "PF01805_X")
CHROM_PF = P("PF00176", "PF00856", "PF02373", "PF02375", "PF00439", "PF00385", "PF01388", "PF04433", "PF00850", "PF01853", "PF07496",
             "PF02791", "PF15612", "PF15613", "PF01426", "PF03366", "PF00855", "PF05641", "PF01429", "PF00505", "PF09011", "PF01448",
             "PF08711", "PF02178", "PF02201", "PF09110", "PF00956", "PF18868", "PF01342", "PF05965", "PF05964", "PF16627", "PF12165",
             "PF07533", "PF02182", "PF00628", "PF13771", "PF13831", "PF17907", "PF15057", "PF12047")
CHROM_RX = re.compile(r"HISTONE-LYSINE|HISTONE LYSINE|CHROMATIN|POLYCOMB|HISTONE DEACETYLASE|HISTONE ACETYLTRANSFERASE|BROMODOMAIN|"
                      r"CHROMODOMAIN|SWI/SNF|METHYL-CPG|HISTONE CHAPERONE|NUCLEOSOME ASSEMBLY|HIGH MOBILITY GROUP|AT-RICH INTERACTIVE|"
                      r"PROTEIN HIRA|ULTRAPETALA|TRANSCRIPTIONAL ADAPTOR|EAF1|DNAJ HOMOLOG SUBFAMILY C MEMBER 2|MICROSPHERULE|"
                      r"HISTONE DEMETHYL|JMJC|SET DOMAIN|HISTONE-BINDING PROTEIN|RETINOBLASTOMA-BINDING PROTEIN [457]|ZINC FINGER CW-TYPE|"
                      r"PHD FINGER FAMILY|HOMEOBOX-DDT|DEK|MORC|INO80|SAGA|SPT-ADA", re.I)
COREG_PF = P("PF02309", "PF06200", "PF09425", "PF04844", "PF16136", "PF05678", "PF02135")
COREG_RX = re.compile(r"TOPLESS|LEUNIG|FILAMENTOUS GROWTH FLO8|SEUSS|AUXIN-RESPONSIVE PROTEIN IAA|TIFY|JASMONATE|OVATE|"
                      r"TRANSCRIPTION REPRESSOR OFP|SYNOVIAL SARCOMA|VQ MOTIF|BTB/POZ AND TAZ|TRANSCRIPTIONAL COREPRESSOR|"
                      r"TRANSCRIPTION COFACTOR|COACTIVATOR|F-BOX-LIKE/WD REPEAT TBL1|NINJA|REGULATORY PROTEIN NPR", re.I)
TFFRAG_RX = re.compile(r"CONSTANS|B-BOX ZINC|PLATZ|SCREAM|IBH1|MYB FAMILY TRANSCRIPTION FACTOR|ETHYLENE INSENSITIVE|TESMIN|"
                       r"EFFECTOR OF TRANSCRIPTION|DEHYDRATION-INDUCED 19|GROWTH-REGULATING FACTOR|HISTONE-LIKE TRANSCRIPTION FACTOR CCAAT", re.I)
TFFRAG_PF = P("PF06203", "PF00643", "PF04640", "PF08879", "PF04873", "PF03638", "PF05605", "PF04504")
UBQ_PF = P("PF13639", "PF00097", "PF13923", "PF13920", "PF12678", "PF14634", "PF13445", "PF12861", "PF17123", "PF12906", "PF03145",
           "PF04564", "PF00646", "PF12937", "PF00632", "PF00240", "PF09409", "PF00789", "PF03152", "PF00627", "PF01485", "PF22191",
           "PF14570", "PF14569", "PF19322", "PF02207", "PF11793", "PF12483", "PF00651", "PF13764", "PF04757", "PF07574", "PF08746")
UBQ_IPR = P("IPR001841", "IPR018957", "IPR004162", "IPR013010", "IPR011016", "IPR001810", "IPR003613")
UBQ_RX = re.compile(r"UBIQUITIN|E3 |RING FINGER|RING-H2|RING ZINC|PRAJA|U-BOX|SINA|F-BOX|RBR FAMILY|PEROXIN|PEROXISOME|DA1-RELATED|"
                    r"PROTEIN DA1|HAKAI|CULLIN|PLANT UBX|NON-SMC ELEMENT", re.I)
RNA_PF = P("PF00076", "PF14259", "PF13893", "PF00270", "PF00271", "PF00013", "PF03114", "PF00098", "PF03159", "PF17846", "PF04818",
           "PF12066", "PF04959", "PF00929", "PF01936", "PF00313", "PF08783", "PF06220", "PF12874", "PF12171", "PF00035", "PF04408",
           "PF01172", "PF09377", "PF01423", "PF02170", "PF02171", "PF00806", "PF16543", "PF08675", "PF01428", "PF18826", "PF04146",
           "PF00642_RNA", "PF13917")
RNA_RX = re.compile(r"SPLICING|RNA-BINDING|RIBONUCLEOPROTEIN|EXORIBONUCLEASE|RNA HELICASE|U2 SNRNP|POLYADENYLATION|CLEAVAGE|"
                    r"SERRATE|ARSENITE|RNA EXONUCLEASE|NUCLEASE|TRANSLATION INITIATION|RIBOSOM|GLYCINE-RICH|TRANSFORMER|DRG|"
                    r"COLD SHOCK|RETINOBLASTOMA-BINDING PROTEIN 6|DNA DAMAGE-INDUCIBLE|ATP-DEPENDENT RNA|SR PROTEIN|ARGONAUTE|DICER|"
                    r"PUMILIO|NUCLEAR INHIBITOR OF PROTEIN PHOSPHATASE|H/ACA", re.I)
ENZ_RX = re.compile(r"SYNTHASE|TRANSFERASE|KINASE|HYDROLASE|OXIDASE|REDUCTASE|DEHYDROGENASE|LIGASE|PEPTIDASE|PROTEASE|PHOSPHATASE|"
                    r"ESTERASE|LYASE|ISOMERASE|POLYMERASE|HELICASE|TOPOISOMERASE|GLYCOSYL|CELLULOSE|METHYLTRANSFERASE|DEAMINASE|"
                    r"CARBOXYLASE|MUTASE|EPIMERASE|ATPASE|ALDOLASE|CASPASE|GLUTAREDOXIN|THIOREDOXIN|LIPASE|AMIDASE|TRANSPORTER|"
                    r"CYTOCHROME|PEROXIDASE|DIOXYGENASE|ARF GTPASE|GTPASE ACTIVATING", re.I)
ENZ_PF = P("PF00069", "PF07714", "PF03552", "PF08241", "PF13649", "PF00481", "PF00274", "PF00462", "PF00656", "PF01116", "PF00004",
           "PF00226", "PF03088", "PF20067", "PF01412", "PF00483", "PF00931", "PF01436")
def cat(g, fam, hs):
    if not hs:
        return "no domain evidence (no InterProScan hit)"
    A = ipr_lib.accs(hs)
    txt = " | ".join(sorted({h["desc"] for h in hs if h["db"] in ("PANTHER", "Pfam", "SMART", "ProSiteProfiles")} | {h["iprdesc"] for h in hs if h["iprdesc"]}))
    pan = " | ".join(h["desc"] for h in hs if h["db"] == "PANTHER")
    if A & TRANSPOSON or re.search(r"POLYPROTEIN|TRANSPOSASE|RETROTRANSPOSON|GAG-POL|MULE|MUDR|HAT FAMILY|DAYSLEEPER", txt, re.I):
        return "transposon / domesticated-transposase"
    if A & HISTONE_IPR or re.search(r"^HISTONE H[234]|\| HISTONE H[234]\b", pan + " |", re.I) and not GTF_RX.search(pan):
        return "core histone"
    if A & GTF_PF or GTF_RX.search(pan):
        return "transcription-related: general transcription machinery / coactivator"
    if A & COREG_PF or COREG_RX.search(pan):
        return "transcription-related: TF co-regulator (no DBD)"
    if A & CHROM_PF or CHROM_RX.search(pan):
        return "transcription-related: chromatin / epigenetic regulator"
    if A & UBQ_PF or A & UBQ_IPR or UBQ_RX.search(pan):
        return "unrelated: ubiquitin system (E3 ligase etc.)"
    if A & TFFRAG_PF or TFFRAG_RX.search(pan):
        return "TF-family protein or fragment without a qualifying DBD (check)"
    if A & RNA_PF or RNA_RX.search(pan) or "IPR001878" in A and fam == "CCHC(Zn)" and re.search("RRM|RNA", txt):
        return "unrelated: RNA binding / processing"
    if A & ENZ_PF or ENZ_RX.search(pan):
        return "unrelated: enzyme / transporter / other defined function"
    return "unrelated or unknown: other domain-only proteins"
rows = []
for g, r in nt.iterrows():
    hs = ipr.get(g, [])
    rows.append(dict(gene_id=g, family=r.family, reg_type=r.reg_type, itak_type=r.itak_type, product=r["product"],
                     wording=("TF interactor and regulator" if "interactor and regulator" in r["product"].lower() else
                              "compound (TF & chromatin / response regulator / and-or)" if re.search(r"chromatin|response regulator|and/or", r["product"], re.I)
                              else "plain 'transcription factor'"),
                     biocat=cat(g, r.family, hs), planttfdb=r.planttfdb_any))
d = pd.DataFrame(rows).set_index("gene_id")
d.to_csv(OUT + "/the_1383_biocat.tsv", sep="\t")
print(pd.crosstab(d.biocat, d.wording, margins=True).to_string())
print()
big = ["C2H2", "WD40-like", "CCHC(Zn)", "Hap3/NF-YB", "GRF"]
d2 = d.assign(fam2=d.family.where(d.family.isin(big), "other families"))
print(pd.crosstab(d2.biocat, d2.fam2, margins=True).to_string())
