import re
# ordered: first match wins (for exclusive assignment); also used non-exclusively
FAMS=[
 ('NCR peptide', r'Nodule-specific Cysteine-Rich|\bNCR\d*\b|Late nodulin'),
 ('defensin / DEFL', r'defensin|gamma-thionin'),
 ('NBS-LRR / NLR / TIR-NBS', r'NB-ARC|NBS-LRR|TIR-NBS|disease resistance protein|\bRPP\d|\bRPM1|\bRPS\d|CC-NBS|NLR\b|resistance protein'),
('TE/repeat-derived ORF (PMD, FAR1/MULE, PIF1/Helitron, Ulp1, SWIM, RPA-C, EEP, TAR1/RRT15, movement protein, MADF)', r'Plant mobile|PMD|MULE|PIF1|Pif1|Helitron|DUF223|hAT|transposase|retrotransposon|reverse transcriptase|\bgag\b|DUF4216|DUF4218|DUF659|FAR1|Ulp1|SWIM zinc|Replication factor-A C|Replication factor A protein 1|Endonuclease/Exonuclease/phosphatase|TAR1|Regulator of rDNA transcription|Movement protein|Myb/SANT-like'),
 ('F-box', r'F-box|FBD|Skp2|\bFBA'),
 ('receptor-like kinase / LRR-RLK', r'receptor(-like)? (protein )?kinase|receptor-like kinase|\bRLK|LRR receptor|lectin.*kinase|wall-associated|L-type lectin|G-type lectin|cysteine-rich receptor|\bkinase\b.*receptor'),
 ('other protein kinase', r'kinase'),
 ('cytochrome P450', r'P450|\bCYP\d'),
 ('transporter', r'transporter|\bABC\b|permease|channel|aquaporin|symporter|antiporter|carrier|MATE|NRT|SWEET|exporter|importer'),
 ('glycosyltransferase/UGT', r'glycosyltransferase|glucosyltransferase|UDP-glycosyl|\bUGT'),
 ('pentatricopeptide (PPR)', r'pentatricopeptide|\bPPR\b'),
 ('TF/DNA-binding', r'transcription factor|\bMYB|bHLH|WRKY|\bNAC\b|ethylene-responsive|AP2|zinc finger|homeobox|MADS|bZIP|GRAS|FAR1|B3 domain'),
 ('peroxidase', r'peroxidase'),
 ('lipid transfer protein', r'lipid transfer|\bLTP|nsLTP|pEARLI'),
 ('glycine/proline-rich, cell wall', r'glycine-rich|proline-rich|extensin|arabinogalactan'),
 ('protease / protease inhibitor', r'protease|peptidase|proteinase|inhibitor'),
  ('uncharacterized/DUF', r'Uncharacterized|unknown|DUF\d|hypothetical'),
]
def fam_first(desc):
    for n,p in FAMS:
        if re.search(p,desc,re.I): return n
    return 'other named'
def fam_all(desc):
    return [n for n,p in FAMS if re.search(p,desc,re.I)]
