"""Text utilities shared by 07_integrate.py and 09_evaluate.py: informative-term matching
between protein descriptions, family-level generalisation of Swiss-Prot names, and clean-up."""
import collections
import re

UNINF = re.compile(
    r"^\s*(putative |probable |predicted |conserved )?(uncharacteri[sz]ed|hypothetical|unknown|unnamed|novel)\b"
    r"|^\s*(putative |probable )?protein\s*$|protein of unknown function|^\s*(putative )?(duf|upf)\d+"
    r"|^\s*expressed protein\s*$|^\s*family not named\s*$|^\s*$|^\s*transmembrane protein\s*$"
    r"|^\s*(putative|probable)\s*$|^\s*[A-Z]{2,}\d{2,}[A-Z]\d{4,}[A-Z]?\s+protein\s*$|^\s*family of unknown function|^\s*plant_[A-Z0-9-]+ protein|^\s*At[1-5]g\d{5}|^\s*[A-Z]{1,2}\d+[A-Z]\d+[.-]\d+ protein", re.I)
STOP = set("""a an and or of the in to for with by from at on as is are be this that its into via
protein proteins putative probable possible predicted family families superfamily domain domains containing
contain like related type subunit isoform homolog homologue chain fragment partial class group member
similar putatively uncharacterized hypothetical unknown complex family-like region motif plant
chloroplastic mitochondrial non-specific specific""".split())
LOCUS = re.compile(r"\b(At[1-5CM]g\d{5}|LOC_Os\d{2}g\d{5}|Os\d{2}g\d{7}|MTR_\d+g\d+|Medtr\d+g\d+|Glyma\.?\d+g\d+"
                   r"|Solyc\d+g\d+|GRMZM\S+|Zm\d+d\d+|Y[A-P][LR]\d{3}[CW](?:-[A-Z])?|[A-Z]{1,2}\d+[A-Z]\d+\.\d+"
                   r"|At\d+g\d+|Os\S+g\d{4,}|OSJNB\S+)\b", re.I)
LOCALIZATION = re.compile(r"(,\s*(chloroplastic|mitochondrial|chloroplastic/mitochondrial|peroxisomal|"
                          r"plastid|amyloplastic|cytoplasmic|vacuolar|apicoplast|plastidic|glyoxysomal)\s*)$", re.I)
SYMBOL = re.compile(r"^(?=.*\d)(?=(?:.*[A-Z]){2})[A-Za-z][A-Za-z0-9]*(-\d+[A-Za-z]?)?$")
PROTECTED = re.compile(r"^(H2A|H2B|H3|H4|H1|H2AX|H2AZ|P450|E[123]|[SL]\d+[A-Za-z]?|CP\d+|PSI+|NAD\w*|ATP\w*|GTP\w*|"
                       r"[1-9][0-9]?S|C[1-9]|U[1-9]|SH[23]|PH|CW|2OG|N6|DNA\w*|RNA\w*|tRNA\w*|II|III|IV|S6|eIF\w*)$")


def norm_tokens(text):
    text = text.lower().replace("_", " ")
    text = re.sub(r"[(),;:/\[\]]", " ", text)
    toks = set()
    for t in re.split(r"\s+", text):
        t = t.strip(".-'\"")
        if not t:
            continue
        for p in [t] + [p for p in t.split("-") if p]:
            p = p.strip(".-")
            if len(p) < 2 or p in STOP or re.fullmatch(r"[\d.]+[a-z]?", p):
                continue
            p = re.sub(r"(ases)$", "ase", p)
            p = re.sub(r"s$", "", p) if len(p) > 4 and not p.endswith("ss") else p
            toks.add(p)
            if p.startswith("nodul"):
                toks.add("nodul")

    return toks


SYNONYMS = [  # tokens treated as equivalent when comparing descriptions
    {"nb-arc", "nbs", "nbs-lrr", "nlr", "tir", "rpp", "rga", "resistance", "disease", "cc-nbs-lrr", "tir-nbs-lrr", "rps", "rpm"},
    {"lrr", "leucine-rich", "leucine"},
    {"kinase", "kinase-like", "rlk", "serine/threonine-protein", "phosphotransferase", "pelle", "rlck"},
    {"cyp", "p450", "cytochrome", "monooxygenase", "hydroxylase"},
    {"ppr", "pentatricopeptide", "dyw"},
    {"tpr", "tetratricopeptide"},
    {"f-box", "fbox", "fbd", "skp2"},
    {"ncr", "nodule-specific", "nodul", "late", "cysteine-rich", "nodulin"},
    {"lipid-transfer", "ltp", "nsltp", "lipid"},
    {"wd40", "wd-40", "wd-repeat", "wd"},
    {"zinc", "zinc-finger", "zf", "finger"},
    {"rna-directed", "reverse", "transcriptase", "retrotransposon", "gag", "gag-pol", "pol", "transposon", "integrase",
     "retrovirus", "polyprotein", "copia", "gypsy", "ty1", "ty3", "transposase", "rnase", "ribonuclease"},
    {"atpase", "aaa", "p-loop", "ntpase", "nucleoside"},
    {"glycosyltransferase", "glucosyltransferase", "ugt", "glucuronosyltransferase", "udp-glycosyltransferase",
     "galactosyltransferase", "xylosyltransferase", "fucosyltransferase", "mannosyltransferase", "transferase"},
    {"abc", "atp-binding", "cassette"},
    {"ubiquitin", "e3", "ring", "ligase", "ubiquitin-protein", "u-box"},
    {"peptidase", "protease", "proteinase", "aspartic", "nepenthesin", "subtilisin", "subtilase", "cathepsin", "papain",
     "endopeptidase", "carboxypeptidase", "aminopeptidase", "metalloprotease", "metalloendoproteinase", "matrilysin",
     "envelysin", "collagenase", "serralysin"},
    {"hydrolase", "esterase", "lipase", "gdsl", "acylhydrolase", "carboxylesterase", "lysophospholipase", "cutinase",
     "thioesterase", "phospholipase"},
    {"transcription", "transcriptional"},
    {"auxin", "saur", "aux", "iaa"},
    {"oxidoreductase", "dehydrogenase", "reductase", "oxidase", "oxygenase", "dioxygenase", "demethylase", "hydroxylase"},
    {"heat", "shock", "hsp", "chaperone", "dnaj", "hsp70", "hsp90"},
    {"pectinesterase", "pectin", "methylesterase", "pme"},
    {"rrm", "rna-binding", "recognition"},
    {"methyltransferase", "methylase", "o-methyltransferase"},
    {"transporter", "permease", "carrier", "channel", "uptake", "efflux", "symporter", "antiporter", "exchanger", "transport"},
    {"glucanase", "glucosidase", "glycosidase", "glycoside", "endoglucanase", "cellulase", "galactosidase", "mannosidase",
     "xylanase", "glucuronidase", "fucosidase", "amylase", "chitinase"},
    {"bhlh", "helix-loop-helix"},
    {"myb", "sant", "myb-like"},
    {"ap2", "erf", "ethylene-responsive", "dreb", "ap2-erebp", "erebp"},
    {"nac", "nam"},
    {"phosphatase", "monoester", "phosphoric", "phosphohydrolase"},
    {"acyltransferase", "acetyltransferase", "malonyltransferase", "hxxxd", "bahd", "hydroxycinnamoyl"},
    {"enolase", "phosphopyruvate"},
    {"polymerase", "nucleotidyltransferase", "adenylyltransferase"},
    {"gtpase", "gtp-binding", "elongation", "translation"},
    {"atp", "synthase", "h+-transporting"},
    {"isomerase", "mutase", "epimerase", "racemase"},
    {"lyase", "decarboxylase", "aldolase", "synthase"},
]
SYN = collections.defaultdict(set)
for i, grp in enumerate(SYNONYMS):
    for t in grp:
        SYN[t].add(i)


def stem(t):
    """Gene-symbol stem: 'leghemoglobin4' -> 'leghemoglobin', 'mtyuc3' -> 'yuc', 'cml44' -> 'cml'."""
    m = re.fullmatch(r"(?:mt|at|os|gm)?([a-z]{3,}?)[-.]?\d+[a-z]?(?:[.-]\d+)?", t)
    return m.group(1) if m and m.group(1) not in STOP else t


def overlap(a, b):
    """Fraction of informative tokens of `a` found in `b` (exact, same gene-symbol stem, or via
    synonym groups)."""
    ta, tb = norm_tokens(a), norm_tokens(b)
    if not ta or not tb:
        return 0.0
    grp_b, stems_b = set(), {stem(t) for t in tb} | tb
    for t in tb:
        grp_b |= SYN.get(t, set())
    hit = sum(1 for t in ta if t in tb or stem(t) in stems_b or (SYN.get(t, set()) & grp_b))
    return hit / len(ta)


def informative(name):
    return bool(name) and not UNINF.search(name)


def generalize(name, gn=""):
    """Family-level form of a gene-specific protein name and the gene symbol removed from it, e.g.
    'Probable WRKY transcription factor 40' -> ('WRKY transcription factor', '');
    'Disease resistance protein RPM1' -> ('Disease resistance protein', 'RPM1');
    'Histone H2B.1' -> ('Histone H2B', ''). Returns (None, sym) if nothing informative remains."""
    s = re.sub(r"^(Probable|Putative|Possible|Predicted)\s+", "", name.strip())
    loc = ""
    m = LOCALIZATION.search(s)
    if m:
        loc, s = m.group(1), s[: m.start()]
    s = LOCUS.sub("", s)
    s = re.sub(r"\s+(isoform|homolog|homologue)(\s+\S+)?$", "", s)
    s = re.sub(r"\s{2,}", " ", s).strip(" ,-")
    toks, sym = s.split(" "), ""
    for _ in range(3):
        if len(toks) < 2:
            break
        last = toks[-1]
        if re.fullmatch(r"\d+[A-Za-z]?(\.\d+)?|[A-Z]|\d+-\d+|[a-z]", last):
            toks.pop()
        elif re.fullmatch(r"([A-Za-z]+\d*[A-Za-z]?)\.\d+[a-z]?", last):            # H2B.1 -> H2B
            toks[-1] = last.split(".")[0]
        elif (gn and last.lower() == gn.lower()) or (SYMBOL.match(last) and not PROTECTED.match(last)):
            sym = sym or last
            toks.pop()
        elif re.search(r"-[A-Z]?\d+[a-z]?$", last) and len(re.sub(r"-[A-Z]?\d+[a-z]?$", "", last)) >= 4:
            toks[-1] = re.sub(r"-[A-Z]?\d+[a-z]?$", "", last)                       # Expansin-A4 -> Expansin
        else:
            break
    out = " ".join(toks).strip(" ,-")
    if not informative(out) or not norm_tokens(out) or out.lower() in ("protein", "protein kinase", "transcription factor"):
        return None, sym
    return out + loc, sym


# casing learnt from properly-cased Swiss-Prot / InterPro names, ignoring name-initial tokens
CASE = collections.Counter()


def learn_case(text):
    for i, t in enumerate(re.findall(r"[A-Za-z][A-Za-z0-9]*", text)):
        if i:
            CASE[t] += 1


def recase(upper_name):
    """PANTHER names are upper case; restore conventional casing."""
    def fix(tok):
        low = tok.lower()
        cands = {low: CASE.get(low, 0), tok: CASE.get(tok, 0), tok.capitalize(): CASE.get(tok.capitalize(), 0)}
        best = max(cands, key=cands.get)
        if cands[best] == 0:
            return tok if re.search(r"\d", tok) or len(tok) <= 3 else low
        return best if cands[best] > 2 * cands[low] else low
    s = re.sub(r"[A-Za-z][A-Za-z0-9]*", lambda m: fix(m.group(0)), upper_name)
    return s[:1].upper() + s[1:]


SPECIAL_NAMES = {
    "small auxin-up rna": "SAUR family auxin-responsive protein",
    "plant self-incompatibility s1": "S-protein homolog (plant self-incompatibility S1 family)",
    "padre domain": "PADRE domain-containing protein",
    "late nodulin": "Late nodulin (nodule-specific cysteine-rich peptide family)",
}


def polish(name):
    """Final clean-up of a description string."""
    s = name.strip()
    s = re.sub(r"\s+_\s+", " / ", s)
    s = re.sub(r"(?<=[A-Za-z0-9])_(?=[A-Za-z0-9])", "/", s)
    s = re.sub(r"^Low protein:\s*", "", s, flags=re.I)
    s = re.sub(r"^\((Rap|RAP) annotation release\s*\d*\)\s*", "", s, flags=re.I)
    s = re.sub(r",\s*expressed$", "", s, flags=re.I)
    s = re.sub(r"(-related)+$", "", s)
    s = re.sub(r",\s*plants?$", "", s)
    s = re.sub(r",\s*family\s+(\S+)$", r" family \1", s)
    if SPECIAL_NAMES.get(s.lower()):
        s = SPECIAL_NAMES[s.lower()]
    if re.search(r"\bfamily$", s) and not re.search(r"protein|factor|enzyme|ase\b", s):
        s += " protein"
    s = re.sub(r"\s{2,}", " ", s).strip(" ,;")
    return cap(s)


def cap(s):
    return s[:1].upper() + s[1:] if s and not re.match(r"^[a-z]+[A-Z0-9]", s) else s


