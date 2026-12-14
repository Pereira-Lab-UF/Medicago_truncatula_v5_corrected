#!/usr/bin/env python3
"""Reconcile all evidence into one evidence-based description per gene and compare it with
the published MtrunA17r5.0-ANR description.

Usage: 07_integrate.py <src_dir> <work_dir> <out_tsv>

Naming hierarchy (first applicable rule wins; see docs/METHODS.md):
  1. Expert-curated LeGOO name (INRAE gene_names.tsv, with PubMed IDs)
  2. Same-gene Swiss-Prot entry (M. truncatula, >=98% identity, >=90% coverage both ways)
  3. DNA-binding TF family assigned by PlantTFDB rules (06_tf_classify.py)
  4. Swiss-Prot ortholog-level hit (>=80% identity, >=80% coverage)  -> Swiss-Prot name
  5. Swiss-Prot homolog (>=50% identity, >=60% coverage)             -> family-level name (+ "(SYMBOL-like)")
  6. InterPro Family entry (InterProScan r87, InterPro 110 names)
  7. Swiss-Prot weak homolog (>=30% identity, >=50% coverage)        -> family-level name
  8. PANTHER subfamily/family name (filtered for clone IDs / uninformative names)
  9. Domain architecture (InterPro domain / Pfam 38.2)               -> "<domain>-containing protein"
 10. "Uncharacterized protein"
"""
import collections
import csv
import gzip
import os
import re
import sys

SRC, WORK, OUT = sys.argv[1:4]
csv.field_size_limit(10 ** 9)


def rtsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from text_utils import (LOCUS, cap, generalize, informative, learn_case, overlap, polish, recase)  # noqa: E402

# ====================================================================== load evidence
genes = list(rtsv(os.path.join(WORK, "genes.tsv")))

sp_meta = {}
for r in rtsv(os.path.join(SRC, "uniprot", "sprot_info.tsv.gz")):
    lin = " " + r.get("Taxonomic lineage (Ids)", "")
    pn = r.get("Protein names", "")
    sp_meta[r["Entry"]] = dict(plant=" 33090 " in lin, ec=set(re.findall(r"EC (\d+\.\d+\.[\d-]+\.[\dn-]+)", pn)),
                               npub=len([x for x in r.get("PubMed ID", "").split(";") if x.strip()]))
    learn_case(pn.split(" (")[0])


def parse_hits(path, kind):
    hits = collections.defaultdict(list)
    if not os.path.exists(path):
        return hits
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            qlen, slen = int(f[12]), int(f[13])
            h = dict(sid=f[1], pid=float(f[2]), bits=float(f[11]), evalue=float(f[10]), title=f[14],
                     qcov=(int(f[7]) - int(f[6]) + 1) / qlen, scov=(int(f[9]) - int(f[8]) + 1) / slen)
            if kind in ("sprot", "ath"):
                m = re.match(r"\S+ (.*?) OS=(.*?) OX=(\d+)(?: GN=(\S+))?(?: PE=(\d))?", f[14])
                acc = f[1].split("|")[1] if "|" in f[1] else f[1]
                h.update(acc=acc, name=m.group(1) if m else f[14], org=m.group(2) if m else "", ox=m.group(3) if m else "",
                         gn=(m.group(4) or "") if m else "", reviewed=f[1].startswith("sp|"))
                meta = sp_meta.get(acc, {})
                h["plant"] = meta.get("plant", kind == "ath")
                h["ec"] = meta.get("ec", set())
            hits[f[0]].append(h)
    for v in hits.values():
        v.sort(key=lambda x: -x["bits"])
    return hits


sp_hits = parse_hits(os.path.join(WORK, "hits_sprot.tsv"), "sprot")
ath_hits = parse_hits(os.path.join(WORK, "hits_ath.tsv"), "ath")
ncbi_hits = parse_hits(os.path.join(WORK, "hits_ncbi.tsv"), "ncbi")

ath_meta = {}
p = os.path.join(SRC, "uniprot", "ath_info.tsv.gz")
if os.path.exists(p):
    for r in rtsv(p):
        oln = r.get("Gene Names (ordered locus)") or r.get("Gene Names (Ordered Locus)") or ""
        agi = [x for x in re.split(r"[\s;/]+", oln) if re.match(r"At[1-5CM]g\d{5}$", x, re.I)]
        syms = [x for x in r.get("Gene Names", "").split() if not re.match(r"(At[1-5CM]g\d{5}|[A-Z]{1,2}\d+[A-Z]{1,2}\d+(\.\d+)?)$", x, re.I)]
        ath_meta[r["Entry"]] = dict(agi=agi[0].upper() if agi else "", symbol=syms[0] if syms else "")

ipr_type, ipr_name, ipr_depth = {}, {}, {}
# current InterPro release, with release 87 (used by the INRAE InterProScan run) for retired entries
for d_ in (os.path.join(SRC, "interpro", "r87"), os.path.join(SRC, "interpro")):
    if not os.path.exists(os.path.join(d_, "entry.list")):
        continue
    for line in open(os.path.join(d_, "entry.list")):
        f = line.rstrip("\n").split("\t")
        if len(f) == 3 and f[0].startswith("IPR"):
            ipr_type[f[0]], ipr_name[f[0]] = f[1], f[2]
            learn_case(f[2])
    for line in open(os.path.join(d_, "ParentChildTreeFile.txt")):
        m = re.match(r"^(-*)(IPR\d+)::", line)
        if m:
            ipr_depth[m.group(2)] = len(m.group(1)) // 2
# PANTHER family names taken from animal/fungal representatives that have no plant meaning
ANIMAL_ONLY = re.compile(r"steroid|nuclear receptor|xenotropic|retrovir|interferon|\bALK\b|A-kinase anchor|eag/elk|"
                         r"neurofilament|autoimmune|sowah|praja|postsynaptic|lymphocyte|immunoglobulin|melanoma|"
                         r"leukemia|carcinoma|tumou?r|insulin", re.I)
# high-impact domain / TF claims that must be backed by a detected domain
CLAIM = re.compile(r"\b(bZIP|bHLH|MYB|WRKY|NAC|AP2|homeobox|homeodomain|NB-ARC|MADS|transcription factor)\b", re.I)
# clone / ORF names that UniProt lists as Arabidopsis gene names (F17L22.120, MFO20.3, T4F9_90)
CLONE_ID = re.compile(r"^([A-Z]{1,4}\d+[A-Z]{0,2}\d*)[._/]\d+$|^[A-Z]{1,3}\d+[A-Z]{1,2}\d+$")
# InterPro family names that are too terse to stand alone
IPR_RENAME = {"IPR003480": "HXXXD-type acyltransferase (BAHD family)"}

iprs = {r["gene_id"]: r for r in rtsv(os.path.join(WORK, "iprscan_condensed.tsv"))}
tf = {r["gene_id"]: r for r in rtsv(os.path.join(WORK, "tf_calls.tsv"))}
pfam = collections.defaultdict(list)
for r in rtsv(os.path.join(WORK, "pfam_domains.tsv")):
    pfam[r["gene_id"]].append(r)
epmc = {}
p = os.path.join(WORK, "epmc_mentions.tsv")
if os.path.exists(p):
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3 and f[2].lstrip("-").isdigit():
            epmc[f[0]] = (int(f[2]), f[3] if len(f) > 3 else "")
ncbi_pgene = {}
for line in open(os.path.join(WORK, "ncbi_protein_gene.tsv")):
    f = line.rstrip("\n").split("\t")
    ncbi_pgene[f[0]] = f[1]

ipr_freq = collections.Counter()
for r in iprs.values():
    for item in r["interpro"].split("; "):
        if item:
            ipr_freq[item.split(":")[0]] += 1

from tf_vocab import LABEL2FAM, TF_NAME  # noqa: E402

BAD_PANTHER = re.compile(r"NOT NAMED|^PROTEIN$|^PROTEIN[- ]RELATED$|EXPRESSED PROTEIN|PUTATIVE-RELATED|PROTEIN, PUTATIVE|"
                         r"OSJNB|OSJNA|\bF\d+[A-Z]\d+|AT\dG\d+|\bT\d+[A-Z]\d+|\bK\d+[A-Z]\d+|\bM[A-Z]{2}\d+|PROMASTIGOTE|"
                         r"^UNCHARACTERIZED|DUF\d+|^OS\d+G|ZGC:|^LOC\d+|POLYPROTEIN|HYPOTHETICAL|OS\d{2}G\d+|B\d{4}[A-Z]\d+|"
                         r"\bP\d[A-Z]\d+|^PROTEIN [A-Z0-9]+-RELATED$|^[A-Z0-9]+-RELATED$|ORF\d|\b[A-Z]{2,}\d{2,}[A-Z]\d{4,}[A-Z]?\b|"
                         r"^PUTATIVE$|GENOME ASSEMBLY|CHROMOSOME|RIKEN|CDNA|ORTHOLOGUE|AFU_|\bUNNAMED\b", re.I)


TF_HOMOLOG = re.compile(r"transcription factor|homeobox|MADS-box|\bMYB|WRKY|\bNAC\b|NAC domain|bZIP|bHLH|helix-loop-helix|"
                        r"ethylene-responsive|heat stress transcription|CONSTANS|B-box zinc finger|auxin response factor|"
                        r"GATA|Dof zinc|squamosa promoter|\bTCP\d|scarecrow|DELLA|LOB domain|trihelix|homeodomain|"
                        r"zinc finger protein (ZAT|JAGGED|SUPERMAN|STOP|GIS)|NIN-like|growth-regulating factor|YABBY|"
                        r"SHI RELATED|E2F|ETHYLENE INSENSITIVE 3|response regulator ARR(1|2|10|11|12|14|18|19|20|21)\b", re.I)


def tf_homolog(sp, t, lab):
    """True when a gene claimed to be a TF lacks a detectable DBD but is clearly homologous to a TF
    (typically an N- or C-terminally truncated gene model)."""
    if sp and sp["pid"] >= 40 and TF_HOMOLOG.search(sp["name"]):
        return True
    fams = LABEL2FAM.get(lab, set())
    try:
        pid = float(t.get("planttfdb_best_pident") or 0)
    except ValueError:
        pid = 0
    return bool(fams) and t.get("planttfdb_best_family") in fams and pid >= 70 and t.get("planttfdb_mt4_family", "") != ""


RLK_NAME = re.compile(r"receptor[- ]like (serine/threonine-)?(protein )?kinase|receptor (protein )?kinase|\bRLKs?\b|"
                      r"serine/threonine(-protein)? kinase|protein kinase domain|resistance kinase|\bkinase family protein", re.I)
KINASE_PFAM = re.compile(r"Pkinase|PK_Tyr|Kinase-like|APH|ABC1|RIO1|Haspin|Kdo", re.I)
KINASE_IPR = ("IPR000719", "IPR001245", "IPR011009", "IPR008271", "IPR017441")


def fix_kinase_name(desc, g, ip):
    """Receptor-kinase names (mostly from PANTHER families) on proteins without any kinase domain
    are replaced by receptor-like protein names."""
    if not RLK_NAME.search(desc):
        return desc
    arch = " ".join(x["pfam_name"] for x in pfam.get(g, []))
    if KINASE_PFAM.search(arch) or (ip and any(k in ip["interpro"] for k in KINASE_IPR)):
        return desc
    ipr = ip["interpro"] if ip else ""
    if re.search(r"LRR|Leucine-rich", arch + " " + ipr, re.I):
        base = "Leucine-rich repeat receptor-like protein"
    elif re.search(r"lectin|B_lectin|Lectin_legB|S_locus", arch + " " + ipr, re.I):
        base = "Lectin receptor-like protein"
    elif re.search(r"Stress-antifung|Gnk2|DUF26", arch + " " + ipr, re.I):
        base = "Cysteine-rich receptor-like protein"
    elif re.search(r"WAK|GUB_WAK|EGF", arch + " " + ipr, re.I):
        base = "Wall-associated receptor-like protein"
    elif re.search(r"Malectin", arch + " " + ipr, re.I):
        base = "Malectin-like domain-containing receptor-like protein"
    else:
        base = desc
    return base + " (kinase domain not detected)"


def ec_level(a, b):
    best = 0
    for x in a:
        for y in b:
            n = 0
            for u, v in zip(x.split("."), y.split(".")):
                if u == v and u not in ("-", "n"):
                    n += 1
                else:
                    break
            best = max(best, n)
    return best


def original_source(r):
    p = r["original_description"].lower()
    if r["curated_product"]:
        return "expert-curated (LeGOO)"
    if re.fullmatch(r"\s*(putative|hypothetical) protein\s*", p):
        return "none (placeholder)"
    if r["inrae_regulator"] and r["inrae_regulator"].lower() in p:
        return "TF/regulator prediction (PlantTFcat/iTAK)"
    if r["inrae_kinase"] and r["inrae_kinase"].lower() in p:
        return "kinase classification (iTAK)"
    if r["inrae_activity"] and r["inrae_activity"].lower().replace("putative ", "") in p:
        return "enzyme-function prediction (E2P2/EC)"
    if r["inrae_ipr_summary"] and p.replace("putative ", "").replace(" domain-containing protein", " domain").replace(" protein", "") in r["inrae_ipr_summary"].lower():
        return "InterPro signature names"
    if r["release"] == "r1.6_only":
        return "GenBank r1.6 product"
    return "InterPro signature names" if p.startswith("putative") else "other"


# ====================================================================== per-gene reasoning
def best_sp(g):
    hs = [h for h in sp_hits.get(g, []) if informative(h["name"]) and h["evalue"] <= 1e-10 and h["qcov"] >= 0.5 and h["scov"] >= 0.4]
    if not hs:
        return None
    top = hs[0]
    for h in hs[1:8]:  # prefer a plant entry when nearly as good as the top hit
        if h["bits"] >= 0.95 * top["bits"] and h["plant"] and not top["plant"]:
            return h
    return top


def sp_tier(h):
    if not h:
        return ""
    cov = min(h["qcov"], h["scov"])
    if h["ox"] == "3880" and h["pid"] >= 98 and cov >= 0.9:
        return "A"
    if h["pid"] >= 80 and cov >= 0.8:
        return "B"
    if h["pid"] >= 50 and cov >= 0.6:
        return "C"
    if h["pid"] >= 30 and h["qcov"] >= 0.5 and h["scov"] >= 0.5 and (h["plant"] or h["pid"] >= 40):
        return "D"
    return ""


def symbol_of(h, sym):
    gn = h.get("gn", "") if h else ""
    if gn and not LOCUS.fullmatch(gn) and not re.fullmatch(r"[A-Z]{1,2}\d+[A-Z]{1,2}\d+(\.\d+)?|ORF\S*|\S+_\S+", gn, re.I):
        return gn
    return sym


def ipr_family(r):
    if not r or not r["interpro"]:
        return "", ""
    cands = []
    for item in r["interpro"].split("; "):
        acc = item.split(":")[0]
        if ipr_type.get(acc) == "Family" and informative(ipr_name.get(acc, "")):
            cands.append((ipr_depth.get(acc, 0), -ipr_freq[acc], acc))
    if not cands:
        return "", ""
    acc = max(cands)[2]
    nm = IPR_RENAME.get(acc, ipr_name[acc])
    if re.search(r"-like$", nm) and not re.search(r"protein|factor|ase\b|-like$", nm[:-5]):
        nm += " protein"
    return acc, nm


GENERIC_DOMAINS = re.compile(r"superfamily|^(zinc finger|leucine-rich repeat|armadillo|ankyrin|tetratricopeptide|WD40|EF-hand|"
                             r"P-loop|coiled coil|disorder|signal peptide)", re.I)


def domain_to_protein(nm):
    nm = re.sub(r"\s*\(.*?\)\s*$", "", nm).strip()
    m = re.match(r"^Zinc finger,\s*(.+)$", nm, re.I)
    if m:
        return f"{m.group(1)} zinc-finger protein"
    nm = re.sub(r",\s*([NC])-terminal(\s+domain)?$", r" \1-terminal domain", nm)
    if re.search(r"\b(domain|repeat|motif|box|finger)s?$", nm, re.I):
        return re.sub(r"s$", "", nm) + "-containing protein"
    return f"{nm} domain-containing protein"


def domain_name(r, g):
    cands = []
    if r and r["interpro"]:
        for item in r["interpro"].split("; "):
            acc = item.split(":")[0]
            nm = ipr_name.get(acc, "")
            if ipr_type.get(acc) in ("Domain", "Repeat") and informative(nm):
                cands.append((GENERIC_DOMAINS.search(nm) is not None, ipr_freq[acc], acc, nm))
    if cands:
        _, _, acc, nm = min(cands)
        return acc, domain_to_protein(nm)
    for p in sorted(pfam.get(g, []), key=lambda x: -float(x["dom_score"])):
        if informative(p["pfam_desc"]) and not p["pfam_desc"].startswith("Domain of unknown function"):
            return p["pfam_acc"].split(".")[0], domain_to_protein(p["pfam_desc"])
    return "", ""


def panther_name(r):
    if not r:
        return "", "", ""
    for key, acc in (("panther_subfamily_name", "panther_subfamily"), ("panther_family_name", "panther_family")):
        nm = r.get(key, "")
        if nm and informative(nm) and not BAD_PANTHER.search(nm):
            g, _ = generalize(polish(recase(nm)))
            if g and len(g.split()) >= 2:
                return acc, r[acc], g
    return "", "", ""


# RefSeq loci covered by two or more v5 protein-coding genes (each with >=30% CDS overlap)
shared_loc = collections.defaultdict(list)
for r in genes:
    if r["biotype"] == "protein_coding" and r.get("ncbi_geneid") and float(r.get("ncbi_cds_overlap") or 0) >= 0.3:
        shared_loc[r["ncbi_geneid"]].append(r["gene_id"])

rows = []
for r in genes:
    g = r["gene_id"]
    out = dict(gene_id=g, original_description_source=original_source(r))
    if r["biotype"] != "protein_coding":
        nc = r["original_description"] if r["biotype"] in ("tRNA", "rRNA") and r["original_description"] else {
            "ncRNA": "Non-coding RNA (unclassified)", "pre_miRNA": "microRNA precursor", "tRNA": "Transfer RNA",
            "rRNA": "Ribosomal RNA"}.get(r["biotype"], r["biotype"])
        if r["biotype"] == "pre_miRNA" and r["original_description"]:
            nc = r["original_description"]
        out.update(corrected_description=nc, confidence="n/a (non-coding)", verdict="Not assessed (non-coding gene)",
                   evidence_basis="INRAE non-coding RNA annotation", original_description_source="INRAE ncRNA annotation")
        rows.append((r, out))
        continue

    ip = iprs.get(g)
    t = tf.get(g, {})
    fam = t.get("tf_family", "")
    sp = best_sp(g)
    tier = sp_tier(sp)
    ipr_acc, ipr_fam = ipr_family(ip)
    p_acc_key, p_acc, p_name = panther_name(ip)
    dom_acc, dom_nm = domain_name(ip, g)
    nc = r.get("ncbi_description", "")
    nc = "" if (not nc or nc.startswith("uncharacterized LOC")) else nc
    ath = ath_hits.get(g, [None])[0]
    cur_name, cur_prod = r["curated_name"], r["curated_product"]
    orig = r["original_description"]

    gen, sym = generalize(sp["name"], sp.get("gn", "")) if sp else (None, "")
    symb = symbol_of(sp, sym) if sp else ""

    # Arabidopsis homolog name (TAIR/UniProt), used when Swiss-Prot gives no close homolog
    ath_name, ath_label = "", ""
    if ath and ath["pid"] >= 35 and ath["qcov"] >= 0.6 and ath["scov"] >= 0.5 and informative(ath["name"]) \
            and not LOCUS.fullmatch(ath["name"].split()[-1]):
        ag, asym = generalize(ath["name"])
        meta = ath_meta.get(ath["acc"], {})
        ath_label = meta.get("agi", "") + (f"/{meta['symbol']}" if meta.get("symbol") else "")
        if ag:
            s_ = meta.get("symbol", "") if ath["pid"] >= 50 else ""
            if CLONE_ID.match(s_) or LOCUS.fullmatch(s_ or "x"):
                s_ = ""
            ath_name = ag + (f" ({s_}-like)" if s_ and s_.lower() not in ag.lower() else "")
    dom_text = " ; ".join(x for x in [ip["interpro"] if ip else "", " ".join(x["pfam_desc"] for x in pfam.get(g, [])),
                                      ath["name"] if ath else "", ipr_fam] if x)

    def supported(name):
        """A PANTHER, Arabidopsis or weak-homolog name is only used if the domain evidence shares its key terms."""
        return overlap(name, dom_text.replace(ath["name"] if ath else "\0", "")) >= 0.34

    def panther_ok(name):
        """Reject PANTHER names from animal-only families, and names claiming a domain or TF family
        that is not detected in the protein (e.g. 'bZIP domain-containing', 'NB-ARC domain-containing')."""
        if ANIMAL_ONLY.search(name):
            return False
        m = CLAIM.search(name)
        if m and not (fam or overlap(m.group(1), dom_text) > 0):
            return False
        return True

    # TAIR/TrEMBL names are noisy: accept them when the domains agree, or for ortholog-like hits
    ath_ok = bool(ath_name) and not re.search(r"putative|probable", ath["name"], re.I) and (
        supported(ath_name) or (ath["pid"] >= 60 and ath["qcov"] >= 0.8 and ath["scov"] >= 0.8))

    # ---------------- choose description
    if cur_prod and informative(cur_prod):
        desc = cap(cur_prod)
        first = cur_name.split("|")[0]
        if first and first.lower() not in desc.lower():
            desc += f" ({first})"
        basis = "expert-curated name (LeGOO; " + (r["curated_pubmed"] or "no PMID") + ")"
    elif tier == "A":
        desc, basis = sp["name"], f"same-gene M. truncatula Swiss-Prot entry {sp['acc']}"
    elif fam:
        desc, basis = TF_NAME.get(fam, fam + " transcription factor"), f"TF family {fam} (PlantTFDB rules, Pfam 38.2)"
        if tier in ("B", "C") and symb:
            desc += f" ({symb}-like)"
        if fam in ("C3H", "LSD", "FAR1", "SAP", "S1Fa-like", "Whirly") and tier == "B":
            desc = sp["name"]
            basis = f"Swiss-Prot ortholog-level hit {sp['acc']}; TF family {fam}"
    elif tier == "B":
        desc, basis = sp["name"], f"Swiss-Prot ortholog-level hit {sp['acc']} ({sp['pid']:.0f}% id)"
    elif tier == "C":
        desc = (gen + (f" ({symb}-like)" if symb else "")) if gen else re.sub(r"^(Probable|Putative)\s+", "", sp["name"]) + "-like"
        basis = f"Swiss-Prot homolog {sp['acc']} ({sp['pid']:.0f}% id; family-level name)"
    elif ath_name and ath_ok and (not sp or ath["pid"] >= sp["pid"] + 15) and not ipr_fam \
            and not re.search(r"superfamily|\(RRM/RBD/RNP", ath_name):
        # a much closer Arabidopsis homolog beats a distant Swiss-Prot entry (e.g. MAGL13 73% vs CSE 35%)
        desc, basis = ath_name, f"Arabidopsis homolog {ath_label} ({ath['pid']:.0f}% id; family-level name)"
    elif ipr_fam:
        desc, basis = ipr_fam, f"InterPro family {ipr_acc}"
    elif tier == "D" and gen:
        desc, basis = gen, f"weak Swiss-Prot homology {sp['acc']} ({sp['pid']:.0f}% id; family-level name)"
    elif p_name and panther_ok(p_name):
        desc, basis = p_name, f"PANTHER {p_acc}"
    elif ath_name and ath_ok:
        desc, basis = ath_name, f"Arabidopsis homolog {ath_label} ({ath['pid']:.0f}% id; family-level name)"
    elif dom_nm:
        desc, basis = dom_nm, f"domain {dom_acc}"
    elif ath and re.match(r"AT[CM]G", ath_meta.get(ath["acc"], {}).get("agi", "")) and ath["pid"] >= 70 and ath["qcov"] >= 0.7 \
            and informative(ath["name"]) and not r["chr"].endswith(("CP", "MT")):
        # short nuclear ORFs matching chloroplast/mitochondrial genes (NUPT/NUMT insertions)
        desc = re.sub(r",\s*(chloroplastic|mitochondrial)$", "", ath["name"]) + "-like"
        basis = f"organelle gene homolog {ath_meta[ath['acc']]['agi']} ({ath['pid']:.0f}% id)"
        ath_label = ath_meta[ath["acc"]]["agi"]
    else:
        desc, basis = "Uncharacterized protein", "no homology or domain evidence"
    desc = fix_kinase_name(polish(desc), g, ip)
    if basis.startswith(("Arabidopsis", "organelle")) and re.match(r"AT[CM]G", ath_label) and not r["chr"].endswith(("CP", "MT")):
        desc += " (organelle-derived sequence in the nuclear genome, possible NUPT/NUMT)"

    # ---------------- support / confidence
    evid = dict(swissprot=sp["name"] if tier in ("A", "B", "C") else "", swissprot_weak=sp["name"] if tier == "D" else "",
                interpro=ipr_fam, panther=p_name, ncbi=nc,
                arabidopsis=ath["name"] if ath and ath["pid"] >= 40 and informative(ath["name"]) else "",
                curated=cur_prod, tf=TF_NAME.get(fam, "") if fam else "")
    support = sorted({k for k, v in evid.items() if v and (overlap(desc, v) >= 0.34 or overlap(v, desc) >= 0.5)})
    strong = [k for k in support if k != "swissprot_weak"]
    if desc == "Uncharacterized protein":
        conf = "No evidence"
    elif basis.startswith("expert") or tier == "A":
        conf = "High" if (len(strong) >= 2 or tier == "A") else "Medium"
    elif len(strong) >= 3 or (len(strong) >= 2 and (tier in ("B", "C") or fam)):
        conf = "High"
    elif strong:
        conf = "Medium"
    else:
        conf = "Low"

    # ---------------- comparison with the published description
    lab, typ = r["inrae_regulator"], r["inrae_regulator_type"]
    claims_tf = bool(re.search(r"transcription factor", orig, re.I))
    src = out["original_description_source"]
    ev_text = " ; ".join(x for x in [desc, sp["name"] if sp else "", ipr_fam, p_name, nc, dom_nm, ath["name"] if ath else "",
                                     r["blast2go_description"], ip["interpro"] if ip else "",
                                     " ".join(x["pfam_desc"] for x in pfam.get(g, [])),
                                     " ".join(h["name"] for h in sp_hits.get(g, [])[:5])] if x)
    sp_ecs = set().union(*[h["ec"] for h in sp_hits.get(g, [])[:5] if h["pid"] >= 30]) if sp_hits.get(g) else set()
    orig_ecs = set(x for x in r["inrae_ec"].split(";") if x)
    note = ""
    if not informative(orig) or src == "none (placeholder)":
        verdict = "Uncharacterized in both" if desc == "Uncharacterized protein" else "Function assigned (original uninformative)"
    elif claims_tf and not fam and tf_homolog(sp, t, lab):
        verdict = "Discrepant: TF homolog but DNA-binding domain not detected (possible incomplete gene model)"
        note = ("Homologous to a transcription factor but no complete DNA-binding domain is detected in this v5 model"
                + (f" (closest Swiss-Prot: {sp['name']}, {sp['pid']:.0f}% id, covering {sp['scov']:.0%} of it)" if sp else "")
                + "; check the gene model before using it (e.g. for cloning or DAP-seq).")
    elif claims_tf and not fam:
        verdict = "Discrepant: not a DNA-binding transcription factor"
        note = (f"Published TF label '{lab or orig}'" + (f" ({typ})" if typ else "") +
                " is not supported: no DNA-binding domain qualifying under PlantTFDB family rules")
        if t.get("tf_rule_notes"):
            note += f" [{t['tf_rule_notes']}]"
        note += f". Evidence indicates: {desc}."
    elif claims_tf and fam and lab in LABEL2FAM and fam not in LABEL2FAM[lab]:
        verdict = "Discrepant: TF family corrected"
        note = f"Published family '{lab}' vs evidence-based family '{fam}'."
    elif claims_tf and fam:
        verdict = "Consistent"
    else:
        ov = overlap(orig, ev_text)
        lvl = ec_level(orig_ecs, sp_ecs) if orig_ecs and sp_ecs else -1
        if src.startswith("kinase") and re.search(r"kinase", ev_text, re.I):
            verdict = "Consistent"
        elif ov >= 0.5 or lvl == 4:
            verdict = "Consistent"
        elif lvl == 3:
            verdict = "Consistent (same enzyme sub-subclass; name refined)"
        elif ov > 0 or lvl == 2:
            verdict = "Partially consistent"
        elif desc == "Uncharacterized protein":
            verdict = "Unsupported: no evidence for published description"
        else:
            verdict = "Discrepant: description not supported by evidence"
            note = "Published name shares no informative terms" + (" or EC class" if lvl >= 0 else "") + f" with the evidence; evidence indicates: {desc}."
        if src.startswith("enzyme") and verdict.startswith(("Partially", "Discrepant")) and lvl in (0, 1, 2):
            note = (note + " " if note else "") + f"Published EC {r['inrae_ec']} (E2P2) vs Swiss-Prot homolog EC {', '.join(sorted(sp_ecs))}."
    if typ and not fam and not claims_tf:
        note = (note + " " if note else "") + f"Published regulator class '{lab}' ({typ}) is not a DNA-binding TF family."
    if basis.startswith("expert") and tier in ("B", "C") and overlap(desc, sp["name"]) == 0 and overlap(sp["name"], desc) == 0 \
            and not (ipr_fam and overlap(desc, ipr_fam) > 0):
        note = (note + " " if note else "") + f"Check: curated name differs from closest Swiss-Prot homolog '{sp['name']}'."
    if desc == "Uncharacterized protein" and not r.get("ncbi_symbol") and r["protein_length"] and int(r["protein_length"]) < 100:
        note = (note + " " if note else "") + "Short ORF without homology/domains and no NCBI RefSeq gene at this locus: possibly not protein-coding."

    def fmt_sp(h):
        if not h:
            return ""
        return f"{h['acc']} | {h['name']} | {h['org']} | {h['pid']:.0f}% id | qcov {h['qcov']:.0%} | scov {h['scov']:.0%}"

    ath_txt = ""
    if ath:
        meta = ath_meta.get(ath["acc"], {})
        ath_txt = (f"{meta.get('agi', '')}" + (f" ({meta['symbol']})" if meta.get("symbol") else "") +
                   f" | {ath['name']} | {ath['pid']:.0f}% id | qcov {ath['qcov']:.0%}").strip(" |")
    ncbi_txt = ""
    if r.get("ncbi_symbol"):
        ncbi_txt = f"{r['ncbi_symbol']} | {r['ncbi_description']} | CDS overlap {float(r['ncbi_cds_overlap'] or 0):.0%}"
        nh = ncbi_hits.get(g, [None])[0]
        if nh and ncbi_pgene.get(nh["sid"]) == r["ncbi_geneid"]:
            ncbi_txt += f" | protein {nh['pid']:.0f}% id"
    # gene-model sanity check from the strongest Swiss-Prot alignment
    gm = ""
    top = sp_hits.get(g, [None])[0]
    if top and top["pid"] >= 50 and informative(top["name"]):
        if top["scov"] < 0.6 and top["qcov"] >= 0.8:
            gm = (f"possible truncated model: covers only {top['scov']:.0%} of its closest homolog "
                  f"({top['name']}, {top['pid']:.0f}% id)")
        elif top["qcov"] < 0.5 and top["scov"] >= 0.8:
            gm = (f"possible fused/chimeric model: closest homolog ({top['name']}, {top['pid']:.0f}% id) "
                  f"aligns to only {top['qcov']:.0%} of the protein")
    mates = [x for x in shared_loc.get(r.get("ncbi_geneid", ""), []) if x != g]
    if mates:
        gm = (gm + "; " if gm else "") + (f"possible split model (or RefSeq merge): RefSeq {r['ncbi_symbol']} also covers "
                                          + ", ".join(mates[:3]) + (" ..." if len(mates) > 3 else ""))
    lit = epmc.get(g)
    out.update(gene_model_flag=gm,
        corrected_description=desc, confidence=conf, verdict=verdict, discrepancy_note=note.strip(),
        evidence_basis=basis, supporting_evidence=",".join(support),
        dna_binding_tf="yes" if fam else "no", tf_family=fam, tf_dapseq_caveat=t.get("tf_dapseq_caveat", ""),
        tf_rule_notes=t.get("tf_rule_notes", ""),
        best_swissprot=fmt_sp(sp), swissprot_tier=tier, best_arabidopsis=ath_txt, ncbi_refseq=ncbi_txt,
        panther=(f"{ip['panther_family']} {ip['panther_family_name']} / {ip['panther_subfamily']} {ip['panther_subfamily_name']}".strip(" /") if ip else ""),
        interpro_family=f"{ipr_acc} {ipr_fam}".strip(), interpro_entries=ip["interpro"] if ip else "",
        pfam_architecture=t.get("pfam_architecture", ""),
        planttfdb_best_hit=(f"{t['planttfdb_best_family']} | {t['planttfdb_best_hit']} | {t['planttfdb_best_pident']}% id" if t.get("planttfdb_best_family") else ""),
        planttfdb_mt4_family=t.get("planttfdb_mt4_family", ""),
        literature_epmc_mt4=(f"{lit[0]} articles" + (f" ({lit[1]})" if lit[1] else "")) if lit and lit[0] > 0 else "",
        tm_helices=ip["tm_helices"] if ip else "", signal_peptide=ip["signal_peptide"] if ip else "",
        published_ec=r["inrae_ec"],
    )
    rows.append((r, out))

COLS = ["gene_id", "corrected_description", "confidence", "verdict", "original_description", "original_description_source",
        "discrepancy_note", "evidence_basis", "supporting_evidence", "dna_binding_tf", "tf_family", "tf_dapseq_caveat",
        "original_tf_label", "best_swissprot", "swissprot_tier", "best_arabidopsis", "ncbi_refseq", "panther", "interpro_family",
        "pfam_architecture", "interpro_entries", "planttfdb_best_hit", "planttfdb_mt4_family", "tf_rule_notes", "gene_model_flag", "published_ec",
        "curated_name", "curated_pubmed", "literature_epmc_mt4", "blast2go_description", "tm_helices", "signal_peptide",
        "biotype", "protein_length", "chr", "start", "end", "strand", "release", "r16_protein_identical",
        "mt4_gene_ids", "ensembl_gene_id", "genbank_protein"]
with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(COLS)
    for r, o in rows:
        o["original_tf_label"] = f"{r['inrae_regulator']} ({r['inrae_regulator_type']})" if r["inrae_regulator"] else ""
        o["original_description"] = r["original_description"]
        for k in ("curated_name", "curated_pubmed", "blast2go_description", "biotype", "protein_length", "chr", "start", "end",
                  "strand", "release", "r16_protein_identical", "mt4_gene_ids", "ensembl_gene_id", "genbank_protein"):
            o.setdefault(k, r.get(k, ""))
        w.writerow([o.get(c, "") for c in COLS])
print("wrote", OUT, len(rows))
