#!/usr/bin/env python3
"""Transcription-factor family assignment following the PlantTFDB v4/v5 rules
(Jin et al. 2017 NAR 45:D1040; http://planttfdb.gao-lab.org/help_famschema.php).

DNA-binding, auxiliary and forbidden domains are evaluated on Pfam 38.2 gathering-threshold
hits (03_pfam_scan.py). PlantTFDB's unpublished self-built HMMs are replaced as follows:
NF-YB/NF-YC, WOX, Trihelix, HD-ZIP, TALE (BELL) -> the family's Pfam domain plus homology to
PlantTFDB v5 TF proteins (DIAMOND, hits_planttfdb.tsv); G2-like/ARR-B -> Myb-like domain plus
the GARP B-motif SH(L)QKYR; STAT and VOZ -> Pfam 38 STAT_bind / VOZ_N / VOZ_C; SAP -> Swiss-Prot
STERILE APETALA homology. HRT-like is not assigned (no diagnostic domain; PlantTFDB's
multi-species set contains mislabelled proteins, so homology alone is not used to define any family).

Usage: 06_tf_classify.py <work_dir> <planttfdb_dir>
Writes <work_dir>/tf_calls.tsv
"""
import collections
import csv
import gzip
import os
import re
import sys

WORK, PTF = sys.argv[1], sys.argv[2]

# ------------------------------------------------------------------ inputs
dom = collections.defaultdict(list)  # gene -> [(acc, name, start, end, score)]
with open(os.path.join(WORK, "pfam_domains.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        dom[r["gene_id"]].append((r["pfam_acc"].split(".")[0], r["pfam_name"], int(r["env_from"]), int(r["env_to"]), float(r["dom_score"])))

seqs, name = {}, None
for line in open(os.path.join(WORK, "proteins.faa")):
    if line.startswith(">"):
        name = line[1:].strip()
        seqs[name] = ""
    else:
        seqs[name] += line.strip()

# PlantTFDB homology: best hit per gene and best hit per family
ptf_best, ptf_fam = {}, collections.defaultdict(dict)
with open(os.path.join(WORK, "hits_planttfdb.tsv")) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        q, pid, alen, qlen, slen, bits = f[0], float(f[2]), int(f[3]), int(f[12]), int(f[13]), float(f[11])
        parts = f[14].split("|")
        fam = parts[1] if len(parts) > 1 else ""
        qcov = (int(f[7]) - int(f[6]) + 1) / qlen
        scov = (int(f[9]) - int(f[8]) + 1) / slen
        rec = dict(subject=f[1], species=parts[0].split(" ", 1)[-1] if parts else "", family=fam, pident=pid,
                   qcov=round(qcov, 2), scov=round(scov, 2), bits=bits)
        if q not in ptf_best:
            ptf_best[q] = rec
        if fam not in ptf_fam[q]:
            ptf_fam[q][fam] = rec

# Swiss-Prot STERILE APETALA homologs (SAP family has no Pfam DNA-binding domain)
sap_like = {}
p = os.path.join(WORK, "hits_sprot.tsv")
if os.path.exists(p):
    with open(p) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if "STERILE APETALA" in f[14] and float(f[2]) >= 35 and (int(f[7]) - int(f[6]) + 1) / int(f[12]) >= 0.5:
                sap_like[f[0]] = True

# PlantTFDB v5 list for Mt4.0v2, projected to v5 through the INRAE correspondence table
mtr_tf = {}
with gzip.open(os.path.join(PTF, "Mtr_TF_list.txt.gz"), "rt") as fh:
    next(fh)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        mtr_tf[f[1]] = f[2]
genes = {}
with open(os.path.join(WORK, "genes.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["biotype"] == "protein_coding":
            genes[r["gene_id"]] = r


# C2H2: Pfam 38 splits the plant C2H2 fingers over several models (BIRD/IDD fingers, Q-type)
C2H2_DBD = {"PF00096", "PF13912", "PF13894", "PF22996", "PF22995", "PF22992"}
C2H2_OK = C2H2_DBD | {"PF13465", "PF12874", "PF12171"}
# domains showing that a C2H2 finger sits in a non-TF protein (PlantTFDB keeps these; we do not)
NON_TF_CONTEXT = {
    "PF02373", "PF02375", "PF00226", "PF00069", "PF07714", "PF00097", "PF13639", "PF13923", "PF13920", "PF00856",
    "PF00271", "PF00270", "PF04851", "PF00076", "PF14259", "PF00929", "PF01612", "PF00575", "PF02037", "PF00628",
    "PF00439", "PF00176", "PF00010", "PF01753", "PF00641", "PF01535", "PF13041", "PF00012", "PF00004", "PF03184",
    "PF17921", "PF00665", "PF00078", "PF07727", "PF13976", "PF14223", "PF03732", "PF10551", "PF00385", "PF02791",
    "PF01936", "PF02902", "PF02148", "PF07496", "PF13456", "PF13966", "PF03372", "PF01426", "PF00443",
}
# DNA-binding / auxiliary domains detected by InterProScan r87 (Pfam, SMART, PROSITE profiles) are
# used as a fallback when the Pfam 38.2 gathering threshold is not reached (divergent or truncated
# domains). Each InterPro entry stands in for the Pfam family used by the PlantTFDB rules.
IPR2PF = {
    "IPR000232": "PF00447", "IPR011598": "PF00010", "IPR017930": "PF00249", "IPR006447": "PF00249",
    "IPR001471": "PF00847", "IPR003657": "PF03106", "IPR003441": "PF02365", "IPR004827": "PF00170",
    "IPR003340": "PF02362", "IPR002100": "PF00319", "IPR002487": "PF01486", "IPR005202": "PF03514",
    "IPR001356": "PF00046", "IPR008422": "PF05920", "IPR003106": "PF02183", "IPR005539": "PF03789",
    "IPR000679": "PF00320", "IPR003851": "PF02701", "IPR005333": "PF03634", "IPR017887": "PF03634",
    "IPR004333": "PF03110", "IPR004883": "PF03195", "IPR006456": "PF04770", "IPR010402": "PF06203",
    "IPR003035": "PF02042", "IPR006780": "PF04690", "IPR044835": "PF06507", "IPR031052": "PF03101",
    "IPR003958": "PF00808", "IPR001289": "PF02045", "IPR000571": "PF00642",
}
ipr_c2h2, ipr_virtual = {}, collections.defaultdict(set)
p = os.path.join(WORK, "iprscan_condensed.tsv")
if os.path.exists(p):
    with open(p) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            # single/few C2H2 fingers detected by SMART/PROSITE but below Pfam GA thresholds
            if "IPR013087" in r["interpro"] or "PS50157" in r["prosite_profiles"]:
                ipr_c2h2[r["gene_id"]] = True
            for item in r["interpro"].split("; "):
                acc = item.split(":")[0]
                if acc in IPR2PF:
                    ipr_virtual[r["gene_id"]].add(IPR2PF[acc])


def homolog_support(g, families, min_id=35.0, min_cov=0.4, min_bits=60):
    """Return the PlantTFDB family (among `families`) with the best qualifying hit, if it is
    also (near) the best PlantTFDB hit overall."""
    best = ptf_best.get(g)
    if not best:
        return None
    cands = [ptf_fam[g][f] for f in families if f in ptf_fam[g]]
    cands = [c for c in cands if c["pident"] >= min_id and max(c["qcov"], c["scov"]) >= min_cov and c["bits"] >= min_bits]
    if not cands:
        return None
    c = max(cands, key=lambda x: x["bits"])
    return c if c["bits"] >= 0.9 * best["bits"] else None


DBD_OF = {  # Pfam DNA-binding domain(s) defining each family (for the InterProScan-only note)
    "AP2": {"PF00847"}, "ERF": {"PF00847"}, "RAV": {"PF00847", "PF02362"}, "ARF": {"PF02362"}, "B3": {"PF02362"},
    "bHLH": {"PF00010"}, "bZIP": {"PF00170", "PF07716"}, "CO-like": {"PF00643"}, "DBB": {"PF00643"}, "Dof": {"PF02701"},
    "GATA": {"PF00320"}, "YABBY": {"PF04690"}, "GRAS": {"PF03514"}, "HD-ZIP": {"PF00046", "PF05920"},
    "TALE": {"PF00046", "PF05920"}, "WOX": {"PF00046", "PF05920"}, "HB-PHD": {"PF00046", "PF05920"},
    "HB-other": {"PF00046", "PF05920"}, "HSF": {"PF00447"}, "LBD": {"PF03195"}, "M-type_MADS": {"PF00319"},
    "MIKC_MADS": {"PF00319"}, "MYB": {"PF00249", "PF13921"}, "MYB_related": {"PF00249", "PF13921"}, "NAC": {"PF02365"},
    "NF-YA": {"PF02045"}, "NF-YB": {"PF00808"}, "NF-YC": {"PF00808"}, "Nin-like": {"PF02042"}, "SBP": {"PF03110"},
    "TCP": {"PF03634"}, "WRKY": {"PF03106"}, "ZF-HD": {"PF04770"}, "FAR1": {"PF03101"},
    "G2-like": {"PF00249", "PF13921", "PF14379"}, "ARR-B": {"PF00249", "PF13921", "PF14379"},
}


def count_nonoverlap(hits):
    hits = sorted(hits, key=lambda h: h[2])
    n, last = 0, -1
    for h in hits:
        if h[2] > last:
            n += 1
            last = h[3]
        else:
            last = max(last, h[3])
    return n


# Families whose DNA binding / TF status carries a caveat relevant to DAP-seq
CAVEAT = {
    "C3H": "CCCH zinc fingers mostly bind RNA; few C3H proteins are DNA-binding TFs",
    "C2H2": "only a subset of C2H2 zinc-finger proteins are sequence-specific DNA-binding TFs",
    "NF-YB": "binds CCAAT only as NF-YA/NF-YB/NF-YC heterotrimer; unlikely to work alone in DAP-seq",
    "NF-YC": "binds CCAAT only as NF-YA/NF-YB/NF-YC heterotrimer; unlikely to work alone in DAP-seq",
    "NF-YA": "binds CCAAT as part of the NF-Y heterotrimer",
    "FAR1": "FAR1/FHY3 family is transposase-derived; many members are not active TFs",
    "Whirly": "single-stranded DNA-binding, organellar/telomere roles",
    "MYB_related": "heterogeneous group (includes telomere-binding and chromatin-associated SANT proteins)",
    "M-type_MADS": "type I MADS; many are pseudogenes or transposon-derived (PlantTFDB note)",
    "LSD": "LSD1-type zinc fingers are not clearly sequence-specific DNA binders",
    "S1Fa-like": "small protein; DNA-binding specificity poorly characterized",
    "SAP": "F-box protein (STERILE APETALA); TF status questionable",
    "STAT": "plant STAT-like proteins are poorly characterized",
    "VOZ": "",
    "GRAS": "GRAS proteins are mostly transcriptional co-regulators without a canonical DBD",
    "CPP": "CXC domain binds DNA as part of DREAM-like complexes",
    "BBR-BPC": "",
}


def classify(g):
    hits = dom.get(g, [])
    by = collections.defaultdict(list)
    for h in hits:
        by[h[0]].append(h)
    notes = []
    virtual = sorted(ipr_virtual.get(g, set()) - set(by))
    for acc in virtual:  # InterProScan-only domain: one instance, no score
        by[acc].append((acc, acc + "(InterProScan)", 0, 0, 0.0))
    D = set(by)
    seq = seqs.get(g, "")
    fam = None
    myb_hits = by.get("PF00249", []) + by.get("PF13921", [])
    # PF00249 and PF13921 each model one repeat; their hits on adjacent repeats overlap, so count
    # repeats per model rather than over the union
    n_myb = max(count_nonoverlap(by.get("PF00249", [])), count_nonoverlap(by.get("PF13921", [])))
    homeo = "PF00046" in D or "PF05920" in D

    if "PF00847" in D:
        n = count_nonoverlap(by["PF00847"])
        fam = "RAV" if "PF02362" in D else ("AP2" if n >= 2 else "ERF")
    elif "PF02362" in D:
        fam = "ARF" if "PF06507" in D else "B3"
    elif "PF06217" in D:
        fam = "BBR-BPC"
    elif "PF05687" in D:
        fam = "BES1"
    elif "PF00010" in D:
        fam = "bHLH"
    elif "PF00170" in D or "PF07716" in D:
        fam = "bZIP"
    elif "PF00643" in D and "PF06203" in D:
        fam = "CO-like"
    elif "PF00643" in D and count_nonoverlap(by["PF00643"]) >= 2:
        fam = "DBB"
    elif "PF02701" in D:
        fam = "Dof"
    elif "PF00320" in D:
        fam = "GATA"
    elif "PF06943" in D:
        fam = None if "PF00656" in D else "LSD"
        if fam is None:
            notes.append("LSD zinc finger with caspase domain (metacaspase; forbidden)")
    elif "PF04690" in D:
        fam = "YABBY"
    elif (D & C2H2_DBD or (ipr_c2h2.get(g) and not (D - C2H2_OK))) and "PF00929" not in D:
        other = D - C2H2_OK
        if other & NON_TF_CONTEXT:
            notes.append("C2H2 zinc finger within an enzyme/chaperone/chromatin protein (" +
                         ", ".join(sorted({h[1] for h in hits if h[0] in other & NON_TF_CONTEXT})) + "); not counted as TF")
        else:
            fam = "C2H2"
    elif "PF00642" in D:
        if D & {"PF00076", "PF00271"}:
            notes.append("CCCH zinc finger with RRM/helicase domain (RNA-binding; forbidden)")
        else:
            fam = "C3H"
    elif "PF03859" in D:
        fam = "CAMTA"
    elif "PF03638" in D:
        fam = "CPP"
    elif "PF02319" in D:
        fam = "E2F/DP"
    elif "PF04873" in D:
        fam = "EIL"
    elif "PF03101" in D:
        fam = "FAR1"
    if fam is None:
        # GARP (G2-like / ARR-B): Myb-like repeat with the B-motif SH(L)QKYR. CCA1/LHY/RVE-type
        # MYB-related proteins carry SHAQKYF instead and must not be captured here.
        garp = bool(re.search(r"SH[LAIVM]QK[YF]R", seq)) and (myb_hits or "PF14379" in D or "PF00072" in D)
        hs = homolog_support(g, ["G2-like", "ARR-B"], min_id=50.0, min_cov=0.5)
        if garp or (hs and (myb_hits or "PF14379" in D)):
            fam = "ARR-B" if "PF00072" in D else "G2-like"
    if fam is None:
        if "PF04504" in D:
            fam = "GeBP"
        elif "PF03514" in D:
            fam = "GRAS"
        elif "PF08879" in D and "PF08880" in D:
            fam = "GRF"
        elif homeo:
            if "PF02183" in D or "PF01852" in D or homolog_support(g, ["HD-ZIP"], min_id=45.0):
                fam = "HD-ZIP"
            elif D & {"PF03789", "PF03790", "PF03791", "PF07526"} or "PF05920" in D or homolog_support(g, ["TALE"], min_id=45.0):
                fam = "TALE"
            elif homolog_support(g, ["WOX"]):
                fam = "WOX"
            elif "PF00628" in D:
                fam = "HB-PHD"
            else:
                fam = "HB-other"
        elif "PF00447" in D:
            fam = "HSF"
        elif "PF03195" in D:
            fam = "LBD"
        elif "PF01698" in D:
            fam = "LFY"
        elif "PF00319" in D:
            fam = "MIKC_MADS" if "PF01486" in D else "M-type_MADS"
        elif myb_hits and "PF04433" not in D:
            tri = homolog_support(g, ["Trihelix"])
            if tri:
                fam = "Trihelix"
            else:
                fam = "MYB" if n_myb >= 2 else "MYB_related"
        elif myb_hits and "PF04433" in D:
            notes.append("SANT/Myb with SWIRM domain (chromatin remodelling complex; forbidden)")
        elif "PF02365" in D:
            fam = "NAC"
        elif "PF01422" in D:
            fam = "NF-X1"
        elif "PF02045" in D:
            fam = "NF-YA"
        elif "PF00808" in D:
            nf = max(h[4] for h in by["PF00808"])
            hi = max((h[4] for h in by.get("PF00125", [])), default=0)
            hs = homolog_support(g, ["NF-YB", "NF-YC"], min_id=40.0)
            if hi > nf:
                notes.append(f"histone-fold: core histone domain (score {hi:.0f}) outscores CBF/NF-Y domain ({nf:.0f})")
            elif hs:
                fam = hs["family"]
            else:
                notes.append("CBF/NF-Y histone-fold without NF-YB/NF-YC homology (e.g. NC2, DPB3/DPB4, CHRAC subunits)")
        elif "PF02042" in D:
            fam = "Nin-like"
        elif "PF08744" in D:
            fam = "NZZ/SPL"
        elif "PF04689" in D:
            fam = "S1Fa-like"
        elif "PF03110" in D:
            fam = "SBP"
        elif "PF05142" in D:
            fam = "SRS"
        elif "PF03634" in D:
            fam = "TCP"
        elif "PF13837" in D and homolog_support(g, ["Trihelix"]):
            fam = "Trihelix"
        elif "PF08536" in D:
            fam = "Whirly"
        elif "PF03106" in D:
            fam = "WRKY"
        elif "PF04770" in D:
            fam = "ZF-HD"
        elif D & {"PF28235", "PF29201"}:
            fam = "VOZ"
        elif "PF02864" in D:
            fam = "STAT"
    if fam is None and sap_like.get(g):
        # STERILE APETALA has no Pfam DBD; PlantTFDB's multi-species SAP set is contaminated, so
        # require a Swiss-Prot STERILE APETALA homolog instead
        fam = "SAP"
    if "PF06203" in D and fam is None:
        notes.append("CCT motif without B-box (CMF/PRR-type; not a TF by PlantTFDB rules)")
    if fam and virtual and not (D - set(virtual)) & DBD_OF.get(fam, set()):
        notes.append("DNA-binding domain detected by InterProScan (SMART/PROSITE/older Pfam) only, below the Pfam 38.2 gathering threshold")
    return fam, notes, n_myb


out = open(os.path.join(WORK, "tf_calls.tsv"), "w")
cols = ["gene_id", "tf_family", "tf_rule_notes", "tf_dapseq_caveat", "planttfdb_best_family", "planttfdb_best_hit",
        "planttfdb_best_pident", "planttfdb_best_qcov", "planttfdb_mt4_family", "pfam_architecture"]
out.write("\t".join(cols) + "\n")
for g in genes:
    fam, notes, _ = classify(g)
    best = ptf_best.get(g, {})
    mt4fam = sorted({mtr_tf[m] for m in genes[g]["mt4_gene_ids"].split("|") if m in mtr_tf})
    arch = "; ".join(f"{h[1]}({h[2]}-{h[3]})" for h in sorted(dom.get(g, []), key=lambda h: h[2]))
    out.write("\t".join([g, fam or "", " | ".join(notes), CAVEAT.get(fam, "") if fam else "",
                         best.get("family", ""), best.get("subject", "") + (" " + best.get("species", "") if best else ""),
                         str(best.get("pident", "")), str(best.get("qcov", "")), "|".join(mt4fam), arch]) + "\n")
out.close()
