#!/usr/bin/env python3
"""Assemble the A17 T2T v6.0 gene set, classify every gene model and give it a description.

Gene models
  * EviAnn genes (after T4's CDS-cluster split and read-through separation)
  * full-length models rebuilt by miniprot from the RefSeq protein where v5 and EviAnn both
    keep a split/truncated model (T5 'repair' alignments: >=90 % identity, >=95 % of the protein,
    no frameshift or stop, start and stop codon present), accepted when the rebuilt protein matches
    a known protein clearly better than the pieces (or the pieces are adjacent parts of one protein);
    the EviAnn pieces they replace are kept as class 'partial_model'
  * v5 (r1.9) genes lifted by Liftoff that no EviAnn gene represents (no EviAnn transcript covering
    >=50 % of their CDS), and every lifted v5 non-coding RNA gene

Classes (gene_class)
  protein_coding         supported by at least one of: transcript evidence (EviAnn 'complete' /
                         'transcript_only'), Swiss-Prot / Arabidopsis / PlantTFDB homology, a Pfam
                         domain, an identical NCBI RefSeq protein, a curated name, or a v5 paralog
                         with evidence
  pseudogene             the best homolog aligned to the locus (miniprot) shows frameshifts or
                         in-frame stop codons over the gene
  gene_fragment          no transcript evidence; the protein covers <30 % of a clear homolog
  transposable_element   transposon / retrotransposon protein domains or names
  readthrough            transcript joining two v5 genes that encode different proteins
  partial_model          EviAnn piece superseded by a rebuilt model or by a more complete lifted v5 model
  lncRNA_candidate       transcript evidence but a short ORF (<100 aa) without homology or domains
  unsupported_orf        no transcript, homology, domain or RefSeq evidence
  lncRNA                 EviAnn lncRNA
  ncRNA                  v5 non-coding RNA gene (tRNA, rRNA, miRNA precursor, ncRNA), lifted

Descriptions: identical (or near-identical) models take the v5 label unchanged; changed and new
proteins are named by 06/07 run on the v6 work directory (integrated_v6.tsv).

Usage: T7_assemble.py <v6_work> <v5 final table> <mp_results_all.tsv> <liftoff polished gff3> <out_dir>
"""
import collections
import csv
import gzip
import os
import re
import sys

W6, TABLE, MP, LIFT, OUT = sys.argv[1:6]
csv.field_size_limit(10 ** 9)
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t2t_common import dapseq, describe  # noqa: E402


def rtsv(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def segs(s):
    return [tuple(map(int, x.split("-"))) for x in s.split(",") if x]


def attrs(col9):
    return dict(kv.split("=", 1) for kv in col9.strip().rstrip(";").split(";") if "=" in kv)


def parse_hit(txt):
    if not txt:
        return None
    f = txt.split("|")
    sid = "|".join(f[:3]) if f[0] in ("sp", "tr") else f[0]
    return dict(sid=sid, pid=float(f[-3]), qcov=float(f[-2]), scov=float(f[-1]))


ge = list(rtsv(os.path.join(W6, "gene_evidence.tsv")))
tx = {r["tx_id"]: r for r in rtsv(os.path.join(W6, "eviann_tx.tsv"))}
v5 = {r["gene_id"]: r for r in rtsv(TABLE)}
integ = {r["gene_id"]: r for r in rtsv(os.path.join(W6, "integrated_v6.tsv"))}
lift = {r["gene_id"]: r for r in rtsv(os.path.join(W6, "v5_lift.tsv"))}
mp = collections.defaultdict(dict)
for r in rtsv(MP):
    mp[r["purpose"]][r["gene_id"]] = r
pt_hits = set()
for line in open(os.path.join(W6, "hits_planttfdb.tsv")):
    pt_hits.add(line.split("\t", 1)[0])
pfam6 = collections.defaultdict(list)
for r in rtsv(os.path.join(W6, "pfam_domains.tsv")):
    pfam6[r["gene_id"]].append(r["pfam_name"])

TE_PFAM = {"RVT_1", "RVT_2", "RVT_3", "zf-RVT", "Retrotran_gag_2", "Retrotran_gag_3", "Retrotrans_gag", "MULE", "Pol_BBD",
           "SH3_retrovirus", "RVP_2", "RT_RNaseH", "RT_RNaseH_2", "Transposase_21", "Transposase_23", "Transposase_24",
           "Transposase_28", "gag_pre-integrs", "rve", "Integrase_H2C2", "hAT-like_RNase-H", "Ty3_capsid", "gag-asp_proteas",
           "Plant_tran", "Transposase_mut", "DBD_Tnp_Mut", "Retrotransp-rel", "UBN2", "UBN2_2", "UBN2_3", "DUF4216", "DUF4218",
           "Transpos_assoc", "Helitron_like_N", "Tnp_P_element", "DDE_Tnp_1", "DDE_Tnp_1_7", "Transposase_1", "HTH_Tnp_Tc5",
           "PEG10_N-capsid", "Dimer_Tnp_hAT", "DDE_Tnp_4", "RNase_H2-Ydr279", "Exo_endo_phos_2"}  # as in T4
TE_DESC = re.compile(r"transpos|retrotranspos|retrovirus-related|gag-pol|\bgag\b|polyprotein|reverse transcriptase|"
                     r"RNA-directed DNA polymerase|integrase|\bTy3\b|\bTy1\b|copia|gypsy|LINE-1|\bMULE\b|helitron|"
                     r"En/Spm|CACTA|hAT family|\bhAT\b|MuDR|Mutator|\bzf-RVT\b|non-LTR|TY3-I", re.I)
DISABLE = dict(min_cov=0.5, min_id=0.5, min_overlap=0.3, max_orf_ratio=0.8)  # max_orf_ratio: ORF length / homolog length


# ---------------------------------------------------------------- liftoff structures (v5 genes)
lg = {}
by_parent = collections.defaultdict(list)
id2lt = {}
for line in open(LIFT):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = attrs(f[8])
    if a.get("extra_copy_number", "0") != "0":
        continue
    if f[2] == "gene":
        lt = a.get("locus_tag")
        id2lt[a["ID"]] = lt
        lg[lt] = dict(f=f, a=a, children=[])
    else:
        by_parent[a.get("Parent", "")].append((f, a))
for lt, g in lg.items():
    gid = g["a"]["ID"]
    for f, a in by_parent.get(gid, []):
        kids = by_parent.get(a.get("ID", ""), [])
        g["children"].append((f, a, kids))


# ---------------------------------------------------------------- label sources
def v5_label(g, how, note=""):
    t = v5.get(g)
    if not t:
        return None
    d = {k: t.get(k, "") for k in ("corrected_description", "confidence", "dna_binding_tf", "tf_family", "tf_dapseq_caveat",
                                   "best_swissprot", "swissprot_tier", "best_arabidopsis", "ncbi_refseq", "panther",
                                   "interpro_family", "pfam_architecture", "gene_model_flag", "curated_name", "curated_pubmed",
                                   "literature_epmc_mt4", "mt4_gene_ids", "review_status", "review_rationale", "evidence_basis",
                                   "verdict", "original_description", "protein_length")}
    d["label_source"] = how + (f" ({note})" if note else "")
    d["v5_verdict"] = d.pop("verdict")
    d["v5_inrae_description"] = d.pop("original_description")
    return d


def v6_label(key, how):
    t = integ.get(key)
    if not t:
        return None
    d = {k: t.get(k, "") for k in ("corrected_description", "confidence", "dna_binding_tf", "tf_family", "tf_dapseq_caveat",
                                   "best_swissprot", "swissprot_tier", "best_arabidopsis", "ncbi_refseq", "panther",
                                   "interpro_family", "pfam_architecture", "gene_model_flag", "curated_name", "curated_pubmed",
                                   "literature_epmc_mt4", "mt4_gene_ids", "evidence_basis", "protein_length")}
    d.update(label_source=how, review_status="automatic (v6 evidence)", review_rationale="", v5_verdict="", v5_inrae_description="")
    return d


def near_same(r):
    vb = parse_hit(r["v5_best"])
    main = r["v5_genes"].split(";")[0] if r["v5_genes"] else ""
    return vb and vb["sid"] == main and vb["pid"] >= 95 and vb["qcov"] >= 0.9 and vb["scov"] >= 0.9


def label_for(r):
    rel = r["relation"]
    if rel == "same":
        return v5_label(r["rep_v5_identical"], "v5 label transferred (identical protein)")
    if rel == "modified" and near_same(r):
        return v5_label(r["v5_genes"].split(";")[0], "v5 label transferred (near-identical protein)",
                        f"{parse_hit(r['v5_best'])['pid']:.0f}% identity")
    if r["evidence_key"].startswith("MtrunA17_"):  # identical to a v5 protein from another locus
        d = v5_label(r["evidence_key"], "v5 label of an identical protein at another locus", r["evidence_key"])
        if d:
            d["curated_name"] = d["curated_pubmed"] = ""
            d["corrected_description"] = re.sub(r"\s*\((Mt[A-Za-z0-9_.-]+(\|[^)]*)?)\)$", "", d["corrected_description"])
            return d
    return v6_label(r["rep_prot_key"], "recomputed from v6 evidence")


# ---------------------------------------------------------------- classification
UNINF_REFSEQ = re.compile(r"uncharacterized|hypothetical|unknown protein", re.I)


def coding_support(r, lab):
    """Lines of evidence that the gene encodes a protein."""
    s = []
    if r.get("tx_support") == "yes":
        s.append("transcript")
    sp, ath = parse_hit(r.get("sprot", "")), parse_hit(r.get("ath", ""))
    if (sp and sp["pid"] >= 30) or (ath and ath["pid"] >= 30) or r.get("evidence_key", "") in pt_hits or (lab and lab.get("panther")):
        s.append("homology")  # Swiss-Prot / Arabidopsis / PlantTFDB hit, or a PANTHER family (conserved across species)
    doms = [d for d in r.get("pfam", "").split(",") if d]
    if doms:
        s.append("domain")
    nb = parse_hit(r.get("ncbi", ""))
    # an identical RefSeq model counts when it has a real name, or the gene is transcribed
    if nb and nb["pid"] >= 95 and nb["qcov"] >= 0.9 and nb["scov"] >= 0.9 and (not UNINF_REFSEQ.search(r.get("ncbi", "")) or "transcript" in s):
        s.append("RefSeq")
    if lab and lab.get("curated_name"):
        s.append("curated")
    vb = parse_hit(r.get("v5_best", ""))
    if vb and vb["pid"] >= 50 and v5.get(vb["sid"], {}).get("confidence") in ("High", "Medium"):
        s.append("v5 paralog")
    if lab and lab["corrected_description"] != "Uncharacterized protein" and not {"homology", "domain"} & set(s):
        s.append("annotation")  # named from InterPro / PANTHER / domain evidence (v5 InterProScan) or curation
    return s


def classify(r, lab, purpose="disable"):
    desc = lab["corrected_description"] if lab else ""
    sup = coding_support(r, lab)
    if r["relation"] == "readthrough":
        return "readthrough", "transcript joins v5 genes " + ", ".join(r["v5_genes"].split(";")[:3]) + " that encode different proteins", sup
    doms = set(d for d in r.get("pfam", "").split(",") if d)
    tier = lab.get("swissprot_tier", "") if lab else ""
    tf = lab and lab.get("dna_binding_tf") == "yes"
    vb = parse_hit(r.get("v5_best", ""))
    paralog_desc = v5.get(vb["sid"], {}).get("corrected_description", "") if vb and vb["pid"] >= 50 else ""
    hit_names = " ".join([r.get("sprot", ""), r.get("sprot_hits", ""), r.get("ncbi", ""), paralog_desc, (lab or {}).get("panther", "")])
    te_names = bool(TE_DESC.search(desc)) or (bool(TE_DESC.search(hit_names)) and "transcript" not in sup and tier not in ("A", "B", "C"))
    if (r.get("te_domain") == "yes" or te_names) and not tf and not (tier in ("A", "B", "C") and not TE_DESC.search(desc)):
        return "transposable_element", ("transposon protein domains: " + ",".join(sorted(doms & TE_PFAM)[:4])) if r.get("te_domain") == "yes" \
            else "transposon-related homolog names", sup
    m = mp[purpose].get(r["gene_id"])
    if m and m["identity"] and float(m["template_cov"]) >= DISABLE["min_cov"] and float(m["identity"]) >= DISABLE["min_id"] \
            and float(m["rep_cds_overlap"] or 0) >= DISABLE["min_overlap"] and int(m["frameshifts"]) + int(m["stops"]) >= 1 \
            and int(r.get("rep_aa") or 0) < DISABLE["max_orf_ratio"] * int(m["template_len"]):
        return "pseudogene", (f"{m['template_source']} homolog {m['template'].split('|')[-1]} aligns over {float(m['template_cov']):.0%} of its length "
                              f"({float(m['identity']):.0%} identity) with {m['frameshifts']} frameshift(s) and {m['stops']} in-frame stop(s)"), sup
    hs = [h for h in (parse_hit(r.get("sprot", "")), parse_hit(r.get("ath", ""))) if h and h["pid"] >= 35]
    nb = parse_hit(r.get("ncbi", ""))
    hs += [h for h in (nb, vb) if h and h["pid"] >= 50]
    # a piece of a conserved protein (>=35 % identity to Swiss-Prot / Arabidopsis, >=60 % to a RefSeq / v5 protein)
    low = [h for h in hs if h["scov"] < 0.3 and h["pid"] >= (35 if h in hs[:2] else 60)]
    no_tx = "transcript" not in sup and "curated" not in sup
    if no_tx and low and int(r.get("rep_aa") or 0) < 200:
        h = min(low, key=lambda h: h["scov"])
        return "gene_fragment", f"no transcript evidence; covers {h['scov']:.0%} of its homolog {h['sid'].split('|')[-1]}", sup
    if no_tx and r["relation"] == "new" and "RefSeq" not in sup:
        # protein-only models at loci without any v5 gene: need near-full-length homology to a characterized protein
        named = [h for h in hs if not (h is vb and v5.get(vb["sid"], {}).get("confidence") not in ("High", "Medium"))
                 and not (h is nb and UNINF_REFSEQ.search(r.get("ncbi", "")))]
        full = [h for h in named if min(h["qcov"], h["scov"]) >= 0.5]
        if not full:
            if hs:
                h = max(hs, key=lambda h: h["scov"])
                return "gene_fragment", f"protein-only model with no v5 counterpart; covers {h['scov']:.0%} of its best homolog {h['sid'].split('|')[-1]}", sup
            return "unsupported_orf", "protein-only model with no v5 counterpart and no full-length homology", sup
    # a v5 paralog (another locus: for 'modified' genes the closest v5 protein is the locus's own old model)
    paralog = vb and vb["pid"] >= 50 and vb["qcov"] >= 0.7 and vb["sid"] not in r.get("v5_genes", "").split(";")
    if "transcript" in sup and len(sup) == 1 and int(r.get("rep_aa") or 0) < 100 and not paralog:
        return "lncRNA_candidate", f"transcript evidence but a {r['rep_aa']}-aa ORF without homology, domain or RefSeq support", sup
    if not sup:
        return "unsupported_orf", "no transcript, homology, domain, named RefSeq model or curated evidence", sup
    return "protein_coding", "", sup


# ---------------------------------------------------------------- repaired models
ge_by_id = {r["gene_id"]: r for r in ge}


def load_hits(keys):
    """Swiss-Prot / Arabidopsis hits (pid >= 30) of the given proteins, from the v5 and v6 work directories."""
    out = collections.defaultdict(list)
    for wd in (W6, os.path.join(W6, "..", "..", "work")):
        for kind in ("sprot", "ath"):
            p = os.path.join(wd, f"hits_{kind}.tsv")
            if not os.path.exists(p):
                continue
            for line in open(p):
                k = line.split("\t", 1)[0]
                if k in keys:
                    f = line.rstrip("\n").split("\t")
                    if float(f[2]) >= 30:
                        out[k].append(dict(sid=f[1], pid=float(f[2]), q=(int(f[7]) - int(f[6]) + 1) / int(f[12]),
                                           s=(int(f[9]) - int(f[8]) + 1) / int(f[13]), s_from=int(f[8]), s_to=int(f[9])))
    return out


def best_cov(hs):
    return max((min(h["q"], h["s"]) for h in hs if h["pid"] >= 35), default=0.0)


def complementary(parts, hits):
    rng = collections.defaultdict(dict)
    for p in parts:
        for h in hits.get(p, []):
            rng[h["sid"]].setdefault(p, (h["s_from"], h["s_to"]))
    for d in rng.values():
        if len(d) >= 2:
            iv = sorted(d.values())
            if all(min(a[1], b[1]) - max(a[0], b[0]) < 0.2 * min(a[1] - a[0], b[1] - b[0]) for a, b in zip(iv, iv[1:])):
                return True
    return False


# rebuilt models: valid alignment, and the rebuilt protein is a better (or the only coherent) match to a known protein
cands = {}
for key, m in mp["repair"].items():
    if m["identity"] and float(m["identity"]) >= 0.90 and float(m["template_cov"]) >= 0.95 and int(m["frameshifts"]) == 0 \
            and int(m["stops"]) == 0 and m["has_stop_codon"] == "yes" and int(m["q_from"]) == 1:
        cands[key] = m
need = {"rp_" + m["template"] for m in cands.values()} | {ge_by_id[p]["evidence_key"] for k in cands for p in k.split("+") if p in ge_by_id}
hits_rp = load_hits(need)
rp_seq, k_ = {}, None
for line in open(os.path.join(W6, "proteins.faa")):
    if line.startswith(">rp_"):
        k_ = line[1:].strip()
        rp_seq[k_] = ""
    elif line.startswith(">"):
        k_ = None
    elif k_:
        rp_seq[k_] += line.strip()
repaired, rejected = {}, {}
for key, m in cands.items():
    parts = [p for p in key.split("+") if p in ge_by_id]
    pkeys = [ge_by_id[p]["evidence_key"] for p in parts]
    rb = best_cov(hits_rp.get("rp_" + m["template"], []))
    pb = max((best_cov(hits_rp.get(k, [])) for k in pkeys), default=0.0)
    # RefSeq also models pseudogene loci and partial proteins: a rebuilt model needs a transcribed piece, or must join
    # >=2 pieces and start with Met (tuned on the QA sample: single untranscribed rebuilds were mostly pseudogenes)
    transcribed = any(ge_by_id[p]["tx_support"] == "yes" for p in parts)
    if not (transcribed or (len(parts) >= 2 and rp_seq.get("rp_" + m["template"], "").startswith("M"))):
        rejected[key] = (m["template"], rb, pb)
        continue
    if (rb >= 0.6 and rb >= pb + 0.15) or (len(set(pkeys)) >= 2 and complementary(pkeys, hits_rp)
                                          and max((h["q"] for h in hits_rp.get("rp_" + m["template"], [])), default=0) >= 0.5):
        repaired[key] = m
    else:
        rejected[key] = (m["template"], rb, pb)
print(f"rebuilt models: {len(cands)} valid alignments, {len(repaired)} accepted, {len(rejected)} rejected (homology does not support them)")

genes = []  # dicts with: gid_src, chr, strand, start, end, gene_class, transcripts[(tx_id, exons, cds)], label, ...
replaced = {}
for key, m in repaired.items():
    parts = key.split("+")
    rid = "rp_" + m["template"]
    lab = v6_label(rid, "recomputed from v6 evidence (rebuilt model)")
    if lab and float(m["identity"]) < 0.97:  # same accession: lower identity usually means missed / shifted introns
        lab["gene_model_flag"] = (f"rebuilt model only {float(m['identity']):.0%} identical to RefSeq {m['template']}: possible mis-splicing; "
                                  "check the exon structure before cloning" + ("; " + lab["gene_model_flag"] if lab.get("gene_model_flag") else ""))
    cds = segs(m["cds"])
    r = dict(gene_id="repair:" + key, relation="rebuilt", tx_support="no", sprot="", ath="", ncbi=f"{m['template']}|x|100|1|1",
             pfam="", te_domain="no", v5_genes=";".join(sorted({g for p in parts if p in ge_by_id for g in ge_by_id[p]["v5_genes"].split(";") if g})),
             rep_aa=(lab or {}).get("protein_length") or m["template_len"], evidence_key=rid, v5_best="")
    genes.append(dict(src="miniprot (RefSeq " + m["template"] + ")", chr=m["chr"], strand=m["strand"], start=cds[0][0], end=cds[-1][1],
                      tx=[("rebuilt-1", cds, cds)], ev=r, label=lab, eviann="", braker="",
                      gene_class="protein_coding", class_reason="", support=["RefSeq"],
                      model_note=f"full-length model rebuilt from RefSeq {m['template']} (miniprot, {float(m['identity']):.0%} identity); "
                                 f"replaces split/truncated models " + ", ".join(parts)))
    for p in parts:
        replaced[p] = m["template"]

represented = set()
for r in ge:
    if r["biotype"] == "lncRNA":
        genes.append(dict(src="EviAnn", chr=r["chr"], strand=r["strand"], start=int(r["start"]), end=int(r["end"]),
                          tx=[(t, segs(tx[t]["exons"]), []) for t in r["tx_ids"].split(",")], ev=r, eviann=r["eviann_gene_id"], braker="",
                          label=dict(corrected_description="Long non-coding RNA", confidence="n/a (non-coding)", label_source="EviAnn lncRNA"),
                          gene_class="lncRNA", class_reason="EviAnn lncRNA (transcript evidence, no ORF)", support=["transcript"], model_note=""))
        continue
    lab = label_for(r)
    cls, why, sup = classify(r, lab)
    note = ""
    if r["gene_id"] in replaced:
        cls, why = "partial_model", f"superseded by the full-length model rebuilt from RefSeq {replaced[r['gene_id']]}"
    if r["relation"].startswith("merged"):
        note = "joins v5 genes " + ", ".join(r["v5_genes"].split(";")) + (" (fixes a v5 split model)" if "split" in r["relation"] else "")
    ts = r["tx_ids"].split(",")
    ts = [r["rep_tx"]] + [t for t in ts if t != r["rep_tx"]]
    genes.append(dict(src="EviAnn", chr=r["chr"], strand=r["strand"], start=int(r["start"]), end=int(r["end"]),
                      tx=[(t, segs(tx[t]["exons"]), segs(tx[t]["cds"])) for t in ts], ev=r, label=lab, eviann=r["eviann_gene_id"],
                      braker=r["braker_genes"], gene_class=cls, class_reason=why, support=sup, model_note=note))
    if cls not in ("readthrough", "partial_model"):
        for x in r["v5_overlaps_rep"].split(","):
            if x:
                g, a, b = x.split(":")
                if float(a) >= 0.5:
                    represented.add(g)
for gdict in genes:
    if gdict["src"].startswith("miniprot"):
        represented.update(g for g in gdict["ev"]["v5_genes"].split(";") if g)

# ---------------------------------------------------------------- v5 genes not represented, and v5 ncRNAs
def hom_cov(sp_txt, ath_txt):
    """min(query, subject) coverage of the best v5 Swiss-Prot / Arabidopsis hit (v5 table format)."""
    best = 0.0
    for h in (sp_txt, ath_txt):
        m = re.search(r"\| (\d+)% id \| qcov (\d+)%(?: \| scov (\d+)%)?", h or "")
        if m and int(m.group(1)) >= 40:
            best = max(best, min(int(m.group(2)), int(m.group(3) or 100)) / 100)
    return best


def v5_top_hits():
    """Top Swiss-Prot / Arabidopsis / RefSeq hits of v5 proteins, in gene_evidence.tsv text format."""
    out = collections.defaultdict(dict)
    wd = os.path.join(W6, "..", "..", "work")
    for kind in ("sprot", "ath", "ncbi"):
        for line in open(os.path.join(wd, f"hits_{kind}.tsv")):
            f = line.rstrip("\n").split("\t")
            d = out[f[0]]
            txt = (f"{f[1]}|{f[14][:90]}|{float(f[2]):.0f}|{(int(f[7]) - int(f[6]) + 1) / int(f[12]):.2f}|"
                   f"{(int(f[9]) - int(f[8]) + 1) / int(f[13]):.2f}")
            if kind not in d:
                d[kind] = txt
            elif kind == "sprot" and d.get("sprot_hits", "").count(" ; ") < 3:
                d["sprot_hits"] = (d.get("sprot_hits", "") + " ; " + txt).strip(" ;")
    return out


v5_hits = v5_top_hits()
ev_gene = {g["ev"]["gene_id"]: g for g in genes if g["src"] == "EviAnn"}
v5_over = collections.defaultdict(list)
for g in genes:
    if g["src"] != "EviAnn":
        continue
    for x in g["ev"].get("v5_overlaps_rep", "").split(","):
        if x:
            v5_over[x.split(":")[0]].append(g["ev"]["gene_id"])

n_rescue = n_nc = 0
ttype = {}
for lt, g in lg.items():
    t = v5.get(lt)
    if not t or t["chr"].endswith(("CP", "MT")):  # organelle genes: v6 has no organelle sequences
        continue
    f = g["f"]
    trs = []
    for tf_, ta, kids in g["children"]:
        ex = sorted((int(k[0][3]), int(k[0][4])) for k in kids if k[0][2] == "exon")
        cd = sorted((int(k[0][3]), int(k[0][4])) for k in kids if k[0][2] == "CDS")
        trs.append((ta.get("ID", lt), ex or [(int(tf_[3]), int(tf_[4]))], cd))
        ttype[ta.get("ID", lt)] = tf_[2]  # v5 feature type (mRNA, ncRNA, tRNA, rRNA, pre_miRNA, miRNA)
    if t["biotype"] != "protein_coding":
        n_nc += 1
        genes.append(dict(src="v5 r1.9 (Liftoff)", chr=f[0], strand=f[6], start=int(f[3]), end=int(f[4]), tx=trs, ev={},
                          label=dict(corrected_description=t["corrected_description"], confidence="n/a (non-coding)",
                                     label_source="v5 label transferred (non-coding RNA)"), v5_gene=lt, eviann="", braker="",
                          gene_class="ncRNA", class_reason="v5 " + t["biotype"] + " gene lifted by Liftoff", support=[], model_note="",
                          ncrna_type=t["biotype"]))
        continue
    if lt in represented or not lift.get(lt, {}).get("cds"):
        continue
    # an EviAnn model covering part of this v5 gene: keep whichever covers its homolog better
    over = [x for x in v5_over.get(lt, []) if x in ev_gene and ev_gene[x]["gene_class"] not in ("readthrough", "partial_model")]
    if any(ev_gene[x]["ev"].get("tx_support") == "yes" and "RefSeq" in ev_gene[x]["support"] for x in over):
        continue  # a transcribed EviAnn model that NCBI also models is not superseded by a lifted v5 model
    if over:
        cov_v = hom_cov(t.get("best_swissprot", ""), t.get("best_arabidopsis", ""))
        cov_e = max(min(h["qcov"], h["scov"]) for x in over for h in [parse_hit(ev_gene[x]["ev"].get("sprot", "")) or dict(qcov=0, scov=0)])
        if not (cov_v >= 0.6 and cov_v >= cov_e + 0.1):
            continue
        for x in over:
            e = ev_gene[x]
            e["gene_class"] = "partial_model"
            e["class_reason"] = f"superseded by the lifted v5 model {lt} (covers {cov_v:.0%} of its homolog vs {cov_e:.0%})"
    n_rescue += 1
    lab = v5_label(lt, "v5 label transferred (v5 model lifted; no EviAnn model)")
    li = lift[lt]
    pseudo = dict(gene_id=lt, relation="v5 only", tx_support="no", pfam="", te_domain="no", chr=f[0], rep_cds=li["cds"],
                  v5_genes=lt, rep_aa=t["protein_length"], evidence_key=lt, v5_best="", **v5_hits.get(lt, {}))
    pseudo["pfam"] = ",".join(re.findall(r"([A-Za-z0-9_-]+)\(\d+-\d+\)", t.get("pfam_architecture", "")))
    if set(pseudo["pfam"].split(",")) & TE_PFAM:
        pseudo["te_domain"] = "yes"
    cls, why, sup = classify(pseudo, lab, "v5disable")
    note = "v5 model lifted by Liftoff (no EviAnn model at this locus)"
    if li.get("valid_orf") == "False":
        note += "; lifted CDS is not a valid ORF on v6"
        if cls in ("protein_coding", "transposable_element"):
            cls, why = "pseudogene", "the lifted v5 CDS has a frameshift or in-frame stop codon on v6 (Liftoff valid_ORF=False)"
    genes.append(dict(src="v5 r1.9 (Liftoff)", chr=f[0], strand=f[6], start=int(f[3]), end=int(f[4]), tx=trs, ev=pseudo, label=lab,
                      v5_gene=lt, eviann="", braker="", gene_class=cls, class_reason=why, support=sup, model_note=note))
print(f"genes: {len(genes)}; rebuilt models {len(repaired)}; v5 coding genes rescued {n_rescue}; v5 ncRNA genes {n_nc}")

# ---------------------------------------------------------------- IDs in chromosome order
CHR_ORDER = {f"chr{i}": i for i in range(1, 9)}
genes.sort(key=lambda g: (CHR_ORDER.get(g["chr"], 99), g["start"], g["end"]))
count = collections.Counter()
for g in genes:
    count[g["chr"]] += 1
    g["id"] = f"MtA17v6_{g['chr'].capitalize()}g{count[g['chr']] * 10:06d}"

cols = ["gene_id", "corrected_description", "gene_class", "rna_type", "class_reason", "coding_evidence", "confidence", "dna_binding_tf", "tf_family",
        "dapseq_recommendation", "tf_dapseq_caveat", "label_source", "model_source", "model_note", "relation_to_v5", "v5_gene_ids",
        "v5_description", "v5_inrae_description", "eviann_gene_id", "braker_gene_ids", "transcript_evidence", "n_transcripts",
        "representative_transcript", "protein_length", "best_swissprot", "swissprot_tier", "best_arabidopsis", "ncbi_refseq", "panther",
        "interpro_family", "pfam_architecture", "miniprot_disablement_test", "gene_model_flag", "curated_name", "curated_pubmed",
        "literature_epmc_mt4", "mt4_gene_ids", "evidence_basis", "review_status", "review_rationale", "chr", "start", "end", "strand"]
rows = []
for g in genes:
    lab = g["label"] or dict(corrected_description="Uncharacterized protein", confidence="No evidence", label_source="none")
    r = g["ev"]
    cls = g["gene_class"]
    parts = [v5.get(x, {}).get("corrected_description", x) for x in r.get("v5_genes", "").split(";")[:3] if x] if r else []
    desc = describe(cls, lab["corrected_description"], r.get("rep_aa", "") if r else "", parts)
    m = mp["disable"].get(r.get("gene_id", ""))
    mtest = ""
    if m and m.get("identity"):
        mtest = (f"{m['template_source']}:{m['template'].split('|')[-1]} cov {float(m['template_cov']):.0%} id {float(m['identity']):.0%} "
                 f"frameshifts {m['frameshifts']} stops {m['stops']} over {float(m['rep_cds_overlap'] or 0):.0%} of CDS")
    v5ids = [x for x in r.get("v5_genes", "").split(";") if x] if r else []
    if g.get("v5_gene"):
        v5ids = [g["v5_gene"]]
    rel = r.get("relation", "") if r else ""
    if g["src"].startswith("v5"):
        rel = "v5 model (lifted)"
    rows.append(dict(
        gene_id=g["id"], corrected_description=desc, gene_class=cls, rna_type=g.get("ncrna_type", "lncRNA" if cls == "lncRNA" else ""),
        class_reason=g["class_reason"],
        coding_evidence=",".join(g["support"]), confidence=lab.get("confidence", ""), dna_binding_tf=lab.get("dna_binding_tf", "") if cls == "protein_coding" else ("no" if lab.get("dna_binding_tf") else ""),
        tf_family=lab.get("tf_family", "") if cls == "protein_coding" else "", dapseq_recommendation=dapseq(cls, desc, lab.get("dna_binding_tf", ""), lab.get("tf_dapseq_caveat", ""),
                                     " ".join([lab.get("gene_model_flag", ""), lab.get("review_rationale", ""), lab["corrected_description"]]),
                                     False, lab.get("v5_inrae_description", "")),
        tf_dapseq_caveat=lab.get("tf_dapseq_caveat", "") if cls == "protein_coding" else "", label_source=lab.get("label_source", ""),
        model_source=g["src"], model_note=g["model_note"], relation_to_v5=rel, v5_gene_ids=";".join(v5ids),
        v5_description=" | ".join(v5.get(x, {}).get("corrected_description", "") for x in v5ids[:3]),
        v5_inrae_description=" | ".join(v5.get(x, {}).get("original_description", "") for x in v5ids[:3]),
        eviann_gene_id=g.get("eviann", ""), braker_gene_ids=g.get("braker", ""), transcript_evidence=r.get("evidence_types", "") if r else "",
        n_transcripts=len(g["tx"]), representative_transcript=f"{g['id']}.1", protein_length=r.get("rep_aa", "") if r else "",
        best_swissprot=lab.get("best_swissprot", ""), swissprot_tier=lab.get("swissprot_tier", ""), best_arabidopsis=lab.get("best_arabidopsis", ""),
        ncbi_refseq=lab.get("ncbi_refseq", ""), panther=lab.get("panther", ""), interpro_family=lab.get("interpro_family", ""),
        pfam_architecture=lab.get("pfam_architecture", ""), miniprot_disablement_test=mtest, gene_model_flag=lab.get("gene_model_flag", ""),
        curated_name=lab.get("curated_name", ""), curated_pubmed=lab.get("curated_pubmed", ""), literature_epmc_mt4=lab.get("literature_epmc_mt4", ""),
        mt4_gene_ids=lab.get("mt4_gene_ids", ""), evidence_basis=lab.get("evidence_basis", ""), review_status=lab.get("review_status", ""),
        review_rationale=lab.get("review_rationale", ""), chr=g["chr"], start=g["start"], end=g["end"], strand=g["strand"]))
    g["row"] = rows[-1]

with open(os.path.join(OUT, "v6_genes.tsv"), "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

# transcript structures for the GFF writer
with open(os.path.join(OUT, "v6_transcripts.tsv"), "w") as fo:
    fo.write("gene_id\ttranscript_id\tsource_transcript\tchr\tstrand\texons\tcds\ttype\n")
    for g in genes:
        for i, (t, ex, cd) in enumerate(g["tx"], 1):
            ex = ex or cd
            fo.write(f"{g['id']}\t{g['id']}.{i}\t{t}\t{g['chr']}\t{g['strand']}\t" + ",".join(f"{a}-{b}" for a, b in sorted(ex))
                     + "\t" + ",".join(f"{a}-{b}" for a, b in sorted(cd)) + f"\t{ttype.get(t, '')}\n")
c = collections.Counter(r["gene_class"] for r in rows)
for k, v in c.most_common():
    print(f"{v:7d}  {k}")
