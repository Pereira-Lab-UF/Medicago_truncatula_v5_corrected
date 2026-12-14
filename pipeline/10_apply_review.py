#!/usr/bin/env python3
"""Apply expert-review decisions (review/decisions/*.tsv) to the integrated table.

Reviewed genes take the reviewer's description and TF call; the verdict is recomputed from the
reviewer's judgement of the published description (published_ok) and the TF call.

Usage: 10_apply_review.py <integrated.tsv> <decisions_dir[,decisions_dir...]> <work_dir> <out.tsv>
Decision directories hold the finalized per-batch files written by `review_tools.py finalize`
(reviewer A decision, overridden by the judge where the skeptic overturned it, plus a
`verification` column). Later directories take precedence for genes present in several.
"""
import csv
import glob
import os
import re
import sys

TABLE, DEC_DIR, WORK, OUT = sys.argv[1:5]
csv.field_size_limit(10 ** 9)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from text_utils import polish  # noqa: E402
from tf_vocab import LABEL2FAM, is_tf_name  # noqa: E402

FAMILIES = set("""AP2 ERF RAV ARF B3 BBR-BPC BES1 bHLH bZIP CO-like DBB Dof GATA LSD YABBY C2H2 C3H CAMTA CPP E2F/DP
EIL FAR1 ARR-B G2-like GeBP GRAS GRF HD-ZIP TALE WOX HB-PHD HB-other HRT-like HSF LBD LFY M-type_MADS MIKC_MADS MYB
MYB_related NAC NF-X1 NF-YA NF-YB NF-YC Nin-like NZZ/SPL S1Fa-like SAP SBP SRS STAT TCP Trihelix VOZ Whirly WRKY
ZF-HD""".split())
FAM_CI = {f.lower(): f for f in FAMILIES}

# family -> DAP-seq caveat, as written by 06_tf_classify.py
caveat = {}
with open(os.path.join(WORK, "tf_calls.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["tf_family"] and r["tf_dapseq_caveat"]:
            caveat[r["tf_family"]] = r["tf_dapseq_caveat"]

# gene-model problem vocabulary ("truncated" must not match "M. truncatula")
MODEL_WORDS = r"\btruncated\b|\bincomplete\b|\bpartial\b|\bsplit\b|\bfragment(ary|s)?\b|\bchimer\w*|\bfused\b|\bfusion\b|\bmerged\b"
MODEL_WORDS_CLAUSE = r"[^.;]*(" + MODEL_WORDS + r")[^.;]*"

dec = {}
for path in [p for ddir in DEC_DIR.split(",") for p in sorted(glob.glob(os.path.join(ddir, "*.tsv")))]:
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6 or not f[0].startswith("MtrunA17"):
                continue
            d = dict(zip(header, f))
            dec[f[0]] = d
print("review decisions:", len(dec))

with open(TABLE) as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    cols = rd.fieldnames
    rows = list(rd)

extra = ["review_status", "review_rationale", "published_description_ok", "review_verification"]
out_cols = cols[:4] + extra[:1] + cols[4:] + extra[1:]
n_changed = 0
for r in rows:
    r.setdefault("review_rationale", "")
    r.setdefault("published_description_ok", "")
    r.setdefault("review_verification", "")
    if r["biotype"] != "protein_coding":
        r["review_status"] = "not reviewed (non-coding)"
        continue
    d = dec.get(r["gene_id"])
    triple = (r["dna_binding_tf"] == "yes" and r["verdict"] == "Consistent" and r["confidence"] == "High"
              and r["tf_family"] in r["planttfdb_mt4_family"].split("|"))
    if not d:
        r["review_status"] = ("auto-confirmed (published TF label, PlantTFDB family and evidence agree)" if triple
                              else "automatic (not flagged for review)")
        continue
    decision = d.get("decision", "").strip().lower()
    r["review_status"] = {"accept": "expert-reviewed: pipeline call accepted", "revise": "expert-reviewed: revised",
                          "uncertain": "expert-reviewed: uncertain"}.get(decision, "expert-reviewed")
    r["review_rationale"] = d.get("rationale", "").strip()
    r["review_verification"] = d.get("verification", "").strip()
    pub_ok = d.get("published_ok", "").strip().lower()
    r["published_description_ok"] = pub_ok
    new_desc = polish(d.get("final_description", "").strip()) if d.get("final_description", "").strip() else r["corrected_description"]
    if new_desc != r["corrected_description"]:
        n_changed += 1
        r["evidence_basis"] = r["evidence_basis"] + "; description revised on expert review"
    r["corrected_description"] = new_desc
    tf_yes = d.get("dna_binding_tf", "").strip().lower() == "yes"
    fam = FAM_CI.get(d.get("tf_family", "").strip().lower(), "") if tf_yes else ""
    if tf_yes and not fam:
        fam = r["tf_family"] or d.get("tf_family", "").strip()
    if (r["dna_binding_tf"] == "yes") != tf_yes or (tf_yes and fam != r["tf_family"]):
        r["tf_rule_notes"] = (r["tf_rule_notes"] + " | " if r["tf_rule_notes"] else "") + \
            f"TF call changed on expert review (rules: {r['tf_family'] or 'no TF'} -> review: {fam or 'no TF'})"
    r["dna_binding_tf"] = "yes" if tf_yes else "no"
    r["tf_family"] = fam
    r["tf_dapseq_caveat"] = caveat.get(fam, "") if tf_yes else ""
    m = re.search(MODEL_WORDS_CLAUSE, r["review_rationale"], re.I)
    if m:
        r["gene_model_flag"] = ("reviewer: " + m.group(0).strip()) + ("; " + r["gene_model_flag"] if r.get("gene_model_flag") else "")
    if decision == "revise" and r["confidence"] == "High":
        r["confidence"] = "Medium"
    elif decision == "uncertain":
        r["confidence"] = "Low"

    # ---- recompute the verdict
    orig = r["original_description"]
    claims_tf = "transcription factor" in orig.lower()
    lab = r["original_tf_label"].split(" (")[0] if r["original_tf_label"] else ""
    old = r["verdict"]
    if claims_tf:
        if tf_yes:
            if lab in LABEL2FAM and fam not in LABEL2FAM[lab]:
                r["verdict"] = "Discrepant: TF family corrected"
                r["discrepancy_note"] = f"Published family '{lab}' vs reviewed family '{fam}'."
            else:
                r["verdict"] = "Consistent"
                r["discrepancy_note"] = ""
        elif re.search(MODEL_WORDS, r["review_rationale"] + " " + new_desc, re.I) and is_tf_name(new_desc):
            r["verdict"] = "Discrepant: TF homolog but DNA-binding domain not detected (possible incomplete gene model)"
            if not old.startswith("Discrepant: TF homolog"):
                r["discrepancy_note"] = "Reviewer: TF homolog with incomplete gene model lacking the DNA-binding domain. " + r["review_rationale"]
        else:
            r["verdict"] = "Discrepant: not a DNA-binding transcription factor"
            if not old.startswith("Discrepant: not a DNA-binding"):
                r["discrepancy_note"] = f"Published TF label '{lab or orig}' not supported on review; evidence indicates: {new_desc}."
            else:
                r["discrepancy_note"] = re.sub(r"Evidence indicates: .*$", f"Evidence indicates: {new_desc}.", r["discrepancy_note"])
    elif old in ("Function assigned (original uninformative)", "Uncharacterized in both"):
        if new_desc == "Uncharacterized protein":
            r["verdict"] = "Uncharacterized in both"
    elif pub_ok in ("yes", "partly", "no"):
        r["verdict"] = {"yes": "Consistent", "partly": "Partially consistent",
                        "no": "Discrepant: description not supported by evidence"}[pub_ok]
        if pub_ok == "yes":
            r["discrepancy_note"] = re.sub(r"^Published name shares no informative terms.*?evidence indicates: [^.]*\.\s*", "", r["discrepancy_note"])
        elif pub_ok == "no" and not r["discrepancy_note"]:
            r["discrepancy_note"] = f"Published name not supported on review; evidence indicates: {new_desc}."
        elif pub_ok == "partly" and not r["discrepancy_note"]:
            r["discrepancy_note"] = f"Published name is over-specific or imprecise; evidence indicates: {new_desc}."

# r1.6-only models (GenBank/Ensembl) were replaced or deleted in r1.9: say which r1.9 gene replaced them
r19 = {}
for r in rows:
    if r["release"].startswith("r1.9"):
        r19.setdefault((r["chr"], r["strand"]), []).append((int(r["start"]), int(r["end"]), r["gene_id"]))
for r in rows:
    if r["release"] == "r1.6_only":
        s, e = int(r["start"]), int(r["end"])
        by = [g for a, b, g in r19.get((r["chr"], r["strand"]), []) if a <= e and b >= s]
        note = ("r1.6 model replaced in r1.9 by " + ", ".join(by)) if by else "r1.6 model deleted in r1.9"
        r["gene_model_flag"] = note + ("; " + r["gene_model_flag"] if r["gene_model_flag"] else "")

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=out_cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
print("descriptions changed on review:", n_changed, "->", OUT)
