#!/usr/bin/env python3
"""Merge the three-step review of the A17 T2T v6.0 gene set (reviewer -> skeptic -> judge) and apply
it to the gene table.

For each review set (tf, qa, tfx) and batch, <review_dir>/<set>_decisions/<batch>.tsv holds reviewer A,
<set>_skeptic/<batch>.tsv the skeptic's verdicts (uphold/overturn) on the rows it checked and
<set>_judge/<batch>.tsv the judge's rulings on overturned rows. The final decision is A's unless the
skeptic overturned it, in which case the judge's ruling applies (reviewer A kept if no ruling).

Writes the reviewed table, <review_dir>/final_decisions.tsv (audit trail) and prints a summary.

Usage: T10_apply_review.py <v6_genes.tsv> <review_dir> <out.tsv>
If <review_dir>/cards_genes.tsv exists (the gene table the cards were written from), card gene IDs are
translated to the current IDs through a stable key (model source, source gene, coordinates), so
that renumbering after the cards were written does not misapply decisions.
"""
import collections
import csv
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t2t_common import CLASSES, PREFIX, dapseq, describe  # noqa: E402

GENES, RD, OUT = sys.argv[1:4]
csv.field_size_limit(10 ** 9)
FAMILIES = set("""AP2 ERF RAV ARF B3 BBR-BPC BES1 bHLH bZIP CO-like DBB Dof GATA LSD YABBY C2H2 C3H CAMTA CPP E2F/DP
EIL FAR1 ARR-B G2-like GeBP GRAS GRF HD-ZIP TALE WOX HB-PHD HB-other HRT-like HSF LBD LFY M-type_MADS MIKC_MADS MYB
MYB_related NAC NF-X1 NF-YA NF-YB NF-YC Nin-like NZZ/SPL S1Fa-like SAP SBP SRS STAT TCP Trihelix VOZ Whirly WRKY
ZF-HD""".split())
FAM_CI = {f.lower(): f for f in FAMILIES}


def read_tsv(path):
    rows = {}
    if not os.path.exists(path):
        return rows
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f and f[0].startswith("MtA17v6_"):
                rows[f[0]] = dict(zip(header, f + [""] * (len(header) - len(f))))
    return rows


final, audit = {}, []
SETS = [x for x in ("tf", "qa", "tfx", "val")] + sorted(os.path.basename(p)[:-6] for p in glob.glob(os.path.join(RD, "*_cards"))
                                                     if os.path.basename(p)[:-6] not in ("tf", "qa", "tfx", "val"))
for rset in SETS:
    for card in sorted(glob.glob(os.path.join(RD, f"{rset}_cards", "batch_*.md"))):
        b = os.path.basename(card)[:-3]
        ids = re.findall(r"(?m)^### (\S+)", open(card).read())
        a = read_tsv(os.path.join(RD, f"{rset}_decisions", b + ".tsv"))
        s = read_tsv(os.path.join(RD, f"{rset}_skeptic", b + ".tsv"))
        j = read_tsv(os.path.join(RD, f"{rset}_judge", b + ".tsv"))
        for g in ids:
            d = dict(a.get(g, {}))
            if not d:
                audit.append(dict(gene_id=g, review_set=rset, batch=b, verification="not reviewed"))
                continue
            sk, ju = s.get(g), j.get(g)
            if not sk:
                v = "single review" if d.get("decision", "").lower() == "accept" else "single review (not re-checked)"
            elif sk.get("verdict", "").lower() == "uphold":
                v = "verified: upheld by independent skeptic"
            elif ju:
                w = ju.get("winner", "").lower()
                for k in ("gene_class", "final_description", "dna_binding_tf", "tf_family"):
                    if ju.get(k, "") != "":
                        d[k] = ju[k]
                d["rationale"] = ju.get("rationale", d.get("rationale", ""))
                d["decision"] = "revise" if w != "a" else d.get("decision", "")
                v = f"contested: resolved by judge ({'reviewer A' if w == 'a' else 'skeptic' if w in ('b', 'skeptic') else 'new call'})"
            else:
                v = "contested: unresolved (reviewer A kept)"
            d.update(review_set=rset, batch=b, verification=v, skeptic_verdict=(sk or {}).get("verdict", ""),
                     skeptic_argument=(sk or {}).get("argument", ""), judge_winner=(ju or {}).get("winner", ""))
            final[(rset, g)] = d
            audit.append(d)

rows = list(csv.DictReader(open(GENES), delimiter="\t"))


def stable(r):
    return (r["model_source"], r["eviann_gene_id"] or r["v5_gene_ids"], r["chr"], r["start"], r["end"], r["strand"])


now = {stable(r): r["gene_id"] for r in rows}
snap = {}  # review set -> {card gene ID -> current gene ID}
for rset in SETS:
    cg = os.path.join(RD, f"{rset}_cards_genes.tsv")
    cg = cg if os.path.exists(cg) else os.path.join(RD, "cards_genes.tsv")
    snap[rset] = ({r["gene_id"]: now.get(stable(r)) for r in csv.DictReader(open(cg), delimiter="\t")} if os.path.exists(cg)
                  else {r["gene_id"]: r["gene_id"] for r in rows})
lost, moved = [], {}
for (rset, g), d in final.items():
    new_id = snap[rset].get(g)
    if new_id:
        moved[new_id] = d  # later review sets (val) take precedence
    else:
        lost.append(g)
for d in audit:
    rset = d.get("review_set")
    new_id = snap[rset].get(d["gene_id"]) if rset else None
    d["card_gene_id"] = d["gene_id"]
    d["gene_id"] = new_id or ""
final = moved
print(f"card IDs translated to current IDs; {len(lost)} reviewed genes no longer in the gene set")
old2new = snap["qa"]
qs = os.path.join(RD, "qa_sample.tsv")
if os.path.exists(qs):
    with open(os.path.join(RD, "qa_sample_current.tsv"), "w") as fo:
        fo.write("gene_id\tstratum\n")
        for r in csv.DictReader(open(qs), delimiter="\t"):
            if old2new.get(r["gene_id"]):
                fo.write(f"{old2new[r['gene_id']]}\t{r['stratum']}\n")
cols = list(rows[0].keys())
for c in ("review_verification", "pipeline_gene_class", "pipeline_description"):
    if c not in cols:
        cols.append(c)
n_changed = collections.Counter()
for r in rows:
    r.setdefault("review_verification", "")
    r["pipeline_gene_class"], r["pipeline_description"] = r["gene_class"], r["corrected_description"]
    d = final.get(r["gene_id"])
    if not d:
        continue
    cls = d.get("gene_class", "").strip() or r["gene_class"]
    if cls not in CLASSES:
        cls = r["gene_class"]
    tf = d.get("dna_binding_tf", "").strip().lower() or r["dna_binding_tf"]
    fam = d.get("tf_family", "").strip()
    fam = FAM_CI.get(fam.lower(), fam) if tf == "yes" else ""
    if tf == "yes" and fam not in FAMILIES:
        fam = r["tf_family"] if r["tf_family"] in FAMILIES else fam
    base = d.get("final_description", "").strip() or PREFIX.sub("", r["corrected_description"])
    if cls != r["gene_class"]:
        n_changed["class"] += 1
    new_desc = describe(cls, base, r["protein_length"], r["corrected_description"].split(": ", 1)[-1].split(" + ") if cls == "readthrough" else None)
    if new_desc != r["corrected_description"]:
        n_changed["description"] += 1
    if tf != r["dna_binding_tf"]:
        n_changed["tf"] += 1
    r.update(gene_class=cls, corrected_description=new_desc, dna_binding_tf=tf if cls == "protein_coding" else "no",
             tf_family=fam if cls == "protein_coding" else "",
             review_status=("expert-reviewed (v6): " + ("pipeline call accepted" if d.get("decision", "").lower() == "accept" else
                                                         "uncertain" if d.get("decision", "").lower() == "uncertain" else "revised")),
             review_rationale=d.get("rationale", ""), review_verification=d["verification"])
    r["dapseq_recommendation"] = dapseq(cls, new_desc, r["dna_binding_tf"], r["tf_dapseq_caveat"] if cls == "protein_coding" else "",
                                        " ".join([r["gene_model_flag"], r["review_rationale"], new_desc]),
                                        False, r["v5_inrae_description"])
with open(OUT, "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
acols = ["gene_id", "card_gene_id", "review_set", "batch", "decision", "gene_class", "final_description", "dna_binding_tf", "tf_family", "rationale",
         "verification", "skeptic_verdict", "skeptic_argument", "judge_winner"]
with open(os.path.join(RD, "final_decisions.tsv"), "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=acols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    w.writerows(audit)
print(f"{len(final)} reviewed genes; changed: {dict(n_changed)}")
print(collections.Counter(d["verification"] for d in final.values()).most_common())
