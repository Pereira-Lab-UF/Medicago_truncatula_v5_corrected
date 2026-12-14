#!/usr/bin/env python3
"""Evidence cards for the expert review of the A17 T2T v6.0 gene set.

Two review sets:
  tf     every protein-coding gene whose description was recomputed (not transferred from v5) and
         that is a DNA-binding TF call, has a TF-like name, or overlaps a v5 TF; plus every rebuilt
         or split-fixed model overlapping a v5 TF. Reviewers check the description and TF call.
  qa     stratified random sample by gene_class (and, for protein_coding, by relation to v5).
         Reviewers check the class (is this a real protein-coding gene, a pseudogene, ...?) and
         the description.
  tfx    TF-relevant genes with a transferred label (DNA-binding TF, TF-like name or v5 TF) that the
         v6 classification moved out of protein_coding (pseudogene, transposon, fragment...): these
         decide DAP-seq exclusions.

  val    validation of rule changes made after the QA review: a fresh random sample of genes whose class
         changed between an earlier gene table (<old_table>) and this one, stratified by type of change
         and excluding genes already reviewed; written with val_sample.tsv (gene_id, change).

Usage: T8_review_cards.py <v6_genes.tsv> <gene_evidence.tsv> <v6 work dir> <v5 final table> <out_dir> [batch] [sets] [old_table]
(sets: comma-separated subset of tf,qa,tfx,val to write; default tf,qa,tfx. A set written as name=path writes cards
for the gene IDs listed in path, e.g. tfx2=ids.txt)
"""
import collections
import csv
import glob
import gzip
import os
import random
import re
import sys

GENES, GE, W6, TABLE, OUT = sys.argv[1:6]
BATCH = int(sys.argv[6]) if len(sys.argv) > 6 else 40
SETS = sys.argv[7].split(",") if len(sys.argv) > 7 else ["tf", "qa", "tfx"]
OLD = sys.argv[8] if len(sys.argv) > 8 else None
csv.field_size_limit(10 ** 9)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from tf_vocab import is_tf_name  # noqa: E402


def rtsv(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


rows = list(rtsv(GENES))
ge = {r["gene_id"]: r for r in rtsv(GE)}
v5 = {r["gene_id"]: r for r in rtsv(TABLE)}
sp_hits = collections.defaultdict(list)
for wd in (W6, os.path.join(W6, "..", "..", "work")):
    p = os.path.join(wd, "hits_sprot.tsv")
    if os.path.exists(p):
        for line in open(p):
            f = line.rstrip("\n").split("\t")
            if len(sp_hits[f[0]]) < 4:
                q = (int(f[7]) - int(f[6]) + 1) / int(f[12])
                s = (int(f[9]) - int(f[8]) + 1) / int(f[13])
                sp_hits[f[0]].append(f"{f[14].split(' OS=')[0][:80]} [{f[14].split('OS=')[-1].split(' OX=')[0][:30]}] {float(f[2]):.0f}%id q{q:.0%}/s{s:.0%}")
pfam = collections.defaultdict(list)
for wd in (W6, os.path.join(W6, "..", "..", "work")):
    p = os.path.join(wd, "pfam_domains.tsv")
    if os.path.exists(p):
        for r in rtsv(p):
            pfam[r["gene_id"]].append(f"{r['pfam_name']}({r['env_from']}-{r['env_to']},{float(r['dom_score']):.0f})")


ev_by_eviann = collections.defaultdict(list)
for x in ge.values():
    ev_by_eviann[x["eviann_gene_id"]].append(x)


def find_ev(r):
    cands = ev_by_eviann.get(r["eviann_gene_id"], [])
    for x in cands:
        if x["chr"] == r["chr"] and int(x["start"]) <= int(r["end"]) and int(x["end"]) >= int(r["start"]) and x["strand"] == r["strand"]:
            return x
    return {}


def make_card(r):
    e = find_ev(r)
    key = e.get("evidence_key", "") or (r["v5_gene_ids"].split(";")[0] if r["model_source"].startswith("v5") else "")
    if r["model_source"].startswith("miniprot"):
        key = "rp_" + r["model_source"].split("RefSeq ")[1].rstrip(")")
        e = {}
    L = [f"### {r['gene_id']} ({r['chr']}:{r['start']}-{r['end']} {r['strand']}; {r['n_transcripts']} transcript(s); protein {r['protein_length'] or '?'} aa)",
         f"Pipeline: {r['corrected_description']} | class {r['gene_class']} | confidence {r['confidence']} | label source: {r['label_source']}",
         f"Class reason: {r['class_reason'] or '-'} | coding evidence: {r['coding_evidence'] or 'none'}",
         f"Pipeline TF call: {'DNA-binding TF, family ' + r['tf_family'] if r['dna_binding_tf'] == 'yes' else 'not a DNA-binding TF'}"
         + (f" | DAP-seq: {r['dapseq_recommendation']}" if r["dapseq_recommendation"] else ""),
         f"Model: {r['model_source']}; relation to v5: {r['relation_to_v5'] or '-'}" + (f"; {r['model_note']}" if r["model_note"] else ""),
         f"EviAnn evidence: {r['transcript_evidence'] or '-'}; evidence protein used by EviAnn: {e.get('evidence_protein', '-')}"]
    for g in r["v5_gene_ids"].split(";")[:3]:
        if g and g in v5:
            t = v5[g]
            L.append(f"v5 {g}: {t['corrected_description']} [{t['confidence']}; TF={t['dna_binding_tf']}{' ' + t['tf_family'] if t['tf_family'] else ''}]"
                     f" (published: {t['original_description']})" + (f" flag: {t['gene_model_flag'][:150]}" if t["gene_model_flag"] else ""))
    hs = sp_hits.get(key, [])
    L.append("Swiss-Prot: " + (" ; ".join(hs) if hs else "none"))
    for k, lab in (("best_arabidopsis", "Arabidopsis"), ("ncbi_refseq", "RefSeq"), ("panther", "PANTHER"), ("interpro_family", "InterPro family")):
        if r.get(k):
            L.append(f"{lab}: {r[k]}")
    L.append("Pfam: " + (" ".join(pfam.get(key, [])) or "none"))
    if r["miniprot_disablement_test"]:
        L.append(f"miniprot (best homolog aligned to the locus): {r['miniprot_disablement_test']}")
    if r["gene_model_flag"]:
        L.append(f"Gene-model flag: {r['gene_model_flag']}")
    return "\n".join(L)


random.seed(11)
tf_set, qa_set = [], []
for r in rows:
    if r["gene_class"] in ("lncRNA", "ncRNA"):
        continue
    transferred = r["label_source"].startswith("v5 label transferred (identical") or r["label_source"].startswith("v5 label transferred (v5 model")
    v5tf = any(v5.get(g, {}).get("dna_binding_tf") == "yes" for g in r["v5_gene_ids"].split(";") if g)
    if not transferred and (r["dna_binding_tf"] == "yes" or is_tf_name(r["corrected_description"]) or v5tf):
        tf_set.append(r)
strata = collections.defaultdict(list)
for r in rows:
    if r["gene_class"] in ("lncRNA", "ncRNA"):
        continue
    k = r["gene_class"] if r["gene_class"] != "protein_coding" else f"protein_coding/{r['relation_to_v5'] or 'other'}"
    strata[k].append(r)
QUOTA = {"pseudogene": 40, "gene_fragment": 40, "unsupported_orf": 50, "lncRNA_candidate": 40, "transposable_element": 30,
         "readthrough": 30, "partial_model": 15}
for k, lst in sorted(strata.items()):
    n = QUOTA.get(k, 30 if not k.endswith("/same") else 40)
    qa_set.extend(random.sample(lst, min(n, len(lst))))
tf_ids = {r["gene_id"] for r in tf_set}
qa_set = [r for r in qa_set if r["gene_id"] not in tf_ids]
qa_ids = {r["gene_id"] for r in qa_set}
tfx_set = []
for r in rows:
    if r["gene_class"] in ("protein_coding", "lncRNA", "ncRNA") or r["gene_id"] in tf_ids or r["gene_id"] in qa_ids:
        continue
    v5tf = any(v5.get(g, {}).get("dna_binding_tf") == "yes" for g in r["v5_gene_ids"].split(";") if g)
    if v5tf or r["dapseq_recommendation"].startswith("exclude: ") and r["dapseq_recommendation"] != "exclude: not a sequence-specific DNA-binding TF":
        tfx_set.append(r)

val_set, val_change = [], {}
if "val" in SETS:
    def stable(r):
        return (r["model_source"], r["eviann_gene_id"] or r["v5_gene_ids"], r["chr"], r["start"], r["end"], r["strand"])
    prev = {stable(r): r for r in rtsv(OLD)}
    reviewed = set()
    for f in glob.glob(os.path.join(OUT, "*_cards_genes.tsv")) + glob.glob(os.path.join(OUT, "cards_genes.tsv")):
        ids = {g for c in glob.glob(os.path.join(OUT, "*_cards", "*.md")) for g in re.findall(r"(?m)^### (\S+)", open(c).read())}
        reviewed |= {stable(r) for r in rtsv(f) if r["gene_id"] in ids}
    QUOTA_V = {"protein_coding->gene_fragment": 40, "protein_coding->transposable_element": 25, "protein_coding->pseudogene": 25,
               "protein_coding->unsupported_orf": 25, "non-coding->protein_coding": 30}
    by = collections.defaultdict(list)
    for r in rows:
        o = prev.get(stable(r))
        if not o or o["gene_class"] == r["gene_class"] or stable(r) in reviewed:
            continue
        k = f"{o['gene_class']}->{r['gene_class']}" if o["gene_class"] == "protein_coding" else (
            "non-coding->protein_coding" if r["gene_class"] == "protein_coding" else "")
        if k in QUOTA_V:
            by[k].append(r)
    random.seed(23)
    for k, lst in sorted(by.items()):
        for r in random.sample(lst, min(QUOTA_V[k], len(lst))):
            val_set.append(r)
            val_change[r["gene_id"]] = k
    random.shuffle(val_set)
    with open(os.path.join(OUT, "val_sample.tsv"), "w") as fo:
        fo.write("gene_id\tchange\n")
        for r in val_set:
            fo.write(f"{r['gene_id']}\t{val_change[r['gene_id']]}\n")
    with open(os.path.join(OUT, "val_frame.tsv"), "w") as fo:
        fo.write("change\tn\n")
        for k, lst in sorted(by.items()):
            fo.write(f"{k}\t{len(lst)}\n")

extra = []
for spec in SETS:
    if "=" in spec:
        name, path = spec.split("=", 1)
        want = [x.strip() for x in open(path) if x.strip()]
        byid = {r["gene_id"]: r for r in rows}
        extra.append((name, [byid[g] for g in want if g in byid]))

for name, lst in [("tf", tf_set), ("qa", qa_set), ("tfx", tfx_set), ("val", val_set)] + extra:
    if "=" in name:
        continue
    if name not in SETS and name not in {n for n, _ in extra}:
        continue
    d = os.path.join(OUT, f"{name}_cards")
    os.makedirs(d, exist_ok=True)
    for i in range(0, len(lst), BATCH):
        with open(os.path.join(d, f"batch_{i // BATCH + 1:03d}.md"), "w") as fo:
            fo.write("\n\n".join(make_card(r) for r in lst[i:i + BATCH]) + "\n")
    print(f"{name}: {len(lst)} cards in {(len(lst) + BATCH - 1) // BATCH} batches -> {d}")
if "qa" not in SETS:
    sys.exit(0)
with open(os.path.join(OUT, "qa_frame.tsv"), "w") as fo:
    fo.write("stratum\tn\n")
    for k, lst in sorted(strata.items()):
        fo.write(f"{k}\t{len(lst)}\n")
with open(os.path.join(OUT, "qa_sample.tsv"), "w") as fo:
    fo.write("gene_id\tstratum\n")
    for r in qa_set:
        k = r["gene_class"] if r["gene_class"] != "protein_coding" else f"protein_coding/{r['relation_to_v5'] or 'other'}"
        fo.write(f"{r['gene_id']}\t{k}\n")
