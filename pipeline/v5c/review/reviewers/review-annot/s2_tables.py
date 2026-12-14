#!/usr/bin/env python3
"""genes.tsv / id_map.tsv vs the GFF3 and the r1.9 annotation"""
import sys, collections, gzip
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from rv_lib import attrs, gff, tsv, fasta
D = sys.argv[1]
REPO = "/home/user/Medicago_truncatula_v5_fix_gene_description"
A = D + "/v5c2/assembly/"
genes = {r["gene_id"]: r for r in tsv(A + "genes.tsv")}
print("genes.tsv rows", len(genes))
gg, gt = {}, collections.defaultdict(list)
for n, f, line in gff(A + "MtrunA17r5.0c2.gff3"):
    if f[2] in ("gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"):
        a = attrs(f[8]); gg[a["ID"]] = (f, a)
    elif f[2] in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript"):
        a = attrs(f[8]); gt[a["Parent"]].append(a["ID"])
print("gff genes", len(gg), "same set:", set(gg) == set(genes))
prot = {}
for k, v in fasta(sys.argv[2]).items():
    prot[k] = v
bad = collections.Counter(); ex = collections.defaultdict(list)
for gid, r in genes.items():
    f, a = gg[gid]
    chk = [("chr", f[0]), ("start", f[3]), ("end", f[4]), ("strand", f[6]), ("gene_class", a.get("gene_class", "")), ("gene_source", a.get("gene_source", "")),
           ("r19_biotype", a.get("r19_biotype", "")), ("description", a.get("description", "")), ("curated_name", a.get("curated_name", "")),
           ("merged_from", a.get("merged_from", "")), ("dna_binding_tf", a.get("dna_binding_tf", "")), ("tf_family", a.get("tf_family", "")),
           ("gene_model_flag", a.get("gene_model_flag", "")), ("v6_gene_ids", a.get("v6_gene_ids", "")), ("gene_name", a.get("Name", "")),
           ("confidence", a.get("confidence", "")), ("merge_support", a.get("merge_support", "")), ("mt4_gene_ids", a.get("mt4_gene_ids", ""))]
    for k, v in chk:
        tv = r[k]
        if k == "change": continue
        if tv != v:
            bad[k] += 1
            if len(ex[k]) < 3: ex[k].append((gid, tv[:80], v[:80]))
    ch = a.get("change", "") or "unchanged"
    if ch != r["change"]:
        bad["change"] += 1
    if int(r["n_transcripts"]) != len(gt[gid]): bad["n_transcripts"] += 1
    rep = r["representative_transcript"]
    if rep != gt[gid][0]: bad["representative not first transcript"] += 1
    pl = int(r["protein_length"])
    p = prot.get(rep)
    if r["gene_class"] in ("pseudogene", "lncRNA", "ncRNA"):
        if pl: bad["protein_length>0 for non-coding class"] += 1
    else:
        if p is None:
            bad["no protein for rep transcript"] += 1
            if len(ex["noprot"]) < 5: ex["noprot"].append((gid, r["gene_class"], pl))
        elif len(p) != pl:
            bad["protein_length mismatch"] += 1
            if len(ex["plen"]) < 5: ex["plen"].append((gid, pl, len(p)))
print("mismatches genes.tsv vs GFF:", dict(bad)); print({k: v for k, v in ex.items()})
# id_map
r19 = {}
for n, f, line in gff(REPO + "/results/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz"):
    if f[2] == "gene":
        a = attrs(f[8]); r19[a.get("locus_tag", a["ID"])] = (f[0], int(f[3]), int(f[4]), f[6], a)
print("r1.9 genes", len(r19))
idm = collections.defaultdict(list)
for r in tsv(A + "id_map.tsv"):
    idm[r["r19_gene_id"]].append(r)
print("id_map rows", sum(len(v) for v in idm.values()), "distinct", len(idm), "missing r1.9:", len(set(r19) - set(idm)), "extra:", len(set(idm) - set(r19)),
      "dups:", sum(len(v) > 1 for v in idm.values()))
masked = {l.split("\t")[0] for l in open(D + "/v5c2/masked_regions.bed")}
c = collections.Counter(); exs = collections.defaultdict(list)
merged_from = {}
for gid, r in genes.items():
    if r["merged_from"]:
        for p in r["merged_from"].split(";"):
            if p in merged_from: c["piece in two merges"] += 1
            merged_from[p] = gid
for g5, rows in idm.items():
    r = rows[0]; tgt, fate = r["v5c_gene_id"], r["fate"]
    onmask = r19[g5][0] in masked
    if tgt == g5:
        if g5 not in genes: c["ERR kept but not in genes.tsv"] += 1; continue
        if onmask: c["ERR kept but on masked contig"] += 1
        if fate != genes[g5]["change"]: c["ERR fate != genes.tsv change"] += 1; exs["fate"].append((g5, fate, genes[g5]["change"]))
        if g5 in merged_from and merged_from[g5] != g5: c["ERR kept but listed as a piece of another gene"] += 1
        c["kept"] += 1
    elif tgt:
        if not fate.startswith("merged into " + tgt): c["ERR target without merged fate"] += 1
        if tgt not in genes: c["ERR merge target missing"] += 1
        elif g5 not in genes[tgt]["merged_from"].split(";"): c["ERR not in merged_from of target"] += 1; exs["nm"].append((g5, tgt))
        if g5 in genes: c["ERR merged-away ID still a gene"] += 1
        c["merged away"] += 1
    else:
        if g5 in genes: c["ERR removed but present"] += 1
        if not onmask: c["ERR removed but not on a masked contig"] += 1; exs["rm"].append((g5, fate))
        if not fate.startswith("removed: on a masked"): c["ERR removed fate text"] += 1
        c["removed"] += 1
for p, tgt in merged_from.items():
    rows = idm.get(p)
    if not rows: c["ERR merged_from piece not an r1.9 gene"] += 1; continue
    if rows[0]["v5c_gene_id"] != tgt: c["ERR piece's id_map target differs"] += 1; exs["pt"].append((p, tgt, rows[0]["v5c_gene_id"]))
# masked-contig genes all removed?
for g5, v in r19.items():
    if v[0] in masked and idm[g5][0]["v5c_gene_id"]: c["ERR masked-contig gene not removed"] += 1
# non-new genes not in r1.9
for gid, r in genes.items():
    if r["gene_source"] != "new_from_v6" and gid not in r19: c["ERR non-new gene not in r1.9"] += 1
    if r["gene_source"] == "new_from_v6" and gid in r19: c["ERR new gene ID collides with r1.9"] += 1
    if r["gene_source"] != "new_from_v6" and gid in r19 and (r19[gid][0] != r["chr"] or r19[gid][3] != r["strand"]): c["ERR seq/strand changed vs r1.9"] += 1; exs["ss"].append(gid)
print(dict(c)); print(dict(exs))
