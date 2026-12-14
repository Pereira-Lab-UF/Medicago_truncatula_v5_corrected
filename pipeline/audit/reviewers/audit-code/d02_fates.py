"""Fate of the 191 disrupted / 3 invalid r1.9 CDS; v5c class of every r1.9 protein-coding gene (r1.9 genes as the unit)."""
import csv, collections, sys
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
chk = {r["gene_id"]: r for r in csv.DictReader(open(S + "/v5c/r19_cds_check.tsv"), delimiter="\t")}
idm = {r["r19_gene_id"]: r for r in csv.DictReader(open(B + "/tables/id_map_r1.9_to_v5c.tsv"), delimiter="\t")}
gt = {r["gene_id"]: r for r in csv.DictReader(open(S + "/v5c/assembly/genes.tsv"), delimiter="\t")}
def kind(g):
    f = idm[g]["fate"]
    if f.startswith("merged into"): return "merged into another gene"
    if f.startswith("removed"): return "removed (masked contig)"
    ch = gt[g]["change"]
    if "merged split gene" in ch or "rebuilt from RefSeq" in ch: return "kept ID of a merged/rebuilt gene"
    if "model replaced" in ch: return "model replaced by v6 (" + ch.split("(")[1].split(")")[0] + ")"
    if "ncRNA re-annotated" in ch: return "ncRNA re-annotated"
    return "kept r1.9 model, class " + gt[g]["gene_class"]
for st in ("disrupted", "invalid_both", "changed_ok"):
    c = collections.Counter(kind(g) for g, r in chk.items() if r["status"] == st)
    print(st, sum(c.values()), dict(c))
# v5c class of every r1.9 protein-coding gene (merged pieces counted through their target)
pc = [g for g, r in chk.items()]
c = collections.Counter()
for g in pc:
    f = idm[g]
    if f["fate"].startswith("removed"):
        c["removed (masked contig)"] += 1; continue
    tgt = f["v5c_gene_id"]
    k = gt[tgt]["gene_class"]
    if f["fate"].startswith("merged into") or ("merged split gene" in gt[tgt]["change"] or "rebuilt from RefSeq" in gt[tgt]["change"]):
        k += " (via merge/rebuild)"
    elif gt[tgt]["gene_source"] == "r1.9_v6model":
        k += " (v6 model adopted)"
    c[k] += 1
print("r1.9 protein-coding genes (unit = r1.9 gene):", len(pc))
for k, v in sorted(c.items(), key=lambda x: -x[1]): print(f"  {v:6d}  {k}")
# what the report's class table counts
v = collections.Counter(r["gene_class"] for r in gt.values() if r["gene_source"] != "new_from_v6" and r["r19_biotype"] == "protein_coding")
print("v5c genes (non-new) with r19_biotype protein_coding, by class:", dict(v), sum(v.values()))
v2 = collections.Counter((r["gene_class"], r["r19_biotype"]) for r in gt.values() if r["gene_source"] in ("r1.9_v6model", "r1.9_merged_v6model"))
print("merged/adopted genes by (class, r19_biotype):", dict(v2))
