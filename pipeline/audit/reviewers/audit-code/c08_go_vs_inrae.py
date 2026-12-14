"""GO terms of the bundle vs the INRAE r1.9 GO terms (README: 'GO terms are the INRAE r1.9 terms')."""
import csv, collections
from urllib.parse import unquote
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
gt = {r["gene_id"]: r for r in csv.DictReader(open(S + "/v5c/assembly/genes.tsv"), delimiter="\t")}
pub = collections.defaultdict(set)
for l in open(S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"):
    f = l.split("\t")
    if len(f) > 8 and f[2] == "mRNA" and "Ontology_term=" in f[8]:
        a = dict(kv.split("=", 1) for kv in f[8].strip().split(";") if "=" in kv)
        pub[unquote(a["locus_tag"])] |= set(unquote(a["Ontology_term"]).split(","))
terms = collections.Counter(); genes = collections.Counter()
for g, r in gt.items():
    if r["gene_source"] == "new_from_v6": continue
    u = set().union(*[pub.get(p, set()) for p in [g] + [p for p in r["merged_from"].split(";") if p]])
    got = set(r["go_ids"].split(",")) if r["go_ids"] else set()
    for t in got - u: terms[("added", t)] += 1
    for t in u - got: terms[("removed", t)] += 1
    if got != u: genes[(("added" if got - u else "") + ("removed" if u - got else ""), r["dna_binding_tf"])] += 1
print("GO terms differing from INRAE r1.9:", dict(terms))
print("genes by (kind, dna_binding_tf):", dict(genes), "total", sum(genes.values()))
