"""Bundle sequence files vs the GFF3 + v5c genome (own extraction/translation), tx2gene, gene2go, primary proteins."""
import sys, collections, gzip, csv
sys.path.insert(0, "lib")
import pysam
from agff import read_gff, spliced, tr
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
v5c = pysam.FastaFile("ref/v5c.fa")
def rfa(p):
    d, hd, n = {}, {}, None
    for l in gzip.open(p, "rt"):
        if l[0] == ">":
            n = l[1:].split()[0]; d[n] = []; hd[n] = l[1:].strip()
        else: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}, hd
fs = read_gff(B + "/annotation/MtrunA17r5.0c.gff3.gz")
T = {f.get("ID"): f for f in fs if f.type in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript")}
G = {f.get("ID"): f for f in fs if f.type in ("gene", "ncRNA_gene", "pseudogene", "transposable_element_gene")}
E = collections.defaultdict(list); C = collections.defaultdict(list)
for f in fs:
    if f.type == "exon": E[f.get("Parent")].append((f.start, f.end))
    elif f.type == "CDS": C[f.get("Parent")].append((f.start, f.end))
cnt_genes = set()
for l in gzip.open(B + "/annotation/MtrunA17r5.0c.counting.gtf.gz", "rt"):
    if not l.startswith("#") and "\tgene\t" in l: cnt_genes.add(l.split('gene_id "')[1].split('"')[0])
tx, txh = rfa(B + "/sequences/MtrunA17r5.0c.transcripts.fa.gz")
cds, _ = rfa(B + "/sequences/MtrunA17r5.0c.cds.fa.gz")
prot, ph = rfa(B + "/sequences/MtrunA17r5.0c.proteins.faa.gz")
prim, _ = rfa(B + "/sequences/MtrunA17r5.0c.proteins.primary.faa.gz")
exp_tx = {t for t, f in T.items() if f.get("Parent") in cnt_genes}
exp_pc = {t for t, f in T.items() if f.get("Parent") in cnt_genes and G[f.get("Parent")].get("gene_class") == "protein_coding" and C.get(t)}
print("transcripts.fa", len(tx), "expected (transcripts of counting-GTF genes)", len(exp_tx), "set equal:", set(tx) == exp_tx)
print("cds.fa", len(cds), "proteins.faa", len(prot), "expected (protein_coding transcripts with CDS in counting GTF)", len(exp_pc),
      "set equal:", set(cds) == exp_pc, set(prot) == exp_pc)
coding_not_pc = [t for t, f in T.items() if C.get(t) and G[f.get("Parent")].get("gene_class") != "protein_coding"]
print("transcripts with CDS but gene_class != protein_coding (no protein in the bundle):", len(coding_not_pc),
      dict(collections.Counter(G[T[t].get("Parent")].get("gene_class") for t in coding_not_pc)))
bad = collections.Counter(); ex = collections.defaultdict(list)
for t in tx:
    f = T[t]
    s = spliced(v5c, f.seq, E[t], f.strand)
    if s != tx[t].upper(): bad["transcript seq != spliced exons"] += 1; ex["tx"].append(t)
for t in cds:
    f = T[t]
    s = spliced(v5c, f.seq, C[t], f.strand)
    if s != cds[t].upper(): bad["cds seq != spliced CDS"] += 1; ex["cds"].append(t)
    p = tr(s)
    q = prot[t]
    if p.rstrip("*") != q.replace(".", "*").rstrip("*"):
        bad["protein != translation of CDS"] += 1; ex["prot"].append((t, p[:10], q[:10]))
    if not p.endswith("*"): bad["CDS without terminal stop"] += 1
    if not p.startswith("M"): bad["protein not starting with M"] += 1
    if "*" in p[:-1]: bad["internal stop"] += 1
print("sequence violations:", dict(bad), {k: v[:3] for k, v in ex.items()})
# primary proteins: one per protein-coding gene = first transcript (representative)
gt = {r["gene_id"]: r for r in csv.DictReader(open(S + "/v5c/assembly/genes.tsv"), delimiter="\t")}
pcg = {g for g, r in gt.items() if r["gene_class"] == "protein_coding"}
print("primary proteins", len(prim), "protein_coding genes", len(pcg),
      "primary = representative transcript of each pc gene:", set(prim) == {gt[g]["representative_transcript"] for g in pcg},
      "same sequences as proteins.faa:", all(prim[t] == prot[t] for t in prim))
# headers gene=
hb = sum(1 for t, h in txh.items() if f"gene={T[t].get('Parent')}" not in h)
print("transcripts.fa headers with wrong gene=:", hb)
# protein_length in genes.tsv vs representative protein
pl_bad = [(g, r["protein_length"], len(prot.get(r["representative_transcript"], ""))) for g, r in gt.items()
          if r["gene_class"] == "protein_coding" and str(len(prot.get(r["representative_transcript"], ""))) != r["protein_length"]]
print("genes.tsv protein_length != primary protein length (pc genes):", len(pl_bad), pl_bad[:3])
npc = [(g, r["gene_class"], r["protein_length"]) for g, r in gt.items() if r["gene_class"] != "protein_coding" and r["protein_length"] not in ("0", "")]
print("non-protein-coding genes with protein_length > 0 in gene table:", len(npc), collections.Counter(x[1] for x in npc))
# tx2gene
t2g = list(csv.DictReader(open(B + "/tables/tx2gene.tsv"), delimiter="\t"))
print("tx2gene rows", len(t2g), "== GFF3 transcripts:", {r["transcript_id"]: r["gene_id"] for r in t2g} == {t: f.get("Parent") for t, f in T.items()})
# gene2go vs genes.tsv go_ids
g2g = collections.defaultdict(set)
for r in csv.DictReader(open(B + "/tables/gene2go.tsv"), delimiter="\t"): g2g[r["gene_id"]].add(r["go_id"])
exp = {g: set(r["go_ids"].split(",")) for g, r in gt.items() if r["go_ids"]}
print("gene2go.tsv == genes.tsv go_ids:", dict(g2g) == exp, len(g2g))
topgo = {l.split("\t")[0]: set(x.strip() for x in l.rstrip("\n").split("\t")[1].split(",")) for l in open(B + "/tables/gene2go.topgo.txt")}
print("gene2go.topgo.txt == gene2go.tsv:", topgo == dict(g2g))
# GO terms vs the published r1.9 Ontology_term (r1.9 genes) / union of pieces (merged genes)
pubgo = collections.defaultdict(set)
for f in read_gff(S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3", {"mRNA"}):
    if f.get("Ontology_term"): pubgo[f.get("locus_tag")] |= set(f.get("Ontology_term").split(","))
gob = collections.Counter()
for g, r in gt.items():
    if r["gene_source"] == "new_from_v6":
        gob["new: has GO" if r["go_ids"] else "new: no GO"] += 1; continue
    pieces = [g] + ([p for p in r["merged_from"].split(";") if p] if r["merged_from"] else [])
    e = set().union(*[pubgo.get(p, set()) for p in pieces])
    gob[("GO == published r1.9 (union of pieces)", (set(r["go_ids"].split(",")) if r["go_ids"] else set()) == e)] += 1
print("GO check:", dict(gob))
