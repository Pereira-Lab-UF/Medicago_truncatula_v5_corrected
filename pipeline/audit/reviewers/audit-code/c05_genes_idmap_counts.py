"""Gene-level invariants of the v5c GFF3 + id map, and independent counts (merges, pieces, new genes, isoforms, masked)."""
import sys, collections, re, csv
sys.path.insert(0, "lib")
from agff import read_gff, merge, overlap_bp
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
PUB = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"
masked = {l.split("\t")[0] for l in open(B + "/genome/masked_redundant_contigs.bed")}
fs = read_gff(B + "/annotation/MtrunA17r5.0c.gff3.gz")
GT = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
genes = {f.get("ID"): f for f in fs if f.type in GT}
tx = {f.get("ID"): f for f in fs if f.type in ("mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA", "lnc_RNA", "pseudogenic_transcript")}
gtx = collections.defaultdict(list)
for t in tx.values(): gtx[t.get("Parent")].append(t)
cds = collections.defaultdict(list)
for f in fs:
    if f.type == "CDS":
        cds[tx[f.get("Parent")].get("Parent")].append((f.start, f.end))
out = []
def P(*a):
    s = " ".join(map(str, a)); print(s); out.append(s)
# --- published r1.9 genes
pub = read_gff(PUB, {"gene"})
r19 = {g.get("locus_tag"): g for g in pub}
P("published r1.9 genes", len(pub), "distinct locus tags", len(r19))
# --- genes on masked contigs
P("v5c genes on masked contigs:", sum(g.seq in masked for g in genes.values()))
P("r1.9 genes on masked contigs (published):", sum(g.seq in masked for g in r19.values()),
  collections.Counter(next((t.type for t in read_gff(PUB, {'mRNA','ncRNA','tRNA','rRNA','pre_miRNA'}) if False), '') for _ in [0]))
# --- id map
idm = list(csv.DictReader(open(B + "/tables/id_map_r1.9_to_v5c.tsv"), delimiter="\t"))
ids = collections.Counter(r["r19_gene_id"] for r in idm)
P("id_map rows", len(idm), "distinct", len(ids), "duplicated", sum(v > 1 for v in ids.values()),
  "r1.9 genes missing from id_map", len(set(r19) - set(ids)), "id_map ids not in r1.9", len(set(ids) - set(r19)))
bad = collections.Counter(); ex = collections.defaultdict(list)
fate_kind = collections.Counter()
for r in idm:
    g, v, fate = r["r19_gene_id"], r["v5c_gene_id"], r["fate"]
    if fate.startswith("merged into"):
        k = "merged into"
        tgt = fate.split("merged into ", 1)[1]
        if v != tgt: bad["merged: v5c_gene_id != target in fate"] += 1
        if g in genes: bad["merged piece still in GFF3"] += 1; ex["merged piece still in GFF3"].append(g)
        if tgt not in genes: bad["merge target missing from GFF3"] += 1
        elif g not in genes[tgt].get("merged_from").split(";"): bad["piece not listed in target merged_from"] += 1; ex["piece not listed"].append((g, tgt))
    elif fate.startswith("removed"):
        k = "removed"
        if g in genes: bad["removed gene still in GFF3"] += 1
        if v: bad["removed gene has a v5c id"] += 1
        if r19[g].seq not in masked: bad["removed gene not on masked contig"] += 1
    else:
        k = "kept"
        if v != g: bad["kept gene renamed"] += 1
        if g not in genes: bad["kept gene missing from GFF3"] += 1; ex["kept missing"].append(g)
        else:
            ch = genes[g].get("change") or "unchanged"
            if ch != fate: bad["fate != GFF3 change attribute"] += 1; ex["fate!=change"].append((g, fate, ch))
    fate_kind[k] += 1
P("id_map fate kinds", dict(fate_kind)); P("id_map consistency violations", dict(bad), dict((k, v[:3]) for k, v in ex.items()))
# genes in GFF3 that are r1.9 IDs but whose id_map says merged/removed, and non-r1.9 ids
kept_ids = {r["r19_gene_id"] for r in idm if not r["fate"].startswith(("merged into", "removed"))}
new_ids = [g for g in genes if g not in r19]
P("GFF3 genes", len(genes), "= r1.9-ID genes", len([g for g in genes if g in r19]), "+ other IDs", len(new_ids))
P("GFF3 r1.9-ID genes not 'kept' in id_map:", len([g for g in genes if g in r19 and g not in kept_ids]))
# --- merged genes
src = collections.Counter(g.get("gene_source") for g in genes.values())
P("gene_source counts", dict(src))
mg = [g for g in genes.values() if g.get("merged_from")]
npieces = collections.Counter(len(g.get("merged_from").split(";")) for g in mg)
P("genes with merged_from", len(mg), "pieces total", sum(len(g.get('merged_from').split(';')) for g in mg), "by #pieces", dict(sorted(npieces.items())))
P("merged genes by change and #pieces", dict(collections.Counter((g.get("change").split(";")[0], min(len(g.get("merged_from").split(";")), 2)) for g in mg)))
viol = [g.get("ID") for g in mg if g.get("ID") not in g.get("merged_from").split(";")]
P("merged genes whose ID is not one of its pieces:", len(viol), viol[:3])
allp = [p for g in mg for p in g.get("merged_from").split(";")]
P("pieces listed twice:", sum(v > 1 for v in collections.Counter(allp).values()))
P("pieces (other than the kept ID) still present as genes:", sum(1 for g in mg for p in g.get("merged_from").split(";") if p != g.get("ID") and p in genes))
# merged gene keeps the ID of the piece holding the start codon (r1.9 CDS of that piece contains the v5c start codon?)
# -> checked on v5 coordinates in the orig GFF3 below is costly; here just the 5'-most rule fallback count is not observable
# --- new genes
newg = [g for g in genes.values() if g.get("gene_source") == "new_from_v6"]
P("new genes", len(newg), dict(collections.Counter(g.get("gene_class") for g in newg)))
pat = re.compile(r"^MtrunA17c_(Chr\d|Chr0c\d\d|CP|MT)g\d{6}$")
P("new gene IDs malformed:", [g.get("ID") for g in newg if not pat.match(g.get("ID"))][:5], "dup:", len(newg) - len({g.get('ID') for g in newg}))
P("new gene ID prefix matches seqid:", all(g.get("ID").split("_")[1].split("g")[0] == g.seq.replace("MtrunA17", "") for g in newg))
byseq = collections.defaultdict(list)
for g in newg: byseq[g.seq].append(g)
order_bad = 0
for s, v in byseq.items():
    v.sort(key=lambda g: int(g.get("ID")[-6:]))
    if [g.start for g in v] != sorted(g.start for g in v): order_bad += 1
P("sequences where new-gene numbering is not in position order:", order_bad)
P("other non-r1.9 IDs:", [g for g in new_ids if not genes[g].get("gene_source") == "new_from_v6"][:5])
# --- isoforms
iso_tx = [t for t in tx.values() if genes[t.get("Parent")].get("gene_source") == "r1.9" and t.get("source_transcript").startswith("v6 ")]
iso_genes = {t.get("Parent") for t in iso_tx}
P("v6-derived transcripts in r1.9-source genes (added isoforms):", len(iso_tx), "on genes:", len(iso_genes))
P("genes with >1 transcript:", sum(len(v) > 1 for v in gtx.values()))
ntx = collections.Counter(t.get("source_transcript").split()[0] for t in tx.values())
P("transcripts by source", dict(ntx), "total", len(tx))
# --- classes
P("gene classes", dict(collections.Counter(g.get("gene_class") for g in genes.values())))
r19pc = {g for g, f in r19.items()}
# --- CDS overlaps between distinct protein-coding genes (same strand / opposite strand)
pcg = {gid: g for gid, g in genes.items() if g.get("gene_class") == "protein_coding"}
anycds = {gid: g for gid, g in genes.items() if cds.get(gid)}
def overl(sel, same):
    ev = collections.defaultdict(list)
    for gid, g in sel.items():
        ev[(g.seq, g.strand if same else "*")].append((g.start, g.end, gid))
    pairs = []
    for k, v in ev.items():
        v.sort()
        act = []
        for s, e, gid in v:
            act = [x for x in act if x[1] >= s]
            for s2, e2, g2 in act:
                if same or sel[g2].strand != sel[gid].strand:
                    o = overlap_bp(merge(cds[gid]), merge(cds[g2]))
                    if o > 0: pairs.append((g2, gid, o))
            act.append((s, e, gid))
    return pairs
for name, sel in (("protein_coding", pcg), ("any gene with CDS", anycds)):
    same = overl(sel, True)
    P(f"CDS overlap between distinct {name} genes, same strand:", len(same), same[:6])
    pr = collections.Counter(tuple(sorted((genes[a].get('gene_source'), genes[b].get('gene_source')))) for a, b, _ in same)
    P("   by gene_source pair", dict(pr))
with open("out/c05_same_strand_cds_overlaps.tsv", "w") as fo:
    fo.write("gene_a\tgene_b\tcds_overlap_bp\tclass_a\tclass_b\tsource_a\tsource_b\n")
    for a, b, o in overl(anycds, True):
        fo.write(f"{a}\t{b}\t{o}\t{genes[a].get('gene_class')}\t{genes[b].get('gene_class')}\t{genes[a].get('gene_source')}\t{genes[b].get('gene_source')}\n")
open("out/c05.log", "w").write("\n".join(out) + "\n")
