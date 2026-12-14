"""The 16 r1.9 CDS whose status depends on the gene-aware placement: where is the boundary-straddling insertion?"""
import sys, csv, collections, bisect
sys.path.insert(0, "lib")
from agff import read_gff
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
PUB = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"
ins = collections.defaultdict(list)
for r in csv.DictReader(open(S + "/v5c/insertions.tsv"), delimiter="\t"):
    ins[r["tname"]].append((int(r["slot_left"]), int(r["slot_right"]), r["seq"]))
for k in ins: ins[k].sort()
want = [l.split("\t") for l in open("out/d01_rule_dependent.tsv").read().strip().split("\n")[1:]]
fs = read_gff(PUB, {"mRNA", "CDS", "exon"})
tx = {f.get("ID"): f for f in fs if f.type == "mRNA"}
cds = collections.defaultdict(list); exs = collections.defaultdict(list)
for f in fs:
    if f.type == "CDS": cds[f.get("Parent")].append((f.start - 1, f.end))
    if f.type == "exon": exs[f.get("Parent")].append((f.start - 1, f.end))
gt = {r["gene_id"]: r for r in csv.DictReader(open(S + "/v5c/assembly/genes.tsv"), delimiter="\t")}
for tid, ga, nv in want:
    t = tx[tid]; segs = sorted(cds[tid]); lt = t.get("locus_tag")
    out = []
    for i, (s, e) in enumerate(segs):
        for pl, pr, x in ins[t.seq]:
            if s < pl < e and pr >= e:
                last = i == len(segs) - 1
                if last:
                    kind = "CDS 3' end (stop codon)" if t.strand == "+" else "CDS 5' end (start codon)"
                else:
                    kind = "splice junction (donor)" if t.strand == "+" else "splice junction (acceptor)"
                # is the CDS end also an exon end?
                exon_end = any(b == e for a, b in exs[tid])
                out.append((kind, "exon end" if exon_end else "internal to exon", pl, pr, x))
    g = gt.get(lt, {})
    print(lt, t.strand, ga, "| naive:", nv, "|", out, "| v5c:", g.get("gene_class"), (g.get("change") or "")[:60])
