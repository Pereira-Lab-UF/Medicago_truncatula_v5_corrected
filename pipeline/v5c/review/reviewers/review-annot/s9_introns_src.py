import sys, collections, gzip
sys.path.insert(0, ".")
from rv_lib import fasta, attrs, gff, revcomp, tsv
D = sys.argv[1]
bad = collections.defaultdict(list)
for l in open("s1_c2.noncanonical_introns.tsv"):
    f = l.rstrip("\n").split("\t")
    if not f[0].startswith("INRAE"): bad[f[3]].append((f[4], f[5], f[6]))
src = {}; exons_new = collections.defaultdict(list)
for n, f, line in gff(D + "/v5c2/assembly/MtrunA17r5.0c2.gff3"):
    a = attrs(f[8])
    if a.get("ID") in bad: src[a["ID"]] = a.get("source_transcript", "")
    if f[2] == "exon" and a.get("Parent") in bad: exons_new[a["Parent"]].append((int(f[3]), int(f[4])))
rs = {r["id"]: r for r in tsv("refseq_tx.tsv") if r["type"] == "mRNA"}
V5 = fasta(D + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta")
def introns(G, seq, ex, st):
    out = []
    ex = sorted(ex)
    for i in range(len(ex) - 1):
        a, b = ex[i][1], ex[i + 1][0]
        d, ac = G[seq][a:a + 2].upper(), G[seq][b - 3:b - 1].upper()
        if st == "-": d, ac = revcomp(ac), revcomp(d)
        out.append((f"{d}-{ac}", b - a - 1))
    return out if st == "+" else out[::-1]
CAN = {"GT-AG", "GC-AG", "AT-AC"}
print("== RefSeq-derived")
for t, s in src.items():
    if s.startswith("RefSeq "):
        r = rs[s[7:]]
        ex = [tuple(map(int, x.split("-"))) for x in r["exons"].split(",")]
        iv = introns(V5, r["seq"], ex, r["strand"])
        nc = [x for x in iv if x[0] not in CAN]
        print(t, s, "introns on v5:", len(iv), "non-canonical on v5:", nc, "| on v5c2:", bad[t], "| exc:", r["cds_exception"][:90])
del V5
want = {s[3:]: t for t, s in src.items() if s.startswith("v6 ")}
ex6 = collections.defaultdict(list); info = {}
import zipfile
for n, f, line in gff(D + "/v5c2/liftoff/v6_subset.gff3"):
    a = attrs(f[8])
    if f[2] in ("mRNA",) and a.get("ID") in want: info[a["ID"]] = (f[0], f[6])
    if f[2] == "exon" and a.get("Parent") in want: ex6[a["Parent"]].append((int(f[3]), int(f[4])))
V6 = fasta(D + "/src/t2t/A17_T2T.v6.0.fa")
print("== v6-derived")
for s, t in want.items():
    if s not in info: print(t, s, "not in v6 subset gff"); continue
    iv = introns(V6, info[s][0], ex6[s], info[s][1])
    nc = [x for x in iv if x[0] not in CAN]
    print(t, s, "introns in v6:", len(iv), "non-canonical in v6:", nc, "| on v5c2:", len(exons_new[t]) - 1, bad[t])
