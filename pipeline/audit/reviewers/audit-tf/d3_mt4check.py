"""For the 42 contradicted curated names: Mt4 ID (LeGOO) -> UniProt Mt4.0 protein; INRAE v5<->Mt4 correspondence;
pairwise identity v5 protein vs Mt4 protein (blastp -subject). Usage: d3_mt4check.py <scripts> <S> <A>"""
import sys, csv, gzip, re, subprocess, os, collections
sys.path.insert(0, sys.argv[1])
import ipr_lib
S, A = sys.argv[2], sys.argv[3]
F = S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation"
leg = list(csv.DictReader(open(A + "/out/legoo.tsv"), delimiter="\t"))
k0, kmt4 = "Mt5.0 (r1.7) locus tag", "Mt4"
ids42 = [l.split("\t")[0] for l in open(A + "/out/S5_curated_contradicted.ids.tsv")][1:]
# Mt4 -> UniProt accession(s)
mt4acc = collections.defaultdict(list); names = {}
with gzip.open(S + "/src/uniprot/mt4_info.tsv.gz", "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        for x in set("Medtr" + y for y in re.findall(r"(?:MTR_|Medtr)(\w+)", r["Gene Names (ordered locus)"] + " " + r["Gene Names"] + " " + r["Gene Names (ORF)"])):
            mt4acc[x].append(r["Entry"]); names[r["Entry"]] = r["Protein names"][:60]
up = {}
for k, v in ipr_lib.read_fasta(S + "/src/uniprot/mt_all.fasta.gz").items():
    up[k.split("|")[1] if "|" in k else k] = v
v5 = ipr_lib.read_fasta(F + "/fasta/MtrunA17r5.0-ANR-EGN-r1.9.prot.fasta")
q = ipr_lib.read_fasta(A + "/blast/query.faa")
mt4map = ipr_lib.load_mt4(S + "/src/inrae/20220812_CorrespondanceTables/JCVI-Mt4.0v2-gene.tsv")
rev = collections.defaultdict(list)
for g, lst in mt4map.items():
    for m, qc, sc in lst: rev[m].append((g, qc, sc))
def ident(a, b, tag):
    pa, pb = f"{A}/d_mt4/{tag}_a.fa", f"{A}/d_mt4/{tag}_b.fa"
    open(pa, "w").write(">a\n" + a + "\n"); open(pb, "w").write(">b\n" + b + "\n")
    o = subprocess.run(["blastp", "-query", pa, "-subject", pb, "-outfmt", "6 pident length qlen slen evalue", "-max_hsps", "1"], capture_output=True, text=True).stdout.strip().split("\n")[0]
    return o
out = open(A + "/out/curated42_mt4check.tsv", "w")
out.write("gene\tacronym\tmt4\tuniprot_mt4\tuniprot_name\tv5_vs_mt4(pid,len,qlen,slen,e)\tINRAE_mt4_maps_to_v5\tv5gene_maps_to_mt4\n")
for g in ids42:
    rows = [d for d in leg if d[k0] == g]
    for d in rows:
        m = d[kmt4]
        accs = mt4acc.get(m, [])
        seqv5 = v5.get(g, q.get(g, "")).rstrip("*")
        res = []
        for a in accs[:3]:
            if a in up:
                res.append((a, names.get(a, ""), ident(seqv5, up[a], g.replace("MtrunA17_", ""))))
        tgt = ";".join(f"{x[0]}({x[1]}/{x[2]})" for x in rev.get(m, []))
        fwd = ";".join(f"{x[0]}({x[1]}/{x[2]})" for x in mt4map.get(g, []))
        r0 = res[0] if res else ("", "", "")
        out.write(f"{g}\t{d['ACRONYM']}\t{m}\t{r0[0]}\t{r0[1]}\t{r0[2]}\t{tgt}\t{fwd}\n")
        print(f"{g} {d['ACRONYM']:12s} mt4={m:15s} UniProt={r0[0]:11s} [{r0[1][:40]}] v5-vs-mt4={r0[2]} | mt4->v5: {tgt} | v5->mt4: {fwd}")
