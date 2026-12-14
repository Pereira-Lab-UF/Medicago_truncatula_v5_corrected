import sys, collections, difflib
sys.path.insert(0, ".")
from rv_lib import tsv, fasta, gff, attrs
D = sys.argv[1]
genes = {r["gene_id"]: r for r in tsv(D + "/v5c2/assembly/genes.tsv")}
prot = fasta("s1_c2.proteins.faa"); p5 = fasta("r19_v5.faa"); RSP = fasta("blast/refseq.faa")
V6P = {k: v.rstrip("*.") for k, v in fasta("/home/user/Medicago_truncatula_v5_fix_gene_description/results/t2t/MtA17_T2T_v6.0.proteins.faa.gz").items()}
ov = collections.defaultdict(set)
for r in tsv("r19_refseq_overlap.tsv"):
    if r["prot"]: ov[r["gene_id"]].add(r["prot"])
src = {}
for n, f, line in gff(D + "/v5c2/assembly/MtrunA17r5.0c2.gff3"):
    if f[2] == "mRNA":
        a = attrs(f[8]); src[a["ID"]] = (a.get("source_transcript", ""), a.get("evidence", ""))
chk = {r["gene_id"]: r for r in tsv(D + "/v5c2/r19_cds_check.tsv")}
refit = {r["gene_id"]: r for r in tsv(D + "/v5c2/refit/refit_models.tsv")}
def sim(a, b):
    return difflib.SequenceMatcher(None, a, b, autojunk=False).ratio() if a and b else 0
c = collections.Counter(); rows = []
for g, r in genes.items():
    gs = r["gene_source"]
    if gs not in ("r1.9_v6model", "r1.9_refseqmodel", "r1.9_cds_refit"): continue
    t = r["representative_transcript"]; p = prot.get(t, "")
    s, ev = src[t]
    v6 = V6P.get(s[3:], "") if s.startswith("v6 ") else ""
    same6 = "identical" if v6 and v6 == p else (f"{sim(p, v6):.3f}" if v6 else "NA")
    best = max(((sim(p, RSP[x]), x, len(RSP[x])) for x in ov.get(g, []) if x in RSP), default=(0, "", 0))
    s5 = sim(p, p5.get(g, ""))
    st = chk.get(g, {}).get("status", "not coding in r1.9")
    c[(gs, r["change"][:55], "v6 protein: " + ("identical" if same6 == "identical" else "differs/NA"))] += 1
    rows.append((gs, g, st, len(p5.get(g, "")), len(p), same6, f"{best[0]:.3f}", best[1], best[2], f"{s5:.3f}", r["gene_class"], r["description"][:35], ev[:60]))
for k, v in sorted(c.items()): print(v, *k)
print("\nreplaced models not identical to v6 and/or weak match to RefSeq and r1.9 (sim<0.8 to both) or strongly shortened:")
print("source\tgene\tr19_status\tr19_aa\tnew_aa\tvs_v6\tbest_refseq_sim\trefseq\trefseq_aa\tsim_r19\tclass\tdesc\tevidence")
for x in sorted(rows):
    flag = (x[5] not in ("identical",) and x[0] == "r1.9_v6model") or (float(x[6]) < 0.8 and float(x[9]) < 0.8) or (x[3] and x[4] < 0.7 * x[3]) or x[0] != "r1.9_v6model"
    if flag: print(*x, sep="\t")
