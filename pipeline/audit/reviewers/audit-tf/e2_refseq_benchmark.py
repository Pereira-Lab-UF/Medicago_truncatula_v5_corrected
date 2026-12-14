"""Test E (RefSeq part): re-derive 81 % vs 58 %; split by published source, review status, placeholder; pre-review;
and an independent simple token metric. Usage: e2_refseq_benchmark.py <S> <R>"""
import sys, re, importlib.util, collections
import pandas as pd
S, R = sys.argv[1:3]
spec = importlib.util.spec_from_file_location("tu", R + "/pipeline/text_utils.py"); tu = importlib.util.module_from_spec(spec); spec.loader.exec_module(tu)
cols = ["gene_id", "biotype", "corrected_description", "original_description", "original_description_source", "ncbi_refseq", "review_status", "verdict"]
fin = pd.read_csv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz", sep="\t", dtype=str, usecols=cols).fillna("")
fin = fin[fin.biotype == "protein_coding"].set_index("gene_id")
pre = pd.read_csv(S + "/work/integrated.tsv", sep="\t", dtype=str, usecols=["gene_id", "corrected_description"]).fillna("").set_index("gene_id")
both = fin[(fin.ncbi_refseq != "") & ~fin.ncbi_refseq.str.contains("uncharacterized LOC")].copy()
both["nc"] = both.ncbi_refseq.str.split(" \\| ").str[1]
def agree(a, b): return tu.overlap(a, b) >= 0.5 or tu.overlap(b, a) >= 0.5
STOP = set("protein proteins putative probable family like domain containing uncharacterized isoform of the and or a in to with type subunit "
           "related homolog factor superfamily".split())
def toks(x): return {t for t in re.findall(r"[a-z0-9]+", x.lower()) if t not in STOP and not t.isdigit() and len(t) > 1}
def agree2(a, b):
    ta, tb = toks(a), toks(b)
    if not ta or not tb: return False
    i = len(ta & tb); return i / min(len(ta), len(tb)) >= 0.5
both["pub_ok"] = [agree(n, o) for n, o in zip(both.nc, both.original_description)]
both["cor_ok"] = [agree(n, c) for n, c in zip(both.nc, both.corrected_description)]
both["pre_ok"] = [agree(n, pre.corrected_description.get(g, "")) for g, n in zip(both.index, both.nc)]
both["pub_ok2"] = [agree2(n, o) for n, o in zip(both.nc, both.original_description)]
both["cor_ok2"] = [agree2(n, c) for n, c in zip(both.nc, both.corrected_description)]
N = len(both)
print(f"genes with a named RefSeq gene: {N}")
print(f"project metric: published {both.pub_ok.sum()} ({both.pub_ok.mean():.1%}), corrected {both.cor_ok.sum()} ({both.cor_ok.mean():.1%}), corrected pre-review {both.pre_ok.sum()} ({both.pre_ok.mean():.1%})")
print(f"my simple token metric: published {both.pub_ok2.mean():.1%}, corrected {both.cor_ok2.mean():.1%}")
ph = both.original_description.str.fullmatch(r"(?i)\s*(putative|hypothetical) protein\s*")
print(f"placeholder published names among them: {ph.sum()} -> excluding placeholders: published {both[~ph].pub_ok.mean():.1%}, corrected {both[~ph].cor_ok.mean():.1%}")
print("\nby published source:")
for s_, g_ in both.groupby("original_description_source"):
    print(f"   {s_:45s} n={len(g_):6d} published {g_.pub_ok.mean():6.1%} corrected {g_.cor_ok.mean():6.1%}")
both["rev"] = both.review_status.str.replace(r":.*", "", regex=True)
print("\nby review status:")
for s_, g_ in both.groupby("rev"):
    print(f"   {s_:45s} n={len(g_):6d} published {g_.pub_ok.mean():6.1%} corrected {g_.cor_ok.mean():6.1%} pre-review corrected {g_.pre_ok.mean():6.1%}")
cons = both[both.verdict.str.startswith("Consistent")]
print(f"\nPublished names the project itself judged 'Consistent' (n={len(cons)}): agree with RefSeq {cons.pub_ok.mean():.1%} (published), {cons.cor_ok.mean():.1%} (corrected)")
cons2 = cons[~cons.original_description.str.fullmatch(r'(?i)\s*(putative|hypothetical) protein\s*')]
print(f"   ...the same set, published wording vs RefSeq, by source:")
for s_, g_ in cons2.groupby("original_description_source"):
    print(f"   {s_:45s} n={len(g_):6d} published-agree {g_.pub_ok.mean():6.1%}")
both[["nc", "original_description", "corrected_description", "original_description_source", "verdict", "pub_ok", "cor_ok"]].to_csv(
    S + "/audit/audit-tf/out/refseq_agreement.tsv", sep="\t")
