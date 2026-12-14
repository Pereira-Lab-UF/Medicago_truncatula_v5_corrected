"""Claim 6: the 2,421 placeholder genes with an 'evidence-based function'. Usage: g1_placeholders.py <R> <A>"""
import sys, re
import pandas as pd
R, A = sys.argv[1:3]
cols = ["gene_id", "biotype", "verdict", "original_description_source", "corrected_description", "evidence_basis", "confidence", "protein_length", "gene_model_flag", "review_status"]
t = pd.read_csv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz", sep="\t", dtype=str, usecols=cols).fillna("")
x = t[(t.original_description_source == "none (placeholder)") & (t.verdict == "Function assigned (original uninformative)")].copy()
print("n =", len(x))
x["basis"] = x.evidence_basis.str.replace(r"\s*\(.*|\s+[A-Z0-9]{5,}.*|\s+IPR\d+.*|\s+PF\d+.*|\s+PTHR\d+.*|;.*", "", regex=True).str.strip()
print(x.basis.value_counts().head(15).to_string())
print("\nconfidence:", x.confidence.value_counts().to_dict())
dom = x.corrected_description.str.contains(r"domain-containing|DUF\d|[Dd]omain of unknown function|-containing protein$|repeat-containing protein", regex=True)
org = x.corrected_description.str.contains("organelle-derived|NUPT|NUMT", regex=True)
frag = x.corrected_description.str.contains(r"fragment|partial|truncated", case=False, regex=True)
duf = x.corrected_description.str.contains(r"DUF\d|unknown function|Uncharacterized", regex=True)
print(f"\ndomain-only names ('...domain-containing/DUF/repeat-containing'): {dom.sum()} ({dom.mean():.0%}); of which DUF/unknown-function: {duf.sum()}")
print(f"organelle-derived (NUPT/NUMT) fragments: {org.sum()}; names saying fragment/partial/truncated: {frag.sum()}")
L = pd.to_numeric(x.protein_length, errors="coerce")
print(f"protein length median {L.median():.0f}; <100 aa: {(L < 100).sum()}")
print("reviewed:", x.review_status.str.replace(r":.*", "", regex=True).value_counts().to_dict())
x.sample(15, random_state=1)[["gene_id", "corrected_description", "evidence_basis", "confidence"]].to_csv(sys.stdout, sep="\t", index=False)
