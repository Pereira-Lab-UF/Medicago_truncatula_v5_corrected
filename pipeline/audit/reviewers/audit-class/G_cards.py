#!/usr/bin/env python3
"""Test G: one evidence card per sampled gene, from raw/independent evidence (+ the rule's own reason, for reference)."""
import collections, os, sys
import pandas as pd, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import A, V5TABLE, read_fasta, R19_PROT, load_r19
G = pd.read_csv(A + "/out/G_sample.tsv", sep="\t", keep_default_na=False)
F = pd.read_csv(A + "/out/F_decider.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
B = pd.read_csv(A + "/out/B_ncbi_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
D = pd.read_csv(A + "/out/D_legume_per_gene.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
E = pd.read_csv(A + "/out/C_expr_per_gene.tsv", sep="\t", keep_default_na=False, index_col=0)
U = pd.read_csv(A + "/out/F_utr_per_gene.tsv", sep="\t", keep_default_na=False, index_col=0)
RP = pd.read_csv(A + "/out/F_repeats.tsv", sep="\t", keep_default_na=False).set_index("gene_id")
C = pd.read_csv(A + "/out/C_bam_counts.tsv", sep="\t", keep_default_na=False)
C = C[C.kind == "gene"].set_index("id")
AS = pd.read_csv(A + "/out/C_antisense.tsv", sep="\t", keep_default_na=False).set_index("gene_id") if os.path.exists(A + "/out/C_antisense.tsv") else None
AT = pd.read_csv(A + "/out/C_atlas_per_gene.tsv", sep="\t", keep_default_na=False, index_col=0) if os.path.exists(A + "/out/C_atlas_per_gene.tsv") else None
v5 = pd.read_csv(V5TABLE, sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
pf = collections.defaultdict(list)
for line in open(A + "/data/cards_pfam.domtbl"):
    if line.startswith("#"):
        continue
    f = line.split()
    pf[f[0]].append((int(f[17]), f[3], int(f[15]), int(f[16]), int(f[5])))  # env_from, name, hmm_from, hmm_to, hmm_len
prot = read_fasta(R19_PROT)
r19, _ = load_r19()
out = open(A + "/out/G_cards.txt", "w")
for r in G.itertuples():
    g = r.gene_id
    f, b, d = F.loc[g], B.loc[g], D.loc[g]
    m = r19[g]
    p = prot[g].rstrip("*")
    doms = ", ".join(f"{n}[{a}-{bb}/{L}]" for _, n, a, bb, L in sorted(pf.get(g, []))) or "none"
    utr = U.loc[g]
    lines = [f"### {g}  [{r.set}:{r.cls}]  r1.9 '{v5.loc[g,'original_description'][:60]}' | project desc '{v5.loc[g,'corrected_description'][:50]}'",
             f"  ORF {len(p)} aa, {len(m.cds)} CDS exon(s), starts {p[:1]}, UTR {utr.utr} (5'{utr.len5}/3'{utr.len3} bp); seq {p[:70]}{'...' if len(p) > 70 else ''}",
             f"  RULE: decider {f.decider} rel={f.relation} v6aa={f.v6_aa} tx={f.tx_evidence or '-'} | {f.class_reason[:110]} | support: {f.coding_evidence or '-'}",
             f"  PFAM(own GA scan): {doms}",
             f"  LEGUMES: best {d.best_sp} {d.best_pid}% qcov {float(d.best_qcov or 0):.2f} scov {float(d.best_scov or 0):.2f} slen {d.best_slen} '{str(d.best_title)[:55]}' | full-length in {d.n_species_full}/3 species"
             if d.best_sp else "  LEGUMES: no hit (e<=1e-5) in soybean/chickpea/common bean",
             f"  NCBI: {b.ncbi_cat} | '{b.ncbi_product[:55]}' | in-frame {float(b.ncbi_inframe):.2f} of r1.9, {float(b.ncbi_inframe_of_ncbi):.2f} of NCBI CDS ({b.ncbi_cds_len} bp)"
             f" | pid {b.pid} q {b.qcov} s {b.scov} | lowQ {b.ncbi_lowq} | RNAseq {b.rnaseq_cov}% intron-samples {b.intron_samples} proteins {b.proteins}"
             + (f" | pseudo '{b.ncbi_pseudo_desc[:40]}'" if b.ncbi_pseudo_desc else "") + (f" | nc {b.ncbi_nc_type}" if b.ncbi_nc_type else ""),
             f"  RNA (roots/shoot): fc reads(7 libs) {E.loc[g,'reads_total']}, FPKMmax {float(E.loc[g,'fpkm_max']):.2f}; BAM own-strand q10 "
             f"{C.loc[g,'reads_q10'] if g in C.index else 'na'}" + (f", sense/anti {AS.loc[g,'sense']}/{AS.loc[g,'anti']}" if AS is not None and g in AS.index else "")
             + (f" | ATLAS expr-stranded libs {AT.loc[g,'n_expr_st']}, unstranded {AT.loc[g,'n_expr_un']}, maxCPM st {float(AT.loc[g,'max_cpm_st']):.1f}" if AT is not None and g in AT.index else ""),
             f"  REPEATS (INRAE): CDS in repeat {float(RP.loc[g,'rep_cov']):.2f}, TE protein match {float(RP.loc[g,'te_protein_match_cov']):.2f} {RP.loc[g,'rep_sources'][:70]}"]
    out.write("\n".join(lines) + "\n\n")
out.close()
print("cards written:", len(G))
