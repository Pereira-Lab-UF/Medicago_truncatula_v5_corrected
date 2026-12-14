#!/usr/bin/env python3
"""Build allele-specific probe strings for strict exonic (v5 protein-coding exon) differences <50 bp.
Probe = full equivalent-placement (shift) range of the event + 15-bp flanks on each side, v5 allele vs v6 allele.
Sites with another strict event inside the probe span are flagged 'complex' and skipped.
Writes v_probes.tsv (site table) and v_patterns.txt (both orientations, for grep -F)."""
import sys, gzip, re, collections, bisect
import pandas as pd
sys.path.insert(0, "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/cmp/wf/v5_base_errors_verify")
from fai import Fasta, rc
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
D = S + "/cmp/wf/v5_base_errors_verify/"
v5 = Fasta(S + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta")
GTF = S + "/bundles/MtrunA17r5.0-ANR_v5_bundle/annotation/MtrunA17r5.0-ANR-EGN-r1.9.all.gtf.gz"
FL = 15
ex = collections.defaultdict(list); cdsiv = collections.defaultdict(list)
for l in gzip.open(GTF, "rt"):
    if l[0] == "#": continue
    f = l.split("\t")
    if 'gene_biotype "protein_coding"' not in f[8] or not f[0].startswith("MtrunA17Chr"): continue
    if f[2] in ("exon", "CDS"):
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        (ex if f[2] == "exon" else cdsiv)[f[0]].append((int(f[3]) - 1, int(f[4]), g))
for d in (ex, cdsiv):
    for t in d: d[t].sort()
def find(d, t, p):
    iv = d.get(t, []); i = bisect.bisect_right(iv, (p, 10**12, "")) - 1
    while i >= 0 and i > len(iv) - 10**9:
        s, e, g = iv[i]
        if s <= p < e: return g
        if e < p - 200000: break
        i -= 1
    return None
G = pd.read_csv(D + "v_gene_effects_org.tsv", sep="\t")
org = set(G[G.org].gene); broken = set(G[G.cat.isin(["frameshift", "premature_stop", "premature_stop_inframe"])].gene)
E = pd.read_csv(D + "v_strict_events.tsv", sep="\t", keep_default_na=False)
E = E[E.len < 50].sort_values(["tname", "tpos"]).reset_index(drop=True)
rows = []; pats = {}
for t, g in E.groupby("tname"):
    seq = v5.fetch(t, 0, v5.length(t))
    pos = g.tpos.tolist()
    for r in g.itertuples():
        p = r.tpos
        gene = find(ex, t, p if r.type != "INS" else max(0, p - 1)) or (find(ex, t, p) if r.type == "INS" else None)
        if gene is None: continue
        cg = find(cdsiv, t, p)
        if r.type == "SNV":
            a, b = p, p + 1
            s5 = seq[a - FL:b + FL]; s6 = seq[a - FL:a] + r.v6seq + seq[b:b + FL]; span = (a - FL, b + FL)
        elif r.type == "INS":
            s = r.v6seq; a = p; ss = s
            while a > 0 and seq[a - 1] == ss[-1]: ss = ss[-1] + ss[:-1]; a -= 1
            b = p; ss = s
            while seq[b] == ss[0]: ss = ss[1:] + ss[0]; b += 1
            s5 = seq[a - FL:b + FL]; s6 = seq[a - FL:p] + s + seq[p:b + FL]; span = (a - FL, b + FL)
            run = b - a
        else:
            L = r.len; a = p
            while seq[a - 1] == seq[a + L - 1]: a -= 1
            b = p
            while seq[b] == seq[b + L]: b += 1
            s5 = seq[a - FL:b + L + FL]; s6 = seq[a - FL:p] + seq[p + L:b + L + FL]; span = (a - FL, b + L + FL)
        # v5 homopolymer run of the event base touching the slot
        hb = (r.v6seq or r.v5seq)[0]
        i = p - 1; n = 0
        while i >= 0 and seq[i] == hb: n += 1; i -= 1
        j = p
        while seq[j] == hb: n += 1; j += 1
        lo = bisect.bisect_left(pos, span[0] - 1); hi = bisect.bisect_right(pos, span[1] + 1)
        complex_ = (hi - lo) > 1
        sid = f"{t}:{p}:{r.type}:{r.len}"
        cls = "SNV" if r.type == "SNV" else ("1bp " if r.len == 1 else ">=2bp ") + r.type
        rows.append(dict(site=sid, tname=t, tpos=p, type=r.type, len=r.len, cls=cls, gene=gene, cds_gene=cg or "", hp=n if r.type != "SNV" else 0,
                         organelle_gene=gene in org, broken_gene=(cg in broken) if cg else False, complex=complex_,
                         p5=s5, p6=s6))
        if not complex_ and "N" not in s5 + s6:
            for v, sq in (("v5", s5), ("v6", s6)):
                pats[sq] = (sid, v); pats[rc(sq)] = (sid, v)
    del seq
R = pd.DataFrame(rows)
R.to_csv(D + "v_probes.tsv", sep="\t", index=False)
with open(D + "v_patterns.txt", "w") as fo:
    for k in pats: fo.write(k + "\n")
print("exonic sites", len(R), "complex", R.complex.sum(), "patterns", len(pats))
print(R[~R.complex].groupby(["organelle_gene", "cls"]).size())
