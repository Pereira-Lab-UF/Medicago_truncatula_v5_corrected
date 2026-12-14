#!/usr/bin/env python3
"""v5c step 9: validation of the corrected genome and annotation.

realign: differences between v6 and v5 (before) and between v6 and v5c (after), in the same confident 1:1 blocks
         (C1 run on v6_to_v5.paf and on a fresh v6 -> v5c alignment), by class -> validation_realignment.tsv
rnaseq:  the same RNA-seq reads (PRJNA554677, 6 root + 1 shoot libraries, 3 M pairs each) mapped and counted on the
         original v5 (r1.9 counting GTF) and on v5c (v5c counting GTF) with identical settings
         (pipeline/compare_v5_v6/rnaseq/map_count.sh): mapping and assignment, organelle reads, per-gene concordance
         (r1.9 genes collapsed through the r1.9 -> v5c ID map), differential expression 48 h vs 0 h (pydeseq2)
         -> validation_rnaseq.tsv, validation_rnaseq_genes.tsv
backmap: the r1.9 exon/CDS boundaries on v5c mapped back to v5 through the correction list -> validation_backmap.tsv
rebuild: v5c rebuilt from the published v5 + corrections VCF + masked BED, compared with v5c -> validation_rebuild.tsv
Usage: C9_validate.py realign <events_v5.tsv> <events_v5c.tsv> <out.tsv> [<insertions.tsv> <v6_to_v5.paf>]
       C9_validate.py backmap <insertions.tsv> <r1.9 gff3.gz> <MtrunA17r5.0c.gff3> <out.tsv>
       C9_validate.py rebuild <published v5 fasta> <corrections.vcf[.gz]> <masked.bed> <MtrunA17r5.0c.genome.fa> <out.tsv>
                (compares with the v5c FASTA when it exists; otherwise writes the rebuilt genome to that path)
       C9_validate.py rnaseq <rnaseq_dir> <id_map.tsv> <genes.tsv> <out_prefix>     (run with the pydeseq2 venv python)
"""
import collections
import csv
import os
import sys


def realign(a, b, out, ins=None, paf=None):
    def classes(path):
        c = collections.Counter()
        for r in csv.DictReader(open(path), delimiter="\t"):
            if r["tname"] in ("MtrunA17CP", "MtrunA17MT"):
                continue
            n = int(r["len"])
            if r["type"] == "SNV":
                k = "SNV in organelle-derived copy" if r["organelle_like"] == "True" else "SNV elsewhere"
            elif n >= 50:
                k = f"{'insertion' if r['type'] == 'INS' else 'deletion'} in v6, >= 50 bp"
            else:
                k = f"{'insertion' if r['type'] == 'INS' else 'deletion'} in v6, 1-49 bp"
            c[k] += 1
        return c
    ca, cb = classes(a), classes(b)
    with open(out, "w") as fo:
        fo.write("difference_class\tv6_vs_original_v5\tv6_vs_v5c\n")
        for k in sorted(set(ca) | set(cb)):
            fo.write(f"{k}\t{ca.get(k, 0)}\t{cb.get(k, 0)}\n")
        fo.write(f"total\t{sum(ca.values())}\t{sum(cb.values())}\n")
        if ins and paf:
            fo.write("\n# v6-vs-v5c differences mapped back to v5 coordinates: do they match a v6-vs-v5 difference (within 60 bp)?\n"
                     "# 'not matched' ones lie either outside the strict blocks of the original alignment (sequence that only\n"
                     "# became alignable at < 0.1 % divergence after correction) or inside them (alignment path changed)\n")
            fo.write("type\tmatches_original\tnot_matched_outside_original_strict_blocks\tnot_matched_inside_original_strict_blocks\n")
            for k, v in sorted(novel(a, b, ins, paf).items()):
                fo.write(f"{k}\t{v[0]}\t{v[1]}\t{v[2]}\n")
    print(open(out).read())


def novel(a, b, ins, paf):
    import bisect
    import os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from v5c_lib import Mapper
    m = Mapper(ins)
    orig = collections.defaultdict(list)
    for r in csv.DictReader(open(a), delimiter="\t"):
        orig[r["tname"]].append(int(r["tpos"]))
    for t in orig:
        orig[t].sort()
    blocks = collections.defaultdict(list)       # strict blocks of the original alignment, as in C1
    for line in open(paf):
        f = line.split("\t")
        de = float(next(x[5:] for x in f[12:] if x.startswith("de:f:")))
        if int(f[11]) == 60 and de < 0.001 and "tp:A:P" in line:
            blocks[f[5]].append((int(f[7]), int(f[8])))
    for t in blocks:
        blocks[t].sort()
    res = collections.defaultdict(lambda: [0, 0, 0])
    for r in csv.DictReader(open(b), delimiter="\t"):
        if r["tname"] in ("MtrunA17CP", "MtrunA17MT"):
            continue
        p5 = m.back(r["tname"], int(r["tpos"]), "start")
        lst = orig[r["tname"]]
        i = bisect.bisect_left(lst, p5 - 60)
        if i < len(lst) and lst[i] <= p5 + 60:
            res[r["type"]][0] += 1
            continue
        bl = blocks.get(r["tname"], [])
        j = bisect.bisect_right(bl, (p5, 10 ** 12)) - 1
        res[r["type"]][2 if j >= 0 and bl[j][0] <= p5 < bl[j][1] else 1] += 1
    return res


def rnaseq(rd, idmap, genes_tsv, prefix):
    import numpy as np
    import pandas as pd
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    samples = ["root_0h_r1", "root_0h_r2", "root_0h_r3", "root_48h_r1", "root_48h_r2", "root_48h_r3", "shoot_48h_r1"]
    root = samples[:6]
    rows = []
    for smp in samples:
        for g in ("v5", "v5c"):
            summ = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{rd}/counts/{smp}_{g}.txt.summary").read().splitlines()[1:]}
            cont = pd.read_csv(f"{rd}/stats/{smp}_{g}.contigs.tsv", sep="\t")
            tot = int(cont.total_pairs.iloc[0])
            unm = int(cont.loc[cont.contig == "*unmapped", "pairs_primary_R1"].sum())
            cp = cont[cont.contig == "MtrunA17CP"]
            mt = cont[cont.contig == "MtrunA17MT"]
            rows.append(dict(sample=smp, genome=g, pairs=tot, mapped_pct=round(100 * (tot - unm) / tot, 2),
                             mapq10_pct=round(100 * cont.mapq10.sum() / tot, 2), assigned_pct=round(100 * summ["Assigned"] / tot, 2),
                             no_feature_pct=round(100 * summ["Unassigned_NoFeatures"] / tot, 2),
                             ambiguous_pct=round(100 * summ["Unassigned_Ambiguity"] / tot, 2),
                             low_mapq_pct=round(100 * summ["Unassigned_MappingQuality"] / tot, 2),
                             chloroplast_pairs=int(cp.pairs_primary_R1.sum()), chloroplast_mapq10=int(cp.mapq10.sum()),
                             mito_pairs=int(mt.pairs_primary_R1.sum()), mito_mapq10=int(mt.mapq10.sum())))
    mp = pd.DataFrame(rows)

    def counts(g):
        return pd.DataFrame({s: pd.read_csv(f"{rd}/counts/{s}_{g}.txt", sep="\t", comment="#", usecols=[0, 6], index_col=0).iloc[:, 0]
                             for s in samples})
    c5, c5c = counts("v5"), counts("v5c")
    im = pd.read_csv(idmap, sep="\t", dtype=str, keep_default_na=False)
    to = dict(zip(im.r19_gene_id, im.v5c_gene_id))
    # r1.9 counts collapsed to v5c genes (merged pieces summed; genes removed without a target are dropped)
    c5m = c5.copy()
    c5m.index = [to.get(g, "") for g in c5m.index]
    c5m = c5m[c5m.index != ""].groupby(level=0).sum()
    genes = pd.read_csv(genes_tsv, sep="\t", dtype=str, keep_default_na=False).set_index("gene_id")
    common = c5m.index.intersection(c5c.index)
    a = c5m.loc[common, root].sum(axis=1) / c5[root].sum().sum() * 1e6 / len(root)
    b = c5c.loc[common, root].sum(axis=1) / c5c[root].sum().sum() * 1e6 / len(root)
    df = pd.DataFrame({"cpm_v5": a, "cpm_v5c": b})
    df["log2_ratio"] = np.log2((df.cpm_v5c + 1) / (df.cpm_v5 + 1))
    df["change"] = genes.reindex(df.index).change
    df["gene_class"] = genes.reindex(df.index).gene_class
    expressed = df[(df.cpm_v5 >= 1) | (df.cpm_v5c >= 1)].copy()
    expressed["group"] = np.where(expressed.change == "unchanged", "unchanged gene model",
                                  np.where(expressed.change.str.contains("merged"), "merged split gene",
                                           np.where(expressed.change.str.contains("replaced|re-annotated"), "model replaced",
                                                    np.where(expressed.change.str.contains("isoform"), "isoforms added", "other change"))))
    grp = expressed.groupby("group").agg(genes=("log2_ratio", "size"), median_log2_ratio=("log2_ratio", "median"),
                                         frac_gt_1_5x=("log2_ratio", lambda x: float(np.mean(np.abs(x) > np.log2(1.5)))),
                                         frac_gt_2x=("log2_ratio", lambda x: float(np.mean(np.abs(x) > 1))))
    new = [g for g in c5c.index if genes.get("gene_source", pd.Series(dtype=str)).get(g, "") == "new_from_v6"]
    new_cpm = c5c.loc[new, root].sum(axis=1) / c5c[root].sum().sum() * 1e6 / len(root)

    meta = pd.DataFrame({"condition": ["h0"] * 3 + ["h48"] * 3}, index=root)

    def de(cnt):
        x = cnt[root]
        x = x[x.sum(axis=1) >= 10].T.astype(int)
        dds = DeseqDataSet(counts=x, metadata=meta, design="~condition", quiet=True)
        dds.deseq2()
        st = DeseqStats(dds, contrast=["condition", "h48", "h0"], quiet=True)
        st.summary()
        r = st.results_df
        return set(r.index[(r.padj < 0.05) & (r.log2FoldChange.abs() >= 1)]), r
    s5, r5 = de(c5m)
    s5c, r5c = de(c5c)
    both = s5 & s5c
    sh = sorted(both)
    lfc_r = float(np.corrcoef(r5.loc[sh, "log2FoldChange"], r5c.loc[sh, "log2FoldChange"])[0, 1]) if sh else float("nan")
    with open(prefix + ".tsv", "w") as fo:
        fo.write("# mapping and assignment (percent of 3 M read pairs), organelle read pairs (primary, and MAPQ >= 10)\n")
        mp.to_csv(fo, sep="\t", index=False)
        fo.write("\n# mean over samples\n")
        mp.groupby("genome")[["mapped_pct", "mapq10_pct", "assigned_pct", "no_feature_pct", "ambiguous_pct", "low_mapq_pct",
                               "chloroplast_pairs", "chloroplast_mapq10", "mito_pairs", "mito_mapq10"]].mean().round(2).to_csv(fo, sep="\t")
        fo.write("\n# per-gene counts, root samples, v5c vs r1.9 collapsed to v5c IDs (expressed: mean CPM >= 1 on either)\n")
        grp.round(4).to_csv(fo, sep="\t")
        fo.write(f"\n# pearson r of log2(CPM+1), expressed genes\t{np.corrcoef(np.log2(expressed.cpm_v5 + 1), np.log2(expressed.cpm_v5c + 1))[0, 1]:.4f}\n")
        fo.write(f"# new genes (from v6): {len(new)}; expressed (mean CPM >= 1) {int((new_cpm >= 1).sum())}; "
                 f"share of assigned root reads {100 * c5c.loc[new, root].sum().sum() / c5c[root].sum().sum():.3f}%\n")
        fo.write(f"# DE root 48h vs 0h (padj<0.05, |log2FC|>=1): v5 (r1.9 collapsed) {len(s5)}, v5c {len(s5c)}, shared {len(both)}, "
                 f"Jaccard {len(both) / max(1, len(s5 | s5c)):.3f}, log2FC r (shared) {lfc_r:.4f}\n")
    expressed.sort_values("log2_ratio").to_csv(prefix + "_genes.tsv", sep="\t")
    print(open(prefix + ".tsv").read())


def backmap(ins, r19_gff, v5c_gff, out):
    """r1.9 exon/CDS boundaries on v5c mapped back through the correction list: exact, or by how many bases they move."""
    import os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from v5c_lib import Mapper, read_gff
    m = Mapper(ins)
    orig = collections.defaultdict(list)
    for f in read_gff(r19_gff):
        if f[2] in ("exon", "CDS"):
            for p in f[8].get("Parent", "").split(","):
                orig[(p, f[2])].append((f[3], f[4]))
        elif f[2] in ("ncRNA", "tRNA", "rRNA", "pre_miRNA", "mRNA"):   # r1.9 small RNAs have no exon lines
            orig[(f[8]["ID"], "span")].append((f[3], f[4]))
    feats = read_gff(v5c_gff)
    r19tx = {f[8]["ID"] for f in feats if f[1] == "INRAE_r1.9" and "Parent" in f[8] and f[2] not in ("exon", "CDS")}
    res = collections.Counter()
    for f in feats:
        if f[2] not in ("exon", "CDS") or f[8].get("Parent") not in r19tx:
            continue
        s = m.back(f[0], f[3] - 1, "start") + 1
        e = m.back(f[0], f[4] - 1, "end") + 1
        cand = orig.get((f[8]["Parent"], f[2])) or (orig.get((f[8]["Parent"], "span"), []) if f[2] == "exon" else [])
        if (s, e) in cand:
            res[(f[2], "exact")] += 1
        else:
            b = min(cand, key=lambda x: abs(x[0] - s) + abs(x[1] - e))
            res[(f[2], f"start {b[0] - s:+d}, end {b[1] - e:+d}")] += 1
    with open(out, "w") as fo:
        fo.write("# r1.9 exon and CDS boundaries on v5c mapped back to v5 through the correction list (insertions.tsv)\n"
                 "# a shift means the feature ends inside a homopolymer/tandem repeat whose inserted unit can sit on either side\n"
                 "feature\tback_mapping\tfeatures\n")
        for (k, v), n in sorted(res.items()):
            fo.write(f"{k}\t{v}\t{n}\n")
    print(open(out).read())


def rebuild(v5_fa, vcf, bed, v5c_fa, out):
    """Rebuild v5c from the published v5 + the corrections VCF + the masked BED, independently of C3, and compare it with
    <v5c_fa>; when <v5c_fa> does not exist, write the rebuilt genome there instead."""
    import gzip

    def fasta(p):
        seqs, name, buf = {}, None, []
        for line in open(p):
            if line[0] == ">":
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
        seqs[name] = "".join(buf)
        return seqs
    g5, rec, mask = fasta(v5_fa), collections.defaultdict(list), collections.defaultdict(list)
    for line in gzip.open(vcf, "rt") if vcf.endswith(".gz") else open(vcf):
        if line[0] != "#":
            c, pos, _, ref, alt = line.split("\t")[:5]
            rec[c].append((int(pos), ref, alt))
    for line in open(bed):
        c, a, b = line.split("\t")[:3]
        mask[c].append((int(a), int(b)))
    write = not os.path.exists(v5c_fa)
    g5c, same = ({} if write else fasta(v5c_fa)), 0
    fw = open(v5c_fa, "w") if write else None
    for c, seq in g5.items():
        parts, last = [], 0
        for pos, ref, alt in sorted(rec[c]):       # VCF POS is 1-based; REF is the SNV base or the insertion anchor
            i = pos - 1
            assert seq[i:i + len(ref)].upper() == ref.upper() and i >= last, (c, pos)
            parts += [seq[last:i], seq[i] + alt[1:] if len(alt) > len(ref) else alt]
            last = i + len(ref)
        t = "".join(parts) + seq[last:]
        for a, b in mask[c]:
            t = t[:a] + "N" * (b - a) + t[b:]
        if write:
            fw.write(f">{c}\n" + "".join(t[i:i + 60] + "\n" for i in range(0, len(t), 60)))
        same += t == g5c.get(c)
    with open(out, "w") as fo:
        fo.write(f"# v5c rebuilt from the published v5 + {os.path.basename(vcf)} + {os.path.basename(bed)}\n"
                 f"sequences\t{len(g5)}\n" + (f"written_to\t{v5c_fa}\n" if write else f"identical_to_v5c\t{same}\n"))
    print(open(out).read())


if __name__ == "__main__":
    if sys.argv[1] == "realign":
        realign(*sys.argv[2:7])
    elif sys.argv[1] == "backmap":
        backmap(*sys.argv[2:6])
    elif sys.argv[1] == "rebuild":
        rebuild(*sys.argv[2:7])
    else:
        rnaseq(*sys.argv[2:6])
