#!/usr/bin/env python3
"""v5c step 9 (release 2): validation of the corrected genome and annotation.

realign: differences between v6 and the published v5 (before) and between v6 and the corrected genome (after), in the
         strict 1:1 blocks of each alignment (C1 run on v6_to_v5.paf and on a fresh v6 -> corrected-genome alignment),
         by class; the differences that remain are matched to the differences known before (first-round and extended
         candidates) through the coordinate map -> validation_realignment.tsv
loose:   the same before/after count in all MAPQ-60 primary alignments with divergence < 2 % (the block set of the
         extended candidates; nearly the same sequence before and after, so the two counts are directly comparable)
rnaseq:  the same RNA-seq reads (PRJNA554677, 6 root + 1 shoot libraries, 3 M pairs each) mapped and counted on the
         published v5 (r1.9 counting GTF) and on the corrected genome (its counting GTF) with identical settings
         (pipeline/compare_v5_v6/rnaseq/map_count.sh): mapping and assignment, organelle reads, per-gene concordance
         (r1.9 genes collapsed through the r1.9 -> corrected ID map), differential expression 48 h vs 0 h (pydeseq2)
         -> validation_rnaseq.tsv, validation_rnaseq_genes.tsv
backmap: the r1.9 exon/CDS boundaries on the corrected genome mapped back to v5 through the edit list
         -> validation_backmap.tsv
rebuild: the corrected genome rebuilt from the published v5 + corrections VCF + masked BED, compared with the genome
         that C3 wrote -> validation_rebuild.tsv
mapcheck: the coordinate map (edits.tsv) and the forward chain file tested base by base against both genomes
probes:  every applied correction cluster must carry the v6 haplotype in the corrected genome, and every difference
         that was kept must still carry the v5 haplotype -> validation_corrected_haplotypes.tsv
Usage: C9_validate.py realign <events_v5.tsv> <events_new.tsv> <out.tsv> [<edits.tsv> <v6_to_v5.paf> [<events_all.tsv>]]
       C9_validate.py loose <v6_to_v5.paf> <v6_to_new.paf> <masked contigs tsv> <out.tsv>
       C9_validate.py backmap <edits.tsv> <r1.9 gff3.gz> <corrected gff3> <out.tsv>
       C9_validate.py rebuild <published v5 fasta> <corrections.vcf[.gz]> <masked.bed> <corrected genome fasta> <out.tsv>
                (compares with the corrected FASTA when it exists; otherwise writes the rebuilt genome to that path)
       C9_validate.py mapcheck <v5.fa> <corrected.fa> <edits.tsv> <snvs.tsv> <v5_to_new.chain> <out.tsv>
       C9_validate.py probes <probes.clusters.tsv> <differences_decisions.tsv> <genome_new.counts.tsv> <patterns.tsv> <out.tsv>
       C9_validate.py rnaseq <rnaseq_dir> <id_map.tsv> <genes.tsv> <out_prefix> [label=v5c2]   (pydeseq2 venv python)
"""
import collections
import csv
import os
import sys


def realign(a, b, out, ins=None, paf=None, a_all=None):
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
        fo.write("# differences between v6 and each genome in the strict 1:1 blocks of each alignment (primary, MAPQ 60, divergence < 0.1 %)\n")
        fo.write("difference_class\tv6_vs_published_v5\tv6_vs_corrected\n")
        for k in sorted(set(ca) | set(cb)):
            fo.write(f"{k}\t{ca.get(k, 0)}\t{cb.get(k, 0)}\n")
        fo.write(f"total\t{sum(ca.values())}\t{sum(cb.values())}\n")
        if ins and paf:
            fo.write("\n# remaining differences mapped back to v5 coordinates: do they match a difference known before\n"
                     "# (first-round or extended candidate, within 60 bp)? 'not matched' ones lie either outside the strict blocks\n"
                     "# of the original alignment (sequence that only became alignable at < 0.1 % divergence after correction)\n"
                     "# or inside them (alignment path changed)\n")
            fo.write("type\tmatches_known_difference\tnot_matched_outside_original_strict_blocks\tnot_matched_inside_original_strict_blocks\n")
            for k, v in sorted(novel(a_all or a, b, ins, paf).items()):
                fo.write(f"{k}\t{v[0]}\t{v[1]}\t{v[2]}\n")
    print(open(out).read())


def novel(a, b, ins, paf):
    import bisect
    import os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from v5c_lib import EditMap
    m = EditMap(ins)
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


def loose(paf_a, paf_b, masked_tsv, out, maxde=0.02):
    """Differences in every MAPQ-60 primary alignment with divergence < maxde, before and after. Target sequence that
    two or more such alignments cover (copies that are collapsed in v5) is left out, as in C1 and C1b."""
    import bisect
    import re
    masked = {r["contig"] for r in csv.DictReader(open(masked_tsv), delimiter="\t") if r.get("mask", "True") == "True"}
    tok = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[+\-][a-z]+|~[a-z]{2}[0-9]+[a-z]{2})")

    def count(paf):
        alns = collections.defaultdict(list)
        for line in open(paf):
            f = line.rstrip("\n").split("\t")
            if f[5] in ("MtrunA17CP", "MtrunA17MT") or f[5] in masked:
                continue
            tags = {x[:2]: x[5:] for x in f[12:]}
            if tags.get("tp") != "P" or int(f[11]) != 60 or float(tags["de"]) >= maxde:
                continue
            alns[f[5]].append((int(f[7]), int(f[8]), tags["cs"]))
        c, single = collections.Counter(), 0
        for t, v in alns.items():
            ev = sorted([(a, 1) for a, b, _ in v] + [(b, -1) for a, b, _ in v])
            multi, d, start, cov1, last = [], 0, None, 0, None
            for pos, x in ev:                      # intervals of depth >= 2, and the bases at depth exactly 1
                if d == 1 and last is not None:
                    cov1 += pos - last
                d += x
                last = pos
                if d >= 2 and start is None:
                    start = pos
                elif d < 2 and start is not None:
                    multi.append((start, pos))
                    start = None
            single += cov1
            ms = [m[0] for m in multi]

            def is_multi(p):
                k = bisect.bisect_right(ms, p) - 1
                return k >= 0 and multi[k][0] <= p < multi[k][1]
            for a, b, cs in v:
                p = a
                for tk in tok.findall(cs):
                    if tk[0] == ":":
                        p += int(tk[1:])
                    elif tk[0] == "*":
                        if not is_multi(p):
                            c["single-base"] += 1
                        p += 1
                    elif tk[0] == "+":             # bases in v6 that the target lacks
                        n = len(tk) - 1
                        if not is_multi(p):
                            c[f"insertion in v6, {'1 bp' if n == 1 else '2-49 bp' if n < 50 else '>= 50 bp'}"] += 1
                    elif tk[0] == "-":
                        n = len(tk) - 1
                        if not is_multi(p):
                            c[f"deletion in v6, {'1 bp' if n == 1 else '2-49 bp' if n < 50 else '>= 50 bp'}"] += 1
                        p += n
                    else:                          # intron-like gap (not produced by asm5)
                        p += int(re.search(r"[0-9]+", tk).group(0))
        return c, single
    (ca, la), (cb, lb) = count(paf_a), count(paf_b)
    with open(out, "w") as fo:
        fo.write(f"# differences between v6 and each genome in all primary MAPQ-60 alignments with divergence < {maxde:g},\n"
                 "# over target sequence that exactly one such alignment covers (organelle sequences and the masked\n"
                 "# redundant contigs excluded)\n")
        fo.write("difference_class\tv6_vs_published_v5\tv6_vs_corrected\n")
        for k in sorted(set(ca) | set(cb)):
            fo.write(f"{k}\t{ca.get(k, 0)}\t{cb.get(k, 0)}\n")
        fo.write(f"total\t{sum(ca.values())}\t{sum(cb.values())}\n")
        fo.write(f"target bases covered once\t{la}\t{lb}\n")
        fo.write(f"differences per Mb\t{1e6 * sum(ca.values()) / la:.1f}\t{1e6 * sum(cb.values()) / lb:.1f}\n")
    print(open(out).read())


def probes(clusters, decisions, counts_new, patterns, out):
    """In-silico check of the corrected genome: probe counts (probecount run on the corrected genome itself).
    A correction cluster in which every difference was corrected must show the v6 probe and not the v5 probe; a
    cluster in which every difference was kept must still show the v5 probe."""
    seq = {}
    for line in open(patterns):
        f = line.rstrip("\n").split("\t")
        seq[f[0]] = f[1]
    cnt = {}
    for line in open(counts_new):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and f[1].isdigit():
            cnt[f[0]] = int(f[1])
    by = collections.defaultdict(set)
    for r in csv.DictReader(open(decisions), delimiter="\t"):
        if r.get("probe_cluster"):
            by[r["probe_cluster"]].add("corrected" if r["decision"].startswith("correct") else "kept")
    res = collections.Counter()
    bad = []
    for r in csv.DictReader(open(clusters), delimiter="\t"):
        st = by.get(r["cluster"], set())
        if not st:
            continue
        if r["usable"] != "yes":
            res["cluster without a probe pair (haplotype longer than 130 bp)"] += 1
            continue
        a, b = cnt.get(r["cluster"] + ".v5", 0), cnt.get(r["cluster"] + ".v6", 0)
        if st == {"corrected"}:
            k = "all differences corrected: v6 haplotype present, v5 haplotype " + ("absent" if a == 0 else "also present elsewhere") if b > 0 \
                else "ERROR all corrected but v6 haplotype not found"
        elif st == {"kept"}:
            k = "all differences kept: v5 haplotype present" if a > 0 else "ERROR all kept but v5 haplotype not found"
        else:
            k = "cluster with corrected and kept differences (neither probe expected)"
        res[k] += 1
        if k.startswith("ERROR"):
            bad.append(r["cluster"])
    with open(out, "w") as fo:
        fo.write("# allele probes of every difference cluster counted in the corrected genome itself\n")
        fo.write("outcome\tclusters\n")
        for k, v in sorted(res.items()):
            fo.write(f"{k}\t{v}\n")
        for b in bad[:50]:
            fo.write(f"# ERROR cluster {b}\n")
    print(open(out).read())


def rnaseq(rd, idmap, genes_tsv, prefix, label="v5c2"):
    import numpy as np
    import pandas as pd
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    samples = ["root_0h_r1", "root_0h_r2", "root_0h_r3", "root_48h_r1", "root_48h_r2", "root_48h_r3", "shoot_48h_r1"]
    root = samples[:6]
    rows = []
    for smp in samples:
        for g in ("v5", label):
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
    c5, c5c = counts("v5"), counts(label)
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
    df = pd.DataFrame({"cpm_v5": a, "cpm_corrected": b})
    df["log2_ratio"] = np.log2((df.cpm_corrected + 1) / (df.cpm_v5 + 1))
    df["change"] = genes.reindex(df.index).change
    df["gene_class"] = genes.reindex(df.index).gene_class
    expressed = df[(df.cpm_v5 >= 1) | (df.cpm_corrected >= 1)].copy()
    expressed["group"] = np.where(expressed.change == "unchanged", "unchanged gene model",
                                  np.where(expressed.change.str.contains("merged"), "merged split gene",
                                           np.where(expressed.change.str.contains("replaced|re-annotated"), "model replaced",
                                                    np.where(expressed.change.str.contains("isoform"), "isoforms added", "other change"))))
    grp = expressed.groupby("group").agg(genes=("log2_ratio", "size"), median_log2_ratio=("log2_ratio", "median"),
                                         frac_gt_1_5x=("log2_ratio", lambda x: float(np.mean(np.abs(x) > np.log2(1.5)))),
                                         frac_gt_2x=("log2_ratio", lambda x: float(np.mean(np.abs(x) > 1))))
    new = [g for g in c5c.index if genes.get("gene_source", pd.Series(dtype=str)).get(g, "") == "new_from_v6"]
    mp["genome"] = mp.genome.replace({label: "corrected"})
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
        fo.write("\n# per-gene counts, root samples, corrected annotation vs r1.9 collapsed to its gene IDs (expressed: mean CPM >= 1 on either)\n")
        grp.round(4).to_csv(fo, sep="\t")
        fo.write(f"\n# pearson r of log2(CPM+1), expressed genes\t{np.corrcoef(np.log2(expressed.cpm_v5 + 1), np.log2(expressed.cpm_corrected + 1))[0, 1]:.4f}\n")
        fo.write(f"# new genes (from v6): {len(new)}; expressed (mean CPM >= 1) {int((new_cpm >= 1).sum())}; "
                 f"share of assigned root reads {100 * c5c.loc[new, root].sum().sum() / c5c[root].sum().sum():.3f}%\n")
        fo.write(f"# DE root 48h vs 0h (padj<0.05, |log2FC|>=1): v5 (r1.9 collapsed) {len(s5)}, corrected {len(s5c)}, shared {len(both)}, "
                 f"Jaccard {len(both) / max(1, len(s5 | s5c)):.3f}, log2FC r (shared) {lfc_r:.4f}\n")
    expressed.sort_values("log2_ratio").to_csv(prefix + "_genes.tsv", sep="\t")
    print(open(prefix + ".tsv").read())


def backmap(ins, r19_gff, v5c_gff, out):
    """r1.9 exon/CDS boundaries on the corrected genome mapped back through the edit list: exact, or by how many bases they move."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from v5c_lib import EditMap, read_gff
    m = EditMap(ins)
    orig = collections.defaultdict(list)
    for f in read_gff(r19_gff):
        if f[2] in ("exon", "CDS"):
            for p in f[8].get("Parent", "").split(","):
                orig[(p, f[2])].append((f[3], f[4]))
        elif f[2] in ("ncRNA", "tRNA", "rRNA", "pre_miRNA", "mRNA"):   # r1.9 small RNAs have no exon lines
            orig[(f[8]["ID"], "span")].append((f[3], f[4]))
    feats = read_gff(v5c_gff)
    r19tx = {f[8]["ID"] for f in feats if f[1] == "INRAE_r1.9" and "Parent" in f[8] and f[2] not in ("exon", "CDS")}
    # transcripts whose CDS this work changed on purpose (re-fitted or entered by hand) are not r1.9 features any more
    own = {f[8]["ID"] for f in feats if f[8].get("ID") in r19tx and ("re-fitted" in f[8].get("evidence", "") or "in this work" in f[8].get("evidence", ""))}
    res = collections.Counter()
    for f in feats:
        if f[2] not in ("exon", "CDS") or f[8].get("Parent") not in r19tx:
            continue
        if f[8]["Parent"] in own:
            res[(f[2], "not compared: model changed in this work (CDS re-fitted, added, or read through into the adjacent gene)")] += 1
            continue
        s = m.back(f[0], f[3] - 1, "start") + 1
        e = m.back(f[0], f[4] - 1, "end") + 1
        cand = orig.get((f[8]["Parent"], f[2])) or (orig.get((f[8]["Parent"], "span"), []) if f[2] == "exon" else [])
        if not cand:
            res[(f[2], "no such feature in r1.9")] += 1
        elif (s, e) in cand:
            res[(f[2], "exact")] += 1
        else:
            b = min(cand, key=lambda x: abs(x[0] - s) + abs(x[1] - e))
            res[(f[2], f"start {b[0] - s:+d}, end {b[1] - e:+d}")] += 1
    with open(out, "w") as fo:
        fo.write("# r1.9 exon and CDS boundaries on the corrected genome mapped back to v5 through the edit list (edits.tsv)\n"
                 "# a shift means that the feature ends inside a homopolymer or tandem repeat in which a base was inserted or\n"
                 "# deleted: the edit is written at the leftmost equivalent position, the feature keeps its length and sequence,\n"
                 "# and its last base maps back to the neighbouring identical base\n"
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
        for pos, ref, alt in sorted(rec[c]):       # VCF POS is 1-based; every record replaces REF by ALT
            i = pos - 1
            assert seq[i:i + len(ref)].upper() == ref.upper() and i >= last, (c, pos)
            parts += [seq[last:i].upper(), alt]
            last = i + len(ref)
        t = "".join(parts) + seq[last:].upper()
        for a, b in mask[c]:
            t = t[:a] + "N" * (b - a) + t[b:]
        if write:
            fw.write(f">{c}\n" + "".join(t[i:i + 60] + "\n" for i in range(0, len(t), 60)))
        same += t == g5c.get(c)
    with open(out, "w") as fo:
        fo.write(f"# corrected genome rebuilt from the published v5 + {os.path.basename(vcf)} + {os.path.basename(bed)}\n"
                 f"sequences\t{len(g5)}\n" + (f"written_to\t{v5c_fa}\n" if write else f"identical_to_corrected_genome\t{same}\n"))
    print(open(out).read())


def mapcheck(v5_fa, new_fa, edits, snvs, chain_fw, out, n=400000):
    """EditMap (edits.tsv) and the forward chain against the two genomes: every tested v5 base must map to the same base
    in the corrected genome (or to the corrected base at an SNV), back-mapping must return it, deleted bases must have
    no image, and the chain file must give the same position."""
    import bisect
    import random
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from v5c_lib import EditMap, read_fasta
    m = EditMap(edits)
    g5, gn = read_fasta(v5_fa), read_fasta(new_fa)
    snv = {(r["tname"], int(r["pos0"])): r["alt"] for r in csv.DictReader(open(snvs), delimiter="\t")}
    ch = {}
    cur = None
    for line in open(chain_fw):
        f = line.split()
        if not f:
            continue
        if f[0] == "chain":
            cur = ch.setdefault(f[2], [])
            t, q = int(f[5]), int(f[10])
        else:
            size = int(f[0])
            cur.append((t, q, size))
            if len(f) == 3:
                t += size + int(f[1])
                q += size + int(f[2])
    random.seed(1)
    res = collections.Counter()
    names = [k for k in g5 if set(gn[k]) != {"N"}]
    edits_by = collections.defaultdict(list)
    for r in csv.DictReader(open(edits), delimiter="\t"):
        edits_by[r["tname"]].append((int(r["left"]), r["kind"], int(r["len"])))
    tests = []
    for t in names:                                   # both sides of every 20th edit, plus random positions
        for i, (l, k, ln) in enumerate(edits_by.get(t, [])):
            if i % 20 == 0:
                tests += [(t, x) for x in range(max(0, l - 3), min(len(g5[t]), l + ln + 3))]
    tot = sum(len(g5[t]) for t in names)
    for t in names:
        tests += [(t, random.randrange(len(g5[t]))) for _ in range(int(n * len(g5[t]) / tot))]
    for t, x in tests:
        y = m.point(t, x)
        deleted = any(l <= x < l + ln for l, k, ln in edits_by.get(t, [])[max(0, bisect.bisect_left(edits_by[t], (x - 60,)) if t in edits_by else 0):
                                                                           (bisect.bisect_right(edits_by[t], (x + 1,)) if t in edits_by else 0)] if k == "D")
        if y is None:
            res["deleted base without image: ok" if deleted else "ERROR: base lost"] += 1
            continue
        if deleted:
            res["ERROR: deleted base has an image"] += 1
            continue
        want = snv.get((t, x), g5[t][x].upper())
        res["base identical" if gn[t][y].upper() == want else "ERROR: base differs"] += 1
        res["back-mapping ok" if m.back(t, y, "start") == x else "ERROR: back-mapping"] += 1
        bl = ch[t]
        i = bisect.bisect_right(bl, (x, 10 ** 12, 0)) - 1
        ok = i >= 0 and bl[i][0] <= x < bl[i][0] + bl[i][2] and bl[i][1] + (x - bl[i][0]) == y
        res["chain agrees" if ok else "ERROR: chain differs"] += 1
    with open(out, "w") as fo:
        fo.write("# coordinate map (edits.tsv) and forward chain tested against the published and the corrected genome\n")
        fo.write(f"positions_tested\t{len(tests)}\n")
        for k, v in sorted(res.items()):
            fo.write(f"{k}\t{v}\n")
    print(open(out).read())
    assert not any(k.startswith("ERROR") for k in res), res


if __name__ == "__main__":
    if sys.argv[1] == "realign":
        realign(*sys.argv[2:8])
    elif sys.argv[1] == "loose":
        loose(*sys.argv[2:6])
    elif sys.argv[1] == "probes":
        probes(*sys.argv[2:7])
    elif sys.argv[1] == "backmap":
        backmap(*sys.argv[2:6])
    elif sys.argv[1] == "rebuild":
        rebuild(*sys.argv[2:7])
    elif sys.argv[1] == "mapcheck":
        mapcheck(*sys.argv[2:8])
    else:
        rnaseq(*sys.argv[2:7])
