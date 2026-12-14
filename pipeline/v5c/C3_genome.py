#!/usr/bin/env python3
"""v5c step 3 (release 2): build the corrected genome.

Applies corrections.tsv (C2) to the published v5 genome: base changes, insertions and deletions. The redundant unplaced
contigs are hard-masked. Sequence names and order are those of v5.

Placement. An insertion or deletion inside a repeat can be written at several equivalent positions. Each is placed at
the leftmost one (left-normalised) and its rightmost equivalent position is recorded, so that the gene models can be
lifted gene-aware (v5c_lib.EditMap). Two indels whose placement ranges touch keep the positions of the alignment and get
no range.

Outputs in <out_dir>:
  <name>.genome.fa                 corrected genome
  corrections.vcf                  every applied change in v5 coordinates, sorted, one record per changed stretch
                                   (changes that touch each other are written as one record); C3b compresses and indexes it
  edits.tsv                        tname, kind (I/D), left, right, len, seq, evidence, cluster: the coordinate-changing edits
  snvs.tsv                         tname, pos0, ref, alt, evidence, cluster
  v5_to_<short>.chain, <short>_to_v5.chain   UCSC chain files (CrossMap / liftOver)
  masked_regions.bed, genome_summary.tsv
Usage: C3_genome.py <v5.fa> <corrections.tsv> <redundant_contigs.tsv> <out_dir> <name> <short>
       e.g. name = MtrunA17r5.0c2, short = v5c2
"""
import collections
import csv
import os
import sys

V5, CORR, RED, OUT, NAME, SHORT = sys.argv[1:7]
EVCODE = {"reads": "reads", "Mt4.0": "Mt4.0", "class rule": "class_rule", "long reads": "long_reads"}


def read_fasta(path):
    seqs, order, name, buf = {}, [], None, []
    for line in open(path):
        if line[0] == ">":
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
            order.append(name)
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf)
    return seqs, order


seqs, order = read_fasta(V5)
mask = [r["contig"] for r in csv.DictReader(open(RED), delimiter="\t") if r["mask"] == "True"]
corr = collections.defaultdict(list)
for r in csv.DictReader(open(CORR), delimiter="\t"):
    corr[r["tname"]].append(r)
vcf = open(os.path.join(OUT, "corrections.vcf"), "w")
vcf.write(f"##fileformat=VCFv4.2\n##source={NAME} pipeline/v5c/C3_genome.py\n"
          "##reference=MtrunA17r5.0-20161119-ANR.genome.fasta\n")
for n in order:
    vcf.write(f"##contig=<ID={n},length={len(seqs[n])}>\n")
vcf.write('##INFO=<ID=EVID,Number=.,Type=String,Description="Evidence for the correction: reads (independent A17 read sets), '
          'Mt4.0 (third assembly), class_rule, long_reads (PacBio HiFi reads of the v6 plant carry the v6 haplotype, in a class of '
          'differences that are v5 errors where independent reads decide)">\n'
          '##INFO=<ID=NDIFF,Number=1,Type=Integer,Description="Number of v5/v6 differences written in this record">\n'
          '##INFO=<ID=CLUSTER,Number=.,Type=String,Description="Probe cluster(s) of the read test">\n'
          '##INFO=<ID=SLOTR,Number=1,Type=Integer,Description="Rightmost equivalent 0-based position of a single insertion or deletion">\n'
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
ed_out = open(os.path.join(OUT, "edits.tsv"), "w")
ed_out.write("tname\tkind\tleft\tright\tlen\tseq\tevidence\tcluster\talignment_pos0\n")
snv_out = open(os.path.join(OUT, "snvs.tsv"), "w")
snv_out.write("tname\tpos0\tref\talt\tevidence\tcluster\n")
chains = {f"v5_to_{SHORT}": [], f"{SHORT}_to_v5": []}
new = {}
stats = collections.Counter()
for name in order:
    v5seq = seqs[name].upper()
    L5 = len(v5seq)
    if name in mask:
        assert not corr.get(name), f"{name} is masked but has corrections: they would be listed and not applied"
        new[name] = "N" * L5
        stats["masked_bp"] += L5
        for k in chains:
            chains[k].append(f"chain {L5} {name} {L5} + 0 {L5} {name} {L5} + 0 {L5} {len(chains[k]) + 1}\n{L5}\n")
        continue
    rs = corr.get(name, [])
    s = list(v5seq)
    regions = []                                    # (start, end, replacement, evidence, cluster, slotr): v5 stretch -> new bases
    for r in rs:
        if r["type"] == "SNV":
            p = int(r["tpos"])
            assert s[p] == r["ref"], (name, p, s[p], r["ref"])
            s[p] = r["alt"]
            stats["snv"] += 1
            regions.append((p, p + 1, r["alt"], r["evidence"], r["cluster"], None))
            snv_out.write(f"{name}\t{p}\t{r['ref']}\t{r['alt']}\t{r['evidence']}\t{r['cluster']}\n")
    seq = "".join(s)                                # v5 with the base changes applied (coordinates unchanged)
    ind = []
    for r in rs:
        if r["type"] == "SNV":
            continue
        p, n = int(r["tpos"]), int(r["len"])
        if r["type"] == "INS":
            x = r["alt"]
            pl, xl = p, x
            while pl > 0 and seq[pl - 1] == xl[-1]:
                xl = xl[-1] + xl[:-1]
                pl -= 1
            pr, xr = p, x
            while pr < len(seq) and seq[pr] == xr[0]:
                xr = xr[1:] + xr[0]
                pr += 1
            ind.append(dict(kind="I", p=p, n=n, x=x, l=pl, r=pr, xl=xl, lo=pl, hi=pr, r0=r))
        else:
            assert v5seq[p:p + n] == r["ref"], (name, p, "deletion")
            pl = p
            while pl > 0 and seq[pl - 1] == seq[pl + n - 1]:
                pl -= 1
            pr = p
            while pr + n < len(seq) and seq[pr] == seq[pr + n]:
                pr += 1
            ind.append(dict(kind="D", p=p, n=n, x=r["ref"], l=pl, r=pr, xl=seq[pl:pl + n], lo=pl, hi=pr + n, r0=r))
    ind.sort(key=lambda e: (e["p"], e["kind"] != "I"))
    # two indels whose placement ranges touch: both keep the alignment position, without a range
    changed = True
    while changed:
        changed = False
        for a, b in zip(ind, ind[1:]):
            if a["hi"] >= b["lo"] and not (a.get("fixed") and b.get("fixed")):
                for e in (a, b):
                    if not e.get("fixed"):
                        e["fixed"] = True
                        e["l"] = e["r"] = e["p"]
                        e["xl"] = e["x"]
                        e["lo"], e["hi"] = e["p"], e["p"] + (e["n"] if e["kind"] == "D" else 0)
                        stats["indels placed at the alignment position (ranges touch)"] += 1
                        changed = True
    ind.sort(key=lambda e: (e["l"], e["kind"] != "I"))
    merged = []
    for e in ind:                                   # insertions normalised to the same slot: concatenate
        if merged and e["kind"] == "I" and merged[-1]["kind"] == "I" and merged[-1]["l"] == e["l"]:
            m = merged[-1]
            m["xl"] += e["xl"]
            m["n"] += e["n"]
            m["r"] = max(m["r"], e["r"])
            m["ev"].add(e["r0"]["evidence"])
            m["cl"].add(e["r0"]["cluster"])
            stats["insertions merged at one slot"] += 1
        else:
            e["ev"], e["cl"] = {e["r0"]["evidence"]}, {e["r0"]["cluster"]}
            merged.append(e)
    out, prev = [], 0
    for e in merged:
        assert e["l"] >= prev, (name, e["l"], prev, "overlapping edits")
        out.append(seq[prev:e["l"]])
        if e["kind"] == "I":
            out.append(e["xl"])
            prev = e["l"]
            stats["ins"] += 1
            stats["ins_bp"] += e["n"]
            regions.append((e["l"], e["l"], e["xl"], "+".join(sorted(e["ev"])), "+".join(sorted(e["cl"])), e["r"]))
        else:
            assert seq[e["l"]:e["l"] + e["n"]] == e["xl"]
            prev = e["l"] + e["n"]
            stats["del"] += 1
            stats["del_bp"] += e["n"]
            regions.append((e["l"], e["l"] + e["n"], "", "+".join(sorted(e["ev"])), "+".join(sorted(e["cl"])), e["r"]))
        ed_out.write(f"{name}\t{e['kind']}\t{e['l']}\t{e['r']}\t{e['n']}\t{e['xl']}\t{'+'.join(sorted(e['ev']))}\t"
                     f"{'+'.join(sorted(e['cl']))}\t{e['p']}\n")
    out.append(seq[prev:])
    new[name] = "".join(out)
    # ---- VCF: changed stretches that touch are one record
    regions.sort(key=lambda x: (x[0], x[1]))
    groups = []
    for g in regions:
        if groups and g[0] <= groups[-1][1]:
            a = groups[-1]
            assert g[0] == a[1], (name, g, "overlapping changes")
            groups[-1] = [a[0], max(a[1], g[1]), a[2] + g[2], a[3] | set(g[3].split("+")), a[4] | set(g[4].split("+")), a[5] + 1, None]
        else:
            groups.append([g[0], g[1], g[2], set(g[3].split("+")), set(g[4].split("+")), 1, g[5]])
    for a, b, repl, evs, cls, nd, slotr in groups:
        info = "EVID=" + ",".join(sorted(EVCODE[x] for x in evs)) + f";NDIFF={nd};CLUSTER=" + ",".join(sorted(x for x in cls if x) or ["."])
        ref = v5seq[a:b]
        if len(ref) == 1 and len(repl) == 1:
            vcf.write(f"{name}\t{a + 1}\t.\t{ref}\t{repl}\t.\tPASS\t{info}\n")
            continue
        if slotr is not None:
            info += f";SLOTR={slotr}"
        if a > 0:
            vcf.write(f"{name}\t{a}\t.\t{v5seq[a - 1]}{ref}\t{v5seq[a - 1]}{repl}\t.\tPASS\t{info}\n")
        else:
            vcf.write(f"{name}\t1\t.\t{ref}{v5seq[b]}\t{repl}{v5seq[b]}\t.\tPASS\t{info}\n")
    stats["vcf_records"] += len(groups)
    # ---- chains from the aligned blocks
    blocks, c5, cn = [], 0, 0
    for e in merged:
        if e["l"] > c5:
            blocks.append((c5, cn, e["l"] - c5))
            cn += e["l"] - c5
            c5 = e["l"]
        if e["kind"] == "I":
            cn += e["n"]
        else:
            c5 += e["n"]
    if L5 > c5:
        blocks.append((c5, cn, L5 - c5))
    Ln = len(new[name])
    assert not blocks or blocks[-1][1] + blocks[-1][2] <= Ln
    t0, q0 = blocks[0][0], blocks[0][1]
    t1, q1 = blocks[-1][0] + blocks[-1][2], blocks[-1][1] + blocks[-1][2]
    fw, bw = [], []
    for i, (b5, bn, size) in enumerate(blocks):
        if i == len(blocks) - 1:
            fw.append(f"{size}")
            bw.append(f"{size}")
        else:
            dt = blocks[i + 1][0] - (b5 + size)
            dq = blocks[i + 1][1] - (bn + size)
            fw.append(f"{size}\t{dt}\t{dq}")
            bw.append(f"{size}\t{dq}\t{dt}")
    k1, k2 = f"v5_to_{SHORT}", f"{SHORT}_to_v5"
    chains[k1].append(f"chain {L5} {name} {L5} + {t0} {t1} {name} {Ln} + {q0} {q1} {len(chains[k1]) + 1}\n" + "\n".join(fw) + "\n")
    chains[k2].append(f"chain {L5} {name} {Ln} + {q0} {q1} {name} {L5} + {t0} {t1} {len(chains[k2]) + 1}\n" + "\n".join(bw) + "\n")
vcf.close()
ed_out.close()
snv_out.close()
for k, v in chains.items():
    with open(os.path.join(OUT, f"{k}.chain"), "w") as fo:
        fo.write("\n".join(v) + "\n")
with open(os.path.join(OUT, f"{NAME}.genome.fa"), "w") as fo:
    for name in order:
        x = new[name]
        fo.write(f">{name}\n")
        for i in range(0, len(x), 60):
            fo.write(x[i:i + 60] + "\n")
with open(os.path.join(OUT, "masked_regions.bed"), "w") as fo:
    for name in mask:
        fo.write(f"{name}\t0\t{len(seqs[name])}\tredundant duplicate of v5 chromosome sequence\n")
with open(os.path.join(OUT, "genome_summary.tsv"), "w") as fo:
    fo.write(f"sequence\tv5_length\t{SHORT}_length\tnet_change_bp\n")
    for name in order:
        fo.write(f"{name}\t{len(seqs[name])}\t{len(new[name])}\t{len(new[name]) - len(seqs[name])}\n")
print(dict(stats), "masked contigs:", len(mask))
