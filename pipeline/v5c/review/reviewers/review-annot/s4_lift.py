#!/usr/bin/env python3
"""independent check of the r1.9 lift (r19_on_v5c2.gff3) and of r19_cds_check.tsv"""
import sys, collections, bisect
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from rv_lib import fasta, attrs, gff, revcomp, xlate, tsv
D = sys.argv[1]
REPO = "/home/user/Medicago_truncatula_v5_fix_gene_description"
V5 = fasta(D + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta")
NEW = fasta(D + "/v5c2/MtrunA17r5.0c2.genome.fa")
masked = {l.split("\t")[0] for l in open(D + "/v5c2/masked_regions.bed")}
ed = collections.defaultdict(list)
for r in tsv(D + "/v5c2/edits.tsv"):
    ed[r["tname"]].append((int(r["left"]), r["kind"], int(r["len"]), r["seq"], int(r["right"])))
sn = collections.defaultdict(dict)
for r in tsv(D + "/v5c2/snvs.tsv"):
    sn[r["tname"]][int(r["pos0"])] = (r["ref"], r["alt"])
# 1. rebuild the genome
bad = 0
for name, s in V5.items():
    if name in masked:
        if set(NEW[name]) != {"N"} or len(NEW[name]) != len(s): print("masked contig not N", name); bad += 1
        continue
    lst = list(s) if (name in sn) else None
    if lst is not None:
        for p, (ref, alt) in sn[name].items():
            if s[p].upper() != ref.upper(): print("SNV ref mismatch", name, p); bad += 1
            lst[p] = alt
        s2 = "".join(lst)
    else:
        s2 = s
    out, c = [], 0
    for left, kind, ln, seq, right in sorted(ed.get(name, []), key=lambda x: (x[0], x[1] != "I")):
        if left < c: print("overlapping edits", name, left); bad += 1
        out.append(s2[c:left])
        if kind == "I":
            out.append(seq); c = left
        else:
            c = left + ln
    out.append(s2[c:])
    r = "".join(out)
    if r.upper() != NEW[name].upper():
        bad += 1; print("REBUILD MISMATCH", name, len(r), len(NEW[name]))
print("genome rebuild from v5 + edits + snvs: mismatching sequences =", bad)
# canonical point map
cm = {}
for name, v in ed.items():
    v = sorted(v, key=lambda x: (x[0], x[1] != "I"))
    pos = [x[0] for x in v]
    cum = [0]
    for x in v: cum.append(cum[-1] + (x[2] if x[1] == "I" else -x[2]))
    cm[name] = (pos, cum, v)
def nedit(name, s0, e0, pad=0):
    """edits whose equivalent placements touch v5 [s0-pad, e0+pad) (0-based)"""
    if name not in cm: return 0
    pos, cum, v = cm[name]
    i = bisect.bisect_left(pos, s0 - pad - 60)
    n = 0
    while i < len(v) and v[i][0] <= e0 + pad:
        l, kind, ln, seq, right = v[i]
        hi = right + (ln if kind == "D" else 0)
        if hi >= s0 - pad and l <= e0 + pad: n += 1
        i += 1
    return n
def nsnv(name, s0, e0):
    return sum(1 for p in sn.get(name, {}) if s0 <= p < e0) if name in sn else 0
snpos = {k: sorted(v) for k, v in sn.items()}
def nsnv(name, s0, e0):
    v = snpos.get(name, [])
    return bisect.bisect_left(v, e0) - bisect.bisect_left(v, s0)
# 2. features (matched by order: r1.9 CDS segments share IDs)
orig_list = []
for n, f, line in gff(REPO + "/results/MtrunA17r5.0-ANR-EGN-r1.9_corrected_descriptions.gff3.gz"):
    a = attrs(f[8])
    orig_list.append((f[2], a.get("ID"), f[0], int(f[3]), int(f[4]), f[6], a.get("Parent")))
c = collections.Counter(); exs = collections.defaultdict(list)
lift = {}
cds_new = collections.defaultdict(list)
tx_gene = {}
gname = {}
i = -1
for n, f, line in gff(D + "/v5c2/r19_on_v5c2.gff3"):
    i += 1
    a = attrs(f[8])
    o = orig_list[i]
    if (f[2], a.get("ID"), a.get("Parent")) != (o[0], o[1], o[6]): c["ERR order/identity mismatch"] += 1; continue
    o = o[2:]
    k = (f[2], a.get("ID"))
    s, e = int(f[3]), int(f[4])
    lift[k] = (f[0], s, e, f[6])
    if f[2] == "gene": gname[a["ID"]] = a.get("locus_tag", a["ID"])
    if f[2] == "mRNA": tx_gene[a["ID"]] = gname[a["Parent"]]
    if f[2] == "CDS": cds_new[a["Parent"]].append((s, e))
    if f[0] != o[0] or f[6] != o[3]: c["seq/strand changed"] += 1
    if f[0] in masked: c["on masked"] += 1; continue
    if f[2] in ("gene", "mRNA", "ncRNA", "tRNA", "rRNA", "pre_miRNA"): continue     # spans recomputed from children
    so = V5[o[0]][o[1] - 1:o[2]].upper(); sn_ = NEW[f[0]][s - 1:e].upper()
    c["child features"] += 1
    if so == sn_: c["identical sequence"] += 1; continue
    ne, ns = nedit(o[0], o[1] - 1, o[2]), nsnv(o[0], o[1] - 1, o[2])
    if ne == 0 and ns == 0:
        c["ERR sequence differs without an edit"] += 1; exs["e"].append((k, o, s, e)); continue
    c[f"differs with edits ({'indel' if ne else ''}{'+' if ne and ns else ''}{'snv' if ns else ''})"] += 1
    c[f"  length change {min(3, max(-3, (e - s) - (o[2] - o[1])))}"] += 1
print("orig features", len(orig_list), "lifted", i + 1)
print(dict(c)); print({k: v[:3] for k, v in exs.items()})
# 3. CDS status with my translation, compared with r19_cds_check
my5 = {r["gene_id"]: r for r in tsv(sys.argv[2])}
p5 = fasta(sys.argv[3])
cc = collections.Counter(); ex2 = collections.defaultdict(list)
rows = {}
tx_strand = {k[1]: v[3] for k, v in lift.items() if k[0] == "mRNA"}
tx_seq = {k[1]: v[0] for k, v in lift.items() if k[0] == "mRNA"}
mynew = {}
for t, segs in cds_new.items():
    gid = tx_gene[t]
    nt = "".join(NEW[tx_seq[t]][a - 1:b] for a, b in sorted(segs)).upper()
    if tx_strand[t] == "-": nt = revcomp(nt)
    p = xlate(nt)
    fl = []
    if set(nt) == {"N"}: fl = ["masked"]
    else:
        if len(nt) % 3: fl.append("len%3")
        if "*" in p[:-1]: fl.append("internal_stop")
        if not nt.startswith("ATG"): fl.append("no_ATG")
        if not p.endswith("*"): fl.append("no_stop")
    mynew[gid] = (",".join(fl) or "ok", p.rstrip("*"), len(nt))
with open(sys.argv[4], "w") as fo:
    fo.write("gene_id\tpipeline_status\tmy_v5\tmy_new\tsame_protein\n")
    for r in tsv(D + "/v5c2/r19_cds_check.tsv"):
        gid = r["gene_id"]
        s5 = my5[gid]["status"]; sN, pN, lN = mynew[gid]
        if r["v5_protein"] != p5.get(gid, ""): cc["ERR v5_protein differs from mine"] += 1
        if sN != "masked" and r["new_protein"] != pN: cc["ERR new_protein differs from mine"] += 1
        same = p5.get(gid, "") == pN
        cc[(r["status"], s5, sN, "same" if same else "diff")] += 1
        fo.write(f"{gid}\t{r['status']}\t{s5}\t{sN}\t{same}\n")
for k, v in sorted(cc.items(), key=str): print(v, k)
