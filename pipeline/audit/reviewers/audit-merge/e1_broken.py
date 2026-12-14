#!/usr/bin/env python3
"""E1: independent re-computation of which r1.9 CDS are broken by the v5c corrections.
Own code: raw INRAE r1.9 GFF3 (v5 coordinates), the published v5 genome and the published corrections VCF (v5 coordinates).
Each correction is applied to the v5 CDS sequence directly (no lifting): an insertion (anchor POS, equivalent slots
POS..SLOTR) is inside a CDS segment when every equivalent slot lies inside it; when the slots straddle a segment boundary it
is 'boundary' and placed outside (the project's rule) and, as a sensitivity test, also inside. SNVs inside are applied.
ORF status as the project defines it: 'ok' = length multiple of 3 and no internal stop.
Writes out/e1_broken.tsv"""
import collections, gzip, os, pickle, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *
import pysam

OUT = A + "/out"
r19 = pickle.load(open(OUT + "/r19_models.pkl", "rb"))
fa = pysam.FastaFile(V5_FA)
vcf = collections.defaultdict(list)
with gzip.open(R + "/results/v5c/evidence/corrections_v5_coordinates.vcf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        pos = int(f[1])
        vcf[f[0]].append(dict(pos=pos, ref=f[3], alt=f[4], slotr=int(info.get("SLOTR", pos)), cls=info.get("CLASS", "")))
for c in vcf:
    vcf[c].sort(key=lambda v: v["pos"])
import bisect
vpos = {c: [v["pos"] for v in vs] for c, vs in vcf.items()}


def orf(s):
    if len(s) % 3:
        return "frame"
    p = translate(s)
    return "stop" if "*" in p[:-1] else "ok"


def corrected_cds(ch, segs, strand, boundary_inside=False):
    """apply corrections segment by segment (segments 1-based inclusive, sorted)"""
    out, n_in, n_bd, n_snv = [], 0, 0, 0
    vs = vcf.get(ch, [])
    ps = vpos.get(ch, [])
    for s, e in segs:
        seq = list(fa.fetch(ch, s - 1, e).upper())
        ins_after = collections.defaultdict(str)  # offset (0-based index in seq) after which to insert
        i = bisect.bisect_left(ps, s - 200)
        while i < len(vs) and vs[i]["pos"] <= e + 1:
            v = vs[i]
            i += 1
            if len(v["ref"]) == 1 and len(v["alt"]) == 1:          # SNV
                if s <= v["pos"] <= e:
                    seq[v["pos"] - s] = v["alt"]
                    n_snv += 1
                continue
            ins = v["alt"][1:]
            lo, hi = v["pos"], v["slotr"]      # insertion after base x, x in [lo, hi]
            inside = lo >= s and hi <= e - 1
            outside = hi < s - 1 or lo > e or (hi < s) or (lo >= e and hi >= e and lo > e - 1)
            if inside:
                ins_after[lo - s] += ins
                n_in += 1
            elif not (hi < s - 1 or lo > e):
                # straddles the boundary: slots both inside and outside (x = s-1 means before the first base; x = e after the last)
                if lo <= e - 1 and hi >= s:
                    n_bd += 1
                    if boundary_inside:
                        x = max(lo, s)
                        if x <= e - 1:
                            ins_after[x - s] += ins
        new = []
        for k, b in enumerate(seq):
            new.append(b)
            if k in ins_after:
                new.append(ins_after[k])
        out.append("".join(new))
    cs = "".join(out)
    return (rc(cs) if strand == "-" else cs), n_in, n_bd, n_snv


rows = []
cnt = collections.Counter()
for gid, g in r19.items():
    for t in g["txs"].values():
        if not t["cds"]:
            continue
        ch, st = g["chr"], g["strand"]
        segs = sorted(t["cds"])
        v5 = "".join(fa.fetch(ch, a - 1, b).upper() for a, b in segs)
        v5 = rc(v5) if st == "-" else v5
        c1, n_in, n_bd, n_snv = corrected_cds(ch, segs, st, False)
        c2, _, _, _ = corrected_cds(ch, segs, st, True)
        a, b, b2 = orf(v5), orf(c1), orf(c2)
        pa, pb = translate(v5), translate(c1)
        if a == "ok" and b == "ok":
            stt = "identical" if pa == pb else "changed_ok"
        elif a == "ok":
            stt = "disrupted"
        elif b == "ok":
            stt = "repaired"
        else:
            stt = "invalid_both"
        cnt[stt] += 1
        rows.append(dict(gene_id=gid, tx=t["id"], status=stt, v5_orf=a, v5c_orf=b, v5c_orf_boundary_inside=b2,
                         n_ins_inside=n_in, n_ins_boundary=n_bd, n_snv_inside=n_snv, v5_len=len(v5), v5c_len=len(c1),
                         v5_aa=len(pa.rstrip("*")), first_stop_aa=(pb.find("*") if "*" in pb[:-1] else -1)))
write_tsv(OUT + "/e1_broken.tsv", rows)
print(dict(cnt))
pub = {r["gene_id"]: r for r in tsv(R + "/results/v5c/evidence/r1.9_cds_changed_by_corrections.tsv")}
mine = {r["gene_id"]: r for r in rows if r["status"] != "identical"}
print("published non-identical:", len(pub), "mine:", len(mine))
pc = collections.Counter(r["cds_status_on_corrected_sequence"] for r in pub.values())
mc = collections.Counter(r["status"] for r in mine.values())
print("published:", dict(pc), "mine:", dict(mc))
agree = collections.Counter((pub[g]["cds_status_on_corrected_sequence"] if g in pub else "identical(pub)",
                             mine[g]["status"] if g in mine else "identical(mine)") for g in set(pub) | set(mine))
for k, v in sorted(agree.items()):
    print(v, k)
dis = [r for r in rows if r["status"] == "disrupted"]
print("disrupted: insertion inside", sum(1 for r in dis if r["n_ins_inside"] > 0), "; SNV only", sum(1 for r in dis if r["n_ins_inside"] == 0 and r["n_snv_inside"] > 0),
      "; nothing inside", sum(1 for r in dis if r["n_ins_inside"] == 0 and r["n_snv_inside"] == 0))
print("disrupted whose status depends on boundary placement:", sum(1 for r in dis if r["v5c_orf_boundary_inside"] == "ok"))
