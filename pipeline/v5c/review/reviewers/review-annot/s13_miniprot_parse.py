import sys, collections
sys.path.insert(0, ".")
from rv_lib import tsv, fasta, revcomp, xlate
D = sys.argv[1]
reg = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open("mp/regions.tsv")}
RG = fasta("mp/regions.fa"); TP = fasta("mp/templates.faa")
info = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open("s11_pseudo.tsv")}
alns = []; cur = None
for line in open("mp/mp.gff"):
    if line.startswith("##PAF"):
        f = line.rstrip("\n").split("\t")
        tags = {t.split(":")[0]: t.split(":", 2)[2] for t in f[13:]}
        cur = dict(q=f[1], qlen=int(f[2]), qs=int(f[3]), qe=int(f[4]), strand=f[5], t=f[6], ts=int(f[8]), te=int(f[9]), match=int(f[10]), blen=int(f[11]),
                   fs=int(tags.get("fs", 0)), st=int(tags.get("st", 0)), cds=[], cg=tags.get("cg", ""))
        alns.append(cur)
    elif not line.startswith("#"):
        f = line.rstrip("\n").split("\t")
        if len(f) > 8 and f[2] == "CDS": cur["cds"].append((int(f[3]), int(f[4])))
        if len(f) > 8 and f[2] == "stop_codon": cur["stopc"] = True
best = collections.defaultdict(list)
for a in alns:
    g, kind, tid = a["q"].split("|")
    if a["t"] != g: continue
    seq, off, end, strand, s, e = reg[g][1], int(reg[g][2]), int(reg[g][3]), reg[g][4], int(reg[g][5]), int(reg[g][6])
    if a["strand"] != strand: continue
    if a["te"] + off < s or a["ts"] + off > e: continue
    cov = (a["qe"] - a["qs"]) / a["qlen"]; idn = a["match"] / max(1, a["blen"])
    # CDS from gff lines
    nt = "".join(RG[g][x - 1:y] for x, y in sorted(a["cds"])).upper()
    if strand == "-": nt = revcomp(nt)
    p = xlate(nt)
    # stop codon right after?
    segs = sorted(a["cds"])
    if strand == "+": nxt = RG[g][segs[-1][1]:segs[-1][1] + 3].upper()
    else: nxt = revcomp(RG[g][segs[0][0] - 4:segs[0][0] - 1].upper())
    has_stop = nxt in ("TAA", "TAG", "TGA") or p.endswith("*")
    # downstream distance to next in-frame stop
    atg = nt.startswith("ATG")
    clean = a["fs"] == 0 and a["st"] == 0 and "*" not in p[:-1] and len(nt) % 3 == 0
    best[g].append(dict(kind=kind, tid=tid, cov=round(cov, 3), idn=round(idn, 3), fs=a["fs"], st=a["st"], clean=clean, atg=atg, stop=has_stop, aa=len(p), qlen=a["qlen"],
                        cds=",".join(f"{x + off}-{y + off}" for x, y in segs), nintron=len(segs) - 1))
cat = collections.Counter(); out = []
for g in info:
    bs = best.get(g, [])
    full = [b for b in bs if b["clean"] and b["cov"] >= 0.9 and b["idn"] >= 0.9]
    fullx = [b for b in full if b["kind"] != "r19"]
    complete = [b for b in full if b["atg"] and b["stop"]]
    if [b for b in complete if b["kind"] != "r19"]: c = "A clean complete model from RefSeq/v6 protein (ATG..stop, cov>=0.9, id>=0.9, no frameshift)"
    elif complete: c = "B clean complete model from the r1.9 protein only"
    elif fullx: c = "C clean full-length RefSeq/v6 alignment but start or stop missing at the alignment ends"
    elif full: c = "D clean full-length r1.9 alignment but start or stop missing"
    elif [b for b in bs if b["clean"] and b["cov"] >= 0.5]: c = "E clean partial alignment only (cov 0.5-0.9 or id<0.9)"
    elif bs: c = "F every alignment has a frameshift or stop"
    else: c = "G no alignment on the gene strand at the locus"
    cat[c] += 1
    b = sorted(bs, key=lambda b: (-b["clean"], -(b["cov"] * b["idn"])))[:1]
    out.append((c[0], g, info[g][1], info[g][2], info[g][9], b[0] if b else "", info[g][7][:160]))
for k, v in sorted(cat.items()): print(v, k)
print()
for o in sorted(out):
    if o[0] in "ABCD":
        b = o[5]
        print(o[0], o[1], "r19aa=" + o[2], o[3], o[4][:35], f"| {b['kind']} {b['tid']} cov={b['cov']} id={b['idn']} aa={b['aa']}/{b['qlen']} atg={b['atg']} stop={b['stop']} introns={b['nintron']} cds={b['cds'][:60]}", "| log:", o[6], sep="\t")
