"""Part B: synthetic unit tests of the coordinate machinery (C3 normalisation + chains + VCF, v5c_lib.Mapper point/feature/back,
C9 rebuild). C3 and C9 are the pipeline's own scripts (copied to lib/), run on synthetic inputs."""
import sys, os, random, subprocess, csv, collections, importlib.util, shutil
sys.path.insert(0, "lib")
import v5c_lib
HERE = os.path.abspath(".")
PY = sys.executable
def run_c3(seqs, ins, outdir, snvs=(), masked=()):
    """seqs: {name: str}; ins: list of (name, raw_slot, bases); returns (genome dict, Mapper, outdir)"""
    shutil.rmtree(outdir, ignore_errors=True); os.makedirs(outdir)
    with open(f"{outdir}/v5.fa", "w") as fo:
        for n, s in seqs.items(): fo.write(f">{n}\n{s}\n")
    with open(f"{outdir}/corr.tsv", "w") as fo:
        fo.write("tname\ttpos\ttype\tlen\tref\talt\tcorrection_class\n")
        for n, p, x in ins: fo.write(f"{n}\t{p}\tINS\t{len(x)}\t\t{x}\tt\n")
        for n, p, a in snvs: fo.write(f"{n}\t{p}\tSNV\t1\t{seqs[n][p]}\t{a}\tt\n")
    with open(f"{outdir}/red.tsv", "w") as fo:
        fo.write("contig\tmask\n")
        for n in seqs: fo.write(f"{n}\t{n in masked}\n")
    r = subprocess.run([PY, "-B", "lib/C3_genome.py", f"{outdir}/v5.fa", f"{outdir}/corr.tsv", f"{outdir}/red.tsv", outdir], capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr[-2000:])
    g = v5c_lib.read_fasta(f"{outdir}/MtrunA17r5.0c.genome.fa")
    return g, v5c_lib.Mapper(f"{outdir}/insertions.tsv"), outdir
def truth(seq, ins_here, snv_here=()):
    s = list(seq)
    for p, a in snv_here: s[p] = a
    base = "".join(s); parts, last = [], 0
    for p, x in sorted(ins_here, key=lambda t: t[0]):
        parts += [base[last:p], x]; last = p
    return "".join(parts) + base[last:]
def parse_chain(path):
    ch = {}
    for block in open(path).read().strip().split("\n\n"):
        L = block.strip().split("\n"); h = L[0].split()
        tname, tsize, ts, te, qname, qsize, qs, qe = h[2], int(h[3]), int(h[5]), int(h[6]), h[7], int(h[8]), int(h[10]), int(h[11])
        rows = [list(map(int, l.split())) for l in L[1:]]
        ch[tname] = (tsize, ts, te, qsize, qs, qe, rows)
    return ch
def chain_ok_and_map(c):
    tsize, ts, te, qsize, qs, qe, rows = c
    t, q, m = ts, qs, {}
    for r in rows:
        for k in range(r[0]): m[t + k] = q + k
        t += r[0]; q += r[0]
        if len(r) == 3: t += r[1]; q += r[2]
    return (t == te and q == qe and 0 <= ts <= te <= tsize and 0 <= qs <= qe <= qsize and all(r[0] > 0 for r in rows)), m
fails = collections.Counter(); notes = []
def check(name, cond, info=""):
    if not cond:
        fails[name] += 1
        if fails[name] <= 3: notes.append(f"FAIL {name}: {info}")
    return cond
# ---------------------------------------------------------------- random stress
random.seed(7)
def rseq(n):
    out = []
    while sum(map(len, out)) < n:
        k = random.random()
        if k < 0.35: out.append(random.choice("ACGT") * random.randint(1, 9))          # homopolymers
        elif k < 0.55: out.append("".join(random.choice("ACGT") for _ in range(2)) * random.randint(1, 6))   # dinucleotide repeats
        elif k < 0.65: out.append("".join(random.choice("ACGT") for _ in range(3)) * random.randint(1, 4))
        else: out.append("".join(random.choice("ACGT") for _ in range(random.randint(1, 8))))
    return "".join(out)[:n]
stats = collections.Counter()
for it in range(60):
    seqs = {f"c{i}": rseq(random.randint(300, 900)) for i in range(3)}
    ins = []
    for n, s in seqs.items():
        for _ in range(random.randint(3, 25)):
            p = random.randint(0, len(s))
            k = random.random()
            if k < 0.5 and p > 0: x = s[p - 1]                      # homopolymer extension
            elif k < 0.7 and p > 1: x = s[p - 2:p]                  # repeat unit
            else: x = "".join(random.choice("ACGT") for _ in range(random.randint(1, 4)))
            ins.append((n, p, x))
    # unique raw slots per sequence (minimap2 never reports two insertions at one slot)
    seen, ins2 = set(), []
    for n, p, x in ins:
        if (n, p) not in seen: seen.add((n, p)); ins2.append((n, p, x))
    try:
        g, m, od = run_c3(seqs, ins2, f"out/synth/r{it}")
    except Exception as e:
        check("C3 crashed", False, str(e)[-300:]); continue
    ch = parse_chain(f"{od}/v5_to_v5c.chain")
    insr = list(csv.DictReader(open(f"{od}/insertions.tsv"), delimiter="\t"))
    stats["merged slots"] += len(ins2) - len(insr)
    for n, s in seqs.items():
        here = [(p, x) for nn, p, x in ins2 if nn == n]
        T = truth(s, here)
        check("C3 genome == raw-slot truth", g[n] == T, (it, n))
        okc, cm = chain_ok_and_map(ch[n])
        stats["slot-0 insertions"] += any(int(r["slot_left"]) == 0 for r in insr if r["tname"] == n)
        stats["end insertions"] += any(int(r["slot_left"]) == len(s) for r in insr if r["tname"] == n)
        endins = any(int(r["slot_left"]) == len(s) for r in insr if r["tname"] == n)
        check("chain valid (block sums == header spans)" + (" [insertion at sequence end]" if endins else ""), okc, (it, n, ch[n][:6]))
        for x in range(len(s)):
            y = m.point(n, x)
            check("point(x) base identity", g[n][y] == s[x], (it, n, x))
            check("chain map == point", cm.get(x) == y, (it, n, x, cm.get(x), y))
            check("back(point(x)) == x", m.back(n, y, "start") == x and m.back(n, y, "end") == x, (it, n, x))
        # features
        L = [(int(r["slot_left"]), int(r["slot_right"]), r["seq"]) for r in insr if r["tname"] == n]
        for _ in range(200):
            a, b = sorted(random.sample(range(len(s) + 1), 2))
            if b - a < 1: continue
            fs, fe = m.feature(n, a, b)
            inside = [(pl, x) for pl, pr, x in L if a < pl and pr < b]
            exp = truth(s[a:b], [(pl - a, x) for pl, x in inside])
            check("feature(): v5c[fs:fe] == v5[s:e] + inside insertions", g[n][fs:fe] == exp, (it, n, a, b, inside))
            stray = [(pl, pr) for pl, pr, x in L if (a < pl < b or a < pr < b) and not (a < pl and pr < b)]
            stats["features with boundary-straddling insertion"] += bool(stray)
            # back-lift of the gene-aware lifted feature
            bs, be = m.back(n, fs, "start"), m.back(n, fe - 1, "end") + 1
            ok = (bs, be) == (a, b)
            stats[("back(feature()) == original", ok, bool(stray))] += 1
    # VCF rebuild (C9) on the synthetic genome
    spec = importlib.util.spec_from_file_location("c9", "lib/C9_validate.py"); c9 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c9)
    with open(f"{od}/empty.bed", "w"): pass
    import io, contextlib
    slot0 = any(int(r["slot_left"]) == 0 for r in insr)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            c9.rebuild(f"{od}/v5.fa", f"{od}/corrections.vcf", f"{od}/empty.bed", f"{od}/MtrunA17r5.0c.genome.fa", f"{od}/rebuild.tsv")
        nid = int(open(f"{od}/rebuild.tsv").read().split("identical_to_v5c\t")[1])
        check("C9 rebuild identical" + (" [slot-0 insertion present]" if slot0 else ""), nid == len(seqs), (it, nid))
    except AssertionError as e:
        check("C9 rebuild crashed (AssertionError)" + (" [slot-0 insertion present]" if slot0 else ""), False, (it, str(e)))
    shutil.rmtree(od)
print("random stress:", dict(stats))
# ---------------------------------------------------------------- deterministic edge cases
E = {}
def edge(name, seq, ins, feats, snvs=()):
    g, m, od = run_c3({"x": seq}, [("x", p, x) for p, x in ins], f"out/synth/{name}", snvs=[("x", p, a) for p, a in snvs])
    insr = list(csv.DictReader(open(f"{od}/insertions.tsv"), delimiter="\t"))
    okc, cm = chain_ok_and_map(parse_chain(f"{od}/v5_to_v5c.chain")["x"])
    okb, _ = chain_ok_and_map(parse_chain(f"{od}/v5c_to_v5.chain")["x"])
    vcf = [l.rstrip("\n").split("\t")[:5] for l in open(f"{od}/corrections.vcf") if l[0] != "#"]
    res = {"v5c": g["x"], "insertions": [(r["slot_left"], r["slot_right"], r["seq"]) for r in insr], "chain_fw_valid": okc,
           "chain_bw_valid": okb, "vcf": vcf, "features": {}}
    for a, b in feats:
        fs, fe = m.feature("x", a, b)
        res["features"][(a, b)] = (fs, fe, g["x"][fs:fe], (m.back("x", fs, "start"), m.back("x", fe - 1, "end") + 1))
    spec = importlib.util.spec_from_file_location("c9", "lib/C9_validate.py"); c9 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c9)
    open(f"{od}/empty.bed", "w").close()
    import io, contextlib
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            c9.rebuild(f"{od}/v5.fa", f"{od}/corrections.vcf", f"{od}/empty.bed", f"{od}/MtrunA17r5.0c.genome.fa", f"{od}/rebuild.tsv")
        res["c9_rebuild_identical"] = open(f"{od}/rebuild.tsv").read().strip().split("\t")[-1] == "1"
    except AssertionError as e:
        res["c9_rebuild_identical"] = "CRASH " + str(e)
    E[name] = res
    return res
r = edge("slot0", "AAAACGTTGCA", [(2, "A")], [(0, 4), (4, 11)])
r = edge("slot0_nonhomopolymer", "CGTTGCAAT", [(0, "T")], [(0, 3)])
r = edge("seq_end", "CGTTGCAAAA", [(10, "A")], [(6, 10), (0, 6)])
r = edge("seq_end_nonrep", "CGTTGCAATC", [(10, "G")], [(0, 10)])
r = edge("adjacent", "ACGTACGTAC", [(4, "G"), (5, "T")], [(0, 4), (4, 5), (5, 10), (0, 10)])
r = edge("same_run", "CCAAAAAAGG", [(3, "A"), (6, "A")], [(0, 4), (2, 10)])
# boundaries exactly at / inside the equivalence interval of an A inserted into the run at 3..7 (slots 3..8)
r = edge("boundary", "GCTAAAAATCG", [(5, "A")], [(0, 3), (3, 11), (0, 5), (5, 11), (0, 8), (8, 11), (4, 6), (2, 9)])
# minus-strand CDS whose stop codon (TTA on + = TAA on -) is followed (5' on +) by an A-run: insertion stays outside the CDS
r = edge("minus_stop", "GGAAAATTAGCATGC", [(3, "A")], [(5, 15), (2, 15)])
# splice donor: exon ...CAG | GTAAG (+); a G inserted into the GG run spanning the exon end and intron start
r = edge("donor", "ATGCAGGTAAGT", [(6, "G")], [(0, 6), (6, 12), (0, 12)])
# overlapping equivalence intervals of two insertions (like MtrunA17Chr7:9209387-9209679)
r = edge("overlap_eq", "GCTCTCTCTATATATAG", [(9, "CT"), (10, "TA")], [(0, 9), (9, 17), (0, 17)])
# masked contig: corrections ignored, identity mapping
g, m, od = run_c3({"x": "ACGTACGT", "y": "AAAACCCC"}, [("y", 2, "A")], "out/synth/masked", masked=("y",))
E["masked"] = {"v5c_y": g["y"], "insertions": open(f"{od}/insertions.tsv").read().strip().split("\n")[1:], "point_y_5": m.point("y", 5), "feature_y": m.feature("y", 1, 6)}
for k, v in E.items():
    print("EDGE", k, v)
print("\nfailures:", dict(fails))
for n in notes: print(n)
