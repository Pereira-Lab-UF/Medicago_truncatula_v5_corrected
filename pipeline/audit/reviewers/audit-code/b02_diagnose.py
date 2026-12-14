"""Diagnose the random-stress failures of b01: minimal cases where C3's per-insertion normalisation (done on the sequence
without the other insertions) changes the sequence, and where Mapper.feature() returns a string that is not v5[s:e] plus
the 'inside' insertions."""
import sys, os, random, csv, collections, itertools, shutil, subprocess
sys.path.insert(0, "lib"); sys.path.insert(0, "scripts")
import v5c_lib
PY = sys.executable
def c3(seq, ins, od):
    shutil.rmtree(od, ignore_errors=True); os.makedirs(od)
    open(f"{od}/v5.fa", "w").write(f">x\n{seq}\n")
    with open(f"{od}/corr.tsv", "w") as fo:
        fo.write("tname\ttpos\ttype\tlen\tref\talt\tcorrection_class\n")
        for p, x in ins: fo.write(f"x\t{p}\tINS\t{len(x)}\t\t{x}\tt\n")
    open(f"{od}/red.tsv", "w").write("contig\tmask\nx\tFalse\n")
    subprocess.run([PY, "-B", "lib/C3_genome.py", f"{od}/v5.fa", f"{od}/corr.tsv", f"{od}/red.tsv", od], check=True, capture_output=True)
    return v5c_lib.read_fasta(f"{od}/MtrunA17r5.0c.genome.fa")["x"], v5c_lib.Mapper(f"{od}/insertions.tsv"), list(csv.DictReader(open(f"{od}/insertions.tsv"), delimiter="\t"))
def truth(seq, ins):
    parts, last = [], 0
    for p, x in sorted(ins):
        parts += [seq[last:p], x]; last = p
    return "".join(parts) + seq[last:]
# exhaustive small search: sequences of length 6 over {A,C}, two insertions of 1-2 bases
random.seed(1)
found_g, found_f = [], []
for n in range(3000):
    L = random.randint(5, 9)
    seq = "".join(random.choice("ACG") for _ in range(L))
    k = random.randint(2, 3)
    slots = sorted(random.sample(range(L + 1), k))
    ins = [(p, "".join(random.choice("ACG") for _ in range(random.randint(1, 2)))) for p in slots]
    g, m, ir = c3(seq, ins, "out/synth/diag")
    T = truth(seq, ins)
    if g != T and len(found_g) < 3:
        found_g.append((seq, ins, "C3:", g, "truth:", T, [(r["slot_left"], r["slot_right"], r["seq"]) for r in ir]))
    if g == T:
        Lr = [(int(r["slot_left"]), int(r["slot_right"]), r["seq"]) for r in ir]
        for a in range(L):
            for b in range(a + 1, L + 1):
                fs, fe = m.feature("x", a, b)
                inside = [(pl - a, x) for pl, pr, x in Lr if a < pl and pr < b]
                exp = truth(seq[a:b], inside)
                if g[fs:fe] != exp and len(found_f) < 3:
                    found_f.append((seq, ins, (a, b), "v5c[fs:fe]=", g[fs:fe], "expected", exp, Lr))
    if len(found_g) >= 3 and len(found_f) >= 3: break
print("C3 sequence != raw-slot truth (interacting insertions):")
for x in found_g: print("  ", x)
print("feature() string != v5[s:e] + inside insertions (genome correct):")
for x in found_f: print("  ", x)
shutil.rmtree("out/synth/diag", ignore_errors=True)
