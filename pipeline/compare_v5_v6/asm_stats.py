import re, sys
def seqs(path):
    name, buf = None, []
    for line in open(path):
        if line[0] == ">":
            if name: yield name, "".join(buf)
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
    if name: yield name, "".join(buf)
TEL = re.compile(r"(?:CCCTAAA){3,}|(?:TTTAGGG){3,}", re.I)
for path in sys.argv[1:]:
    print("==", path.split("/")[-1])
    tot_n = gaps = 0; contigs = []
    for name, s in seqs(path):
        su = s.upper()
        runs = [(m.start(), m.end()) for m in re.finditer(r"N+", su)]
        nN = sum(e - b for b, e in runs); tot_n += nN; gaps += len(runs)
        # contigs = sequence between N runs
        prev = 0
        for b, e in runs:
            if b > prev: contigs.append(b - prev)
            prev = e
        if len(su) > prev: contigs.append(len(su) - prev)
        def tel(x): return sum(m.end() - m.start() for m in TEL.finditer(x))
        t5, t3 = tel(su[:20000]), tel(su[-20000:])
        gc = (su.count("G") + su.count("C")) / max(1, len(su) - nN)
        lower = sum(1 for c in s[:2000000] if c.islower()) / min(len(s), 2000000)
        print(f"{name}\t{len(s)}\tgaps={len(runs)}\tN={nN}\ttelomere_bp_start20kb={t5}\tend20kb={t3}\tGC={gc:.3f}\tsoftmasked_first2Mb={lower:.2f}")
    contigs.sort(reverse=True); half = sum(contigs) / 2; acc = 0
    for c in contigs:
        acc += c
        if acc >= half: n50 = c; break
    print(f"TOTAL gaps={gaps} N={tot_n} contigs={len(contigs)} contigN50={n50}")
