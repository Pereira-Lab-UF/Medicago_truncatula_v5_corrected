import re, sys
def seqs(path):
    name, buf = None, []
    for line in open(path):
        if line[0] == ">":
            if name: yield name, "".join(buf)
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
    if name: yield name, "".join(buf)
# telomeric array: runs of the 7-mer (either orientation), merging runs <=50 bp apart; report the largest within 200 kb of each end
UNIT = re.compile(r"(?:CCCTAAA|TTTAGGG)+", re.I)
for path in sys.argv[1:]:
    print("==", path.split("/")[-1])
    for name, s in seqs(path):
        if len(s) < 5_000_000: continue
        for end, sub, off in (("start", s[:200000], 0), ("end", s[-200000:], len(s) - 200000)):
            runs = [(m.start(), m.end()) for m in UNIT.finditer(sub) if m.end() - m.start() >= 14]
            arrays = []
            for b, e in runs:
                if arrays and b - arrays[-1][1] <= 50: arrays[-1][1] = e
                else: arrays.append([b, e])
            if not arrays: print(f"{name}\t{end}\tnone"); continue
            b, e = max(arrays, key=lambda x: x[1] - x[0])
            dist = b if end == "start" else 200000 - e
            print(f"{name}\t{end}\tlargest_array={e-b} bp\tdistance_from_end={dist} bp")
