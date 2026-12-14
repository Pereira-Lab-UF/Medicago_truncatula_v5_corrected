import sys
# split FASTA into fixed windows named <seq>:<start0>; skip windows that are all N
path, out, W = sys.argv[1], sys.argv[2], int(sys.argv[3])
def seqs(path):
    name, buf = None, []
    for line in open(path):
        if line[0] == ">":
            if name: yield name, "".join(buf)
            name, buf = line[1:].split()[0], []
        else: buf.append(line.strip())
    if name: yield name, "".join(buf)
with open(out, "w") as fo:
    for name, s in seqs(path):
        for i in range(0, len(s), W):
            w = s[i:i + W]
            if w.upper().count("N") < len(w):
                fo.write(f">{name}:{i}\n{w}\n")
