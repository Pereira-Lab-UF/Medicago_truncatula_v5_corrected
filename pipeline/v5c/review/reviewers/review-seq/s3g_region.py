import sys
def get(path, name, a, b):
    seq, on = [], False
    pos = 0
    for line in open(path):
        if line[0] == ">":
            if on: break
            on = line[1:].split()[0] == name
            continue
        if on:
            s = line.strip(); L = len(s)
            if pos + L > a and pos < b:
                seq.append(s[max(0, a - pos):max(0, b - pos)])
            pos += L
            if pos >= b: break
    return "".join(seq).upper()
D = sys.argv[1]
v6 = get(D + "/src/t2t/A17_T2T.v6.0.fa", "chr1", 33660000, 33760000); off6 = 33660000
v5 = get(D + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta", "MtrunA17Chr1", 25800000, 25840000); off5 = 25800000
print(len(v6), len(v5))
# for windows of v5 X (25,810,000..25,824,000), where do exact 31-mers occur in the v6 region?
import collections
idx = collections.defaultdict(list)
K = 31
for i in range(len(v6) - K + 1):
    idx[v6[i:i + K]].append(i + off6)
hits = collections.Counter()
rows = []
for p in range(25808000, 25826000, 250):
    k = v5[p - off5:p - off5 + K]
    rows.append((p, [x - (p + 7861612) for x in idx.get(k, [])]))
for p, h in rows:
    print(p, "offsets of exact 31-mer hits in v6 relative to the collinear position:", h)
