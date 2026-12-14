#!/usr/bin/env python3
"""Count genome occurrences of every allele probe (both orientations): stream one sequence at a time as a single line
into grep -F -o (Aho-Corasick). Usage: v19b_uniq.py <fasta> <out>"""
import sys, subprocess
fa, out = sys.argv[1], sys.argv[2]
D = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/cmp/wf/v5_base_errors_verify/"
fo = open(out, "w")
def run(name, buf):
    s = "".join(buf).upper()
    p = subprocess.run(["grep", "-F", "-o", "-f", D + "v_patterns.txt"], input=s + "\n", capture_output=True, text=True, env={"LC_ALL": "C"})
    for l in p.stdout.splitlines(): fo.write(name + "\t" + l + "\n")
name, buf = None, []
for line in open(fa):
    if line[0] == ">":
        if name: run(name, buf)
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
if name: run(name, buf)
fo.close()
