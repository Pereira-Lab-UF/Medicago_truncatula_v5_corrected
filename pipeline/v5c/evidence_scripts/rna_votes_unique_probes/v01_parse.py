#!/usr/bin/env python3
"""Independent cs walk of v6_to_v5.paf (query = v6 1-Mb chunks, target = v5).
Writes v_alns.tsv and v_events.tsv (all primary alignments), and tests the strand convention of cs on '-' alignments
by fetching real bases from both genomes under two hypotheses.
Event coords: v5 tpos 0-based (INS = inserted before tpos); v6 qpos 0-based forward start of the v6 bases (INS/SNV)
or v6 slot (DEL: deleted v5 bases would sit before qpos in v6 forward coords for '+'; for '-' see note).
seq columns are in v5 (+) orientation.
"""
import re, sys, random
sys.path.insert(0, "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/cmp/wf/v5_base_errors_verify")
from fai import Fasta, rc

S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
OUT = S + "/cmp/wf/v5_base_errors_verify/"
v5 = Fasta(S + "/src/inrae/MtrunA17r5.0-20161119-ANR.genome.fasta")
v6 = Fasta(S + "/src/t2t/A17_T2T.v6.0.fa")
tok = re.compile(r"(:[0-9]+|\*[a-z][a-z]|[+\-][a-z]+|~[a-z]{2}[0-9]+[a-z]{2})")
random.seed(7)
fa = open(OUT + "v_alns.tsv", "w")
fe = open(OUT + "v_events.tsv", "w")
fa.write("aid\tqname\tqs\tqe\tstrand\ttname\tts\tte\tmapq\tde\talen\tnm\tprimary\n")
fe.write("aid\ttype\ttname\ttpos\tlen\tv5seq\tv6seq\tqname\tqpos\tstrand\n")
end_ok = end_bad = 0
# hypothesis tests on '-' alignments: SNV query base and INS bases
hyp = {"snv_target_orient": [0, 0], "snv_query_orient": [0, 0], "ins_target_orient": [0, 0], "ins_query_orient": [0, 0],
       "snv_plus": [0, 0], "ins_plus": [0, 0]}
for aid, line in enumerate(open(S + "/cmp/v6_to_v5.paf")):
    f = line.rstrip("\n").split("\t")
    qn, off = f[0].rsplit(":", 1); off = int(off)
    qs, qe = int(f[2]) + off, int(f[3]) + off
    strand, tn, ts, te = f[4], f[5], int(f[7]), int(f[8])
    tags = {x[:2]: x[5:] for x in f[12:]}
    prim = tags.get("tp") == "P"
    fa.write(f"{aid}\t{qn}\t{qs}\t{qe}\t{strand}\t{tn}\t{ts}\t{te}\t{f[11]}\t{tags.get('de')}\t{f[10]}\t{tags.get('NM')}\t{int(prim)}\n")
    if not prim:
        continue
    cs = tags["cs"]
    t = ts
    q = qs if strand == "+" else qe  # for '-', q is exclusive forward end of not-yet-consumed query
    for m in tok.findall(cs):
        op = m[0]
        if op == ":":
            n = int(m[1:]); t += n
            q = q + n if strand == "+" else q - n
        elif op == "*":
            tb, qb = m[1].upper(), m[2].upper()
            if strand == "+":
                qpos = q
                if random.random() < 0.01:
                    r = v6.fetch(qn, qpos, qpos + 1) == qb; hyp["snv_plus"][0 if r else 1] += 1
            else:
                qpos = q - 1
                if random.random() < 0.02:
                    real = v6.fetch(qn, qpos, qpos + 1)
                    hyp["snv_target_orient"][0 if real == rc(qb) else 1] += 1
                    hyp["snv_query_orient"][0 if real == qb else 1] += 1
            fe.write(f"{aid}\tSNV\t{tn}\t{t}\t1\t{tb}\t{qb}\t{qn}\t{qpos}\t{strand}\n")
            t += 1
            q = q + 1 if strand == "+" else q - 1
        elif op == "+":
            s = m[1:].upper(); L = len(s)
            if strand == "+":
                qpos = q
                if random.random() < 0.002:
                    r = v6.fetch(qn, qpos, qpos + L) == s; hyp["ins_plus"][0 if r else 1] += 1
                q += L
            else:
                qpos = q - L
                if random.random() < 0.005:
                    real = v6.fetch(qn, qpos, q)
                    hyp["ins_target_orient"][0 if real == rc(s) else 1] += 1
                    hyp["ins_query_orient"][0 if real == s else 1] += 1
                q -= L
            fe.write(f"{aid}\tINS\t{tn}\t{t}\t{L}\t\t{s}\t{qn}\t{qpos}\t{strand}\n")
        elif op == "-":
            s = m[1:].upper(); L = len(s)
            fe.write(f"{aid}\tDEL\t{tn}\t{t}\t{L}\t{s}\t\t{qn}\t{q}\t{strand}\n")
            t += L
        else:
            raise SystemExit("unexpected op " + m)
    if t == te and q == (qe if strand == "+" else qs):
        end_ok += 1
    else:
        end_bad += 1
print("primary alignments walk end OK", end_ok, "bad", end_bad)
for k, v in hyp.items():
    print(f"{k}: match {v[0]} mismatch {v[1]}")
