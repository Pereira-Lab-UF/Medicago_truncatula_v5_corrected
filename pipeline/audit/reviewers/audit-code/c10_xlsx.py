import csv, gzip, collections, sys
import openpyxl
csv.field_size_limit(10**9)
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
rows = list(csv.DictReader(gzip.open(B + "/tables/MtrunA17r5.0c_gene_table.tsv.gz", "rt"), delimiter="\t"))
cols = list(rows[0].keys())
mx = max((len(v), k) for r in rows for k, v in r.items())
print("longest field in gene table:", mx, "(Excel cell limit 32767)")
print("fields starting with '=':", sum(1 for r in rows for v in r.values() if v.startswith("=")))
wb = openpyxl.load_workbook(B + "/tables/MtrunA17r5.0c_gene_table.xlsx", read_only=True)
print("sheets:", wb.sheetnames)
exp = {"All genes": rows, "Changed genes": [r for r in rows if r["change"] != "unchanged"],
       "Transcription factors": [r for r in rows if r["dna_binding_tf"] == "yes" or r["dapseq_recommendation"] != ""]}
for sh in wb.sheetnames:
    it = wb[sh].iter_rows(values_only=True)
    hdr = list(next(it))
    n = 0; bad = 0; badcols = collections.Counter()
    for i, row in enumerate(it):
        e = exp[sh][i] if i < len(exp[sh]) else None
        n += 1
        if e is None: bad += 1; continue
        for c, v in zip(hdr, row):
            v = "" if v is None else str(v)
            if v != e[c]:
                badcols[c] += 1
    print(sh, "rows", n, "expected", len(exp[sh]), "header ok:", hdr == cols, "cell mismatches by column:", dict(badcols))
