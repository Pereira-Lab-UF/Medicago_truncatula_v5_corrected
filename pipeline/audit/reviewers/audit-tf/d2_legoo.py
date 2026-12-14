"""Export LeGOO xlsx to TSV and show entries for the 42 contradicted genes and all MtFIE rows."""
import sys, csv, collections
import openpyxl
X, OUT, F = sys.argv[1:4]
wb = openpyxl.load_workbook(X, read_only=True, data_only=True)
ws = wb.worksheets[0]
rows = list(ws.iter_rows(values_only=True))
hdr = [str(h) for h in rows[2]]
data = [dict(zip(hdr, ["" if v is None else str(v) for v in r])) for r in rows[3:] if any(r)]
with open(OUT + "/legoo.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t"); w.writeheader(); w.writerows(data)
print("LeGOO rows:", len(data))
ids42 = [l.split("\t")[0] for l in open(OUT + "/S5_curated_contradicted.ids.tsv")][1:]
pub = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(OUT + "/S5_curated_contradicted.ids.tsv")}
def find(g):
    return [d for d in data if g in (d[hdr[0]], d[hdr[2]], d[hdr[3]], d[hdr[4]], d[hdr[7]]) or g in d[hdr[4]]]
for g in ids42:
    print(f"\n### {g} | published: {pub[g][1]} | gene_names.tsv: {pub[g][2]} / {pub[g][3]} / {pub[g][4]}")
    for d in find(g):
        print("    LeGOO:", " | ".join(f"{k.split(' (')[0][:12]}={v}" for k, v in d.items() if v))
print("\n\n#### all rows whose acronym contains FIE:")
for d in data:
    if "FIE" in d["ACRONYM"].upper():
        print("   ", " | ".join(f"{k[:14]}={v}" for k, v in d.items() if v))
