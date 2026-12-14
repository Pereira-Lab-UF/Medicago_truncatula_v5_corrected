#!/usr/bin/env python3
"""F: IDs after merging. (1) Does the merged gene keep the ID of the piece whose CDS holds the merged start codon?
(2) Which curated / literature-cited r1.9 genes are now 'merged into' another ID?
Curated names: INRAE r1.9 gene_names.tsv and the LeGOO list (Mt_gene_Acronyms_IDs_latest.xlsx); literature: curated_pubmed
and literature_epmc_mt4 columns of the project's v5 table. Writes out/f1_ids.tsv, out/f1_curated_merged_away.tsv"""
import collections, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from lib import *

OUT = A + "/out"
M = tsv(OUT + "/merges.tsv")
E = {r["merge_id"]: r for r in tsv(OUT + "/merge_evidence.tsv")}
v5t = {r["gene_id"]: r for r in tsv(R + "/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz")}
names = {r["locus_tag"]: r for r in tsv(R19_NAMES)}
legoo = collections.defaultdict(set)
try:
    import openpyxl
    wb = openpyxl.load_workbook(S + "/src/inrae/Mt_gene_Acronyms_IDs_latest.xlsx", read_only=True)
    for ws in wb.worksheets:
        rows = ws.iter_rows(values_only=True)
        hdr = [str(x) for x in next(rows)]
        for row in rows:
            vals = [str(x) for x in row if x is not None]
            ids = [v for v in vals if "MtrunA17_" in v]
            acr = row[0] if row and row[0] else ""
            for v in ids:
                for g in v.replace(",", " ").replace(";", " ").split():
                    if g.startswith("MtrunA17_"):
                        legoo[g].add(str(acr))
    print("LeGOO genes:", len(legoo), "header:", hdr[:8])
except Exception as ex:   # openpyxl only in the project venv
    print("LeGOO not read:", ex)


def segs(s):
    return [tuple(map(int, x.split("-"))) for x in s.split(",") if x]


rows, cnt = [], collections.Counter()
for m in M:
    if m["kind"] == "single-piece replacement":
        continue
    mc = segs(m["merged_cds_v5"])
    start = mc[0][0] if m["strand"] == "+" else mc[-1][1]
    ps = m["pieces"].split(";")
    pcs = [segs(x) for x in m["pieces_cds_v5"].split(" | ")]
    holder = [p for p, c in zip(ps, pcs) if any(a <= start <= b for a, b in c)]
    if not holder:
        five = ps[0]  # pieces are listed 5'->3'
        ok = m["merge_id"] == five
        k = "no piece holds the start codon; 5'-most piece kept" if ok else "no holder; kept ID is not the 5'-most piece"
    else:
        ok = m["merge_id"] in holder
        k = "kept ID = start-codon piece" if ok else "kept ID != start-codon piece"
    cnt[k] += 1
    # is the keeper the 5'-most piece? the most-cited / curated piece?
    rows.append(dict(merge_id=m["merge_id"], kind=m["kind"], start_codon_holder=";".join(holder), five_prime_piece=ps[0], check=k))
write_tsv(OUT + "/f1_ids.tsv", rows)
print(dict(cnt))
# curated / literature genes merged away
cur = []
for m in M:
    for p in m["pieces"].split(";"):
        if p == m["merge_id"]:
            continue
        v = v5t.get(p, {})
        nm = names.get(p, {}).get("acronym", "") or v.get("curated_name", "")
        lg = ",".join(sorted(legoo.get(p, set())))
        pub = names.get(p, {}).get("genePublication", "") or v.get("curated_pubmed", "")
        lit = v.get("literature_epmc_mt4", "")
        if nm or lg or pub or lit:
            e = E.get(m["merge_id"], {})
            cur.append(dict(merged_away=p, merged_into=m["merge_id"], curated_name=nm, legoo=lg, pubmed=pub, literature_mt4=lit[:120],
                            keeper_name=names.get(m["merge_id"], {}).get("acronym", "") or v5t.get(m["merge_id"], {}).get("curated_name", ""),
                            audit_category=e.get("category", ""), homology=e.get("homology_class", "")))
write_tsv(OUT + "/f1_curated_merged_away.tsv", cur)
print("curated/literature genes merged into another ID:", len(cur),
      "| with curated name:", sum(1 for r in cur if r["curated_name"] or r["legoo"]),
      "| with PubMed/EPMC literature:", sum(1 for r in cur if r["pubmed"] or r["literature_mt4"]))
print("  of which in audit category D/C (tandem-duplicate fusions):", sum(1 for r in cur if r["audit_category"][:1] in "DC"))
