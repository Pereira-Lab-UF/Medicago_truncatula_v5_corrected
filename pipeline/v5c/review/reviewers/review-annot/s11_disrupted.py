import sys, collections, csv
sys.path.insert(0, ".")
from rv_lib import tsv, fasta
D = sys.argv[1]
genes = {r["gene_id"]: r for r in tsv(D + "/v5c2/assembly/genes.tsv")}
idm = {r["r19_gene_id"]: r for r in tsv(D + "/v5c2/assembly/id_map.tsv")}
chk = {r["gene_id"]: r for r in tsv(D + "/v5c2/r19_cds_check.tsv")}
cands = collections.defaultdict(list)
for r in tsv(D + "/v5c2/refit/refit_candidates.tsv"): cands[r["gene_id"]].append(r)
models = {r["gene_id"]: r for r in tsv(D + "/v5c2/refit/refit_models.tsv")}
log = collections.defaultdict(list)
for r in tsv(D + "/v5c2/assembly/assembly_log.tsv"): log[r["id"]].append((r["step"], r["outcome"], r["detail"]))
IND = {r["gene_id"]: r for r in tsv("/home/user/Medicago_truncatula_v5_fix_gene_description/pipeline/v5c/data/r19_independent_evidence.tsv.gz")}
fate = collections.Counter(); rows = []
for g, c in chk.items():
    if c["status"] not in ("disrupted", "invalid_both"): continue
    m = idm[g]
    tgt = m["v5c_gene_id"]
    fg = genes.get(tgt)
    if tgt != g: f = "piece merged into " + fg["gene_source"]
    else:
        f = fg["gene_source"] + "/" + fg["gene_class"]
    fate[(c["status"], f)] += 1
    rows.append((g, c["status"], f, tgt))
for k, v in sorted(fate.items()): print(v, *k)
# the pseudogenes
ps = [r for r in rows if r[2] == "r1.9/pseudogene"]
print("\npseudogenes from disruption:", len(ps))
why = collections.Counter(); c2 = collections.Counter()
with open("s11_pseudo.tsv", "w") as fo:
    fo.write("gene\tr19_aa\tncbi_category\tncbi_protein\tlegumes\thas_refit_model\tbest_candidate\tlog\tcorrections\tdescription\n")
    for g, st, f, tgt in ps:
        cs = cands.get(g, [])
        best = ""
        if cs:
            b = sorted(cs, key=lambda r: -float(r["identity"]) * float(r["coverage"]))[0]
            best = f"{b['template_kind']} {b['template']} id={b['identity']} cov={b['coverage']} rej={b['rejected']}"
            reasons = {(r["template_kind"], r["rejected"].split("(")[0].strip() or "VALID") for r in cs}
        else: reasons = {("none", "no alignment")}
        valid = [r for r in cs if not r["rejected"]]
        c2["has valid refit candidate" if valid else "no valid refit candidate"] += 1
        i = IND.get(g, {})
        c2[("ncbi", i.get("ncbi_category", "NA"))] += 1
        lg = "; ".join(f"{a}:{b}:{c[:70]}" for a, b, c in log.get(g, []))
        fo.write("\t".join([g, str(len(chk[g]["v5_protein"])), i.get("ncbi_category", ""), i.get("ncbi_protein", ""), i.get("legumes_with_full_length_homolog", ""), str(bool(g in models)),
                            best, lg, chk[g]["corrections_in_cds_detail"][:150], genes[g]["description"][:50]]) + "\n")
for k, v in sorted(c2.items(), key=str): print(v, k)
