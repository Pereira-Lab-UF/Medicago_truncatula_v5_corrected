import sys, csv, collections, gzip, re
sys.path.insert(0, "lib")
from agff import read_gff
csv.field_size_limit(10**9)
S = "/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad"
R = "/home/user/Medicago_truncatula_v5_fix_gene_description"
B = S + "/v5c/bundle/MtrunA17r5.0c_bundle"
V6T = {r["gene_id"]: r for r in csv.DictReader(open(S + "/t2t/out/v6_genes_reviewed.tsv"), delimiter="\t")}
# (a) mis-splicing flag by relation
c = collections.Counter((r["relation_to_v5"], r["gene_class"]) for r in V6T.values() if "mis-splicing" in r["gene_model_flag"])
print("(a) v6 genes whose gene_model_flag contains 'mis-splicing':", dict(c))
# (c) new protein-coding genes: representative protein present in the v6 protein file?
prot = set()
for l in gzip.open(R + "/results/t2t/MtA17_T2T_v6.0.proteins.faa.gz", "rt"):
    if l[0] == ">": prot.add(l[1:].split()[0])
gt = {r["gene_id"]: r for r in csv.DictReader(open(S + "/v5c/assembly/genes.tsv"), delimiter="\t")}
newpc = [g for g, r in gt.items() if r["gene_source"] == "new_from_v6" and r["gene_class"] == "protein_coding"]
miss = [g for g in newpc if V6T[gt[g]["v6_gene_ids"]]["representative_transcript"] not in prot]
print("(c) new protein-coding genes whose v6 representative protein is missing (protein check skipped):", len(miss), miss[:3])
adm = [g for g, r in gt.items() if r["gene_source"] in ("r1.9_merged_v6model", "r1.9_v6model") and V6T[r["v6_gene_ids"]]["representative_transcript"] not in prot]
print("    merged/adopted genes whose v6 representative protein is missing:", len(adm))
cand_nc = collections.Counter(gt[g]["gene_class"] for g in gt if gt[g]["gene_source"] == "new_from_v6" and gt[g]["protein_length"] not in ("0", ""))
print("    new genes with a CDS by class:", dict(cand_nc))
# (g) RNA veto keys: do they match events?
ev = {(r["tname"], int(r["tpos"]), r["type"], int(r["len"])): r for r in csv.DictReader(open(S + "/v5c/events.tsv"), delimiter="\t")}
for p in (R + "/pipeline/v5c/data/rna_votes_nm0.tsv", R + "/pipeline/v5c/data/rna_votes_unique_probes.tsv"):
    rows = list(csv.DictReader(open(p), delimiter="\t"))
    v5v = [r for r in rows if r["verdict"] == "v5"]
    keys = [(r["tname"], int(r["tpos"]), r["type"], int(r["len"])) for r in rows]
    print("(g)", p.split("/")[-1], "rows", len(rows), "keys matching an event:", sum(k in ev for k in keys), "of", len(keys),
          "| verdict v5 rows:", len(v5v), "matching:", sum((r["tname"], int(r["tpos"]), r["type"], int(r["len"])) in ev for r in v5v),
          "| organelle col:", [k for k in rows[0] if "organelle" in k])
# (k) GTF gene_name vs GFF3 Name
gname = {}
for l in gzip.open(B + "/annotation/MtrunA17r5.0c.all.gtf.gz", "rt"):
    if "\tgene\t" in l:
        gname[l.split('gene_id "')[1].split('"')[0]] = l.split('gene_name "')[1].split('"')[0]
d = [(g, gname[g], r["gene_name"]) for g, r in gt.items() if gname[g] != r["gene_name"]]
print("(k) GTF gene_name != gene table/GFF3 Name:", len(d), d[:5])
# (l) literal commas in GFF3 attribute values other than Parent/Dbxref/Ontology_term
cnt = collections.Counter(); exl = []
for l in gzip.open(B + "/annotation/MtrunA17r5.0c.gff3.gz", "rt"):
    if l.startswith("#"): continue
    f = l.rstrip("\n").split("\t")
    for kv in f[8].split(";"):
        k, _, v = kv.partition("=")
        if "," in v and k not in ("Dbxref", "Ontology_term", "Parent"):
            cnt[(f[2], k)] += 1
            if len(exl) < 2: exl.append(kv[:100])
print("(l) attribute values with a literal (unescaped) comma, by (feature, key):", dict(cnt), exl)
pubc = 0
for l in open(S + "/src/inrae/20220708_MtrunA17r5.0-ANR-EGN-r1.9_FunctionalAnnotation/annotation/MtrunA17r5.0-ANR-EGN-r1.9.gff3"):
    if l.startswith("#"): continue
    f = l.rstrip("\n").split("\t")
    if len(f) > 8:
        for kv in f[8].split(";"):
            k, _, v = kv.partition("=")
            if "," in v and k not in ("Dbxref", "Ontology_term", "Parent"): pubc += 1
print("    the same in the published INRAE r1.9 GFF3:", pubc)
# (b) duplicate transcript structures within a gene
fs = read_gff(B + "/annotation/MtrunA17r5.0c.gff3.gz", {"exon", "mRNA", "lnc_RNA", "ncRNA", "pseudogenic_transcript", "tRNA", "rRNA", "pre_miRNA"})
par = {f.get("ID"): f.get("Parent") for f in fs if f.type != "exon"}
ex = collections.defaultdict(list)
for f in fs:
    if f.type == "exon": ex[f.get("Parent")].append((f.start, f.end))
by = collections.defaultdict(collections.Counter)
for t, v in ex.items(): by[par[t]][tuple(sorted(v))] += 1
dup = [(g, n) for g, cc in by.items() for k, n in cc.items() if n > 1]
print("(b) genes with two transcripts of identical exon structure:", len(dup), dup[:3])
chains = collections.defaultdict(collections.Counter)
for t, v in ex.items():
    v = sorted(v); chains[par[t]][tuple((a[1], b[0]) for a, b in zip(v, v[1:]))] += 1
dupc = sum(1 for g, cc in chains.items() for k, n in cc.items() if n > 1)
print("    (gene, intron chain) shared by >1 transcript (allowed for 3'-extension isoforms):", dupc)
