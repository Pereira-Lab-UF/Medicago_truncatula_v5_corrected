#!/usr/bin/env python3
"""Test A: recount split-gene merges, replaced models and the 191 broken models from the published files.
Usage: a_recount.py <repo> <outdir>"""
import collections, csv, gzip, re, sys, os
R, OUT = sys.argv[1:3]
E = f"{R}/results/v5c/evidence"
csv.field_size_limit(10**9)

def tsv(p):
    op = gzip.open if p.endswith('.gz') else open
    return list(csv.DictReader(op(p, 'rt'), delimiter='\t'))

out = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ---- split_genes_merged.tsv
sm = tsv(f"{E}/split_genes_merged.tsv")
say("split_genes_merged rows:", len(sm))
c = collections.Counter(r['change'] for r in sm)
say("by change:", dict(c))
pieces = collections.Counter()
npieces = collections.Counter()
allp = []
for r in sm:
    p = [x for x in r['merged_from'].split(';') if x]
    pieces[r['change']] += len(p)
    npieces[(r['change'], len(p))] += 1
    allp += p
    if r['gene_id'] not in p:
        say("  WARNING merged id not among pieces:", r['gene_id'], r['merged_from'])
say("pieces by change:", dict(pieces), "total", sum(pieces.values()), "distinct", len(set(allp)))
say("n pieces distribution:", sorted(npieces.items()))
dup = [k for k, v in collections.Counter(allp).items() if v > 1]
say("pieces listed in >1 merge:", len(dup), dup[:5])

# ---- id_map
im = tsv(f"{R}/results/v5c/tables/id_map_r1.9_to_v5c.tsv.gz")
say("id_map rows:", len(im))
fate = collections.Counter()
mi = collections.defaultdict(list)
for r in im:
    f = r['fate']
    if f.startswith('merged into'):
        fate['merged into'] += 1
        mi[r['v5c_gene_id']].append(r['r19_gene_id'])
    elif 'merged split gene' in f:
        fate['merged split gene (kept id)'] += 1
    elif 'model rebuilt from RefSeq' in f:
        fate['rebuilt (kept id)'] += 1
    elif f.startswith('removed'):
        fate['removed'] += 1
    elif f == 'unchanged':
        fate['unchanged'] += 1
    else:
        fate['other change'] += 1
say("id_map fates:", dict(fate))
# consistency between id_map and split table
smi = {r['gene_id']: set(x for x in r['merged_from'].split(';') if x) for r in sm}
bad = 0
for gid, ps in smi.items():
    others = ps - {gid}
    if set(mi.get(gid, [])) != others:
        bad += 1
        if bad <= 5:
            say("  id_map mismatch", gid, sorted(others), sorted(mi.get(gid, [])))
say("merges whose 'merged into' set in id_map != merged_from minus keeper:", bad)
extra = set(mi) - set(smi)
say("'merged into' targets that are not in split table:", len(extra), sorted(extra)[:10])

# ---- GFF3
gff_genes = {}
op = gzip.open(f"{R}/results/v5c/annotation/MtrunA17r5.0c.gff3.gz", 'rt')
for line in op:
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    if f[2] in ('gene', 'pseudogene', 'ncRNA_gene', 'transposable_element_gene'):
        a = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
        gff_genes[a['ID']] = (f, a)
say("GFF3 genes:", len(gff_genes))
src = collections.Counter(a.get('gene_source', '') for f, a in gff_genes.values())
say("GFF3 gene_source:", dict(src))
mg = {gid: a for gid, (f, a) in gff_genes.items() if a.get('gene_source') == 'r1.9_merged_v6model'}
chg = collections.Counter(a.get('change', '') for a in mg.values())
say("GFF3 merged genes by change:", dict(chg))
npc = sum(len([x for x in a.get('merged_from', '').split('%3B') + a.get('merged_from', '').split(';') if x.startswith('Mtrun')]) for a in mg.values())
# merged_from may be URL-encoded
def mf(a):
    v = a.get('merged_from', '').replace('%3B', ';').replace('%2C', ',')
    return [x for x in re.split('[;,]', v) if x]
say("GFF3 merged genes:", len(mg), "pieces:", sum(len(mf(a)) for a in mg.values()))
diff = set(mg) ^ set(smi)
say("GFF merged set vs split table symmetric diff:", len(diff))
bad = [g for g in mg if set(mf(mg[g])) != smi.get(g)]
say("GFF merged_from != split table merged_from:", len(bad), bad[:3])
cls = collections.Counter((gff_genes[g][0][2], gff_genes[g][1].get('gene_class')) for g in mg)
say("GFF merged genes type/class:", dict(cls))

# ---- decisions
dec = tsv(f"{E}/annotation_decisions.tsv.gz")
c = collections.Counter((r['step'], r['outcome']) for r in dec)
say("decisions:", sorted(c.items()))
rej = collections.Counter(re.sub(r'MtrunA17\S+|MtA17v6\S+|[0-9.]+', '#', r['detail'])[:70] for r in dec if r['step'] == 'merge' and r['outcome'] != 'accepted')
say("merge rejected/skipped reasons:")
for k, v in rej.most_common():
    say(f"   {v:4d} {k}")
acc = [r for r in dec if r['step'] == 'merge' and r['outcome'] == 'accepted']
single = [r for r in acc if 'replaces the model of' in r['detail']]
partial = [r for r in acc if 'pieces not covered' in r['detail'] and 'replaces the model' not in r['detail']]
say("merge accepted:", len(acc), "of which single-piece replacement:", len(single), "partial cover:", len(partial))
for r in single + partial:
    say("   ", r['id'], r['detail'])

# ---- models_replaced
mr = tsv(f"{E}/models_replaced.tsv")
say("models_replaced rows:", len(mr), dict(collections.Counter(r['change'] for r in mr)))

# ---- r1.9 cds changed
cc = tsv(f"{E}/r1.9_cds_changed_by_corrections.tsv")
say("cds_changed rows:", len(cc), dict(collections.Counter(r['cds_status_on_corrected_sequence'] for r in cc)))
dis = [r for r in cc if r['cds_status_on_corrected_sequence'] == 'disrupted']
f3 = collections.Counter()
for r in dis:
    f = r['fate_in_v5c']
    if 'replaced by the v6 model' in f:
        f3['replaced'] += 1
    elif f.startswith('merged into') or 'merged split gene' in f or 'rebuilt' in f:
        f3['merged'] += 1
    elif 'kept as non-coding' in f:
        f3['pseudogene'] += 1
    else:
        f3['other: ' + f[:50]] += 1
say("fates of disrupted:", dict(f3))
# fates from the GFF/id_map as an independent route
imd = {r['r19_gene_id']: r for r in im}
f4 = collections.Counter()
for r in dis:
    g = r['gene_id']
    fm = imd[g]['fate']
    if fm.startswith('merged into'):
        f4['merged (piece)'] += 1
    elif g in mg:
        f4['merged (keeper)'] += 1
    elif g in gff_genes:
        a = gff_genes[g][1]
        f4[(gff_genes[g][0][2], a.get('gene_class'), a.get('gene_source'))] += 1
    else:
        f4['absent: ' + fm[:40]] += 1
say("fates of disrupted via id_map + GFF:", dict(f4))
# CDS insertions count
ins = collections.Counter(int(r['insertions_in_cds']) > 0 for r in dis)
say("disrupted with >=1 insertion counted in CDS:", dict(ins))

# ---- 221 broken relative to v6
b221 = tsv(f"{R}/results/v5_vs_v6/v5_genes_with_cds_errors.tsv")
say("v5_genes_with_cds_errors rows:", len(b221), "distinct genes:", len({r[list(r)[0]] for r in b221}))
say("columns:", list(b221[0].keys()))
open(os.path.join(OUT, 'a_recount.txt'), 'w').write("\n".join(out) + "\n")
