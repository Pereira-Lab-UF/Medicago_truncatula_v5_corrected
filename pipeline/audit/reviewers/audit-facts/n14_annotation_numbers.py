# Recompute annotation numbers of report sections 1, 2.3, 3.1-3.5, 4.6 from committed tables.
import sys, csv, gzip, collections, re
R = sys.argv[1]; E = R + '/results/v5c/evidence/'; T = R + '/results/v5c/tables/'
rd = lambda p: list(csv.DictReader((gzip.open(p, 'rt') if p.endswith('.gz') else open(p)), delimiter='\t'))
v5 = rd(R + '/results/MtrunA17r5.0-ANR_gene_descriptions.tsv.gz')
r19 = [r for r in v5 if r['release'] != 'r1.6_only']
print('r1.9 genes', len(r19), ' r1.9 protein-coding', sum(r['biotype'] == 'protein_coding' for r in r19), ' biotypes', collections.Counter(r['biotype'] for r in r19))
pc19 = {r['gene_id'] for r in r19 if r['biotype'] == 'protein_coding'}
masked = {'MtrunA17Chr0c%02d' % i for i in (12, 19, 20, 22, 27, 28, 29, 30, 31, 32)}
onm = [r for r in r19 if r['chr'] in masked]
print('2.3: r1.9 genes on the 10 masked contigs', len(onm), collections.Counter(r['biotype'] for r in onm))
idm = rd(T + 'id_map_r1.9_to_v5c.tsv.gz'); fate = {r['r19_gene_id']: r for r in idm}
print('   their fates:', collections.Counter(re.sub(r' MtrunA17\S+', '', fate[r['gene_id']]['fate']) for r in onm))
rem = rd(E + 'r1.9_genes_removed_or_merged.tsv'); print('removed_or_merged rows', len(rem), collections.Counter(re.sub(r' MtrunA17\S+', '', r['fate']) for r in rem))
# 3.1 CDS check
cds = rd(E + 'r1.9_cds_changed_by_corrections.tsv')
print('3.1 cds table rows', len(cds), collections.Counter(r['cds_status_on_corrected_sequence'] for r in cds))
br = [r for r in cds if r['cds_status_on_corrected_sequence'] not in ('changed_ok', 'invalid_both')]
print('   broken status values', collections.Counter(r['cds_status_on_corrected_sequence'] for r in br), ' fates', collections.Counter(re.sub(r' MtrunA17\S+', '', r['fate_in_v5c']) for r in br))
print('   genes in cds table', len({r['gene_id'] for r in cds}), ' pc genes total', len(pc19), ' => identical =', len(pc19) - len({r['gene_id'] for r in cds}))
# fate of the 104 pseudogenes in v6 (v6 classes)
rec = {r['gene_id']: r for r in rd(E + 'r1.9_coding_genes_reclassified.tsv')}
ps104 = [r['r19_gene_id'] for r in idm if r['fate'].startswith('CDS disrupted by sequence correction')]
print('   104-check', len(ps104), ' v6 classes of these:', collections.Counter((rec[g]['v6_classes'] if g in rec else 'NA') for g in ps104).most_common(12))
# 3.2 merges
mg = rd(E + 'split_genes_merged.tsv'); ch = collections.Counter(r['change'] for r in mg)
pieces = collections.Counter(); 
for r in mg: pieces[r['change']] += len(r['merged_from'].split(';'))
print('3.2 merged genes', len(mg), dict(ch), ' pieces', dict(pieces), ' total pieces', sum(pieces.values()))
print('   merged-into fates', sum(1 for r in idm if r['fate'].startswith('merged into')), ' merged split gene fates', sum(1 for r in idm if r['fate'] == 'merged split gene'), ' rebuilt fates', sum(1 for r in idm if r['fate'] == 'model rebuilt from RefSeq protein'))
# 3.3 new genes
ng = rd(E + 'new_genes.tsv'); print('3.3 new genes', len(ng), collections.Counter(r['gene_class'] for r in ng))
print('   ncRNA reannotated', len(rd(E + 'ncrna_reannotated_as_coding.tsv')), ' models_replaced rows', len(rd(E + 'models_replaced.tsv')), collections.Counter(r['change'] for r in rd(E + 'models_replaced.tsv')))
# 3.4 reclassified table
print('3.4 reclassified rows', len(rec), collections.Counter(r['gene_class'] for r in rec.values()))
print('   pc19 not in reclassified/disrupted etc. -> v5c classes of r1.9 pc genes via id map:')
cls = collections.Counter()
for g in pc19:
    f = fate.get(g, {}).get('fate', 'NA'); cls[re.sub(r' MtrunA17\S+', '', re.sub(r'^\d+ isoform\(s\) added.*', 'isoforms added', f))] += 1
for k, v in cls.most_common(): print('     ', v, k)
# 3.5 isoforms
iso = rd(E + 'isoforms_added.tsv'); n = sum(int(r['n_transcripts']) - 1 for r in iso)
print('3.5 genes with isoforms added', len(iso), ' isoforms added (n_transcripts-1)', n)
gt = rd(T + 'MtrunA17r5.0c_gene_table.tsv.gz')
print('gene table rows', len(gt), ' classes', collections.Counter(r['gene_class'] for r in gt), ' sources', collections.Counter(r['gene_source'] for r in gt))
print('   genes with >1 transcript', sum(int(r['n_transcripts']) > 1 for r in gt), ' total transcripts', sum(int(r['n_transcripts']) for r in gt))
print('   unchanged fate', sum(1 for r in idm if r['fate'] == 'unchanged'), ' id map rows', len(idm))
# 4.6 partial models
for g in ['MtrunA17_Chr8g0369351', 'MtrunA17_Chr8g0369361', 'MtrunA17_Chr3g0108441', 'MtrunA17_Chr4g0017131', 'MtrunA17_Chr7g0222011', 'MtrunA17_Chr4g0065621', 'MtrunA17_Chr7g0237071']:
    r = next((x for x in v5 if x['gene_id'] == g), None)
    print('4.6', g, r['protein_length'] if r else None, (r['curated_name'] if r else ''), '|', (r['corrected_description'][:60] if r else ''), '|', fate.get(g, {}).get('fate'), '|', (rec[g]['v6_classes'] if g in rec else ''))
