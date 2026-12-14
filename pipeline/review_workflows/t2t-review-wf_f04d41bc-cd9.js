export const meta = {
  name: 't2t-review',
  description: 'Three-step expert review (reviewer, skeptic, judge) of A17 T2T v6.0 gene-model cards',
  phases: [
    { title: 'Review', detail: 'reviewer A decides class, description, TF call per card' },
    { title: 'Skeptic', detail: 'independent skeptic tries to refute every row' },
    { title: 'Judge', detail: 'tie-break on overturned rows' },
  ],
}
const REPO = '/home/user/Medicago_truncatula_v5_fix_gene_description'
const S = '/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad'
const R = S + '/t2t/review'
const W6 = S + '/t2t/work'
const W5 = S + '/work'
const set = args.set
const LOCAL = `Optional local evidence for ambiguous cards (read-only; use grep/awk/python with -I):
- ${S}/t2t/out/v6_genes.tsv: the v6 gene table (one row per gene_id on the card).
- ${W6}/gene_evidence.tsv: per EviAnn gene, the protein key used for evidence (column evidence_key), transcripts, v5 overlaps.
- DIAMOND hits (outfmt 6 + qlen slen stitle) keyed by evidence key: ${W6}/hits_sprot.tsv, hits_ath.tsv, hits_ncbi.tsv, hits_planttfdb.tsv (v6 protein keys start with 'p' or 'rp_'), and ${W5}/hits_*.tsv (keys are v5 gene IDs MtrunA17_...).
- Pfam: ${W6}/pfam_domains.tsv and ${W5}/pfam_domains.tsv. Proteins: ${W6}/proteins.faa, ${W5}/proteins.faa.
- v5 corrected table: ${W5}/final.tsv. miniprot results: ${S}/t2t/mp/mp_results.tsv.
Do not modify any file except the one output file named below. Do not browse the web.`

const COUNT = { type: 'object', properties: { rows: { type: 'integer' }, revised: { type: 'integer' }, uncertain: { type: 'integer' } }, required: ['rows', 'revised'] }
const SK = { type: 'object', properties: { rows: { type: 'integer' }, overturned_ids: { type: 'array', items: { type: 'string' } } }, required: ['rows', 'overturned_ids'] }
const JU = { type: 'object', properties: { rows: { type: 'integer' } }, required: ['rows'] }

const results = await pipeline(
  args.batches,
  b => agent(`You are Reviewer A in an expert review of gene models on the Medicago truncatula A17 T2T v6.0 genome.
1. Read ${REPO}/docs/review/T2T_GUIDELINES.md (task, classes, output format) and the sections "Output" conventions for descriptions and "TF rules of thumb" in ${REPO}/docs/review/GUIDELINES.md.
2. Read your batch of cards: ${R}/${set}_cards/${b}.md (each card starts with "### <gene_id>").
3. For EVERY card decide gene_class, final_description, dna_binding_tf, tf_family and write a rationale, following the guidelines.
${set === 'val' ? 'This batch is a random validation sample of genes whose class was decided by refined rules (some were called protein-coding, others pseudogene, gene fragment, transposon or unsupported ORF). Judge each call on its own evidence: is the gene_class right, and is the description right?' : set.startsWith('tfx') ? 'This batch holds genes whose v5 label (a TF, a TF-like name, or a v5 TF at the locus) was transferred, but whose v6 model the pipeline classified as NOT protein-coding (pseudogene, transposable element, gene fragment, partial model, read-through or unsupported ORF). These calls decide whether a TF is excluded from a DAP-seq panel, so check carefully whether the class is right: is this a real, intact TF gene (then gene_class protein_coding with the right TF family) or a disabled / partial / transposon copy?' : set === 'tf' ? 'This batch holds genes whose description was recomputed for v6 (changed, merged, rebuilt or new models) and that are TF calls, have TF-like names, or overlap a v5 TF. Pay particular attention to the TF family (PlantTFDB rules), to whether the DNA-binding domain is complete, and to whether merged/rebuilt models are one real protein.' : 'This batch is a stratified random quality-control sample across all gene classes. Pay particular attention to whether the gene_class is right (real protein-coding gene vs pseudogene / fragment / transposon / read-through / lncRNA candidate / unsupported ORF), then to the description.'}
${LOCAL}
4. Write your decisions with the Write tool to ${R}/${set}_decisions/${b}.tsv (create the directory if needed): exact header
gene_id\tdecision\tgene_class\tfinal_description\tdna_binding_tf\ttf_family\trationale
one row per card, tab-separated, no tabs/newlines inside fields. Verify the row count equals the number of cards.
Return the counts.`, { label: `A:${set}:${b}`, phase: 'Review', schema: COUNT }),
  (a, b) => agent(`You are the independent skeptic auditing Reviewer A's decisions on Medicago truncatula A17 T2T v6.0 gene models.
1. Read ${REPO}/docs/review/T2T_SKEPTIC.md, ${REPO}/docs/review/T2T_GUIDELINES.md and the TF rules in ${REPO}/docs/review/GUIDELINES.md.
2. Cards: ${R}/${set}_cards/${b}.md. Reviewer A's decisions: ${R}/${set}_decisions/${b}.tsv.
3. Re-examine EVERY card and try to refute Reviewer A (class, description, TF call and family). Overturn only with concrete evidence.
${LOCAL}
4. Write with the Write tool to ${R}/${set}_skeptic/${b}.tsv (create the directory if needed), exact header
gene_id\tverdict\tgene_class\tfinal_description\tdna_binding_tf\ttf_family\targument
one row per card (verdict uphold or overturn). Verify the row count.
Return the row count and the list of gene_ids you overturned.`, { label: `S:${set}:${b}`, phase: 'Skeptic', schema: SK }),
  (s, b) => (s && s.overturned_ids && s.overturned_ids.length) ? agent(`You are the judge between two curators on Medicago truncatula A17 T2T v6.0 gene models.
1. Read ${REPO}/docs/review/T2T_JUDGE.md and ${REPO}/docs/review/T2T_GUIDELINES.md (and the TF rules in ${REPO}/docs/review/GUIDELINES.md).
2. Cards: ${R}/${set}_cards/${b}.md. Reviewer A: ${R}/${set}_decisions/${b}.tsv. Reviewer B (skeptic): ${R}/${set}_skeptic/${b}.tsv.
3. Rule ONLY on these contested genes: ${s.overturned_ids.join(', ')}. Decide each on the evidence; you may use local evidence:
${LOCAL}
4. Write with the Write tool to ${R}/${set}_judge/${b}.tsv (create the directory if needed), exact header
gene_id\twinner\tgene_class\tfinal_description\tdna_binding_tf\ttf_family\trationale
one row per contested gene (winner A, B or new; fill every field with your final values).
Return the row count.`, { label: `J:${set}:${b}`, phase: 'Judge', schema: JU }) : { rows: 0 }
)
return results
