export const meta = {
  name: 'mtr-qa-unflagged',
  description: 'QA of unflagged Medicago v5 annotations: blind review of a stratified sample plus skeptic check of found errors',
  phases: [
    { title: 'QA review', detail: 'reviewer adjudicates sampled unflagged genes' },
    { title: 'QA skeptic', detail: 'independent curator checks every claimed error' },
  ],
}
const R = '/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/review'
const TOOLS = 'python3 -I /home/user/Medicago_truncatula_v5_fix_gene_description/pipeline/review_tools.py'
const COUNT = { type: 'object', properties: { genes: { type: 'integer' }, a: { type: 'integer' }, b: { type: 'integer' }, c: { type: 'integer' }, note: { type: 'string' } }, required: ['genes', 'a', 'b', 'c'] }

const reviewPrompt = (b) => `You are reviewing automated gene re-annotations for Medicago truncatula. Work only with local files; do not browse the web.
These genes come from a random quality-control sample of genes the pipeline did NOT flag. Judge each one on its own merits, exactly as you would a flagged gene.
1. Read the reviewer guidelines: ${R}/GUIDELINES.md
2. Read every card in ${R}/qa_cards/batch_${b}.md (whole file, in chunks if needed).
3. Write your decisions (7 columns incl. published_ok, exactly as in the guidelines; one row per card, in card order) to ${R}/qa_decisions/batch_${b}.tsv (create the directory if needed). Use "revise" only when the pipeline description or TF call is materially wrong or misleading; wording preferences are "accept".
4. Verify: the row count equals the number of "### " cards; every row has 7 tab-separated fields.
Return genes, a = accept, b = revise, c = uncertain, note = the recurring error patterns you saw (one or two lines).`

const skepticPrompt = (b) => `You are an independent second curator auditing another curator's gene-annotation decisions for Medicago truncatula. Work only with local files; do not browse the web.
1. Run: ${TOOLS} subset ${R}/qa_cards/batch_${b}.md ${R}/qa_decisions/batch_${b}.tsv ${R}/qa_skeptic/batch_${b}.subset.md   (create ${R}/qa_skeptic first)
2. Read your guidelines: ${R}/SKEPTIC.md
3. Read every card in the subset file; each ends with "Reviewer A: ...". Wherever Reviewer A chose "revise" or "uncertain", decide whether the pipeline was really wrong: uphold A's correction, or overturn it (meaning the pipeline was fine, or a different correction is needed). For the other cards, apply the guidelines as written.
4. Write one row per subset card (7 columns: gene_id, verdict, final_description, dna_binding_tf, tf_family, published_ok, argument) to ${R}/qa_skeptic/batch_${b}.tsv.
5. Verify the row count.
Return genes = cards checked, a = upheld, b = overturned, c = 0, note = one line.`

const res = await pipeline(
  args.batches,
  (b) => agent(reviewPrompt(b), { label: `qa-review:${b}`, phase: 'QA review', schema: COUNT, agentType: 'general-purpose' }),
  async (rev, b) => {
    if (!rev) return null
    const sk = await agent(skepticPrompt(b), { label: `qa-skeptic:${b}`, phase: 'QA skeptic', schema: COUNT, agentType: 'general-purpose' })
    return { batch: b, rev, sk }
  },
)
return res.filter(Boolean)
