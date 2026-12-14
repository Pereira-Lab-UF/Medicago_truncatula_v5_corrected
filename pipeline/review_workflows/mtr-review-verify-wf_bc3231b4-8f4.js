export const meta = {
  name: 'mtr-review-verify',
  description: 'Expert review of flagged Medicago v5 genes: reviewer, adversarial skeptic, judge',
  phases: [
    { title: 'Review', detail: 'reviewer A adjudicates every evidence card in the batch' },
    { title: 'Skeptic', detail: 'independent curator tries to refute high-impact decisions' },
    { title: 'Judge', detail: 'tie-break on contested genes' },
  ],
}

const R = '/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/review'
const TOOLS = 'python3 -I /home/user/Medicago_truncatula_v5_fix_gene_description/pipeline/review_tools.py'
const batches = args.batches            // e.g. ["015", ...]
const needA = new Set(args.needA || [])  // batches that still need reviewer A

const COUNT = { type: 'object', properties: { genes: { type: 'integer' }, a: { type: 'integer' }, b: { type: 'integer' }, c: { type: 'integer' }, note: { type: 'string' } }, required: ['genes', 'a', 'b', 'c'] }

const reviewPrompt = (b) => `You are reviewing automated gene re-annotations for Medicago truncatula. Work only with local files; do not browse the web.
1. Read the reviewer guidelines: ${R}/GUIDELINES.md
2. Read every card in ${R}/cards/batch_${b}.md (whole file, in chunks if needed).
3. Write your decisions (7 columns incl. published_ok, exactly as in the guidelines; one row per card, in card order) to ${R}/decisions/batch_${b}.tsv. Writing via a Python heredoc is fine, but every row must reflect your own judgement of that card.
4. Verify: the row count equals the number of "### " cards; every row has 7 tab-separated fields.
Return genes = number of genes, a = accept count, b = revise count, c = uncertain count, note = up to 3 notable corrections.`

const skepticPrompt = (b) => `You are an independent second curator auditing another curator's gene-annotation decisions for Medicago truncatula. Work only with local files; do not browse the web.
1. Run: ${TOOLS} subset ${R}/cards/batch_${b}.md ${R}/decisions/batch_${b}.tsv ${R}/skeptic/batch_${b}.subset.md
2. Read your guidelines: ${R}/SKEPTIC.md
3. Read every card in ${R}/skeptic/batch_${b}.subset.md (whole file, in chunks if needed). Each ends with "Reviewer A: ..." decisions.
4. For every card, try to refute Reviewer A as the guidelines describe, and write one row per card (7 columns: gene_id, verdict, final_description, dna_binding_tf, tf_family, published_ok, argument) to ${R}/skeptic/batch_${b}.tsv. Every row must reflect your own judgement of that card.
5. Run: ${TOOLS} contested ${R}/skeptic/batch_${b}.subset.md ${R}/skeptic/batch_${b}.tsv ${R}/judge/batch_${b}.contested.md
6. Verify that the row count equals the number of cards in the subset file.
Return genes = cards checked, a = upheld, b = overturned, c = 0, note = the most important overturns (up to 3, one line each).`

const judgePrompt = (b) => `You are the tie-breaking judge between two plant protein curators who disagree about Medicago truncatula gene annotations. Work only with local files; do not browse the web.
1. Read your guidelines: ${R}/JUDGE.md
2. Read every card in ${R}/judge/batch_${b}.contested.md. Each card holds the evidence, then Reviewer A's decision, then Reviewer B's (the skeptic's) overturn.
3. Write one row per card (7 columns: gene_id, winner, final_description, dna_binding_tf, tf_family, published_ok, rationale) to ${R}/judge/batch_${b}.tsv.
4. Verify that the row count equals the number of cards.
Return genes = cards judged, a = winner A count, b = winner B count, c = new-call count, note = one-line summary.`

const results = await pipeline(
  batches,
  async (b) => needA.has(b)
    ? agent(reviewPrompt(b), { label: `review:${b}`, phase: 'Review', schema: COUNT, agentType: 'general-purpose' })
    : { genes: -1, a: 0, b: 0, c: 0, note: 'reviewer A run separately' },
  async (rev, b) => {
    if (!rev) return null
    const sk = await agent(skepticPrompt(b), { label: `skeptic:${b}`, phase: 'Skeptic', schema: COUNT, agentType: 'general-purpose' })
    return { rev, sk }
  },
  async (st, b) => {
    if (!st || !st.sk) return { batch: b, ...(st || {}) }
    if (st.sk.b === 0) return { batch: b, ...st, jd: { genes: 0, a: 0, b: 0, c: 0, note: 'nothing contested' } }
    const jd = await agent(judgePrompt(b), { label: `judge:${b}`, phase: 'Judge', schema: COUNT, agentType: 'general-purpose' })
    return { batch: b, ...st, jd }
  },
)
const ok = results.filter(Boolean)
log(`${ok.length}/${batches.length} batches completed`)
return ok
