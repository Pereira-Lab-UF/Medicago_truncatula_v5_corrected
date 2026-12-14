export const meta = {
  name: 'mtr-curated-conflicts',
  description: 'Review curated LeGOO names that conflict with homology/domain evidence: reviewer, skeptic, judge',
  phases: [
    { title: 'Review', detail: 'reviewer adjudicates curated-name conflicts' },
    { title: 'Skeptic', detail: 'independent curator tries to refute' },
    { title: 'Judge', detail: 'tie-break on contested genes' },
  ],
}
const R = '/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/review'
const TOOLS = 'python3 -I /home/user/Medicago_truncatula_v5_fix_gene_description/pipeline/review_tools.py'
const C = `${R}/cur_cards`, D = `${R}/cur_decisions`, K = `${R}/cur_skeptic`, J = `${R}/cur_judge`
const COUNT = { type: 'object', properties: { genes: { type: 'integer' }, a: { type: 'integer' }, b: { type: 'integer' }, c: { type: 'integer' }, note: { type: 'string' } }, required: ['genes', 'a', 'b', 'c'] }

const reviewPrompt = (b) => `You are reviewing gene annotations for Medicago truncatula. Work only with local files; do not browse the web.
1. Read ${R}/GUIDELINES.md and then ${R}/CURATED_ADDENDUM.md (the addendum takes precedence for this batch).
2. Read every card in ${C}/batch_${b}.md.
3. Write your decisions (7 columns as in the guidelines, one row per card, in card order) to ${D}/batch_${b}.tsv (mkdir -p ${D} first).
4. Verify the row count and field count.
Return genes, a = curated name kept, b = revised, c = uncertain, note = the clearest curation errors (up to 3).`
const skepticPrompt = (b) => `You are an independent second curator. Work only with local files; do not browse the web.
1. mkdir -p ${K} ${J}; run: ${TOOLS} subset ${C}/batch_${b}.md ${D}/batch_${b}.tsv ${K}/batch_${b}.subset.md
2. Read ${R}/SKEPTIC.md and ${R}/CURATED_ADDENDUM.md (the addendum explains when a curated name should be kept).
3. Try to refute Reviewer A on every card in the subset file, and write one row per card (7 columns: gene_id, verdict, final_description, dna_binding_tf, tf_family, published_ok, argument) to ${K}/batch_${b}.tsv.
4. Run: ${TOOLS} contested ${K}/batch_${b}.subset.md ${K}/batch_${b}.tsv ${J}/batch_${b}.contested.md
Return genes = cards checked, a = upheld, b = overturned, c = 0, note.`
const judgePrompt = (b) => `You are the tie-breaking judge between two plant protein curators. Work only with local files; do not browse the web.
Read ${R}/JUDGE.md and ${R}/CURATED_ADDENDUM.md, then every card in ${J}/batch_${b}.contested.md, and write one row per card (7 columns: gene_id, winner, final_description, dna_binding_tf, tf_family, published_ok, rationale) to ${J}/batch_${b}.tsv. Verify the row count.
Return genes, a = winner A, b = winner B, c = new calls, note.`

const res = await pipeline(
  args.batches,
  (b) => agent(reviewPrompt(b), { label: `cur-review:${b}`, phase: 'Review', schema: COUNT, agentType: 'general-purpose' }),
  async (rev, b) => rev ? { rev, sk: await agent(skepticPrompt(b), { label: `cur-skeptic:${b}`, phase: 'Skeptic', schema: COUNT, agentType: 'general-purpose' }) } : null,
  async (st, b) => {
    if (!st || !st.sk) return st
    if (st.sk.b === 0) return { batch: b, ...st }
    return { batch: b, ...st, jd: await agent(judgePrompt(b), { label: `cur-judge:${b}`, phase: 'Judge', schema: COUNT, agentType: 'general-purpose' }) }
  },
)
return res.filter(Boolean)
