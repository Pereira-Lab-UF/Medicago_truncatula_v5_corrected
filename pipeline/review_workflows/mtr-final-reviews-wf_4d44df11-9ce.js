export const meta = {
  name: 'mtr-final-reviews',
  description: 'Judge the contested QA genes and run reviewer, skeptic and judge on the leftover flagged genes',
  phases: [
    { title: 'QA judge', detail: 'tie-break on 2 contested QA genes' },
    { title: 'Leftover review', detail: 'reviewer, skeptic and judge on 8 newly flagged GRAS genes' },
  ],
}
const R = '/tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/review'
const TOOLS = 'python3 -I /home/user/Medicago_truncatula_v5_fix_gene_description/pipeline/review_tools.py'
const COUNT = { type: 'object', properties: { genes: { type: 'integer' }, a: { type: 'integer' }, b: { type: 'integer' }, c: { type: 'integer' }, note: { type: 'string' } }, required: ['genes', 'a', 'b', 'c'] }
const judge = (cont, out) => `You are the tie-breaking judge between two plant protein curators. Work only with local files; do not browse the web. Read ${R}/JUDGE.md, then every card in ${cont}, and write one row per card (7 columns: gene_id, winner, final_description, dna_binding_tf, tf_family, published_ok, rationale) to ${out}. Verify the row count. Return genes, a = winner A, b = winner B, c = new calls, note.`

const qa = agent(judge(`${R}/qa_judge/batch_002.contested.md`, `${R}/qa_judge/batch_002.tsv`), { label: 'qa-judge:002', phase: 'QA judge', schema: COUNT, agentType: 'general-purpose' })

const left = (async () => {
  const rev = await agent(`You are reviewing gene annotations for Medicago truncatula. Work only with local files; do not browse the web.
1. Read ${R}/GUIDELINES.md. 2. Read every card in ${R}/left_cards/batch_001.md. 3. Write 7-column decisions (one row per card, in card order) to ${R}/left_decisions/batch_001.tsv (mkdir -p first). 4. Verify. Return genes, a = accept, b = revise, c = uncertain, note.`, { label: 'left-review', phase: 'Leftover review', schema: COUNT, agentType: 'general-purpose' })
  const sk = await agent(`You are an independent second curator. Work only with local files; do not browse the web.
1. mkdir -p ${R}/left_skeptic ${R}/left_judge; run: ${TOOLS} subset ${R}/left_cards/batch_001.md ${R}/left_decisions/batch_001.tsv ${R}/left_skeptic/batch_001.subset.md
2. Read ${R}/SKEPTIC.md. 3. Try to refute Reviewer A on every subset card; write 7-column rows (gene_id, verdict, final_description, dna_binding_tf, tf_family, published_ok, argument) to ${R}/left_skeptic/batch_001.tsv.
4. Run: ${TOOLS} contested ${R}/left_skeptic/batch_001.subset.md ${R}/left_skeptic/batch_001.tsv ${R}/left_judge/batch_001.contested.md
Return genes, a = upheld, b = overturned, c = 0, note.`, { label: 'left-skeptic', phase: 'Leftover review', schema: COUNT, agentType: 'general-purpose' })
  const jd = sk && sk.b > 0 ? await agent(judge(`${R}/left_judge/batch_001.contested.md`, `${R}/left_judge/batch_001.tsv`), { label: 'left-judge', phase: 'Leftover review', schema: COUNT, agentType: 'general-purpose' }) : null
  return { rev, sk, jd }
})()
return { qa: await qa, left: await left }
