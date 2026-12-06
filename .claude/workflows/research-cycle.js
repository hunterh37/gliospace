export const meta = {
  name: 'research-cycle',
  description: 'Analyze preregistered ledger hypotheses one at a time, then refute and source each result',
  whenToUse: 'After the main session has preregistered hypotheses with harness/ledger.py prereg. Pass args {ids: ["H002", ...]}.',
  phases: [
    { title: 'Analyze', detail: 'one analyst per hypothesis, sequential (CPU-bound)', model: 'sonnet' },
    { title: 'Refute', detail: 'statistics skeptic and biology skeptic per result', model: 'sonnet' },
    { title: 'Source', detail: 'novelty search and quote-verified citations', model: 'haiku' },
  ],
}

const ROOT = '/Users/hunter/Dev/OpenAstro'
const ids = (args && args.ids) || []
if (!ids.length) {
  log('no hypothesis ids passed in args.ids')
  return { ran: [] }
}

const RESULT = {
  type: 'object',
  properties: {
    id: { type: 'string' },
    status: { type: 'string', enum: ['supported', 'refuted', 'inconclusive', 'blocked'] },
    summary: { type: 'string' },
    artifacts: { type: 'array', items: { type: 'string' } },
  },
  required: ['id', 'status', 'summary'],
}
const VERDICT = {
  type: 'object',
  properties: {
    refuted: { type: 'boolean' },
    reason: { type: 'string' },
    missing: { type: 'array', items: { type: 'string' } },
  },
  required: ['refuted', 'reason'],
}
const SOURCED = {
  type: 'object',
  properties: {
    known: { type: 'boolean' },
    notes: { type: 'string' },
    verified_pmids: { type: 'array', items: { type: 'string' } },
  },
  required: ['known', 'notes'],
}

const analyst = id => `Repo: ${ROOT}. You analyze exactly one hypothesis: ${id}.
1. Read notes/CONTEXT.md, notes/DATA_INVENTORY.md, then run: python3 harness/ledger.py show ${id}
2. If it has no prereg_at, or needed data is missing, run "python3 harness/ledger.py block ${id} --reason ..." and return status blocked. Do not write a prediction yourself.
3. Run: python3 harness/ledger.py start ${id}
4. Write research/analyses/${id}_<slug>.py that follows analysis_plan. Run it with .venv/bin/python, one process at a time, never in the background. Write figures (PNG) and tables (CSV) to research/out/${id}/. If the hypothesis has a viz field, also write the 3D export described in viz/SPEC.md for that viz type to research/out/${id}/.
5. The script must include at least one control (a negative control gene set, a permutation, or a known-positive check) and a second independent method or dataset for the same claim.
6. Judge the result against the preregistered prediction and kill_criterion as written. A refuted or inconclusive result is a valid outcome. Never edit the prediction.
7. Record it: python3 harness/ledger.py result ${id} --status ... --summary ... --effect ... --uncertainty ... --n ... --artifact <path> (repeat) --control <text> (repeat) --replication <text>
Patient data never leaves this machine: no uploads, no patient values in web searches. Return the status, a two-sentence summary with numbers, and artifact paths.`

const skeptic = (id, lens, brief) => `Repo: ${ROOT}. Try to refute the recorded result of hypothesis ${id}. Lens: ${lens}.
Run: python3 harness/ledger.py show ${id}. Read the analysis script in research/analyses/ and its outputs in research/out/${id}/.
${brief}
You may read files and run short checks on the existing outputs. No heavy recomputation.
If you are uncertain, set refuted to true. List in missing every check that would change your verdict.
Record your verdict before returning: python3 harness/ledger.py review ${id} --lens ${lens} --refuted yes|no --reason "<text>" --missing "<check>" (repeat --missing).`

const sourcer = id => `Repo: ${ROOT}. Source and novelty check for hypothesis ${id}.
Run: python3 harness/ledger.py show ${id}. Search the literature for (a) the primary sources behind its rationale and (b) whether its claim is already published for IDH-mutant astrocytoma. Search with gene names and general terms only; never include patient values.
For each primary source with a PMID, pick one sentence from its PubMed abstract that supports the link and run:
python3 harness/ledger.py cite ${id} --pmid <pmid> --quote "<verbatim words from the abstract>"
The command fails if the quote is not verbatim; fix the quote or drop the source. Get at least one verified citation.
Then run: python3 harness/ledger.py novelty ${id} --known yes|no --notes "<what exists, with PMIDs>"
Return known, notes and the verified PMIDs.`

const ran = []
for (const id of ids) {
  const a = await agent(analyst(id), { label: `analyze:${id}`, phase: 'Analyze', schema: RESULT, model: 'sonnet' })
  if (!a || a.status === 'blocked') {
    log(`${id}: ${a ? 'blocked, ' + a.summary : 'analyst returned nothing'}`)
    ran.push({ id, status: a ? 'blocked' : 'failed', summary: a ? a.summary : '' })
    continue
  }
  const [stats, bio, src] = await parallel([
    () => agent(skeptic(id, 'statistics',
      'Look for: effect inside noise, multiple testing, small n, dropout or probe-design artifacts, batch or block confounding, a control that does not test the claim, a replication that reuses the same data.'),
      { label: `refute-stats:${id}`, phase: 'Refute', schema: VERDICT, model: 'sonnet' }),
    () => agent(skeptic(id, 'biology',
      'Look for: a simpler biological or technical explanation, conflict with established glioma biology, overreach from one tumor sample, a claim that says more than the data shows, clinical framing that a neuro-oncologist would reject.'),
      { label: `refute-bio:${id}`, phase: 'Refute', schema: VERDICT, model: 'sonnet' }),
    () => agent(sourcer(id), { label: `source:${id}`, phase: 'Source', schema: SOURCED, model: 'haiku' }),
  ])
  ran.push({
    id, status: a.status, summary: a.summary,
    refuted_by: [stats && stats.refuted ? 'statistics' : null, bio && bio.refuted ? 'biology' : null].filter(Boolean),
    missing: [...((stats && stats.missing) || []), ...((bio && bio.missing) || [])],
    known: src ? src.known : null,
  })
  log(`${id}: ${a.status}; refuted by ${ran[ran.length - 1].refuted_by.join(', ') || 'none'}`)
}
return { ran }
