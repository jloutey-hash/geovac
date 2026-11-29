export const meta = {
  name: 'qa-round',
  description: 'One /qa L1 round: three lens reviewers read the owner paper in parallel, findings located; or a diff check of the PM fixes',
  whenToUse: 'Called by /qa loop mode. args.mode = "round" (L1 read) or "diffcheck" (after the PM applies a round of fixes). The PM still verifies and fixes in the main session.',
  phases: [
    { title: 'Read', detail: 'three fresh Opus claims-reviewers, one lens each, whole paper' },
    { title: 'Locate', detail: 'one batched Sonnet lookup per lens: confirm quotes, attach paragraph and cited backing (no judgment)', model: 'sonnet' },
    { title: 'Diffcheck', detail: 'fresh Sonnet claims-reviewer on the fix diff only', model: 'sonnet' },
  ],
}

// args: { mode, paper, criteria, inventory?, edited_loci?: [str], queued?: [str], diff?: path, round?: n }
const A = args || {}
if (!A.paper) throw new Error('args.paper is required')

const FINDINGS = {
  type: 'object',
  properties: {
    findings: {
      type: 'array',
      items: {
        type: 'object',
        properties: {
          quote: { type: 'string', description: 'verbatim text from the paper, 8-40 words' },
          line: { type: 'integer' },
          severity: { type: 'string', enum: ['OWNER-LARGE', 'OWNER-SMALL', 'UNBACKED'] },
          klass: { type: 'string', description: 'scope-drop | quantifier | tier | comparison | credit | contradiction | referent | other' },
          why: { type: 'string', description: 'what the sentence claims versus what its backing supports, one or two sentences' },
          backing: { type: 'string', description: 'the locus the sentence rests on (eq/thm/test/cite), or NONE' },
        },
        required: ['quote', 'line', 'severity', 'klass', 'why', 'backing'],
      },
    },
  },
  required: ['findings'],
}

const LOCATED = {
  type: 'object',
  properties: {
    found: { type: 'boolean' },
    line: { type: 'integer' },
    paragraph: { type: 'string' },
    backing_excerpt: { type: 'string', description: 'verbatim text of the cited backing locus, or "" if NONE / not found' },
    note: { type: 'string' },
  },
  required: ['found', 'line', 'paragraph', 'backing_excerpt', 'note'],
}

const DIFFCHECK = {
  type: 'object',
  properties: {
    rows: {
      type: 'array',
      items: {
        type: 'object',
        properties: {
          new_text: { type: 'string' },
          line: { type: 'integer' },
          claims: { type: 'string', description: 'what the new wording asserts, in plain words' },
          backing: { type: 'string' },
          verdict: { type: 'string', enum: ['MATCHES', 'OVERSTATES', 'UNDERSTATES', 'UNBACKED', 'CONTRADICTS', 'BREAKS-NEIGHBOUR'] },
          why: { type: 'string' },
        },
        required: ['new_text', 'line', 'claims', 'backing', 'verdict', 'why'],
      },
    },
  },
  required: ['rows'],
}

const COMMON = [
  `Owner paper: ${A.paper}. Frozen criteria: ${A.criteria || 'docs/qa/<paper>.done.md'}.`,
  A.inventory ? `Claim inventory with source notes for prior-art sentences: ${A.inventory}.` : '',
  A.edited_loci && A.edited_loci.length ? `Loci the loop has edited so far (weight these): ${A.edited_loci.join('; ')}.` : '',
  A.queued && A.queued.length ? `Claims already queued for test building (do not re-report): ${A.queued.join('; ')}.` : '',
  'Read the WHOLE paper in full (chunk by section if needed). You are not shown any earlier round. Report OWNER-LARGE (a load-bearing sentence that claims more than its backing, or contradicts the paper), OWNER-SMALL, and UNBACKED (no derivation, test or citation). Quote verbatim. Do not propose rewrites. Return an empty list if you find nothing in your lens; do not pad.',
].filter(Boolean).join('\n')

const LENSES = [
  { key: 'scope', text: 'LENS: scope and quantifiers. Strong words first (only, all, every, always, never, is not, cannot, unique, exactly, generic, any, no). A qualifier present in the body (on this system, for these exponents, at this geometry, in this basis) missing from a restatement. A comparison whose matched condition (equal qubits vs equal accuracy, same basis, same convention) is unstated.' },
  { key: 'tier', text: 'LENS: tier and backing. For each result sentence, open the backing it rests on (proof, test assertion, record, table) and check the sentence does not exceed it: a measured result stated as proved, an observation stated as a theorem, a finite check stated as general, a test that asserts less than the prose says. Tier tags must sit on the claim itself, matching the body, in every summary surface (title, abstract, intro, conclusion).' },
  { key: 'consistency', text: 'LENS: credit and internal consistency. Every prior-art sentence against the inventory source notes (who did what, and its scope). Any sentence contradicting another sentence, a table, a caption or a theorem statement of this paper. Dangling or shifted referents (This, Those, the above, the former) and summaries that no longer match the body they summarize.' },
]

if ((A.mode || 'round') === 'round') {
  const all = await pipeline(
    LENSES,
    lens => agent(`${COMMON}\n\n${lens.text}`, {
      label: `read:${lens.key}`, phase: 'Read', agentType: 'claims-reviewer', schema: FINDINGS,
    }),
    // One batched Sonnet lookup per lens (round 1 of P58 run 2 used one agent per finding: 44 agents).
    async (res, lens) => {
      const fs = (res && res.findings) || []
      if (!fs.length) return []
      const list = fs.map((f, i) => `[${i}] near line ${f.line}; backing named: "${f.backing}"\nQUOTE: ${f.quote}`).join('\n\n')
      const out = await agent(
        `Mechanical lookup, no judgment of merit. In ${A.paper}, find each quote below (it may be off by whitespace or line wrap). ` +
        'For each, in the same order, return found=false if it is not in the file; otherwise its actual line, the full paragraph containing it verbatim, and the verbatim text of the backing it names if that is a locus you can find in the paper or the repo (equation, theorem, test function, bibitem), else "".\n\n' + list,
        { label: `locate:${lens.key}`, phase: 'Locate', model: 'sonnet', effort: 'low',
          schema: { type: 'object', properties: { items: { type: 'array', items: LOCATED } }, required: ['items'] } },
      )
      const items = (out && out.items) || []
      return fs.map((f, i) => ({ ...f, lens: lens.key, loc: items[i] || null }))
    },
  )
  const flat = all.filter(Boolean).flat().filter(Boolean)
  // A quote not found is KEPT and flagged, never discarded: in P58 run 2 round 6 a real finding was
  // "not found" only because the paper writes \textsc{GeoVac}.  The PM verifies it like any other.
  const dropped = flat.filter(f => !f.loc || !f.loc.found)
  for (const f of dropped) f.loc = { found: false, line: f.line, paragraph: '', backing_excerpt: '', note: (f.loc && f.loc.note) || 'lookup failed' }
  const kept = flat
  // Merge across lenses by line (within 2 lines) — plain code; keep every lens's reason.
  const merged = []
  for (const f of kept.sort((a, b) => a.loc.line - b.loc.line)) {
    const m = merged.find(x => Math.abs(x.line - f.loc.line) <= 2)
    if (m) { m.lenses.push(f.lens); m.reasons.push(`[${f.lens}/${f.severity}/${f.klass}] ${f.why}`); if (f.severity === 'OWNER-LARGE') m.severity = 'OWNER-LARGE' }
    else merged.push({ line: f.loc.line, quote: f.quote, severity: f.severity, lenses: [f.lens], reasons: [`[${f.lens}/${f.severity}/${f.klass}] ${f.why}`], backing: f.backing, paragraph: f.loc.paragraph, backing_excerpt: f.loc.backing_excerpt })
  }
  if (dropped.length) log(`${dropped.length} finding(s) not located verbatim: kept and flagged (result.unlocated); verify by hand`)
  log(`round ${A.round || '?'}: ${merged.length} merged findings, ${merged.filter(m => m.severity === 'OWNER-LARGE').length} claimed OWNER-LARGE (unverified)`)
  return { mode: 'round', round: A.round || null, findings: merged, unlocated: dropped.map(d => ({ lens: d.lens, line: d.line, severity: d.severity, quote: d.quote, note: d.loc.note })) }
}

if (A.mode === 'diffcheck') {
  if (!A.diff) throw new Error('args.diff (path to a unified diff of the round fixes) is required')
  const r = await agent(
    `You check a round of fixes, not the paper. The unified diff is at ${A.diff}; the paper after the fixes is ${A.paper}.\n` +
    'For EVERY added or changed sentence in the diff: state in plain words what it now claims, open the backing it rests on (in the paper or the repo) and give a verdict: MATCHES; OVERSTATES (quantifier, scope or tier beyond the backing); UNDERSTATES (below what the body proves); UNBACKED; CONTRADICTS (another sentence or table of the paper). ' +
    'Also read the paragraph around each edit and report BREAKS-NEIGHBOUR when a deletion removed an antecedent (a dangling This/Those), left a summary that no longer matches, or exposed a neighbouring sentence that now reads as a stronger claim. ' +
    'You did not write these fixes and owe them nothing. Return every row, MATCHES included.',
    // Sonnet by default: matched Opus on the Paper 58 replay (8/21 vs 6/21 caught, blind judge, 2026-11-28).
    { label: `diffcheck:${A.model || 'sonnet'}${A.tag ? ':' + A.tag : ''}`, phase: 'Diffcheck', agentType: 'claims-reviewer', schema: DIFFCHECK, model: A.model || 'sonnet' },
  )
  const rows = (r && r.rows) || []
  log(`diffcheck: ${rows.length} rows, ${rows.filter(x => x.verdict !== 'MATCHES').length} not MATCHES`)
  return { mode: 'diffcheck', rows }
}

throw new Error(`unknown mode ${A.mode}`)
