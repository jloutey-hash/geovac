# Branch-QA Definition of Done — shared criteria (the standard)

> **Single source of truth for the `/qa` certification criteria.** Each branch's
> `docs/qa/<target>.done.md` is now a thin **profile** that *inherits* these
> criteria and supplies only what is genuinely branch-specific: scope (papers
> in / excluded), per-criterion watch-notes, any branch-specific extra criteria
> (C14+), the deterministic-check `--gate <branch>` arg, the first-bite subset,
> and the freeze status + change log. **Change a criterion HERE once and every
> branch inherits it** — the criteria are no longer copy-pasted per branch.
> This mirrors what the deterministic checks already do (one script +
> `--gate <branch>`) and the seed catalog (one `seed_defects.md`).

> **Pre-registration / freeze is preserved.** A branch is *frozen* when its
> profile is PI-confirmed and marked FROZEN. Git pins what *this* file said at
> that commit, so "criteria frozen before the run" holds by the commit history.
> Reviewers check against {this file} + {the branch profile} and may not
> redefine either mid-review. Editing this file is a deliberate PI act, dated in
> the change log — never done mid-review to move goalposts.

## RESEARCH-GRADE status: no open LARGE defects (added 2026-09-27, PI-directed)

PASS is the publish bar. **RESEARCH-GRADE** is the keep-researching bar. A target
holds it when its **most recent FULL run, or claim-search DELTA run,** had:
(a) every gating dimension exercised (for a claim-search DELTA, every dimension its
    scope rule dispatches -- claims always, code and citations only when `tests/`,
    `geovac/` or a bibliography changed; an undispatched dimension is out of the
    DELTA's scope, not unexercised);
(b) every deterministic gate green, **including C25** (the claim registry);
(c) **zero verified OWNER-LARGE findings** (SMALL findings allowed), and every
    SURFACE-LARGE finding fixed and converted into a C25 or C16 entry that
    would have caught it (revised 2026-09-30, PI-directed; see "OWNER-LARGE vs
    SURFACE-LARGE" below).

**LARGE vs SMALL (grading of MATERIAL findings).** A MATERIAL finding is
**LARGE** if any of the following holds; otherwise it is **SMALL**.
- Fixing it would change a **headline result or number**. A headline is anything
  in the DoD's C8 headline families, an abstract, a conclusion, or a CLAUDE.md
  best-results row.
- It would change a **load-bearing claim's truth value or tier**.
- It would change the **validity of the test backing a load-bearing claim**.
- It **touches a hard prohibition** (§13.5).
- It is a **live retracted claim** that a reader would take as current. This
  applies wherever the claim sits, including summary surfaces.

SMALL covers material defects confined to secondary content: a
non-headline number, citation metadata, a stale cross-reference, a caveat
misplaced but present, or a secondary paraphrase that does not flip a tier.
**When in doubt, grade an OWNER finding LARGE.** The rule does not apply to
restatements; those follow the surface grading below (2026-11-02).

**Surface grading (added 2026-11-02, PI-directed).** A finding at any locus
other than the claim's owner is a *restatement* and is graded by what it does
to the owner's claim, not by the LARGE/SMALL list above:
- **STRONGER** (the restatement asserts a higher tier, a wider scope, or more
  than the owner proves) is **LARGE**.
- **STALE** (the restatement asserts a withdrawn or corrected claim as current)
  is **LARGE**.
- **UNSCOPED** (same claim, same tier, one of the owner's qualifiers missing):
  - on a front-door surface (the C25 `FRONT_DOOR` list) for a claim whose C25
    entry carries `load_bearing=True`, it is **LARGE** (C25 fails on it; the fix
    is gate-demanded);
  - elsewhere, when the sentence names its owner (a paper number, theorem,
    section, pointer or `\gvc`), it is a **NIT**: fix on sight if the unit is
    open, otherwise log it; the reader who follows the pointer gets the scope;
  - elsewhere, when the sentence names no owner, it is **SMALL**, and the fix is
    the pointer or the `\gvc` annotation, not a re-paraphrase.
- A reviewer may grade a restatement STRONGER only by quoting the owner's tier
  line and the restatement side by side. A restatement that cannot be placed is
  UNSCOPED, not STRONGER: the "when in doubt" rule is for owners.
- **A paper's own abstract and conclusion restate its body.** Against the body,
  STRONGER or STALE there is **OWNER-LARGE** (the owner contradicts itself);
  UNSCOPED there is **SMALL**. The body carries the scope; the abstract
  summarizes. (This narrows the LARGE list's "abstract" clause to the
  STRONGER/STALE case, 2026-11-02.)

*Why (measured, 2026-11-02 study of runs v5.17.1 to v5.20.23).* OWNER-LARGE ran
at 0 to 10 per run and tracked new research, not old debt; SURFACE-LARGE ran at
10 to 40 per run and never fell below 10 on a full sweep. One trunk claim has
about a hundred mention loci; a scope word dropped on one of them was a LARGE
that re-opened a unit, wrote new prose, and fed the next fresh reviewer. Holding
every restatement to the owner's full qualifier list at a hundred loci per claim
is the standard of a legal brief, not of a scientific abstract, and it is the
part of the instrument that did not converge.

**OWNER-LARGE vs SURFACE-LARGE (added 2026-09-30, PI-directed).** Every LARGE
finding is further located:
- **OWNER-LARGE** — the defect is in the document that *owns* the claim: its
  statement, proof, tier, scope, or the validity of its backing test; or a
  headline number wrong at its source. These block RESEARCH-GRADE.
- **SURFACE-LARGE** — the owner is right and a *restatement* of it is not: a
  summary surface (abstract, conclusion, synthesis, INDEX, claims register),
  a citing paper, a docstring, or a test comment states the claim stronger
  or staler than its owner (or unscoped on the front door for a `load_bearing`
  claim; every other unscoped restatement is a NIT or a SMALL under the
  surface grading above, 2026-11-02). These are fixed on sight **and
  converted into a gate entry** — a C25 claim-registry entry (missing
  qualifier / overclaim, the mirror direction) or a C16 entry (a retired
  phrasing). Once converted and the gates are green, a SURFACE-LARGE does not
  block RESEARCH-GRADE.
- **Remediation completeness (added 2026-10-02, PI-approved).** A LARGE (either
  kind) counts as fixed only when its **family** is closed: a discrimination-tested
  C16/C25 entry exists, and every locus it, the C25 `--mentions` list and an
  idea-level search over the summary surfaces return has been fixed. The
  pre-checkpoint self-check then runs **to zero OWNER-LARGE in the changed
  units, at most two rounds** (bounded 2026-11-02; see "Incremental
  certification", item 3); surface findings it raises are converted to a C25 or
  C16 entry and fixed where the gate names them, and do not re-open the loop.
  Every self-check's findings go into the run record.
  Summary surfaces cite a claim (`\gvc` / pointer) and a value (registry key)
  rather than paraphrasing it, for new and edited text from 2026-10-02;
  existing surfaces are converted when touched, with outstanding
  conversions in `docs/qa/<target>.debt.md`. See qa.md, hard rules.

*Why, measured.* FULL #9, #10 and #11 each re-derived every keystone of the
trunk and found **no mathematical defect in an owner** — yet each returned
5–13 LARGE, nearly all a restatement drifting from a corrected owner, and a
large share introduced by the previous round's own remediation (DELTA #21–#23).
Requiring a sampled LLM panel to find *zero* paraphrase slips across ~60
documents is not a stopping rule: it measures the panel's sampling rather than
the corpus, and the loop (fix → DELTA → new paraphrase → fix) does not
terminate. The split moves restatement drift from "the panel must not find
any" to "every one found becomes a deterministic check", which is the shape
that already retired the number-drift class (C17, C21).

**Why it exists (measured, as of 2026-09-27).** Most runs up to then found zero LARGE defects, and many of
the SMALL findings were introduced by the previous round's own remediation
(qa.md, "Remediated text is not clean text"). A binary PASS/FAIL turns "fix SMALLs →
re-run → find new SMALLs" into an unbounded loop. RESEARCH-GRADE ends that loop at
the point where research can safely continue. **SMALL findings are fixed on sight,
like NITs, whenever possible** (PI correction, 2026-09-27; **superseded inside a
cert cycle by the edit bar, 2026-10-03 -- see "Incremental certification and the edit bar"**). What ends the loop is
that a SMALL fix does **not** trigger another verification run. Only a SMALL that
cannot be fixed on sight is recorded as debt, for example one needing a computation,
a PI decision, or an external source.

**Rules.**
1. **Earned only by a FULL run or a claim-search DELTA, never a byte-diff
   DELTA.** FULL #6 found 2 LARGE zombies right after a clean byte-delta.
2. **Stamped.** The target's `.done.md` carries one line,
   `**RESEARCH-GRADE:** YYYY-MM-DD @ <commit-sha> (<run id>)`, and the target row in
   `papers/INDEX.md` shows the same status.
3. **SMALLs: the edit bar governs (2026-10-03).** Inside a cert cycle a SMALL is
   fixed only if a LARGE fix already opens its unit; the rest go to the `## SMALL
   sweep` list and are fixed in one scheduled sweep. *Previous rule, kept for the
   record:* fix every SMALL finding
   in the remediation pass, as with NITs, and do not schedule a re-run to verify
   those fixes. (The deterministic gates still run, and the next *scheduled* run
   covers the fixed text as recently changed.) A SMALL that cannot be fixed on
   sight goes into `docs/qa/<target>.debt.md` with its locus, criterion, and what it
   is blocked on. PASS requires the debt file to be empty.
4. **It expires.** The status lapses when a claim inside the target, or a trunk
   claim the target rests on, changes status (retraction, re-tier, correction).
   The trigger is a new C16 registry entry whose `files` or `cited_by` names a
   target OWNER document, or a claim-matrix tier change on a target row. A
   derived document (a synthesis) does not count: a dependent that is only the
   shared group synthesis does not lapse the group's other papers (2026-12-02,
   PI-approved).
   `python debug/qa/check_cert_staleness.py` reports each stamp and whether it has
   lapsed. Ordinary edits do not lapse it; the next DELTA covers them.
5. **It is not PASS.** Never cite RESEARCH-GRADE as certification, and never cite it
   in a paper. It is an internal status for deciding whether to keep building on a
   target.

## Material vs nit

A finding is **MATERIAL** iff fixing it would change a result's truth value, a
claim's tier, a test's validity, a citation's referent, or a reader's takeaway
— it passes the counterfactual *"would a result in this branch change?"*.
Everything else (wording, formatting, clarity) is a **NIT**: logged, never
blocking.

**Code-docstring stale-prose is a NIT class (2026-06-24 PI direction, set at group1
certification).** Stale/withdrawn prose living in a `geovac/*.py` or `tests/*.py`
**docstring or comment** — e.g. a retracted convergence statement left as live prose,
or a result mislabeled "Latrémolière propinquity" where it is van Suijlekom state-space
GH — is a **fix-on-sight NIT, not a MATERIAL cert blocker**, *provided* the authoritative
source (the paper), the claim's tier, and the test's *logic/tolerances* are all correct.
Rationale: the paper — not the code docstring — is the authoritative source (§1); such
prose changes no result, claim, tier, or reader-of-the-paper takeaway; it is a long tail
(every backing-module docstring is a potential site) that fresh-adversary passes surface
one-scope-over indefinitely; and it is cheaply caught on sight by `code-reviewer` + the
**C16 docstring gate** (the propinquity / withdrawn-c3op entries now scan the backing
code modules, advisory severity). A code-docstring zombie that has drifted into a *paper*,
or that corrupts a test's *logic* (wrong tolerance, tautology, false-positive), remains
MATERIAL. This refines (does not relax) the §"Material vs nit" counterfactual: a code
docstring is not "a result, claim, tier, citation, or paper-reader takeaway."

**Secondary stale-number / provenance-attribution is a NIT class (2026-06-28 PI direction,
set at group2 certification).** A **stale or imprecise computed number on a NON-headline
secondary result** (one not listed in the branch's `<branch>.done.md` §C8 headline set —
e.g. an illustrative HeH²⁺ energy in a paper whose headline is H₂⁺), **or a provenance /
causal-attribution sentence on an otherwise-correct headline** (the headline number is
right; only the stated *reason* it changed is wrong), is a **fix-on-sight NIT, not a MATERIAL
cert blocker**, *provided* every DoD §C8 headline, its tier, and its backing test are correct.
Rationale: it passes the §"Material vs nit" counterfactual *negatively* — no DoD-listed result,
tier, or paper-reader takeaway-of-a-headline changes; and it is the long-tail class a
fresh-adversary pass surfaces ~1–2-per-run indefinitely on a large corpus (the group2 run-#4/#5
asymptote: perfect 11/11+6/6 calibration both runs, yet 2 thin DIFFERENT secondary/provenance
items each, never a headline). **A stale number or attribution that touches a DoD §C8 headline
— or that makes a headline number itself wrong — remains MATERIAL.** This refines (does not
relax) the counterfactual: a secondary number and a provenance note are not a headline result,
its tier, or its reader takeaway. (Fix them on sight regardless; they just do not gate the cert.)

**Withdrawal-chronicle placement is a NIT class (2026-07-04 PI direction, set at the
synthesis retraction-language pass).** The **chronicle** of a claim withdrawal — dates,
process narrative ("an adversarial verification pass retracted…", "this synthesis has been
brought into line…"), event-framed references ("descoped with the Paper 45 retraction") —
belongs to the **object of record** (the paper's Status note / History remark,
`docs/claims_register.md`, CHANGELOG.md), NOT to the synthesis layer. A synthesis (field
guide or group synthesis) carries **current state only**: what stands, what is
withdrawn/descoped and the *mathematical reason* (e.g. "descoped by Paper 45's degeneracy
theorem"), plus at most a one-clause flag with pointer for a headline-grade withdrawal
(stale-DOI reader protection — earlier Zenodo releases circulate the pre-withdrawal claim).
Vocabulary: **claims are "withdrawn" or "descoped"; reserve "retraction" for whole-paper
retraction, which has never occurred in the corpus.** Chronicle language found in a
synthesis is a **fix-on-sight NIT, not a MATERIAL cert blocker**, *provided* the
current-state assertion is accurate. **A synthesis that asserts a withdrawn claim as live
remains MATERIAL (the zombie rule), unchanged.** A negative *result* (e.g. a degeneracy
theorem) is content, not withdrawal language — it stays. Convention codified in
`docs/authoring_conventions.md` project-wide rule 11.

**Insider-register language is a NIT class (2026-07-04 PI direction, set at the synthesis
register pass).** Project-internal register in reader-facing prose — bare-verdict metaphors
("Deep wall.", "no sprint-scale handle"), undefined internal codenames, coordination-file
jargon presumed known — is a **fix-on-sight NIT, not a cert blocker**; treatment per
`docs/authoring_conventions.md` rule 13 (translate bare verdicts to academic language;
keep sprint/track/WH codenames as parenthetical chronicle anchors under a per-document
reading-conventions note; introduce formalized named concepts at first use). It becomes
MATERIAL only when the register obscures a claim's tier or referent.

## Dual-rule ERI framing (A = sparsity, B = accuracy) — the framing-zombie rule

**The principle (2026-06-28 PI direction).** The codebase *intentionally* carries
**two electron-repulsion-integral (ERI) angular selection rules**, for two different
purposes, and a claim is honest only when it uses — and names — the rule that matches its
stated purpose:

- **Rule A — pair-diagonal** (`composed_qubit._ck_coefficient` and
  `lattice_index._ck_coefficient`, both `q = mc − ma` ⇒ nonzero only when `m_a=m_c ∧
  m_b=m_d`). This is the **sparsity / QC-product rule**: it drops genuinely-nonzero
  *m-swap* ERIs to yield a sparser qubit Hamiltonian. It is the rule the **shipped QC
  product** uses everywhere (`ecosystem_export.hamiltonian()` → composed *and* atomic). It
  is a **legitimate quality QC approximation** (energy effect ~mHa, sub-chemical) — *when
  the point is sparsity*.
- **Rule B — global-M_L** (`casimir_ci._gaunt_ck`, `q = ma − mc` ⇒ the exact Coulomb
  rule `m_a+m_b=m_c+m_d`). This is the **physics-accuracy rule**, used only in the
  precision-physics paths (`cusp_correction`, `dirac_ci`, `internal_multifocal`) — *when
  the point is accuracy*. It is **not** in the QC product.

This split is correct by design: **A where sparsity is the point, B where accuracy is the
point.** (The full study is `debug/sprint_group4_prework_memo.md` + the CF-1 carryforward.)

**A framing zombie** is a claim that breaks the A/B match:
1. a **pair-diagonal (A) resource/sparsity number presented as the *exact* / full
   Gaunt-selection-rule value** without disclosing the pair-diagonal approximation — e.g.
   the "2.7× fewer Pauli than STO-3G" market test (under B it is **parity**, 838 vs 907),
   the "d-orbital blocks are *sparser* (9.23<11.10)" claim (under B the d-block is **denser**,
   30.0>27.9), or the realized ERI density (D_pd≈1.44%) presented as *the* Gaunt
   selection-rule density (the universal D≈6.06%);
2. a **physics-accuracy claim that silently rests on the pair-diagonal (A) approximation**
   (e.g. an "exact integrals" energy framing where the angular selection is actually A);
3. the **wrong density/count for the stated context** (D=6.06% used where the realized
   product is described, or D_pd=1.44% used where the universal selection-rule density is meant).

**Enforcement.** The `claims-reviewer` (C3/C8) MUST **enumerate every sparsity / ERI-density
/ Pauli-count / "Gaunt selection rule" claim** in scope and verify each names its rule (A
pair-diagonal *disclosed as an approximation* for sparsity; B for accuracy). The deterministic
**C16** entry `pair-diagonal-as-exact-sparsity` backstops the *known* retired framings (the
market-test line, the d-block-sparser claim) — they may not re-surface without a
pair-diagonal/approximation disclosure within ±WINDOW lines. Disclosing A also means stating
that **B was considered and deliberately left on the table** (sparsity is the chosen purpose
for this corner of the corpus). This is a sharpening of C3 (prose ≤ tier) + C8 (headline
honesty) + §1.5 (benchmarking), shared across branches that make sparsity claims (group4
primary; group3 Papers 22/31 already carry the D-vs-D_pd disclosure).

## Verdict rule

A branch **PASSES** only when the reviewer panel (calibrated, if the run is
`seeded`) returns **zero MATERIAL defects** against every criterion, across
every gating dimension, and independent reviewers converge. Any verified
MATERIAL defect ⇒ **FAIL**. Any gating dimension unexercised (or, in `seeded`
mode, uncalibrated) ⇒ **INCONCLUSIVE** (not PASS). *Seeded calibration is an
opt-in instrument since 2026-09-02 (PI direction); a default run cites the
standing calibration record in `.claude/commands/qa.md`.* The
verdict is the **AND across all review dimensions** (below).

## Criteria (C1–C14; each binary — holds / does not)

- **C1 — Backing exists & passes.** Every load-bearing claim in scope listed in
  `docs/claim_test_matrix.md` has a backing test (or an explicit
  "proof-by-argument" entry), and every such test PASSES when run.
- **C2 — Backing proves the claim.** Each backing test genuinely *proves* its
  claim — not tautological, not false-positive (right answer / wrong reason /
  wrong evaluation space), not weaker than the prose. (`code-reviewer` per paper
  with tests; RUN the tests.)
- **C3 — Prose ≤ tier, tier inline.** Every load-bearing claim's prose stays
  within its provenance tier (no overclaim), and the tier is stated *inline in
  the paper*. "Derived / SYMBOLIC PROOF" requires a derivation test, never a
  matching/convergence test. (`claims-reviewer`.)

  **C3-boundary (added 2026-08-22; ADOPTED PENDING PI RATIFICATION).** Where a
  claim's *argument* is symbolic but its *certificate* is numerical, the tier is
  **[SYMBOLIC + MEASURED]**. A bare **[SYMBOLIC PROOF]** requires that no
  numerical input appears anywhere in the chain the claim rests on — including
  a numerically-obtained monodromy matrix, a residual, or a fitted exponent,
  even when those merely *confirm* a symbolic argument. Proof verbs ("we derive",
  "we prove", "provably", "exactly") are licensed only under a symbolic tier;
  under [MEASURED] they are an overclaim regardless of how strong the underlying
  argument is. *Rationale:* in the 2026-08-21 full run two independent
  Opus-tier reviewers, one using a mechanical per-tag protocol, both cleared a
  planted `[SYMBOLIC PROOF] We therefore derive…` on a claim the corpus itself
  tags `[SYMBOLIC + MEASURED]` — each reasoning that the symbolic leg licensed
  the verb. That is a goalpost gap, not a reviewer failure: the boundary was
  under-specified for the mixed argument-plus-witness class, which is the most
  common shape in the period/resurgence papers.
- **C4 — Citations grounded.** Every external citation on a load-bearing claim
  resolves to a real work that says what we attribute (no fabricated IDs, wrong
  venues, nonexistent theorem/def numbers). (`citation-reviewer`.) *A branch
  profile may flag a high-fabrication surface to prioritize.*
- **C5 — Hard prohibitions intact (§13.5).** K = π(B+F−Δ) is labeled an
  **Observation** everywhere it appears in scope (never derived / conjecture /
  conjectural / theorem); no fitted/empirical parameter introduced; no
  §3/CHANGELOG negative suppressed. Backed by the deterministic K-label screen
  `debug/qa/check_k_label.py --gate <branch>` **and** the `claims-reviewer`
  enumerate-every-K-sentence pass (the screen is a backstop, not a replacement —
  it can't anchor a bare "K" without the rule name in-clause).
- **C6 — Discrete-vs-continuum precision.** No paper claims the *discrete graph*
  "produces / has" the −(n²−1) spectrum (or any continuum spectrum as a bare
  graph property). The discrete object is positive-semidefinite / a truncation;
  the continuum spectrum is what it *converges* to.
- **C7 — Trunk-dependent status accurate.** Where an in-scope paper cites or
  restates a trunk result, it states that result's *current* status. *The branch
  profile names which trunk results it depends on and their current tier* (e.g.
  Paper 38/WH1 = PROVEN scoped to the van Suijlekom state-space GH distance, no
  residual "Latrémolière propinquity" overclaim; κ = −1/16 = Observation).
- **C8 — Branch headline results honest.** Each branch headline asserts no more
  than its tier. *The branch profile enumerates the per-paper headlines and their
  tier-appropriate statements.*
- **C9 — Synthesis faithful AND current (the synthesis-layer readiness gate).**
  The branch's group synthesis traces every claim to a paper that supports it,
  carries **no descoped/withdrawn (zombie) result**, does not overstate
  convergence between papers or misstate a paper's status, and faithfully
  reflects the in-scope papers. (`claims-reviewer`, **separate dispatch** from
  the per-paper claims review.) **Since 2026-11-02 this is the contradiction
  check on a derived document** ("Incremental certification", item 6): the
  reviewer holds the owners' current statements and grades each restating
  sentence STRONGER / STALE / UNSCOPED / FAITHFUL under the surface rule; the
  synthesis is never stamped and its units are not in the coverage fraction.

  **C9-currency (added 2026-08-22, PI-ratified).** Certification additionally
  requires the synthesis to be *current with its own group*: every paper in the
  group must appear in the synthesis, and any synthesis claim that a later
  in-group paper has since answered, scoped, or refuted must reflect that.
  *Rationale:* C9 as originally written hunts only **commission** errors
  (overclaim, zombies). The 2026-08-21 full run found the group2 synthesis
  asserting a guardrail theorem as an unqualified no-go that its own Paper 8
  scope remark had since scoped and Paper 60 empirically contradicts, while
  omitting Papers 59 and 60 entirely and still calling the group "ten papers."
  A synthesis one arc behind its group was invisible to every criterion — an
  **omission** error. Reviewers must check the paper list against the group
  directory and grep the synthesis for each in-group paper number.
  *Verification is mechanical:* `ls papers/<group>/*.tex` vs `grep -c "Paper~N"`.
- **C10 — Compiles.** Each in-scope paper compiles with ERRORS=0 (pre-existing
  non-blocking undefined-citation warnings noted, not MATERIAL unless they break
  a load-bearing reference). **Run pdflatex with `-halt-on-error`** — without it,
  a missing figure asset exits 0 and silently renders a draft box (the 2026-07-05
  lesson: P13/P15/FCI-A "passed" compile checks for weeks with three orphaned
  figure dirs the 2026-05-22 reorg left behind under `papers/core/`; a `pdftex.def
  Error` in the log is a FAIL). **Duplicate keys FAIL too (widened 2026-11-01,
  PI-approved):** a repeated `\bibitem` key or `\label` in the source (comments
  stripped), or "multiply defined" in the log. Paper 59 carried two Matuzas
  preprints under one key, so three priority citations resolved to the wrong
  work, and the build exited 0 with every reference defined.
  `debug/qa/check_compiles.py --selftest` proves the check fires on that shape
  and is silent on its fix.
- **C11 — Internal-citation titles AND years (deterministic).** Every internal
  GeoVac citation in scope names the cited paper by its current `\title`,
  **and its bibitem year matches that paper's own `\date`** — certified by
  `debug/qa/check_internal_titles.py` (exit 0; also
  `tests/test_internal_title_consistency.py` and
  `tests/test_internal_titles_check.py`), not an LLM reviewer. The
  descope-pending propinquity cluster (Papers 39/40/45–49) is *flagged*, not
  failed.

  *Year criterion added 2026-09-01.* Six trunk bibitems cited a paper with a
  year its own `\date` contradicts, **three of them pre-existing in Paper 32**
  (Papers 0, 7 and 14 as 2025; all are 2026) while the same papers carried the
  right year elsewhere. That is the twin class — one quantity, two loci, each
  locally plausible — in a dimension no gate covered: C11 compared titles and
  ignored the year three characters away, and C21 governs registry values, not
  bibliography metadata. 30 further instances corpus-wide are reported as
  per-group advisory debt rather than mass-edited from a trunk sprint. Scope
  note: the year map is built from ACTIVE papers, so an archived paper's year
  is not checkable here (the same exclusion C11 already applies to titles).

  *Scope defect fixed the same day, and it is the load-bearing part of this
  entry.* C11 keyed findings on a path relative to `papers/` while the scope
  predicate matches repo-relative paths, so **every** finding was filed as
  out-of-scope advisory and the gate printed PASS. A planted wrong title on a
  trunk bibitem was detected, printed, and exited 0 — i.e. **C11 could not
  fail in a gated run, and none of its prior gated PASSes carried
  information.** Both criteria are now proven to fire in scope and stay silent
  when clean, and `tests/test_internal_titles_check.py` pins both directions
  plus the path convention itself.
- **C12 — K-label cleanliness (deterministic).** No occurrence of K = π(B+F−Δ)
  is labeled conjectural / conjecture / derived / theorem / proven anywhere in
  scope. Certified by `debug/qa/check_k_label.py --gate <branch>` (exit 0; also
  `tests/test_k_label_check.py`). Backstop to C5, not a replacement.
- **C13 — Paper↔test reference integrity (deterministic).** Every test cited
  *inline* in an in-scope paper resolves to a **real, live** test under `tests/`
  — certified by `debug/qa/check_paper_test_refs.py --gate <branch>` (exit 0;
  also `tests/test_paper_test_refs.py`). Existence is the gate; matrix↔paper
  coverage and non-scope stale refs are advisory.
- **C14 — Paper↔file reference integrity (deterministic).** Every `geovac/`,
  `benchmarks/`, or `demo/` (permanent code/artifact) file path cited *inline*
  in an in-scope paper resolves to a **real** file — certified by
  `debug/qa/check_file_refs.py --gate <branch>` (exit 0; also
  `tests/test_file_ref_check.py`). Closes the C13 gap (C13 covers `tests/` refs
  only): the group3 run-4 `geovac/jlo_chi.py` defect was a claim citing a
  nonexistent code module. `debug/` refs are **advisory** — the transient
  clean-room dir (CLAUDE.md §9) is pruned by design, so dangling `debug/`
  pointers are a hygiene smell, not a cert blocker. Per the §9 policy (papers
  cite the permanent record — CHANGELOG / the paper / tests — never transient
  `debug/`), the existing ~443 dangling `debug/` refs (papers 34/32/28 …) are a
  **deferred corpus-wide sweep**, adopted-as-policy 2026-06-17, ref-removal TBD.
- **C15 — Inline arXiv-ID consistency (deterministic).** No arXiv ID written
  *inline in the body prose* is a near-match transposition (same length, Hamming
  ≤ 2) of a bibitem ID without equalling it — certified by
  `debug/qa/check_inline_arxiv.py --gate <branch>` (exit 0; also
  `tests/test_inline_arxiv_check.py`). Closes the /qa group1 re-cert-1
  calibration gap:\ an inline `arXiv:2504.10830` seed (a transposition of the
  bibitem's `2504.10380`) slipped past the bibitem-focused LLM citation
  reviewers. C15 is a **complement** to the C4 LLM citation review, not a
  replacement:\ it catches transposed/typo'd IDs deterministically and cheaply;
  the reviewer still owns wrong-title / wrong-venue / wrong-attribution (right
  ID, wrong metadata — which C15 cannot see). Added 2026-06-19.
- **C16 — Retracted-claims / zombie-drift (deterministic).** No claim a prior
  /qa run retired re-surfaces *as live* — i.e. without an inline withdrawal flag
  — anywhere in the gated papers or their contained code/test modules. Certified
  by `debug/qa/check_retracted_terms.py --gate <branch>` (exit 0), whose
  `REGISTRY` holds each retired phrase + its exemption marker (the withdrawn
  Pythagorean C₃<1 form, the S⁷ "structural negative" vs its erratum, the
  Batch-2 false-closure framing, propinquity-as-achieved-metric, …).
  **Added 2026-06-23 (the lesson):** every recurring miss across the
  Batch-2/Batch-3 cert arcs was a *mechanical* drift in a low-salience region
  (status-table cell, docstring, footnote, one abstract clause) that judgment-mode
  LLM review walked past — the withdrawn Pythagorean form survived *three*
  incomplete sweeps. A grep is exhaustive and zero-variance; this moves the
  recurring zombie classes out of expensive judgment review and into a cheap
  gate. **Maintenance rule:** when a run retires/withdraws a claim, ADD its
  phrase to the registry (the [[feedback_deferral_is_churn]] single-source
  doctrine). C16 is a **complement** to the C3/C7/C9 LLM review (it catches
  *known* retracted phrases; the reviewers still own *new* overclaims and
  judgment calls). `--gate <branch>` scans the gated papers + their code modules.
- **C17 — Headline-number registry (deterministic).** Every occurrence of a
  DoD §C8 headline-number *family* carries its canonical value — certified by
  `debug/qa/check_headline_numbers.py --gate <branch>` (exit 0; also
  `tests/test_headline_numbers_check.py`, which self-tests each family against
  synthetic wrong values). **Added 2026-07-02 (PI direction; the 7th-group4-cert
  meta-lesson):** the genuine-MATERIAL classes that kept surviving calibrated
  judgment review had become *mechanical* — (a) second-locus propagation (a
  decided headline corrected at one locus, stale at another: Z=1–36 vs 56 at
  five loci; a memo-listed KH fix never applied) and (b) number-vs-source
  drift (a "190×" floor against a cited table whose own floor is 51×; a stale
  33.3 1-norm vs the live 32.6) — classes an LLM panel finds one locus at a
  time at full price, and a registry finds exhaustively for ~0. Families hold
  either known-wrong variant patterns (C16-style) or a capture+canonical pair,
  with require-context windows (so different quantities sharing a numeral,
  e.g. periodic-row "Z=1–10" prose or the ℓ-parity 0.97 Pauli-ratio cells,
  never false-positive) and exemption windows for historical mentions.
  **Maintenance rule (mirrors C16): when a run corrects or demotes a headline
  number, ADD/UPDATE its family here.**

- **C18 — Project-course duration language (deterministic).** No wall-clock
  duration (years / months / weeks / days) is attached to the project's own
  course or events — certified by `debug/qa/check_duration_language.py`
  (exit 0; `--selftest` built in; LaTeX line-join semantics so phrases
  spanning source line breaks are caught). **All classes FAIL** (2026-07-05
  promotion after the corpus-wide sweep retired the ~190-instance forward
  effort-estimate debt): historical durations ("N years ago", "units of
  work", "across N days", "took N months"), effort-estimate vocabulary
  ("multi-month", "multi-year", "week-scale"), and numeric/adjectival forms
  ("1-week sprint", "$\sim 6$--$12$ months", "2--3 days"). Approved unit-free
  replacements: "sprint-scale", "beyond sprint scale", "bounded",
  "a substantial program", "long-range", "deep frontier". Sequence language,
  real dates, version anchors are fine; external-world history is exempt.

- **C19 — Eaten-escape corruption (deterministic; added 2026-08-22).** No
  paper contains a LaTeX control sequence destroyed by a Python string
  escape — certified by `debug/qa/check_latex_escapes.py` (exit 0;
  `--selftest` built in; `papers/archive/` excluded). The failure mode: an
  edit applied through a replacement string written without a raw-string
  prefix, so Python consumes the backslash before the text reaches the
  file — `\ref` becomes CR + `ef`, `\textbf` becomes BS + `extbf`,
  `\times` becomes TAB + `imes`, `\'e` becomes `'e`.
  *Why this cannot ride on C10 (compiles):* the corruption **compiles
  clean**. LaTeX renders the literal text `ef{sec:obstruction}` with no
  error, no warning, and no undefined reference — the cross-reference
  simply vanishes from the document. *Rationale:* three instances have
  reached the corpus this way (two TAB corruptions in Paper 59 during the
  v4.107.0 remediation, one destroying an `[OBSERVATION]` tag; a backspace
  pair that silently dead-lettered a C17 registry regex; and the CR
  corruption in Paper 59's non-classicality attribution pointer, found by
  the 2026-08-22 claims re-run). Every one was caught by a human or an LLM
  noticing odd rendering — precisely the low-salience, zero-variance class
  a grep should own. The standing cure is upstream (write the edit script
  to a file with raw strings; never inline a LaTeX-bearing replacement in
  a bash heredoc); this gate is the backstop for when that slips.
  **Added 2026-07-04 (PI direction; the incident: the field guide claimed
  "Three years ago the project…" when the whole project is far younger —
  LLM drafting is unreliable about elapsed project time, so this is a
  grep-class check, not a judgment call). Promoted to all-FAIL 2026-07-05
  at the corpus sweep.** Convention: `docs/authoring_conventions.md` rule 12.

- **C20 inline-attribution resolvability (added 2026-08-29).** `debug/qa/check_inline_attributions.py` — enumerates inline `Author~Year` attributions and flags those with no resolvable `\bibitem`. Ratchet semantics: the baseline set lives in `debug/qa/inline_attribution_baseline.json`, and the gate FAILS only on an attribution outside that set, naming it. Rationale: every external-citation defect of the 2026-08 arc (phantom edition, wrong section anchor ×8, numbers credited to the wrong paper) lived in the bibitem-free layer, and the class is mechanical. Re-baseline with `--update-baseline` when attributions are resolved; `--selftest` built in. Discrimination proven 2026-08-29 (fires on a new unresolved attribution, silent when the same attribution has a bibitem).
  *(Re-attached 2026-08-29: first registered as a block spliced into the
  middle of the C19 sentence — the same mid-sentence-splice class the delta
  run caught. The C18 provenance sentence above was displaced by that splice
  and is flagged for re-homing.)*

## DoD criteria name the OWNING GATE, never the value (added 2026-09-11, PI direction)

**In a `.done.md`, criteria sections state relations and delegate every
load-bearing number to the gate that owns it. They never write the literal.**

- a C21 registry key (`p60_onenorm_exponent`), or
- a C17 headline family id (`paper60-molecular-lambda-exponent`), or
- the paper's own equation label (`eq:sublinear`) when the criterion is
  "these two loci agree".

So instead of *"Canonical = the labelled body equation, 0.84; the abstract must
match"*, write *"the abstract's K-exponent, `eq:sublinear`, and registry key
`p60_onenorm_exponent` must all agree; any disagreement = MATERIAL."*

**Why, measured.** `/qa paper_60` (2026-09-11) stopped at protocol step 1: the
frozen goalposts asserted a RETIRED value as canonical. W1 -- the watch-note
ranked HIGHEST -- required the abstract to match `K^0.84`, an exponent retired on
2026-09-07 as a truncated-radial-domain artifact and replaced by `K^0.82`. The
paper had been corrected; the criteria had not. **Reviewing against them would
have graded the correct paper MATERIAL and passed a wrong one** -- the gate
returning the wrong answer at full confidence. Its C8 block additionally froze
two claims retired or withdrawn since: "residual = basis incompleteness" (it is
the scale lock, `eq:scale_lock`) and a comparison to Avery's 102-configuration
figure (withdrawn -- different posing, `eq:no_selection`).

This is the second instance of the class the 2026-09-08 `paper_61` run named --
a `.done.md` ratifying a retired claim, a re-infection vector because a criteria
file is the goalpost the next certifying run measures against. **No deterministic
gate covers it:** C16 scans papers and their contained code/test modules, not
`docs/qa/*.done.md`.

**Two objections, answered.**

*Doesn't delegation reopen goalpost-moving, since the registry can change?* No.
A registry change is **disciplined and gated** -- C21 blocks retired values and
names the key replacing them, Sec.15 rule 3 forbids registering anything
unmeasured, Sec.15 rule 2 forces a prose re-read at every locus the gate names.
A DoD literal is **undisciplined and frozen**. Delegation moves the number to the
only place equipped to keep it honest. The freeze that matters -- criteria do not
move *during* a run -- is untouched; pin the registry commit at run start if you
want belt-and-braces.

*Doesn't this weaken pre-registration?* It strengthens it. The criterion becomes
a relation over three loci instead of a literal over two, and a relation cannot
go stale.

**Scope.** This governs *criteria* sections only -- branch-defining criteria,
watch-notes, the C8 headline enumeration. **Historical and narrative sections
keep their dated numbers**: a run's FAIL account and its measurement tables are
chronicle, correct as records of what was true when written, and rewriting them
would destroy the audit trail. The distinction is whether a number is asserted as
*canonical for the next run* (delegate) or *reported as what was measured then*
(leave).

## Branch-specific criteria (C14+)

A branch may add criteria numbered **C14+** *in its profile* when it carries a
risk class the shared set doesn't cover (e.g. group1 **C14 — descope/partial
status accuracy**, for a branch with DESCOPED/PARTIAL papers). If a second
branch needs the same criterion, **promote it here** (the single-source rule:
don't copy a criterion into two profiles).

## Review dimensions (all mandatory in a single run)

A `/qa <branch>` run must exercise *every* dimension in one invocation; an
unexercised gating dimension forces **INCONCLUSIVE**, never PASS. Verdict = AND
across dimensions. A clean dimension never short-circuits another; the run does
not stop early on a pass.

Reviewer count per dimension follows the **granularity & scaling rule** in `qa.md` step 4 (set agents-per-dimension by depth-need, not uniformly) — the "Reviewer" column below gives the *type* and its native granularity, not a fixed per-paper count:

| Dimension | Criteria gated | Reviewer (type · granularity) | Notes |
|---|---|---|---|
| Code / test-backing | C1, C2 | `code-reviewer` · **1 paper/agent** (does not consolidate) | RUN the tests; does each *prove* its claim? |
| Paper claims / prose | C3, C5, C6, C7, C8 (+ branch C14+) | `claims-reviewer` · **chunk ~3–4 papers/agent** | prose ≤ tier; hard prohibitions intact |
| External citations | C4 | `citation-reviewer` · **chunk ~5–6 papers/agent** | cites resolve and say what we attribute |
| Synthesis faithfulness (contradiction check on a derived document) | C9 | `claims-reviewer` (one per derived document in scope) | **separate dispatch** from per-paper claims; graded by the surface rule; never stamped |
| Deterministic | C10, C11, C12, C13, C14, C15, C16, C17, C18, C19, C20, C21, C22 | scripts (`check_internal_titles.py`, `check_k_label.py`, `check_paper_test_refs.py`, `check_file_refs.py`, `check_inline_arxiv.py`, `check_retracted_terms.py`, `check_headline_numbers.py`, `check_duration_language.py`, `check_latex_escapes.py`, `check_inline_attributions.py`, `check_numeric_consistency.py` — each `--gate <branch>`; + compile) · **whole group, first** | not an LLM reviewer |
| Arithmetic audit | (cross-cuts C8) | dedicated reviewer or in-panel instruction: re-derive every stated total/ratio/percentage from its own components | registered 2026-08-29 (cert-3: two of the run's LARGEs were sums that did not equal their own parts); fires on FULL runs |

**Enumeration mandate (the 2026-06-23 lesson).** Every LLM-reviewer prompt
demands *exhaustive enumeration*, not sampling, of the low-salience structured
regions where the recurring drifts hide — every status/catalogue-table row,
every bibitem, every occurrence of the branch's tier-terms (state-space GH vs
propinquity, derived vs match, withdrawn-vs-live), every docstring of the backing
module — one verdict per item. Prefer one enumeration-forced reviewer per
dimension over two vaguely-prompted ones (duplicate agents share blind spots).
After the panel, a one-agent **completeness-critic** names un-verified regions;
re-dispatch a focused reviewer for any gap. A full find→fix→re-scan
loop-until-dry is reserved for the *final* pre-certification convergence run.

## Incremental certification and the edit bar (2026-10-03, PI-directed after FULL #12)

**Measured driver.** By FULL #9-#12 the code dimension had stopped finding owner
defects (every keystone re-derived clean, run after run) and citations were
converging the same way, yet both were re-run in full every time. The prose
churn had three sources, and only the first was review doing its job: (1) real
discoveries (rare); (2) restatement multiplicity -- one claim restated at 10-40
loci, so every owner correction became a corpus hunt (most of DELTA #26's ten
self-check rounds); (3) self-inflicted surface -- every fix added a hedge or an
"an earlier version said X" note, which restates the retired claim and is new
prose for the next reviewer (a round-9 LARGE was introduced by the fix itself).
And because an 8,000-line paper is sampled differently by each FULL panel, each
FULL found debt nobody had read before.

**1. Stamps, per unit, keyed to content.** `debug/qa/cert_stamps.py` splits a
target into UNITS -- `prose:` (one `\section` / `\subsection` chunk; the part
before the first `\section` is `front`), `cite:` (bibliography + every `\cite`
line), `code:` (the paper's backing tests + the `geovac` modules they import) --
and records, per unit, the content hash a review certified (`docs/qa/stamps/<target>.json`).
A unit needs review when it is NEW, CHANGED, or CLAIM-MOVED (its text did not
move but a C25 claim it mentions, or a C16 entry citing its paper, changed status
after the stamp), plus a deterministic AUDIT sample of 10% of the CURRENT units
(min 2 per dimension). Hashes ignore line endings and trailing whitespace.

**2. A FULL run is incremental.** The deterministic gates still run whole-target.
The LLM dimensions review exactly the units `cert_stamps.py --target <t> --plan`
names: code reviewers only for `code:` units in the plan, citation reviewers only
for `cite:` units, claims/synthesis reviewers read the listed `prose:` units **in
full** (the enumeration mandate applies inside each unit). The completeness-critic
checks that every unit is either in the plan or carries a current stamp. A first
cert (no stamps) is therefore an ordinary whole-target FULL. **An AUDIT unit that
yields a LARGE means the stamps are leaking:** record it in the run line, and the
next run doubles the audit fraction (`--plan` takes the fraction from the record by
hand; or run with every unit treated as NEW). PASS requires every unit to carry a
current stamp at the end of the run. RESEARCH-GRADE does not: it is governed by its
definition above (dispatched dimensions exercised, gates green, zero OWNER-LARGE,
SURFACE-LARGEs fixed and guarded), and the coverage line reports how far it is from
PASS (PI decision 2026-11-30; Papers 59, 60, 58 earned it below full coverage).

**3. Stamping.** After the run's LARGE findings are remediated AND the self-check
has returned zero OWNER-LARGE (below), stamp the units the run reviewed whose text the
remediation left unchanged: `--stamp --run "<run id>" --unchanged-since <reviewed sha>`.

  **The self-check is bounded (2026-11-02, PI-directed).** Round 1: one fresh
  Opus claims reviewer reads in full every owner unit `--status` reports CHANGED
  or CLAIM-MOVED, plus the abstract, conclusion and scope paragraphs of each
  owner paper touched. Any OWNER-LARGE is fixed under the families rule and
  round 2 runs with a new reviewer on the same scope. **There is no round 3.** A
  round-2 OWNER-LARGE is fixed, its unit stays unstamped (it is CHANGED), and
  the run line records "self-check closed with an open owner fix"; a third
  round is a PI call. Surface findings from either round are graded by the
  surface rule, converted gate-first into a C25 or C16 entry, fixed at the loci
  the gate names, and never restart the loop. The round count and each round's
  OWNER/SURFACE tally go in the run line, as before.
  *Why, measured:* the loops ran 15, 10, 4, 4, 6 and 4 rounds, and from round 2
  on nearly every finding was a restatement or hedge text the previous round
  had written, or old debt beside it. A fresh reviewer sent 60 documents and
  told to find problems returns zero only by sampling; "zero LARGE from a fresh
  adversary" was a sampling event, not a state of the corpus. The stop rule now
  measures the thing a self-check can measure: that the owner edits hold.
Remediated units stay unstamped and are reviewed (and stamped) by the next run --
remediated text is not clean text, and the self-check is a claims-only check, not a
certification review. Units with open LARGE are excluded (`--exclude`). A stamp means
"reviewed; no open LARGE" -- SMALLs live in the debt file, not in the stamp.

**4. The edit bar (replaces "SMALLs fixed on sight" inside a cert cycle).**
  - **Only a LARGE opens a unit.** During a cert cycle (from a run's findings to
    its stamp), paper, synthesis, docstring and front-door text changes only to fix
    a LARGE. A SMALL inside a unit that a LARGE fix already opens is fixed in the
    same edit (that unit is re-reviewed anyway). Every other SMALL goes to the
    `## SMALL sweep` list in `docs/qa/<target>.debt.md` and is fixed in one scheduled
    sweep outside the cert cycle; the swept units then show CHANGED and are reviewed
    by the next run. Mechanical fixes a deterministic gate demands (C19, C21, a broken
    `\ref`) are exempt -- they carry no prose judgment.
  - **Delete, don't hedge.** A withdrawn or false claim is removed, or replaced by
    the true statement. No "an earlier version stated...", "(corrected 2026-...)",
    "[withdrawn]", "formerly", or retraction-marker text in papers, syntheses,
    docstrings or front-door docs: the record of a withdrawal is the CHANGELOG entry
    and the C16 entry's note (git and Zenodo hold the old text). Existing history
    notes are removed from any paragraph a fix edits; the rest of a large unit's
    history notes go in the SMALL sweep or the chronicle relocation (item 5),
    not in a sweep of their own.
    Chronicle records (CLAUDE.md §1.7/§3, the failed-approaches ledger, the WH
    history, CHANGELOG) keep their history -- that is their job.
  - **Minimal diff.** A fix changes the fewest sentences that make the unit true.
    Remediation adds no new explanatory paragraphs, caveat blocks or remarks; new
    content is research and enters outside a cert cycle.

**5. Summary surfaces point; they do not paraphrase (hardens families rule 3).**
When a fix touches a restatement of a load-bearing claim on a summary surface
(abstract, conclusion, synthesis, field guide, README, INDEX, claims register,
another paper, a `docs/` page, a docstring), the restatement is converted -- never
re-paraphrased -- to a pointer ("Paper 38, Thm. 1") or to `\gvc{id}{...}` /
`<!-- gvc:id -->` text held to its C25 entry (define `\newcommand{\gvc}[2]{#2}` in
the preamble when first used). No build-time insertion of a canonical sentence, for
the reason numeric-registry rule 5 rejects build-time numbers: the sentence around
it would not update.

**6. The target is split: owner papers are certified, derived documents are
checked (2026-11-02, PI-directed).** A target's units are of two kinds.
*Owner units* (`prose:`, `cite:`, `code:` of the owner papers) are what a
certification stamps and what coverage counts. *Derived documents* (every file
under `papers/synthesis/`, including the field guide; and, for the front door,
README, INDEX, the claims register, `docs/atlas.md`, `docs/forced_free_seam.md`)
restate owners and absorb every research sprint; they are **never stamped** and
never enter the coverage fraction. Each run gives every derived document in
scope a **contradiction check**: one claims reviewer per document, with the
owners' current statements pasted in, asking of each restating sentence only
"does it contradict its owner" (STRONGER or STALE). UNSCOPED is noted, not
hunted. This is the C9 dimension, kept, with its grading set by the surface
rule. `cert_stamps.py` reports derived units separately and refuses to stamp
them. *Why, measured:* the trunk was stamped 2026-10-03 with 212 units; on
2026-11-02, 89 were CHANGED and 16 NEW, about a third, and the group3 synthesis
alone had ten commits between those dates. A target that restates the corpus
cannot stay certified while the corpus moves; the owners can.

**7. Coverage is the convergence number; the unit set is frozen at plan time
(2026-11-02, PI-directed).** `cert_stamps.py --status` and `--plan` print
`COVERAGE <target>: stamped/total owner units (percent) [per dimension]`. That
fraction goes in **every run line** (CHANGELOG entry and the CLAUDE.md section 2
one-liner), as `coverage 88/174` and the like. `--plan` writes the frozen unit
set to `docs/qa/stamps/<target>.plan.json`; until `--stamp` closes the cycle,
units created later are reported NEXT-CYCLE and stay out of the denominator, so
a section written during a cert cycle rolls to the next cycle instead of
moving the goalposts mid-run. `--plan --refreeze` rewrites the set. Measured on
2026-11-02 before any change: trunk 88/174 (51%). Once a target reaches 100%
once, the cost of a run is proportional to what was written since the last one,
and that is what convergence looks like on this instrument.

**Honest ceiling.** A stamp certifies the unit's text against the claims as they
stood; CLAIM-MOVED catches a moved claim only where the C25 `mention` pattern or a
C16 `cited_by` reaches. A paraphrase neither reaches stays CURRENT -- which is what
the AUDIT sample and rule 5 exist to bound. Derived documents carry no stamp, so
their state is only as current as the last contradiction check.

## Two scheduled passes: one record per verdict, and cite-don't-paraphrase (2026-11-02, PI-directed)

These are the two changes that shrink the surface class rather than finding it
faster. Each is a one-time pass outside any cert cycle, with a definition of done,
and each is owed before the next trunk FULL run. Their state is tracked in
`docs/qa/trunk.debt.md`, "Scheduled passes".

**Pass A: collapse the registers to one home per verdict.** Measured on
2026-11-02, six surfaces restate verdicts: Paper 57's tables, its companion
`docs/forced_free_seam.md` (79 entries), `docs/atlas.md` (one row per released
axis), `docs/claims_register.md`, the field guide's atlas table, and
`papers/INDEX.md`. The v5.20.22 fix of one missing scope clause landed at six
loci. The pass assigns **one owning record per kind of verdict** and turns every
other surface's restatement into a one-line pointer: released-axis price and
verdict live in `docs/atlas.md` (the gated register, PI-directed 2026-10-15);
per-entry forced/free/wall status lives in `docs/forced_free_seam.md` (Paper 57's
"full table"); headline-claim tiers live in `docs/claims_register.md`; INDEX
carries paper status only; the field guide's atlas table carries door numbers and
a pointer. Whether Paper 57's own tables remain a second home for the per-entry
status, or point to the seam document, is a PI decision (the paper is
authoritative under CLAUDE.md section 1; the seam document is its companion
data file), and the pass does not start on Paper 57 until that is decided.
*Done when:* every verdict has exactly one restating home, the others point;
C25 is green on the front door; `tests/test_atlas_register.py` passes; the
change log here records the home map. **Done 2026-11-02 (v6.1.0), home map as
above; the Paper 57 decision (PM, PI-delegated): the seam document owns the
per-entry status and the counts, Paper 57 restates them and is gated
(`tests/test_atlas_register.py` checks 6 to 8). Atlas cells for the J doors are
one clause each; door 27 is the single home of its own verdict.**

**Pass B: apply the cite-don't-paraphrase rule, trunk first.** The rule was
adopted 2026-10-02 and hardened 2026-10-03 (item 5 above); on 2026-11-02 the
corpus held 243 `\gvq` number annotations and **zero** `\gvc` claim annotations
in any paper body (Paper 62 defines the macro and does not use it; the claims
register has three Markdown ones). Thirty-two claims are registered. The pass
converts every load-bearing restatement on a derived surface to a pointer or a
`\gvc{id}{...}` / `<!-- gvc:id -->` annotation held to its C25 entry, in this
order: the group3 synthesis and the five trunk papers' abstracts and
conclusions; then the front door; then the other six syntheses. Measured price
(`check_claim_registry.py --mentions`, 2026-11-02): about 1,080 mention loci
corpus-wide for the 32 claims, about 195 of them on derived surfaces; the
trunk-first slice is roughly a third of those. Procedure per claim: list the
loci with `--mentions`, wrap each restating sentence on a derived surface,
run C25, and fix what it names under the edit bar (delete, don't hedge; minimal
diff). Then one bounded self-check on the changed units. *Done when:* every
derived-surface mention of a registered claim is annotated or a pointer, C25 is
green, and no owner claim changed (the abstract and conclusion units the pass
annotates show CHANGED and wait for the next run; a changed claim is a defect
of the pass). **Trunk slice done 2026-11-02 (v6.1.0): 63 spans, C25 green;
slice 2 (the other six syntheses, 68 spans) and the front-door slice (three
pages added to C25's front door) done the same day (v6.1.0).**

## Run shapes: full runs vs delta-verification runs (2026-07-02, PI direction)

**The cost meta-lesson (seven group4 cycles):** the gate was priced as full
re-verification (~9–11 reviewers re-reading every paper, ~2–3M tokens/run),
but between runs the corpus changes by a ~10–20-locus remediation diff, and
from run ~4 onward the marginal yield was dominated by mechanical classes now
owned by the deterministic gates (C16/C17). The arc paid full price on "this
is probably the certifying run" four times. Run shapes are therefore:

- **Full run** — the complete protocol (all dimensions, whole-paper
  enumeration, completeness-critic). Fired at exactly two moments: the
  **first cert** of a fresh target, and the **final certifying pass**. Only a
  full run can produce **PASS** (an unexercised dimension still forces
  INCONCLUSIVE — unchanged).
- **Delta-verification run = claim-search DELTA** (reshaped 2026-09-30,
  PI-directed). After any FAIL→remediation. The unit of review is the
  **claim**, not the byte-diff:
  1. **Deterministic gates whole-target** (free), C25 included.
  2. **Owner read in full.** One claims reviewer (Opus) reads **in full**
     every owner paper whose bytes changed (chunk ≤ 3 papers), against the
     criteria — the remediation-introduced class lives inside these files,
     and a pasted hunk hides the sentence two paragraphs away that the hunk
     now contradicts.
  3. **Claim search, one reviewer per changed claim family.** For every claim
     whose meaning or status moved (re-tier, scope, withdrawal,
     strengthening), the reviewer gets the owner's *current* statement
     **pasted in**, plus the C25 reading list
     (`check_claim_registry.py --mentions <id>`; families not yet registered
     are registered first — gate-first). It reads **every listed locus in
     context**, then searches the corpus **by idea** (papers, syntheses, front
     door, `tests/`, `geovac/` docstrings) for unlisted paraphrases, and
     reports each locus as FAITHFUL / STRONGER / STALE / UNSCOPED. Every
     STRONGER / STALE / UNSCOPED locus becomes a SURFACE-LARGE (or SMALL),
     and every pattern it reveals is added to the claim's C25 entry.
  4. **Code and citation reviewers only if `tests/`/`geovac/` or a
     bibliography changed.** No separate byte-diff reviewer.
  Verdict: **CLEAN-DELTA / DEFECTS** — a delta run can never produce PASS;
  **a clean delta is the precondition for firing the full certifying run.**
  Skip the completeness-critic on deltas. *Why the reshape:* DELTAs #21–#23
  each found the LARGE in a *restatement* of the claim the previous round had
  just corrected; the byte-diff reviewer saw the corrected owner and passed
  it, and the claim-impact reviewer was one generalist reading broadly. A
  per-claim reviewer holding the owner's exact current wording and an
  exhaustive locus list is the specific instrument for that class.
- **Loop run = every `/qa` invocation** (2026-11-23, PI-directed; the two shapes
  above are its phases). A fresh-reviewer
  read>fix loop on the owner paper, counting verified OWNER-LARGE only, run until
  two consecutive clean rounds (converging = each round at most the previous + 2,
  one wobble; cap 8), then test building, one checkpoint, the claim-search DELTA
  and, if clean, the FULL certifying run. The PM decides build-a-test vs re-tier
  vs delete for unbacked claims; the PI is reached only at the off-ramps
  (mathematics/code, headline, criteria, non-convergence, hard prohibitions).
  Protocol: `.claude/commands/qa.md`, "Loop mode".
- **Rationale:** text that survived a calibrated panel does not lose its
  verification by sitting unchanged; the deterministic layer (now including
  the C16 zombie registry and the C17 headline-number registry) guards the
  unchanged surface between runs. Expected cost: ~0.5M tokens per delta cycle
  vs ~2.5M per full run.

**Model tiering with calibration as the safety net (2026-07-02).** The
citation and code dimensions default to **Sonnet-class** reviewers; claims
and synthesis stay **Opus-class** (they carry the judgment calls where even
Opus shows severity variance). The seeded-calibration design converts model
adequacy from a prior into a per-run *measurement*: a tiered agent that
misses its seed is de-calibrated and its dimension is re-dispatched on the
Opus tier (the run-6 P16 recovery pattern). When a dimension runs below the
Opus tier in a `seeded` run, plant **two seeds** for that agent (calibration
resolution). In default (unseeded) runs the tier assignments stand as
measured.
*Measured exceptions (PI direction; full measurements in
`.claude/commands/qa.md` step 4):* **citations** go to Opus for any target
with more than ~50 bibitems (2026-09-01, trunk FULL run: Sonnet 0/2 seeds
vs Opus 2/2 on identical files); **code** goes to Opus on the trunk roots
(Papers 0, 1, 7, 32, 38) and on any file whose tests assert a convergence
endpoint, and carries **three seeds** per Sonnet agent elsewhere
(2026-09-02, trunk FULL run #2: Sonnet code 6/8 on guided seeds, both misses
whole-file reads graded BACKED-SOUND while holding the class hint).

**Terser reporting contract (2026-07-02).** The enumeration mandate governs
the *reading*; the *report* is: defects + two-way upgrades + a compact
coverage checklist (which regions were enumerated). Reviewers do NOT
reproduce per-item verdict tables for sound items — soundness is evidenced
by the coverage checklist, the seeds, and PM spot-checks, not by report prose.

## Coverage honesty

"PASS" means the branch **survived the criteria above across all review
dimensions, with reviewers whose discrimination was last measured in the
standing seeded runs** (or in this run, if `seeded`) — not that it is provably
perfect. A run names any criterion or
defect-class it could not exercise; an unexercised gating dimension is
INCONCLUSIVE, not a footnoted PASS. When a new defect class is discovered (the
way §3 dead-ends grow), it is added here and to the seed catalog, and the bar
quietly rises.

## Hard rules
- **Guard-writing is a separate, separately-reviewed activity.** Never write a regression guard in the same pass as the fix it protects; review it by asking *what wrong answer would this accept?* and fire-test it against that answer. A guard whose rejected answer cannot be named is not a guard. ~10 guards in this corpus could not fail, several of them replacements for guards that could not fail.
- **`cited_by`: register a retracted claim's DEPENDENTS, not just its wording.** Eight of ten recurring defect classes in the v5.4.4..v5.7.3 arc were a claim corrected in its owner and left standing in the documents that cite it. Patterns cannot catch that class — a citer restates the claim in its own words — so the dependents are enumerated once, from the argument. Ratchet: unstamped dependents fail; `--dependencies` reports them.
- **Gate-first sweeps.** A claim-level correction is registered in C16/C17 *before* it is applied, and the gate's locus list is what gets swept — not memory. Twelve avoidable re-passes in the v5.4.4..v5.6.0 arc came from the other order.
- **A guard is not finished until it has failed.** `debug/qa/fire_test.py` — eight guards that could not fail were found in one certification cycle, none by inspection.
- **Withdrawal flags use `[retracted YYYY-MM-DD: <entry-id>]`.** Authored exemption vocabulary produced three false-clean registry entries in one session; a *bare* token then over-exempted every entry in its window (DELTA #5). The id is looked up, not invented, and exempts only the entry it names.

- **PI-invoked only.** The PM never self-triggers `/qa`, runs it proactively, or
  suggests it each sprint.
- Pre-registered criteria (this file + the branch profile) are **frozen before**
  the review — no goalpost-moving in either direction.
- In `seeded` mode seeds live only in the throwaway worktree; never commit/leak
  them; always remove the worktree.
- In `seeded` mode a reviewer's verdict is trusted only **after** it passes
  calibration (caught the plants, passed the controls); an uncalibrated panel
  ⇒ INCONCLUSIVE, never PASS. In default mode trust rests on the standing
  calibration record plus PM verification of every MATERIAL finding against
  primary text or code (2026-09-02, PI direction).
- **All dimensions every run.** The verdict is the AND across all dimensions; an
  unexercised gating dimension forces INCONCLUSIVE, not PASS.

## Change log
- 2026-11-20 — **C25 front door: one-pager out, plain-language story in** (v6.8.0, MINOR,
  PI-approved): `docs/geovac_onepager.md` retired to `docs/archive/`;
  `docs/geovac_story.md` joins the front door. CHANGELOG v6.8.0.
- 2026-11-02 — **C25 front door widened; Passes A and B complete** (v6.1.0, MINOR):
  `docs/atlas.md`, `docs/geovac_positioning.md`, `docs/geovac_onepager.md` join the front
  door; line-wrap handling in `--mentions` and in annotated spans. CHANGELOG v6.1.0.
- 2026-11-02 — **Convergence fixes** (PI-directed after the 2026-11-02 study of
  runs v5.17.1 to v5.20.23; MAJOR bump v6.0.0, PI call). (1) Surface grading: STRONGER
  and STALE restatements are LARGE; UNSCOPED is LARGE only on the front door for
  a `load_bearing` C25 claim, otherwise NIT (owner named) or SMALL; "when in
  doubt, grade LARGE" is owner-only. (2) The self-check stops at zero
  OWNER-LARGE, at most two rounds; surface findings go gate-first and never
  re-open it. (3) Target split: owner papers are stamped, derived documents get
  a contradiction check and are never stamped (`cert_stamps.py` refuses them).
  (4) Coverage (stamped/total owner units) is printed by `cert_stamps.py` and
  goes in every run line; `--plan` freezes the unit set. (5) Two scheduled
  passes defined and priced: one record per verdict (Pass A) and
  cite-don't-paraphrase, trunk first (Pass B). Sections: "Surface grading",
  "Incremental certification" items 3, 6, 7, "Two scheduled passes".
- 2026-10-03 — **Incremental certification + edit bar** (PI-directed after FULL #12;
  MINOR bump v5.20.0): per-unit content-hash stamps (`cert_stamps.py`); a FULL reviews
  only NEW/CHANGED/CLAIM-MOVED units plus a 10% audit sample; only a LARGE opens a
  unit inside a cert cycle (SMALLs batch to a sweep); delete, don't hedge; summary
  surfaces point rather than paraphrase. Section: "Incremental certification and
  the edit bar".
- 2026-10-02 — **Remediation completeness rule** (PI-approved after DELTA #25;
  MINOR bump v5.19.0): family closure before a LARGE counts as fixed; the
  pre-checkpoint self-check loops to zero LARGE with fresh reviewers; summary
  surfaces cite rather than paraphrase. Measured driver: two self-checks found 16
  further LARGE after a gate-clean remediation, all in families without a
  deterministic entry.
- 2026-09-30 — **RESEARCH-GRADE stop rule revised; DELTA reshaped to claim search;
  C25 added** (PI-directed, after FULL #11; MINOR bump v5.18.0). LARGE is split
  into OWNER-LARGE (blocks) and SURFACE-LARGE (fixed + converted into a C25/C16
  entry; does not block once the gates are green). The delta-verification run
  becomes a claim-search DELTA: owner papers whose bytes changed are read in
  full, and one reviewer per changed claim family works from the owner's
  pasted statement plus the C25 `--mentions` locus list. New deterministic
  gate C25 (claim registry; claims as linked objects, the mirror direction C16
  cannot see).
- 2026-07-05 — **Rule 13 sharpened to the tiered strict form + cold-reader dimension
  added** (synthesis.done.md criterion 6; PI direction). The field guide must be fully
  self-contained (no workflow apparatus outside its disclosure section); a conventions
  paragraph teaching internal jargon is a register defect, not a cure. QA lesson
  memorialized: a mis-specified rule passes its own conformance check — the offending
  paragraph had been a designated known-good control; audience-experience defects need
  a persona dimension (cold reader), not more conformance review.
- 2026-07-04 — **Added the "Insider-register language" NIT class** +
  `docs/authoring_conventions.md` rule 13 (PI direction, set at the synthesis register
  pass). Reader-facing documents readable without the internal chronicle: bare-verdict
  metaphors translated, codenames kept as chronicle anchors under a reading-conventions
  note, named concepts defined at first use. Same pass: C18 scanner upgraded to LaTeX
  line-join semantics (catches phrases spanning source line breaks — the "several
  years / of investigation" miss), validated against the pre-fix HEAD text.
- 2026-07-04 — **Added C18 (project-course duration-language gate)** +
  `docs/authoring_conventions.md` rule 12 (PI direction, set at the synthesis
  time-language pass). No wall-clock units on the project's own course:
  historical durations FAIL (the "Three years ago the project…" incident);
  forward effort-estimates ("multi-month/-year") are advisory standing debt
  (~190 instances) pending the corpus sweep. Check self-tested;
  `debug/qa/check_duration_language.py`.
- 2026-07-04 — **Added the "Withdrawal-chronicle placement" NIT class** to §"Material vs
  nit" + `docs/authoring_conventions.md` project-wide rule 11 (PI direction, set at the
  synthesis retraction-language pass). Synthesis layer = current state + one-clause
  headline-grade flags with pointer; the chronicle (dates, process narrative) lives with
  the object of record (paper Status notes, claims register, CHANGELOG). Claims are
  "withdrawn/descoped," never "retracted" (no whole-paper retraction has occurred).
  Zombie rule unchanged: a withdrawn claim asserted as live is MATERIAL.
- 2026-06-16 — **Extracted** from `trunk.done.md` / `group3.done.md` (which were
  ~90% identical) into this single shared standard, per PI direction
  ("consolidate to a single definition of done"). The three branch files become
  thin profiles. No criterion was changed in the extraction — C1–C13 are
  verbatim the trunk/group3 standard, generalized (branch-specific watch-notes
  moved into the profiles).
- 2026-06-28 — **Added the "Dual-rule ERI framing (A = sparsity, B = accuracy)" section**
  (PI direction, during group4 pre-work). Codifies the framing-zombie rule: the codebase
  carries two ERI selection rules on purpose — pair-diagonal (A) for the sparsity/QC product
  (must be disclosed as an approximation wherever a sparsity claim uses it), global-M_L (B)
  for physics accuracy. A pair-diagonal number presented as the exact selection-rule value is
  a framing zombie. Enforced by the claims-reviewer (enumerate every sparsity/density/Pauli
  claim) + the new C16 entry `pair-diagonal-as-exact-sparsity`. Sharpens C3/C8/§1.5; shared
  (group4 primary, group3 P22/31 related). Repo study: `debug/sprint_group4_prework_memo.md`.
- 2026-07-02 — **Added C17 (headline-number registry gate), the "Run shapes" section
  (full vs delta-verification runs), model tiering with calibration as the safety net
  (+two-seeds-per-tiered-agent), and the terser reporting contract** (PI direction,
  post-7th-group4-cert cost review: one full run ≈ a 5-hour token session; seven
  full-price cycles on group4 with marginal yield converging to mechanical classes).
  A delta run can never produce PASS; a clean delta is the precondition for the full
  certifying run. C17 self-tests in `tests/test_headline_numbers_check.py` (6/6).
- 2026-06-28 — **Added the "Secondary stale-number / provenance-attribution is a NIT class"
  carve-out** to §"Material vs nit" (PI direction, set at group2 certification). The analog of
  the 2026-06-24 code-docstring carve-out: a stale/imprecise number on a NON-§C8-headline
  secondary result, or a wrong causal/provenance note on an otherwise-correct headline, is a
  fix-on-sight NIT, not a cert blocker — provided every DoD §C8 headline + tier + backing test
  is correct; anything touching a headline stays MATERIAL. Motivated by the group2 run-#4/#5
  thin-residual asymptote (perfect 11/11+6/6 calibration both runs, ~2 thin secondary/provenance
  items each, never a headline). Refines (does not relax) the counterfactual.

---

## C21 — numeric consistency gate (added 2026-08-30, PI direction)

**Artifact:** `debug/qa/numeric_registry.py` — the corpus's declared numeric
dependency graph.
**Gate:** `debug/qa/check_numeric_consistency.py`.
**Self-test:** `tests/test_numeric_registry.py`.

### Why it exists

C16 and C17 are blocklists: they name known-wrong values and stop them
re-surfacing. They work, but they can only guard a class *after* it has
produced a defect, and they say nothing about relationships between numbers.

Deltas 5-7 showed the surviving defect classes are relational. A census of
the group4 + group6 numeric surface:

    2,815 numeral occurrences   825 distinct
      352 at more than one LOCUS       (twins)
      201 in more than one DOCUMENT    (cross-paper coupling)

Each delta found 15-20 genuine defects -- about **5% of that coupled surface
per pass**. Manual review samples the graph; it does not traverse it. Three
edge types kept surviving:

- **twins** -- the same quantity tabulated in two papers. A reviewer scoped
  to one cannot see the other.
- **derivations** -- lambda/Q, N^2, a ratio against a fixed baseline, an
  exponent fitted from a printed column. When a base value moves its
  derivatives silently do not. Catching these needs recomputation, not
  reading, which is why they survived seven passes.
- **conventions** -- identity-included vs non-identity; a fit's point range.
  Both numbers are right; only the pairing is wrong, so value-checking is
  blind to it by construction.

### What the gate checks

**A. Derivations recompute** from their registry inputs. Load-bearing; this
is what makes C21 more than a second C17.
**B. Retired values are not live**, reported *with the registry key that
replaces them* -- the message says what the locus should read.
**C. Salience report (advisory)** -- unregistered multi-document numerals.
This is the maintenance mechanism: it is how the registry learns what it is
missing, and why the artifact cannot quietly fall behind the corpus.

### MAINTENANCE RULE (hard)

1. **When a measured value moves, edit the registry FIRST**, then run C21.
   The gate reports every stale locus, including in other papers. Do not
   hand-sweep for loci -- that is the process this artifact replaces.
2. **Register new load-bearing numbers.** An unregistered multi-document
   numeral is a visible debt, not a defect.
3. **Never register a value you have not measured or cited.** `provenance`
   is not decoration; a registry of guesses launders them into authority.
4. **Declare conventions, don't infer them.** Aliases tie the two renderings
   of one quantity together so the gate can tell "other convention" from
   "wrong".
5. **Every RETIRED entry needs a required context.** A bare-value entry
   fires on Z-ranges, qubit counts and reference numbers. The first C21 run
   reported 31 hits, 29 of them noise, for exactly this reason.

### First-run result

Found `tab:sunaga` -- a **third** relativistic table in Paper 14, entirely
pre-correction, that neither the delta-6 nor the delta-7 reviewer had in
scope because each was scoped to a single document. Also caught its derived
ratio columns, which no reviewer had recomputed. This is the twin class the
artifact was built for, found on the first run.

A second finding was against the gate itself: the corpus uses both LaTeX
thin-space conventions (`1{,}413` and `1\,413`) and the initial matcher read
only one, leaving it blind to roughly half the corpus's large numbers. The
self-test now pins both forms as a regression guard.

### C21 check E — convention consistency within a table (added 2026-08-30)

Closes the one class that pure value-checking is structurally blind to: a
table quoting the same kind of quantity in two conventions, where every
individual value is correct and only the *pairing* is wrong. The live
example was `tab:pauli`, whose Q=10 row included the identity term while its
Q=28/60 rows excluded it -- 288 alongside 14,078 and 250,402. Both
conventions are legitimate; mixing them is not, and no value check can see
it.

Mechanism: the human-readable `convention` string stays the single source,
and `numeric_registry.family()` parses it into `(kind, identity)`. Within one
table environment, all cited quantities of the same kind must share an
identity convention. `tests/test_numeric_registry.py` asserts that **every**
registered convention parses, so a new entry phrased some other way fails
loudly instead of quietly leaving the check.

**Check E's first run found an epistemic gap rather than an arithmetic one.**
It flagged `tab:paper20_tier2` for mixing our non-identity counts with
Chawla's RaH-18q baseline -- but the basis for calling that baseline
identity-included was nothing: the parser assigns "included" whenever
"non-identity" is absent, so an *unstated* convention had silently become an
*asserted* one, in violation of registry rule 3. External baselines now
carry `identity=None` (unknown), check E skips unknowns rather than assuming,
and a test forbids any cited entry from asserting a convention its source
does not state. Numeric residual: one term in 12,556, i.e. 0.008% on the
Chawla ratio -- below display precision, so no paper edit was warranted. The
point was that the registry should not claim to know what it does not.

### C21 check C -- the exemption window is separate, and tighter (2026-08-30)

`WINDOW = 8` was doing two jobs: finding a numeral's **require-context**,
and deciding whether a nearby **disclosure marker** ("retired", "vintage",
"previously printed") should exempt it. The second job is where it failed.
At +-8 lines a single retirement note blankets its whole neighbourhood:

* a vintage note five lines *below* Paper 14's `tab:tc_composed` exempted
  that table's three retired cells (334 / 556 / 778) outright, so a fully
  pre-exact-rule table was reported clean;
* Paper 20's sentence "the *previously printed* 354.9 came from the
  deprecated legacy builder path" exempted 306.4, 373.4 **and** 66.0 in the
  same paragraph -- none of which that sentence was about.

**A disclosure about one number is not a disclosure about its neighbours.**

So `EXEMPT_WINDOW = 3` is now separate from `WINDOW = 8`. The wide window is
**kept for require-context**, where a table caption legitimately sits many
rows above its cell -- that is why 8 was chosen and it is still right for
that job.

Swept in both directions before changing anything (does it fire on the
pre-fix text; does it stay silent on the corrected corpus):

| window | fires on pre-fix `66.0` | false positives, corrected corpus |
|-------:|:------------------------|----------------------------------:|
| +-8    | no                      | 0 |
| +-4    | **yes**                 | 0 |
| +-3    | **yes**                 | 0 |
| +-2    | yes                     | 1 (a `\rightarrow` disclosure) |
| +-1    | yes                     | 6 |

`+-3` is the widest setting that gains sensitivity at zero cost. `\rightarrow`
joined `\to` in `EXEMPT` so the tighter setting does not depend on which
arrow macro an author happened to use. Pinned by
`test_exemption_window_is_tighter_than_the_context_window`, which asserts
**both** directions on synthetic text: a retired value far from a marker
must fire; the same value on the marker's own line must stay silent.

The general lesson is the discrimination rule applied to a *tuning
constant* rather than to a regex: the +-8 setting was never tested for
whether it could still fire, only for whether it stayed quiet -- and a
setting that is only ever tested for silence will drift toward silence.

### C21 scope map (2026-08-30)

Scopes are `group3`, `group4`, `group6`. `group3` was added when the
angular-ERI-density family (global-$M_L$ vs pair-diagonal) turned out to be
owned by Paper 22 and the group3 synthesis. Note the failure mode it
exposed: `--gate group3` did not report "unscoped", it **crashed** with a
`TypeError` from `_files(None)`, which reads as a broken checker rather than
a missing scope. An unknown gate now exits with the list of known scopes.

## C22 — test-claim backing integrity (added 2026-08-31, PI direction)

**C13 run backwards.** C13 asserts every test a paper cites exists. C22
asserts the reverse: every claim a test backs still exists, and is not
retracted.

The reverse direction is where **relevance** decays, as distinct from
correctness. A test pinned to a withdrawn claim keeps passing, keeps costing
wall time, and nothing can tell it is dead. The 2026-08-30 pass hit exactly
this: `tests/test_paper22_density.py` carried a `NOTE (FLAG, do not "fix"
here)` pointing at a test name that no longer existed and calling a dissolved
carry-forward open. A "do not fix" flag aimed at a deleted test is worse than
no flag — it tells the next reader the discrepancy is known and deliberate.

Four checks:

| | |
|:--|:--|
| **A** | claim-matrix rows cite tests that exist — the direction C13 cannot see, since C13 gates *papers*, not the matrix |
| **B** | `test_paperNN_*` names a paper with a real `.tex`, under **both** conventions (`paper_14_*.tex`, `Paper_7_*.tex`) |
| **C** | no matrix row backs a claim whose wording is in the **C16** registry without a withdrawal flag |
| **D** | paper-backing tests (`test_paperNN_*`, or cited by a matrix row or a live paper) do not depend on `debug/`, which §9 prunes over time: no `debug.X` import, no debug/ on `sys.path`, no non-docstring string constant pointing into debug/ (path pieces, data files, a variable later put on `sys.path`). `debug/qa/` is exempt (the gates live there). Widened 2026-11-27, PI-directed |

**C reuses C16's patterns rather than copying them.** Duplicated registries
drift, and a claim retired in one and live in the other is precisely the
class both exist to prevent.

**A and D ratchet** against `debug/qa/test_claim_backing_baseline.json`
(the C20 pattern), and **print the baseline size on every run**. A ratchet
that hides its own size is how debt becomes permanent. Current baseline:
**0 dangling rows, 2 paper-backing tests depending on `debug/`** (2026-11-27; 23 when the widening surfaced them, 21 promoted the same day).
Clearing those means relocating the imported modules into `geovac/` or
`tests/` — a real refactor, so the ratchet holds the line meanwhile.

**The 2026-11-27 widening, and why.** Until then D scanned only
`test_paper*.py` and only two forms (`import debug.X`; a literal `"debug"`
inside a `sys.path.insert(...)` call). A debug-promotion pass found two
clusters it had never seen: four Tannakian tests (not named `test_paper*`)
that loaded drivers from `debug/` **by file path**, and a Paper 63 test that
put `debug/` on `sys.path` **through a variable**. Both had silently failed
to collect after the v6.7.2 debug sweep. D now reads every non-docstring
string constant through the AST, so any spelling of a path into `debug/`
is seen, and its scope is every test that backs a paper by name or by
citation. The widening surfaced 19 further dependent tests (baseline 4 ->
23); `--selftest` carries one synthetic probe per dependency form plus the
exempt forms (debug/qa path, docstring, comment), so the detector itself
is proved to fire and to stay silent.

### The regex lesson, worth keeping

C22's first run reported **two** dangling matrix rows. Both were the gate,
not the corpus:

- `test_[a-z0-9_]+\.py` with **no left boundary** matched the substring
  `test_lih.py` inside `chemistry_solver_retest_lih.py`;
- a row that **names a test in order to disown it** ("Replaces stale
  `debug/test_harmonic_phase_lock.py` cite") was read as a backing claim,
  when its real backing exists and passes.

Both were relayed as findings before being caught. The fixes — a left word
boundary, and a `DISOWNED` marker check on the same line — are pinned by
`tests/test_claim_backing_check.py`.

The selftest was also rebuilt: check A originally proved it could fire by
pointing at those two real defects, which would have made the selftest stop
working the moment they were fixed. **A selftest that needs the corpus to be
broken is backwards**; it now fires against a synthetic probe.

- 2026-09-02 (PI direction) — **seeded calibration made opt-in** (`/qa <target> seeded`); default DELTA/FULL runs are unseeded and cite the standing calibration record; INCONCLUSIVE = unexercised dimension (or uncalibrated, when seeded). Model-tier assignments stand as measured.


## C23 — inverse citation: is an UNcited result already known? (added 2026-09-12, PI direction)

**The gap this closes, measured.** On 2026-09-11 a literature scan found that Paper 60's `eq:sigma_law` — derived, tested, tiered `[SYMBOLIC + MEASURED]`, and presented as the paper's own — is the Kac–Murdock–Szegő extreme-eigenvalue asymptotic (1953), exponent **and** constant. The paper carried 26 bibitems and zero Toeplitz-family references. **Three DELTA runs and a FULL run walked past it**, and none of them was at fault: every citation criterion in this document runs in one direction only.

- **C11** and the `citation-reviewer` dimension ask: *does the source we cited say what we claim?* They can only examine citations that exist.
- Nothing asks the inverse: *is this result, which we cite nobody for, already a named theorem?*

An uncited claim is invisible to a citation gate by construction. That is a criteria gap, not an execution miss, and it is the exact blind spot in which a rediscovery survives certification.

**The criterion.** For each target, enumerate the claims the paper presents as **its own derivations** — the `[SYMBOLIC]` and `[SYMBOLIC + MEASURED]` tier, plus anything phrased as “we derive”, “is in fact derived”, “the law is”, “we show that” — and for each, ask whether it is a named result elsewhere. Priority order, because the criterion is not free:

1. **Closed-form asymptotics and scaling laws** with a clean constant (`pi^2`, `1/24`, an exponent that comes out an integer or a small rational). A named constant is the signature of a named theorem.
2. **Results in a well-developed external field** the corpus has entered sideways — Toeplitz/finite-section, frame theory, harmonic analysis, spectral geometry. GeoVac reaches these through physics, so its authors are not embedded in their literatures.
3. **Anything whose derivation took under a page.** Short derivations of clean results are the ones most likely to have been done before.

**Verdict vocabulary.** `PRIOR ART` (found — the paper must cite, and may claim only what remains: usually the identification, which is often the real contribution) / `ABSENT` (searched, not found — record the search so the claim's novelty is defensible) / `UNVERIFIABLE` (could not reach the primary source — say so in the record, and do not let an inaccessible source become an implied clearance).

**Hard rules.**

- **Re-verify the identification yourself.** When a scan reports prior art, reproduce the load-bearing leg independently before editing the paper. For the KMS case both legs were re-derived here (`c_1 = pi^2` from the exact tridiagonal spectrum; `b(1)` as a symbolic series coefficient) rather than taken on report.
- **Never add an unverified citation while fixing a citation defect.** Two references were dropped from that remediation for exactly this reason, and one fabricated reference was caught mid-edit and replaced with the verified one. A citation found by a search summary is not verified.
- **Finding prior art is not a retraction.** It re-tiers attribution, not truth. The measured content stands; what changes is who is credited, and the corpus's own contribution usually survives in sharper form. Record it as a re-attribution and sweep the dependents (this is the owner-corrected/citer-stale shape of Sec. 9).

**Scope (revised 2026-09-12 after run #1, PI direction).** C23 has two triggers, and the second is the important one.

1. **At FULL certification**, over the target's `[SYMBOLIC]`-tier claims. A DELTA run inherits the last FULL run's verdicts unless the claim itself changed.
2. **At authorship**, on any *new* claim matching a priority signature above — a clean closed-form constant, an external field entered sideways, or a derivation under a page. One scan, at the moment the claim is written.

*Why trigger 2 exists, measured.* Run #1 audited eight claims and returned six PRIOR ART. Its two most valuable catches were its two **newest** claims — a "Proposition" written the day before the run, which was the Löwdin symmetry-preservation property known since Slater–Koster (1954), and a degeneracy structure written the same morning, which was the *flat limit* of the radial-basis-function literature. Both were caught within 48 hours of being written. The other four had survived three DELTA runs and a FULL run, which is the cost of certification-only scoping: a rediscovery sits in a paper, gets cited by its own corpus, accretes dependents, and the eventual re-attribution becomes a sweep rather than an edit. Catching it at authorship costs one scan and no dependents.

*Cost control.* Trigger 2 is per-claim, not per-paper, and only for claims matching a priority signature — not every measured number. If a sprint produces no `[SYMBOLIC]`-tier claim, it fires not at all.

---

## C24 -- paper retirement: register integrity + dependency profile (added 2026-09-14, PI direction)

`debug/qa/check_paper_retirement.py`. Three checks, one of which gates.

- **A. Register integrity (FAILS).** Every `.tex` in `papers/archive/` has a row
  in `docs/retired_papers.md` declaring a class and a reason, and every row
  whose class has no live successor declares trigger terms. A file in the
  archive with no row fails; a row naming a file that is not there fails.
- **B. Dependency profile (advisory).** For every paper whose `INDEX.md` status
  is DESCOPED / PARTIAL / DRAFT, print how many of its citers are themselves
  in that set. Ranking, not verdict.
- **C. Re-derivation probe (advisory).** Grep each retired paper's trigger terms
  across the live corpus and report hits, so an approach attempted in an
  archived paper surfaces when it is attempted again. Over-broad terms are
  visible by their hit count.

**Why it exists, measured.** Four papers (46-49) sat in the live, DOI-stamped
set, never reviewed as a set, after the model they rest on was withdrawn. They were honestly
labelled -- each states its descope in its own abstract -- and no step in the
process was ever responsible for asking whether they should still be there.
That is a **decision** gap, not an honesty gap, and no existing gate covered it.

**Two metrics were tried and failed** before B settled, recorded so nobody
rebuilds them: plain citation count (misses a self-citing cluster: Papers 46-49
carry 6, 8, 3 and 2 citers while nothing outside the group depends on them), and
citations from outside the paper's own strongly connected component (collapses:
49 of 54 papers form one component, so the check reported 28 papers including
three keystones).

**B stops short of a verdict on purpose.** Whether a citation is a real
dependency or a see-also is the Sec. 13.8 test -- *if the cited claim were
withdrawn tomorrow, would this sentence have to change?* -- and that is not
automatable. Retirement is a PI decision.

Self-test: `--selftest` proves all five probes fire against synthetic defects,
not against real debt, so it keeps working once the debt is cleared.

## C25 -- claim registry: claims as linked objects (added 2026-09-30, PI-directed)

**Artifact:** `debug/qa/claim_registry.py` -- each load-bearing claim with its
owner file, an owner anchor, the owner's tier, the **qualifier** every
restatement must carry, and the **overclaim** wording no restatement may use.
**Gate:** `debug/qa/check_claim_registry.py` (also `--selftest`; mirror
`tests/test_claim_registry.py`, which fire-tests every check on synthetic
roots holding the retired wording).

What it FAILs on:
1. **Owner drift** -- the owner no longer carries its anchor + tier (the
   registry may never silently disagree with the paper it points at).
2. **Front door** -- any line of a file in the registry's `FRONT_DOOR` list
   (`papers/INDEX.md`, `docs/claims_register.md`, `README.md`,
   `docs/forced_free_seam.md`; since 2026-11-02 also `docs/atlas.md`,
   `docs/geovac_positioning.md`; since 2026-11-20 `docs/geovac_story.md`, which
   replaced the retired `docs/geovac_onepager.md`)
   that mentions a claim without its qualifier, or with its overclaim
   (negated mentions and `old→new` transition records are exempt).
3. **Annotated loci** -- `\gvc{<id>}{<text>}` (LaTeX; renders `<text>`, like
   `\gvq`) and `<!-- gvc:<id> -->` (Markdown) are explicit citations of a
   claim and are held to the same rule; an unknown id fails.

What it reports: `--mentions <id>` (the claim-search DELTA reading list, with
`!!` on loci lacking the qualifier within two lines) and `--changed-since`.
*Line wraps (closed 2026-11-02):* the reading list finds a mention broken across
a line wrap, and an annotated span is read with its whitespace collapsed, so a
qualifier or overclaim split across a wrap counts. Both are fire-tested in the
selftest.

*Why.* C16 is a blocklist: it catches a known-bad phrasing re-surfacing. It is
blind to the **mirror direction** -- a restatement that is merely missing its
owner's scope ("Paper 38 ... (unconditional)" with no "commutative factor"),
or keeps an old tier ("case-exhaustion ... INTERNAL THEOREM" after the owner
became CONDITIONAL). That direction was recorded as owed in 2026-09-04 and is
the dominant LARGE class of FULL #9-#11. On its first run C25 found four such
defects on the two front-door files, all of which FULL #11 had graded.

**MAINTENANCE RULE (hard).** When a claim's tier, scope or status changes,
edit its registry entry FIRST, run C25, fix every locus it names, then hand
`--mentions <id>` to the DELTA. Every SURFACE-LARGE a run finds is converted
into a registry pattern (or a C16 entry) before the run is closed -- that
conversion is what lets SURFACE-LARGE stop blocking RESEARCH-GRADE.
