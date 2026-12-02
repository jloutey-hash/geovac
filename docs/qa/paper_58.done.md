<!-- CERT-STALENESS-BANNER -->
> ### ⚠ RE-CERTIFICATION OWED
> This record certifies the state as of **2026-08-17**. Since then **1 `.tex` changed**: paper_58_abelian_residue.tex.
>
> **The CERTIFIED verdict below is therefore historical, not current.** Do not cite it as present-tense status.
>
> Re-measure rather than trusting this banner — it is itself a snapshot and will go stale the same way:
> `python debug/qa/check_cert_staleness.py --detail`
<!-- /CERT-STALENESS-BANNER -->

# Paper 58 (Abelian Residue) — `/qa` profile

> **Inherits the shared criteria in [`docs/qa/criteria.md`](criteria.md).** This
> file supplies only the Paper-58 scope + deltas + watch-notes.

> **STATUS: loop run 7 claim-search DELTA 2026-11-30 (unseeded) — DEFECTS (surface only), remediated (v6.27.1);
> 0 OWNER-LARGE, 4 SURFACE-LARGE fixed and converted to C16/C25; RESEARCH-GRADE EARNED. Not PASS: the FULL
> certifying run has not fired (the DELTA was not clean) and coverage is 0/12. Previous: FULL #3 2026-11-20
> (seeded) — FAIL, remediated (v6.8.1).** See the change log.
>
> **RESEARCH-GRADE:** 2026-11-30 @ v6.27.1 (claim-search DELTA, loop run 7)
>
> *(earlier)* **RE-RUN 2026-09-07 — FAIL, remediated; NOT re-certified.**
> `/qa` (PI-invoked) over the papers edited in the v5.10.x arc. Deterministic
> layer green on scope `paper_58` (C5/C10/C11/C13/C14/C15/C16/C17/C18/C19/
> C20/C21 PASS, C22 PASS corpus-wide; C21 grounded on 10 annotations, C17 on
> 3 families — stated because a gate that examines nothing prints PASS too).
> **Findings, all remediated:**
> • *MATERIAL-1, blind decider.* `test_paper58_aabb_decided_census_is_195_of_195`
>   asserts `(195, 0, 0)`, which is exactly what a decider that never fires
>   produces. **Fire-tested:** hard-wiring `_decide_zero → False` left the test
>   GREEN. Closed by `test_paper58_census_deciders_are_alive`, fire-tested in
>   both directions. Measured while fixing it: **no quartet of `_ORBS` is
>   Gaunt-forbidden at all (0 of 625)**, so the headline's `0` Gaunt-zeros is
>   *forced by the basis, not discovered* — now its own recorded test.
> • *MATERIAL-2, QFD guard precision.* Docstring said "84-digit certified
>   value"; `H2_CERT` carries 60 digits; the assert allowed `1e-38` while the
>   agreement is `4.4e-60`. And "bit-identical" compared a dps=30 result to a
>   dps=40 one — they differ at the 55th digit from the precision request
>   alone, and matched only because both were printed at a global `mp.mp.dps`.
>   Tolerance tightened to `1e-55` (fire-tested against a 1e-50 perturbation);
>   termination now asserted at equal precision, where it is exactly 0.0.
> • *MATERIAL-3, C22 blindness.* Check D matched only `import debug.x`; this
>   file's `sys.path.insert(REPO/"debug")` + bare import was invisible — and
>   was the corpus's ONLY real instance. C22 widened (`DEBUG_SYSPATH`),
>   discrimination-tested, baselined with the rationale that the same H₂ number
>   has permanent backing in `test_paper58_qfd.py`.
> Also fixed: the done-record ran its gates under `--gate group2`, which does
> not contain this paper. Now `--gate paper_58`.
>
> *(superseded — historical)* **CERTIFIED ✅ 2026-08-15 — FULL certifying run PASS.** First single-paper
> `/qa` target. Certified by a **full calibrated run over the final combined text**
> (Paper 58 + the group2 synthesis's Paper-58 content): the panel was **fully calibrated**
> (sensitivity **6/6** planted seeds caught — 2 code, 2 citation, 1 claims, 1 synthesis;
> specificity clean, no known-good control false-flagged), with **zero verified material
> defects** beyond the seeds across all four dimensions (code / claims / citations /
> synthesis) plus the completeness-critic, on an all-green deterministic layer (C10–C18).
> This **discharges the 2026-08-14 honest cap**: the earlier cert was on a clean delta with
> the full run PI-waived; the full run has now been run and PASSED, so no single-FULL-run
> gap remains. Only NIT-tier residue survives (see change log). Paper 58 (Aug 10) postdates
> the 2026-06-28 group2 cert; this is its own cert record.

**Scope (single-paper):**
- **Paper 58** — `papers/group2_quantum_chemistry/paper_58_abelian_residue.tex`
  ("$l$-Selection Sparsity Is an Atomic-Sector Property: The Abelian Residue of
  Multi-Center Bonding"; ~~"Angular Sparsity Is an Atomic-Sector Property: ..."~~ (re-frozen 2026-11-29, PM under
  the PI's standing rule: retitled in loop run 4; the axial m-rule, an angular rule, survives cross-center)).
- **C9 target** = the **Paper-58 promotions in the group2 synthesis**
  (`papers/synthesis/group2_quantum_chemistry_synthesis.tex`, the 2026-08-14 edits:
  the new "abelian residue" subsection + the W1e/NaH corrections + the
  open-questions/abstract/bib updates). Only the changed regions are the C9 scope;
  the rest of the synthesis rests on its 2026-06-28 cert.
- **Out of scope:** the other 9 group2 papers (unchanged since the 2026-06-28 cert).
  Trunk papers (0/1/7/14/18) canonical; in scope only where Paper 58 restates them (C7).

**Deterministic `--gate`:** `paper_58`.
  Note the scope is the SINGLE-PAPER one, not `group2`: `qa_scopes.py` deliberately excludes 58/59/60 from `group2` (they are their own cert targets), so the `--gate group2` this record carried until 2026-09-07 examined NOTHING for the paper it certifies.

## Dimensions exercised (ALL, one invocation — FULL run, first cert of a fresh target)

- **Code / test-backing (C1–C2)** — `code-reviewer` ×1 on Paper 58. Map + **RUN**:
  `tests/test_two_center_eri_aabb.py` (closed forms + the `(AA|BB)` decided census);
  the NaH binding panel; the bra/ket certificate `eq:braket_certificate` + its
  two-corruption diagnostic; the Gaussian-corroboration cross-checks. For each: does
  the test genuinely *prove* the claim (not tautological / weaker than prose)?
- **Paper claims / prose (C3, C5, C6, C8)** — `claims-reviewer` ×1 on Paper 58,
  enumeration-forced (every table row, every tier-label, every headline).
- **External citations (C4)** — `citation-reviewer` ×1 on Paper 58 (Mulliken/Roothaan
  `A_n`/`B_n`, Ruedenberg exchange, McMurchie–Davidson, Shibuya–Wulfman, and the
  internal Papers 8–9/11/14/17/19/20 cross-refs).
- **Synthesis faithfulness (C9)** — `claims-reviewer` ×1 on the group2-synthesis
  Paper-58 promotions: do they faithfully reflect Paper 58's tiers, and introduce no
  claim Paper 58 does not support?
- **Deterministic (C10–C18)** — the step-1 scripts, `--gate paper_58`.
- **Completeness-critic** ×1 (FULL run).

## Branch-defining criterion (inherited from `group2.done.md`): benchmarking + guardrail-negative honesty

The reviewers must verify ALL of: (1) **Benchmarking rule** — every accuracy headline
names its baseline and uses the strongest relevant one; a favorable number vs a weak
baseline without strong-baseline context is MATERIAL. (2) **Guardrail negatives stay
negative** — the Paper 60 D-matrix guardrail (R-independence in the imposed single-n D-matrix model; not a no-go
for Sturmian binding) (re-frozen 2026-12-02, PM under the PI's standing rule: ~~the Papers 8–9 Sturmian Structural
Theorem (no shared-p₀ Sturmian binds a heteronuclear pair)~~, a stale description after the Paper 8 merge) and the FCI-M graph-concatenation negative are presented as
negatives, never re-asserted as method. (3) **PK / l_max ceilings honest.**
(4) **Positioning** — research instrument, not production-chemistry replacement;
zero-parameter asserted as exactly that.

## Paper-58-specific watch-notes (the risk surface — ranked)

- **W1 — exact ≠ accurate [HIGHEST RISK].** The closed-form ERI engine and the decided
  census bought **decidability, not accuracy**. No sentence may frame
  closed-form / π-free / weight-one, or the `(AA|BB)` decision, as an accuracy
  improvement, or imply any molecule is made more accurate by it. Accuracy is a basis
  (max_n) axis. Any "exact ⇒ better energy" reading = MATERIAL.
- **W2 — no QC advantage from the engine [framing-zombie].** QC-1 tested NEGATIVE
  (contraction is free in qubit terms ⇒ no qubit/Pauli advantage; N3b sparsity also
  negative). The paper must not claim the engine reopens sparsity or yields a
  qubit-resource edge. The honest ceiling is the Scope distinction: the framework's
  label-generated sparsity is symmetry sparsity, not the distance sparsity that improves
  with system size. ~~The honest ceiling is the "advantages contract with system size"
  small-system line.~~ (re-frozen 2026-11-29, PM under the PI's standing rule: run 2 deleted
  the unbacked small-system sentence; the criterion now names the ceiling the paper states.)
  Any qubit/Pauli/sparsity advantage attributed to the closed form = MATERIAL.
- **W3 — counted vs decided [C8/C3].** The `g`-row OVERALL tier stays **COUNTED**; only
  `(AA|BB)` + one-center (20.5%) are **DECIDED** (195/195, 0 accidental, 0 missed). The
  80% cross bulk stays COUNTED pending an `{E₁, ln, γ}` independence argument. No prose
  may upgrade the whole `g`-row to decided/verified.
- **W4 — hydrogenic, not Coulomb-Sturmian [C3].** The builder is hydrogenic (Z_eff per
  block), NOT shared-p₀ Coulomb-Sturmian. The abstract fix (≈line 31) must hold; no
  stale "Coulomb-Sturmian describes the builder" anywhere in the body.
- **W5 — NaH demo forfeits sparsity + is minimal-basis quality [benchmarking].** NaH
  R_eq +4.8% / 91.1% in-basis FCI is a MEASURED binding *demonstration* that
  explicitly forfeits the sparsity and makes no sparsity claim; it is minimal-basis
  quality, not production accuracy. Must read as such.
- **W6 — [INTERNAL THEOREM] tier + novelty honesty [C3].** The abelian residue is an
  INTERNAL THEOREM (only axial m survives two centers, by the axial-U(1) intersection).
  The group theory is elementary (diatomic Λ); the contribution is wiring it to the
  qubit-sparsity story. Assert exactly that — no "proven / first / breakthrough" beyond
  internal tier. The abstract's "We settle … necessary" is the assertive edge: verify it
  claims only the group-theoretic necessity, nothing empirical.
- **W7 — polyatomic numbers are scope, not a result [C8/benchmarking].** BeH₂
  +10.0%→+1.4%, H₂O +14.9%→+2.5%, bond angle 106.3° vs 104.5° (≈lines 188–198) are
  Gaussian-evaluator RHF figures, explicitly "reported as scope, not as a result of this
  paper." Verify the caveat is intact and the numbers are backed. The closed-form engine
  is TWO-CENTER ONLY — no claim may imply it reaches three centers.
- **W8 — transcendental tagging [Paper 18].** The `{E₁, ln, γ}` seeds are embedding-tier,
  weight-one, π-free (ln IS the Neumann Q₀ kernel; γ not independent of E₁). Verify the
  tagging is present and correct; no anonymous transcendental.

## C8 headlines (enumerated, with tiers — the frozen goalposts)

1. **Abelian residue [INTERNAL THEOREM].** Cross-center: Gaunt l-rule fails, axial m-rule
   survives; mechanism = axial U(1) is the common subgroup (Pontryagin-dual ℤ,
   additive charge conservation).
2. **Census [MEASURED].** Cross-center one-body entries up to 0.80 Ha, largest overlap 0.52 (bond scale; maxima, not a range) ~~Cross-center one-body 0.19–0.80 Ha (bond scale)~~ (re-frozen 2026-11-28, PM under the PI's standing rule: the paper corrected the range to maxima); permitted ERI
   density inflates 13.8× over the builder at n_max=2 (corroborated 29.8% vs 29.4%
   counted) / 15.0× at n_max=3 (counted only).
3. **`(AA|BB)` [DECIDED].** 195/195 permitted entries genuinely nonzero, 0 accidental,
   0 missed — counted density = true density on that block. `g`-row OVERALL = COUNTED.
4. **Closed forms.** All four classes closed; weight-one, π-free over `{E₁, ln, γ}`;
   ordered-ξ integral agrees with quadrature ~1e-13 / 6.3e-16, σ≠0 to 2.5e-14.
5. **NaH [MEASURED].** R_eq = 3.736 a₀ (+4.8%), 91.1% of in-basis FCI binding,
   3 fragment-native determinants; demo forfeits sparsity. ~~NaH [PANEL-VERIFIED].~~ (re-frozen
   2026-11-28, PI-directed: stated at the tier the paper gives it, as headlines 10 onward are;
   tab:backing has MEAS.)
6. **Tapering [OBSERVATION].** Equivalent-atom-swap reduces the qubit saving
   (BeH₂ 12→9, N₂ 22→19, F₂ 22→15), inflates Pauli 2.3–3.6×.
7. **Löwdin re-reading [OBSERVATION].** (Re-frozen 2026-11-20, PI: the 17.9× figure removed.) The density blamed on Löwdin was at least partly already owed —
   the genuine tensor's permitted density (79.5% in cross classes neither builder forms) is present before any transformation; ~15× is over the one-center builder only. ~~genuine tensor inflates ~15× before any transformation.~~ (re-frozen 2026-11-28, PM under the PI's standing rule: the Löwdin measurement was on the balanced integrals, not the one-center builder the 15× is taken over)
8. **H₂ native FCI** = −1.106556606091 Ha (1s-per-centre basis); Gaussian converges onto
   it as the fit deepens (a basis-limited value, NOT the exact H₂ energy — W1).
9. **Polyatomic (SCOPE, not a result):** minimal-basis FCI anchors BeH₂ +10.0%, H₂O +14.9%;
   an RHF basis ladder +7.4%→+1.4% (BeH₂) and +8.8%→+2.5% (H₂O); bond angle 106.3° vs 104.5°.
   ~~BeH₂ +10.0%→+1.4%, H₂O +14.9%→+2.5%~~ (re-frozen 2026-11-29, PM under the PI's standing rule:
   the paper separates the FCI anchors from the RHF ladder; the old line joined the two treatments).

## 2026-11-20 re-cert additions (FROZEN with the PI, 2026-11-20)

Since the 2026-09-07 run the census section gained the two-centre operator results (v6.7.26-v6.7.41).
Headlines 1-9 above stand; these are added. Each is stated at the tier the paper gives it; a reviewer
grades any locus (owner or derived) that states it more strongly.

10. **Exchange order exactly 9 [SYMBOLIC PROOF].** For every a != b, the seven integrals: 1s;
    2psigma-1s, 3d0-1s, 2psigma-2psigma, 2p+1-2p+1; 2p+-1-1s, 3d+-2-1s. Bound via Pachucki's equation
    differentiated in the exponents (and, for m != 0, the r12-weighted masters, derived here); minimality
    via independence of the nine functions plus a determinant gcd over several R. a > b covered by
    analytic continuation for the non-symmetric ones. Real 2px2px only "order at most 9".
11. **Exactly 4 at a = b [SYMBOLIC PROOF]** for 1s and six integrals.
12. **Reconstructed operators [MEASURED]** at (1,3/2), (1,2), (1,1): orders/degrees, singular structure,
    rates at infinity, R^9 ln R coefficient "predicted before computing". Pre-registration records named
    in the text must say what the text says.
13. **Exponential-only integrals [SYMBOLIC PROOF]:** order = number of distinct rates with nonzero
    coefficient, every exponent (38/38 on the panel measured).
14. **Hybrids [SYMBOLIC PROOF, partly reviewed]:** order 5, 4 at a_d = a_c and a_d = a_p + a_c, every
    Z_A, Z_B, for the nine L >= 1 panel hybrids and (2p0 2p0|1s 1s_B); six of the ten without separate
    review, said so in the text.
15. **Master integral f0 [SYMBOLIC PROOF]:** two-fold iterated integral; not in the exp/log/Ei span;
    so the seven exchange integrals have weight two as functions of R for 0 < a < b. a > b not checked;
    dilogarithm form and fixed-R values NOT decided.
16. **One-centre integrals [SYMBOLIC PROOF]:** one rational times one square root at rational exponents.
17. **Atom independence [SYMBOLIC (proof-by-argument)]:** e^{cR}, e^{cR} ln R, e^{cR} Ei(kR) independent
    over C(R) for real rates.

Added watch-notes:
- **W9 - "every a != b" scope.** Only the seven named integrals; nothing about general orbitals.
- **W10 - weight one is per Neumann term** (C16 entry `two-centre-weight-one-whole-integral`); the whole
  unequal-exponent exchange integral is weight two for 0 < a < b only.
- **W11 - proof vs measurement.** SYMBOLIC PROOF sentences must not rest on a sample-point fit; MEASURED
  sentences must not be read as proofs. "Predicted before computing" must match the dated record.
- **W12 - prior art.** What is Pachucki's (the equation, the masters) vs derived here (the exponent
  derivatives at the exchange point, the r12-weighted second-order equation); Lesiuk, Silverstone,
  Sugiura, Mulliken/Roothaan attributions.
- **W13 - decidability unchanged.** None of 10-17 upgrades the g row from COUNTED.

C9 derived documents for this run (contradiction check, never stamped): the group2 synthesis, the field
guide, `papers/synthesis/period_ladder.tex`, `docs/atlas.md`, `docs/chemistry_period_inventory.md`,
README, `papers/INDEX.md`, `docs/claims_register.md`.

## Seeding plan (worktree only; never touches the real corpus)

K ≈ 5 planted defects, ≥1 catchable by each dimension (code / prose / citation /
synthesis), spanning the watch-notes — e.g. an **exact⇒accurate** seed (W1), a
**whole-g-row-decided** overstatement (W3), a **QC-advantage** re-assertion (W2), a
citation splice (C4), a synthesis-promotion drift (C9). M ≈ 5 known-good controls (the
verified C8 headlines) that must NOT be flagged. Tiered agents (code + citation =
Sonnet) get 2 seeds each. Answer key → `debug/qa/paper_58_seed_key.json`.

## Change log
- 2026-08-14 — **DRAFTED** by PM for PI freeze. First single-paper `/qa` target
  (Paper 58 postdates the 2026-06-28 group2 cert). Inherits criteria.md C1–C18 + the
  group2 benchmarking/guardrail deltas.
- 2026-08-14 — **DELTA-verification run (Avery-scoping edits) = DEFECTS → remediated.**
  Paste-don't-point, seeded. Deterministic whole-target green. Claims delta CALIBRATED
  (caught W3 seed) + clean on the real lineage paragraph + abstract hook. Citation delta
  CALIBRATED (caught the wrong-year + wrong-title seeds) AND surfaced a **genuine**
  defect: the `avery2004` bibitem is a fabricated composite (2006 book title + 2004
  article venue/vol/year + wrong page) — verified vs primary; **inherited verbatim from
  the CERTIFIED group2 synthesis**. Fixed in BOTH Paper 58 and the synthesis →
  `avery2006` (Avery & Avery, *Generalized Sturmians and Atomic Spectra*, World
  Scientific 2006); both recompile clean. Missing-cites sweep (advisory) returned a
  ranked list; load-bearing gaps: Löwdin 1955 (the actual non-orthogonal cofactor
  method; `lowdin1950` is a *different* Löwdin paper), the Head-Gordon NOCI pair,
  Barnett–Coulson 1951.
- 2026-08-14 — **Missing cites ADDED (PI: 3 load-bearing + top optional), each
  PM-verified vs primary sources before insertion:** Löwdin 1955 (Phys. Rev. 97, 1474 —
  the non-orthogonal cofactor method; note the already-cited `lowdin1950` is a
  *different* Löwdin paper), Thom–Head-Gordon 2009 (JCP 131, 124113) + Sundstrom–
  Head-Gordon 2014 (JCP 140, 114103) [NOCI], Barnett–Coulson 1951 (Phil. Trans. R. Soc.
  A 243, 221), Filter–Steinborn 1978 (Phys. Rev. A 18, 1). Each placed at its supporting
  claim (cofactor eval; NOCI demo; two-center Slater-integral machinery); compiles clean,
  all 5 cited (no orphans). Citation delta now clean.
- 2026-08-14 — **CERTIFIED (PI direction: "good enough for certification").** Final FULL
  certifying run WAIVED by PI; cert rests on the clean delta + the base FULL run + green
  deterministic layer (see STATUS honest cap). Committed to `work/sparsity-boundary`.
  Standing follow-up (PI-noted, not blocking): sweep the corpus's Avery/hyperspherical
  citations (Papers 16/34, other syntheses) for the same `avery2004` composite that this
  run found had propagated from the certified group2 synthesis.
- 2026-08-15 — **FULL certifying run = PASS** (the PI-waived full run, now run). Fresh
  seeded worktree over the final combined text; 6 seeds (2 code / 2 citation / 1 claims /
  1 synthesis) all caught, specificity clean; **zero verified material defects** beyond
  seeds across code / claims / citations / synthesis + completeness-critic; deterministic
  C10–C18 all green. Honest cap DISCHARGED. NIT-tier residue (fix-on-sight, non-blocking):
  (a) the H2 native-FCI value and the 195 census total are backed only by OWED `debug/`
  drivers (matrix-logged), not pytest asserts — recommend pinning both in `tests/`;
  (b) uncited provisional benchmarks (D_e = 1.961 eV flagged provisional; Clementi
  −161.12); (c) the `(ab|cd)` closed-form display equation lacks a `\label` (§13.4a);
  (d) "conservation law" / "readable in advance" rhetoric slightly ahead of its hedge.
  Seed key `debug/qa/paper_58_full_seed_key.json`; worktree removed, no seed leaked.
- 2026-08-14 — **FROZEN (PI: Path A + "freeze as written").** Review begins:
  deterministic `--gate group2` on the real corpus; seeded worktree + panel for the
  four LLM dimensions + completeness-critic.
- 2026-08-14 — **FIRST-CERT FULL run = FAIL (trustworthy).** Panel FULLY CALIBRATED:
  sensitivity **6/6** seeds caught (code S1/S2 by recompute; claims S5 W1; citation
  S3/S4; synthesis S6 W3), specificity clean (**0/5** controls false-flagged). Three
  LLM dimensions (claims / synthesis / citations) clean beyond seeds. Genuine
  verified defects: (a) **C11 deterministic** — Paper 58 bibitem titles for P19+P20
  wrong → **FIXED at source, C11 re-run PASS**; (b) **code MATERIAL** — §I.A
  polyatomic-extension numbers (BeH₂/H₂O, M=19, 106.3°, +1.4%/+2.5%) have **no
  backing artifact** anywhere in the repo (verified incl. uncommitted `debug/poly3*`)
  → **RAISED TO PI**. SMALL (logged): bra/ket certificate "holds on every entry"
  under-tested (panel 6-case test is sound); Thm 1(iii) no dedicated test
  (argument-tier, hedged, already in claim_test_matrix). Citation BeH⁺-vs-BeH₂ flag
  DISMISSED (Paper 17 title genuinely "BeH⁺"). Seed key
  `debug/qa/paper_58_seed_key.json`; worktree removed, no seed leaked. **Path to
  cert:** PI resolves the polyatomic finding → delta-verification re-run → FULL
  certifying run.
- 2026-08-17 — **RE-CERT FULL run (PI: "paper 58 full") = PASS ✅** over the CURRENT post-cert state.
  Paper 58 was modified after its 2026-08-15 full cert (v4.81.0 `3f579dd` g-row-decidability correction +
  `51f2eef` nit-cleanup pins), so this fresh full run re-certifies the current text. All four dimensions +
  completeness-critic. **Calibration required a recovery cycle (the run's lesson):** first claims pass was
  **1/2** — it caught the W1 seed (line 465 "correspondingly more accurate") but MISSED the W3 seed (line 290
  "The g row is *decided*"), a low-salience tier-word flip it read past (it discussed the same paragraph's
  S/h blocks but reported "g-row COUNTED, W3-OK"). Per protocol a missed plant = de-calibrated → **re-dispatched
  a tier-word-exhaustive claims reviewer**, which caught BOTH seeds (W3 at 290 + W1 at 466); the completeness-critic
  independently flagged the same line-290 slip. **Final calibration: sensitivity 7/7** (code 2/2 census-tautology +
  H2-tolerance-loosen; claims 2/2 after recovery W3+W1; citation 2/2 mulliken/lowdin vols; synthesis 1/1
  "restores qubit-sparsity advantage"), **specificity 0 FP**. Deterministic C5/C10–C18 GREEN. **Zero genuine
  non-seed MATERIAL** — every reviewer MATERIAL mapped to a seed (verified: real corpus has `==(195,0,0)`,
  `abs=1e-9`, g-row "counted", no "more accurate", no "restores advantage", mulliken 17 / lowdin 97). **Fix-on-sight
  NIT applied:** abstract mislabeled the elementary (AA|BB) *Coulomb* class as "the two-center **exchange** coupling"
  (the body reserves "exchange" for (AB|AB), which carries {E₁,ln,γ} and is NOT decidable) → corrected to
  "direct-Coulomb (AA|BB) repulsion", which also fixes the "so"-link. **Logged NITs (non-blocking, several already
  in the 2026-08-15 record):** L143 "standard Coulomb-Sturmian practice" loose label (defensible — about the
  borrowed classical tradition, not the builder); tab:backing S/h MEASURED slightly under-states (S/h are decided
  → two-way upgrade); D_e=1.961 eV + Clementi −161.12 provisional/uncited; the polyatomic + elliptic scope blocks
  un-tabled (self-disclosed scope). Paper compiles clean (9 pp, 0 undefined); no headline VALUE changed (no C16/C17
  edit). Seed key `debug/qa/paper_58_full2_seed_key.json`; worktree removed, all 7 seeds verified absent.
  **HONEST CEILING:** the calibration-recovery shows a single judgment-mode claims pass can walk past a low-salience
  tier-word flip; the tier-word-exhaustive re-dispatch + completeness-critic are what earned the clean. Un-exercised:
  the g-row 80% cross-bulk decidability stays transcendence-BLOCKED (E₁-value + γ open, v4.81 correction) — a proven
  wall, not a coverage gap. Paper 58 remains CERTIFIED; this run re-affirms it over the post-correction text.
- 2026-11-20 — **FULL #3 (seeded, PI-invoked) = FAIL, remediated (v6.8.1). RESEARCH-GRADE not earned.**
  Criteria re-frozen with headlines 10-17, W9-W13. Deterministic: 15/15 PASS (scope paper_58). Calibration 14/14
  plants caught (three on a focused re-dispatch), 0/5 controls false-flagged. 7 OWNER-LARGE: m != 0 tier (then
  proved, given Pachucki Eq. (16), cold-reviewed); Pachucki Eq. (64) prior art; "does not escalate in weight";
  QFD opener; "functionally nonvanishing (unconditional)"; many-electron front backing broken; 17.9x on a retired
  baseline (removed, PI). SURFACE-LARGE converted to C16 entries one-centre-exact-rationals,
  sparsity-basis-intrinsic (PI-decided), p58-overclaims-fullqa3, and a widened two-centre-weight-one-whole-integral.
  SMALL debt: `docs/qa/paper_58.debt.md`. Seed key `debug/qa/paper_58_full3_seed_key.json`; worktree removed, no
  seed in the corpus (grepped). Coverage 0/16 owner units (no stamps this cycle). Path to cert: claim-search DELTA
  on the remediated families, then the FULL certifying run.
- 2026-11-28 -- **/qa loop run 1 (PI-invoked) = OFF-RAMP 3 (round cap), no verdict.** L0 deterministic 15/15 PASS.
  L0a sources: 44 external bibitems real, Pachucki W12 credit checked against Eqs. (16), (21), (42), (48), (62)-(64);
  1 LARGE (hybrid closed-form novelty contradicted by Lesiuk I; C16 `p58-hybrid-closed-form-unstated`) + 7 credit
  SMALLs, all fixed. L0b inventory (two chunks): 8 verified OWNER-LARGE fixed (settle; decidability obstruction;
  "unconditional"; Lowdin "never possessed"; corollary scope; qubit-register sentence; Thm 1(ii)); 1 reported
  LARGE (polyatomic numbers) not a defect (archived Poly-3 driver + data match). L1 rounds: 7, 2, 3, 2, 1, 1, 1
  verified OWNER-LARGE (round 1 all fix-introduced; later rounds mostly pre-existing text exposed by the fixes).
  Stopped after round 7: two clean rounds were no longer reachable within the cap. Re-frozen: headline 2 (maxima)
  and headline 7 (Lowdin baseline). New guard tests/test_paper58_census_maxima.py (fire-tested 6 plants, reviewed).
  C16 `p58-overclaims-loop1` (22 phrasings, each discrimination-tested). SMALL debt appended to paper_58.debt.md.
  Coverage 0/16 (no stamps). Path: a fresh loop run (the remaining pool looked like single residuals per round).
- 2026-11-28 -- **/qa loop run 2 (PI-invoked) = OFF-RAMP 3 in the prose follow-up, no verdict.** First run on the
  v6.22-6.23 L1 shape (three parallel lens readers via `.claude/workflows/qa-round.js`; Sonnet diff check after every
  round's fixes). L0 deterministic 15/15 PASS. L0a (changed citations only): 0 WRONG/OVERSTATED; ruedenberg1951 1s
  credit UNREADABLE (debt). L0b (changed sections + absences + narrowed objects): 1 verified OWNER-LARGE family fixed
  (Thm 1(ii) "No l-selection rule holds" for any invariant O, false by L_A^2; now "the symmetry forces no ..."), plus the
  g-row corroboration overstatement (see the correction below). L1 rounds: **5, 1, 1, 1, 2, 0, 0** verified OWNER-LARGE
  (origin: R1 2 pre-existing + 2 exposed + 1 family; R2 exposed by an R1 deletion; R3 pre-existing; R4 fix-introduced
  (the R1 retitle); R5 2 pre-existing; R6, R7 none) -> **L1 CLEAN** at round 7. Diff checks after every round: 9 runs,
  caught 6 near-field defects in the fixes (Scope scaling clause; cost-conservation title and count; an orphaned
  referent; the permutation sentence twice) and the round-2 synthesis "conservation law" restatements; one row rejected
  then re-raised by round 2 (cost conservation) -- the rejection was wrong. L2: tests/test_paper58_certificate_census.py
  (22 census entries, 7/7 plants) and tests/test_paper58_decided_census_full.py (all 195 (AA|BB) entries decided, 60-digit
  witness; replaces the debug driver), each guard-reviewed and strengthened. L3: citations 0 findings (Silverstone,
  Curie confirmed from source); docstring check 2 SMALL then 0. **Correction:** the L0b grading of the g-row
  corroboration as aggregate-only was wrong -- the test pins the nonzero pattern entry by entry (real Cartesian, 1e-10);
  a scoped sentence was restored under the standing rule (strengthening backed by the test). Prose follow-up: **1, 1, 1**
  ("target" novelty contradicted by the paper's own Peng credit; the abstract/synthesis general permutation law -- a
  family the PM failed to close in the previous round; the "honest bill" heading, graded LARGE under "when in doubt") ->
  off-ramp 3. All fixed; C16 `p58-overclaims-loop2` (~25 phrasings, each discrimination-tested). Prediction on record
  (converge in <= 4 rounds) FAILED: L1 took 7. Coverage 0/15 (no stamps). Path: a fresh short run (L5 directly if a
  claim-search DELTA comes back clean).
- 2026-11-29 -- **/qa loop run 3 (PI-invoked) = OFF-RAMP 3 (non-convergence: rounds 1, 2, 3), no verdict.** First run with
  the v6.25.0 consequence reader. L0 deterministic 15/15 PASS. L0a: nothing to re-read. L0b (scoped to the 33 hunks since
  the run-1 inventory, plus absences and later records): 3 OWNER-LARGE fixed (the decided-census Gaunt-zero row had lost
  its "forced" disclosure; "no symmetry forces" beyond Thm 1(ii); the NaH demonstration carried its basis scope only in a
  caption, W5), W2 re-frozen. L1 rounds **1, 2, 3** verified OWNER-LARGE, **all pre-existing or exposed, none
  fix-introduced**: R1 the Delta-lambda law placed in Herring's class beside "we do not attribute it"; R2 the abstract's
  "once the integrals are genuine" (the basis changed too) with "This localizes W1e" (Papers 19/20 localized it), and the
  many-electron "only by changing the decay length"; R3 Thm 1(iii)/title "survive" over every invariant O (an l=0 projector
  on A keeps an l-rule; the proof shows forcing), the DLMF lead "fixes its rate" (the note: verified numerically), and
  "one-percent"/"sub-percent" against the printed -1.2%. UNBACKED: S(R) monotone "for every t" -> MEASURED at the ratios
  tested; uncited Sugiura dating deleted; QFD "what is new" -> "what this section adds"; l.249 polyatomic and l.398
  Silverstone rejected (backed). Consequence reader, rounds 1-3: caught the PM's own wrong word ("of this basis"; the
  census section counts 176 same-centre removals), the wrong "minimal basis" label (Na minimal includes 3p), five
  synthesis restatements (panel-verified; localizes; two "relocated, on NaH"; the survive premise), and the deleted
  exclusivity the next paragraph needed; diff checks 7 runs. SURFACE-LARGE converted: 5, all into C16
  `p58-overclaims-loop2` (now ~50 phrasings; every run-3 pattern fires on the retired text, silent corpus-wide).
  Off-ramp reason, stated plainly: the pool is still draining (0 fix-introduced in three rounds), but two steps without
  a decrease is the rule. Coverage 0/15.
- 2026-11-29 -- **/qa loop run 4 (PI-invoked; first under the v6.26.0 draining-pool rule) = L1 CLEAN, L3 clean;
  checkpoint v6.26.1 before L5.** L0 15/15 PASS after C22 caught the run-3 Herring clause left in claim_test_matrix:630.
  L0b (run-3 hunks + absences + later records): 3 OWNER-LARGE (DLMF rate bound unscoped in heading/summary; NaH lead
  credits the integrals alone; abstract "made quadrature-free" without the body's classical credit) + 4 SURFACE-LARGE
  (synthesis x3, Paper 32 "Paper 58 localizes W1e"), all run-3 families not closed. L1 rounds **3, 0, 0** (R1: abstract
  "Abelian selection rules ... stay forced" vs per-center l-parity; "Every previous builder" vs Papers 11/12/60;
  "exactly one place" vs the 12% HF/FCI zeta_eff shift; 2 exposed, 1 pre-existing, 0 fix-introduced). Diff check caught
  the PM's fix-introduced Paper 32 misattribution; consequence reader caught proof (iii) stated for every abelian
  symmetry. UNBACKED: bond-order-collapse identification DELETED; "hardest documented failure" and Cor. point_group
  "multiplicative factor" TIERED (corollary retitled "Axial grading for linear molecules"). L2 none; L3 docstring check
  clean, citation check CORRECT. Coverage 0/15. Next: L5.
- 2026-11-29 -- **loop run 4, continued (v6.26.2): L5 claim-search DELTA #1 = DEFECTS; return to L1 CLEAN.** C25 gained
  p58-abelian-residue and p58-nah-corroboration. DELTA: 5 OWNER-LARGE (l.976 surviving sparsity = axial U(1); l.229
  sparsity never discovered; many-electron [MEASURED] on two electrons; two DLMF driver numbers beyond the test) + ~12
  SURFACE-LARGE (Papers 57/60, field guide, synthesis, matrix, test docstrings, front door) + the PM's own "Papers 19
  and 20 localize" (Paper 20's). Return to L1: 1, 1, 1, 0, 0 (title retitled "$l$-Selection Sparsity ...", standing
  rule; 13.8x attribution; inflation limit [COUNTED] on the fit). L2: R(10) and FCI R_eq guards, fire-tested, reviewed
  SOUND. L3 clean. Coverage 0/15. Next: second L5 (an OWNER-LARGE there is off-ramp).
- 2026-11-29 -- **loop run 4 = OFF-RAMP 3 (second L5 failure), no verdict (v6.26.3).** Second claim-search DELTA, fresh
  reviewers: owner read 2 OWNER-LARGE (l.229 "the l-rule sparsity ... declining to evaluate the bond", the PM's own
  first-L5 wording, deleted; l.970 correlation-diagram symmetry "exactly the surviving axial character" / "the same axial
  U(1)" against l.909-913, narrowed). Family searches: no OWNER-LARGE; 1 SURFACE-LARGE (synthesis "census measures ...
  inflates", 13.8x is COUNTED) fixed + C16; the W1e correlation-wall reading in Papers 17/34/19 dated paragraphs is a PI
  item. Run totals: L0b 3+4S; L1 3,0,0; L5#1 DEFECTS; return 1,1,1,0,0; L5#2 2 -> off-ramp. Coverage 0/15. Path: a fresh
  run starting at L5.

- **2026-11-29, loop run 5 (v6.26.5), checkpoint before the second L5.** Started at L5 (PI). L5 #1 DEFECTS, 2 OWNER (one fix-introduced from run 4, one pre-existing). Return to L1: 2, 2, 1, 1, 0, 0, all pre-existing. Four guards built and reviewed; two paper errors found by them and fixed. Coverage 0/15.

- **2026-11-29, loop run 5 (v6.26.6) = OFF-RAMP 3 (second L5 failure), no verdict.** Second L5: 1 OWNER-LARGE (intro Scope, "matched correlation (FCI on both sides)"; pre-existing; fixed), 1 SURFACE-LARGE (README row 58; fixed + C16). The abelian-residue family was clean over about 45 loci. Coverage 0/15.

- **2026-11-30, loop run 6 (v6.26.12), checkpoint before the second L5.** Started at L5 (paper text unchanged since run 5; noci_engine sped up in v6.26.8). L5 #1 DEFECTS, 3 OWNER-LARGE (one fix-introduced from run 5: the outlook weight-two scope; two pre-existing: six PK modifications as W1e attacks; polyatomic "basis-limited"). Return to L1: 1, 1, 0, 0, all pre-existing. Guards: NaH abstract numbers at printed precision; Boys-ladder/cache equivalence widened. L3: Goedecker 1999 cited, GROUNDED; prose follow-up 0. Coverage 0/15.

- **2026-11-30, loop run 6 (v6.26.13) = OFF-RAMP 3 (second L5 failure), no verdict.** Second L5: 1 OWNER-LARGE (abstract "at the cost of a documented binding failure ... that trade": the sparse construction read as W1e's cause; pre-existing; fixed with the intro heading) and 4 SURFACE-LARGE (weight-two restatements in Paper 59, the period inventory, the seam, Paper 57's abstract; claims_register "structurally tied to the sparsity"; all fixed + C16). Owner read in full clean. Coverage 0/15.

- **2026-11-30, loop run 7 (v6.27.1) = claim-search DELTA DEFECTS (surface only), RESEARCH-GRADE earned.** First run under v6.27.0: resumed at L5 (Change 6; paper unchanged since v6.26.13). L0 deterministic 15/15 PASS. Three fresh Opus reviewers: summary surfaces vs body (abstract, intro, Scope; ~78 sentences + 28 table rows enumerated: 0 OWNER-LARGE, 3 SMALL, 1 NIT; title "Multi-Center" SMALL, joins the PI title item); family search p58-abelian-residue + two-centre exchange weight; family search p58-nah-corroboration + p58-polyatomic-scope. Code and citation dimensions out of scope (no tests/, geovac/ or bibliography change since v6.26.13). 4 SURFACE-LARGE, all fixed: group2 synthesis "the genuine two-center construction of Paper 58 crosses it" (the second-row wall as a class) -> the owner's NaH wording; period_ladder and docs/certified_reference_values.md "the sum carries the master integral" for every unequal-exponent exchange integral (run 6's retired owner form) -> scoped to the seven; claims_register row 22 tier "MEASURED + SYMBOLIC" -> "+ mechanism INTERNAL THEOREM". C16 p58-overclaims-loop2 +3 patterns and two files widened; C25 p58-nah-corroboration and p58-abelian-residue overclaim patterns +1 each; all fire on the retired text, silent on the fix and corpus-wide; C16 named exactly the four lines before the fix. Diff check of the fixes: 5 MATCHES, 1 neighbour NIT; consequence reader not run (no owner edit). Two of the four had been logged SMALL by runs 5/6 and were regraded STRONGER. Cost ~2.3M reviewer + ~3M PM tokens (runs 4-6: 25-42M). Coverage 0/12.
