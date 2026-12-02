# Paper 62 (Water at Equal Size: Slater versus Gaussian) — `/qa` profile

> **STATUS (2026-12-01, v6.27.9): RESEARCH-GRADE earned** -- loop run 1 = claim-search DELTA #1 DEFECTS (surface
> only): 0 OWNER-LARGE; 4 SURFACE-LARGE fixed and converted (C16). Not PASS (no FULL run; SMALL debt). Coverage 0/20. One claim-search DELTA (v6.7.15, 2026-11-11) = DEFECTS, remediated.
> **RESEARCH-GRADE:** 2026-12-01 @ v6.27.9 (claim-search DELTA #1, loop run 1)
>
> Loop run 1 started 2026-11-30 (v6.27.6+); rows 8, 11 and 16-18 re-frozen at its L0 (PM under the PI's standing rule).

> **Pre-registered 2026-11-01, before any review** (PI-delegated: "you can do the paper 62 dod"). Drafted by the
> PM; the PI may tighten or relax any line before the first run, but not during it (the /qa protocol, step 1). No
> run has happened. Not certified.

This file supplies only the Paper 62-specific scope and deltas. Everything else (C1-C25, LARGE/SMALL grading,
the edit bar, incremental stamps, the three-way verdict) is inherited from `docs/qa/criteria.md` and
`docs/qa/group2.done.md`, whose branch-defining criterion (benchmarking rule + guardrail-negative honesty) applies
here in full.

## Scope

**Paper:** `papers/group2_quantum_chemistry/paper_62_water_equal_size_slater.tex` (~~973 lines, 12 sections, 23
bibitems~~ 1431 lines, 13 sections, 42 bibitems; re-measured 2026-11-30, loop run 1 L0). Also in the `group2` scope. Deterministic gate: `--gate paper_62` (resolves to the `.tex` and its PDF).

**Summary surfaces (C9, GATING; measured non-empty 2026-11-01):**
- `papers/synthesis/group2_quantum_chemistry_synthesis.tex`, the subsection "Water at equal basis size" (from L974).
- `papers/INDEX.md` row 62 (L106) and the group2 row (L40).
- `CLAUDE.md` §1.5 composed-builder caveat and the §2 one-liners for v5.21.25 to v5.22.0.
- `docs/claim_test_matrix.md` rows `| 62 |` (L847 to L856 on 2026-11-01).
Do not record C9 as N/A.

**Records the paper rests on (C7):** `docs/predictions/2026-10-30_scale_ladder.md` (SL), its R3 addendum,
`2026-10-31_matched_accuracy_gaussian.md` (MA), `2026-10-31_hf_slater_second_molecule.md` (HS). Each is
pre-registered; the paper's "predicted before computing" sentences are checked against the record's commit order.

## Branch-defining criterion: **equal size is not equal accuracy, and canonical orbitals are not all orbitals**

The paper's central comparison is at equal basis size. Its cost comparison is at matched accuracy. Its Pauli-count
claim holds in canonical orbitals. A run PASSes this criterion only if all four hold:

1. **No sentence anywhere in scope** (paper, synthesis, INDEX, CLAUDE.md, matrix) presents an equal-size result as
   a matched-accuracy cost result, or the reverse.
2. **"Same Pauli count" carries "in canonical orbitals"** (or an equivalent scope) wherever it is stated as a
   finding. ~~Koridon et al. 2021 show orbital rotations change the count~~ orbital rotations change the count (the paper's own H6-ring measurement; Koridon et al. 2021 measure the 1-norm only -- re-frozen 2026-11-30, PM, L0a source read); the abstract carries the qualifier, the
   synthesis and INDEX row 62 did not on 2026-11-01. Check each locus.
3. **"Nothing tuned on water" is true** for every number it is attached to. The Slater DZP's polarization
   exponents WERE tuned on water (fc-CCSD); only the ladder rungs are atom-set. Any sentence that blurs the two is
   a LARGE.
4. **Not a lattice result.** The paper says the bases are tuned exponential functions and the angular sparsity does
   not enter. Every summary of it must keep that (§1.5 rhetoric rule; the composed caveat of 2026-10-31).

## Dimensions to exercise (FULL run)

- **Code / test-backing (C1-C2)**, `code-reviewer` ×1, Opus. **Run with `--slow`** and report passed-vs-skipped per
  test. Files: `tests/test_water_ccsd.py` (solver), `tests/test_paper62_dzp_headline.py`,
  `tests/test_paper62_native_kits.py`, `tests/test_paper62_scale_ladder.py`, `tests/test_paper62_matched_accuracy.py`,
  `tests/test_paper62_hf_second_molecule.py`. The slow layer is about 2 h at 4 threads; budget it. Mandates: say
  for each headline whether its number is RECOMPUTED or READ as a literal; fire-test every guard.
- **Paper claims / prose (C3, C5, C6, C8)**, `claims-reviewer` ×1, Opus, enumeration-forced over every tier tag
  (9 bold tags on 2026-11-01: 4 MEASURED, 3 MEASURED pre-registered, 2 MEASURED negative) and every untagged
  numeric sentence in sec:native, sec:qubit, sec:prior and sec:limits.
- **External citations (C4)**, `citation-reviewer` ×1, Opus. Highest-risk items: `trenev2025` (the 107,382
  cc-pVDZ Pauli count is cited to its Table 5), `koridon2021`, `lesiuk2015`, `nemec2010`, `stark2025` (the
  -0.2558 Ha value is Table 3; geometry and basis are SI Tables S1-S2), `ema2003`, `forster2021`, `rico2004`,
  `dunning1989`, `crawford_projects`. Three-way verdicts; UNVERIFIABLE is not a pass.
- **Synthesis (C9)**, `claims-reviewer` ×1. GATING; see Scope.
- **Arithmetic audit**: every derived number (gaps, ratios, percentages, "covers about 94% / 45%") recomputed from
  the table it comes from. C21 covers the `\gvq` ones; the rest are by hand.
- **Deterministic (C10-C25)**, `--gate paper_62`. State grounded counts; record zero-surface criteria as
  UNMEASURED, not PASS (measure the surface at run start; do not copy it from here).
- **Completeness-critic** ×1, briefed from the reviewers' own reports.

## C8 headline claims (frozen goalposts, with backing as of 2026-11-01)

| # | Claim | Tier | Backing |
|---|---|---|---|
| 1 | Slater DZP 40.7 mHa below cc-pVDZ at fc-CCSD(T), 28.8 at SCF, 24 functions | MEASURED | RECOMPUTED: `test_paper62_dzp_headline.py` (slow), cc-pVDZ also in `test_paper62_matched_accuracy.py` |
| 2 | Fit converged: 12 -> 16 Gaussians moves every energy 0.07 mHa | MEASURED | RECOMPUTED: `test_paper62_dzp_headline.py::test_twelve_gaussians_are_converged_to_a_tenth_of_a_millihartree` (slow) |
| 3 | Hydrogenic Z/n kit 196 mHa above cc-pVDZ | MEASURED, negative | RECOMPUTED: `test_paper62_native_kits.py` (slow) |
| 4 | Single-scale Sturmian more than 1 Ha above; two-scale kit 130 mHa above | MEASURED, negative | two-scale = ladder R2 (`test_paper62_scale_ladder.py`); single-scale RECOMPUTED: `test_paper62_single_scale_sturmian.py` (atom fast; water slow, 878 s; added 2026-11-02) |
| 5 | Ladder: R5 3.1 mHa below cc-pVDZ, R5H 7.0; SL1 0.900, SL2 0.516 | MEASURED, pre-registered | `test_paper62_scale_ladder.py` |
| 6 | R3 diagnosis: correlation loss transfers one to one; 3d passenger; HF pieces cancel | MEASURED | `::test_r3_correlation_loss_is_a_one_centre_effect_carried_by_the_3d` (slow); the three water substitution runs are record-only |
| 7 | Pauli count 107,382 on 46 fc qubits for every 24-function basis, in canonical orbitals; 1-norm 405 to 706 Ha | MEASURED | counter vs openfermion (`test_water_ccsd.py`), cc-pVDZ count recomputed (MA guard); **the other kits' counts and the 1-norm range are READ** |
| 8 | MA, **cc-pV family only** (re-frozen 2026-11-30, PM under the PI's standing rule: the paper now scopes it to the cc-pV family; ~~unscoped~~): aug-cc-pVDZ 8.0 mHa short at 9.2x terms, 2.7x 1-norm, 80 vs 46 qubits; crossing before cc-pVTZ. Presenting 9.2x as THE Gaussian matched-accuracy cost (rather than the cc-pV family's) = LARGE | MEASURED, pre-registered | `test_paper62_matched_accuracy.py` (aug recomputed; DZP target now recomputed by #1) |
| 9 | HF: Slater DZP 59.5 mHa below cc-pVDZ at 19 functions; aug-cc-pVDZ short at ~~9.3x~~ 8.8x terms; Pauli counts and 1-norms in C2v-symmetry-adapted orbitals (re-frozen 2026-12-01, PM under the PI's delegation: record SA; canonical HF counts depend on a degenerate-pair rotation). Stating an HF count or 1-norm without the orbital convention = LARGE | MEASURED, pre-registered | `test_paper62_hf_second_molecule.py` (Gaussian rungs recomputed; **Slater DZP READ**, 23 min) |
| 10 | External check: E_corr in Stark et al.'s TZ set agrees to 0.3 mHa | MEASURED, reported comparison | **record-only** (2.5 h): `debug/data/stark_zimmerman_hf_tz.jsonl` |
| 11 | Water-tuned DZP stays 34 mHa below the best atom-set rung; 21.7 with the atom-set 3d (re-frozen 2026-11-30, PM: the paper adds that R5Hd stays 4.7 mHa above ANO-R1) | MEASURED (cap) | derived from #1 and #5 (C21); the 21.7 from #12 |
| 12 | SL-3d: the 3d set on the atom's fc-CCSD(T) (Dunning's rule); transfer within 15% on four rungs; R5Hd 19.0 mHa below cc-pVDZ | MEASURED, pre-registered | `test_paper62_scale_ladder_3d.py` (ratios, band, SL3d-M, R5Hd position derived; R3 atom optimum and R3d water recomputed, slow; other rungs READ) |
| 13 | H6 ring (HR): Slater DZP 3.5 mHa below cc-pVDZ* at 30 functions, short of the 6.2 bar (STOP); cc-pVDZ+TZpol and aug-cc-pVDZ beat it, cheapest at 6.3x terms; canonical counts spread 1.4%, fixed labels equal; ring labels 5 vs 3 Z2, 4.37x fewer terms at 1e-10, site fewer at 1e-2 | MEASURED, pre-registered (STOP) | `test_paper62_hydrogen_ring.py` (all derived fast; cc-pVDZ* recomputed by the original solver and both labellings rebuilt, slow); **Slater DZP row READ** (45 min), 48-84 function rows READ |
| 14 | Torus (TR): toroidal winding exact; Z2 2/4/5 even N, 2/3/4 odd N; poloidal leak slopes rise toward 1 and 2; full/tor fraction fixed (observation) | MEASURED, pre-registered (GO) | `test_paper62_hydrogen_torus.py` (6x3, 7x3, slow 8x3 at the control geometry; slow: the scored step N = 10 -> 11 at s = 1.4 recomputed against the stored rows and TR3a's band); the other scored values and the full/tor ratio READ |
| 15 | Squashed ring (SQ): ring momentum dies as eps^p(c), charge-2 counting, wrap-around orders at odd N | MEASURED, pre-registered (GO) | `test_paper62_squashed_ring.py` (N = 7, 8 rebuilt, ten slopes); scored N = 9-13 values READ |
| 16 | SZ (added 2026-11-30, PM under the PI's standing rule; the paper's abstract lead since v6.7.13): of three published 24-function Gaussian bases ANO-R1 is 23.6 mHa below cc-pVDZ; the Slater DZP's margin over ANO-R1 is 17.1 mHa. Stating the 40.7 margin as over "Gaussian bases of the same size" (rather than cc-pVDZ) = LARGE | MEASURED, pre-registered | `test_paper62_samesize_gaussian.py` |
| 17 | AM (added 2026-11-30, PM): in the ANO family a 35-function ANO-R2 truncation is 6.2 mHa below the Slater DZP at 4.7x the Pauli terms, 2.3x the 1-norm, 68 vs 46 qubits (AM1 missed); for contracted Gaussian bases the measured matched-accuracy cost is at most 4.7x the terms; the 24-35 crossing not located. Stating "at least 9.2x" or any lower bound on the Gaussian cost = LARGE | MEASURED, pre-registered | `test_paper62_ano_matched_accuracy.py` |
| 18 | FN (added 2026-11-30, PM): frozen natural orbitals from cc-pVTZ (water's own MP2, semicanonical) reach the Slater DZP with 18 active orbitals (36 vs 46 qubits) at 0.37x its Pauli terms and 0.59x its 1-norm; only the Gaussian side compressed. Stating any matched-accuracy qubit-cost advantage for the Slater DZP without this = LARGE | MEASURED, pre-registered | `test_paper62_fno_baseline.py` |

## Watch-notes (things the PM already suspects, ranked)

1. **Canonical-orbital qualifier.** The synthesis (water paragraph, first Pauli mention) and INDEX row 62 gained it
   2026-11-01, before any run. Check the remaining "same Pauli count" loci (synthesis HF sentence, CLAUDE.md §2).
2. **READ literals.** Rows 4, 7, 9 and 10 still rest partly on literals. A reviewer should say for each whether the
   prose claims more certainty than a READ number supports.
3. **sec:limits** says the solver is validated against an external reference only on STO-3G water and that the one
   larger-basis check is correlation-only on HF (edited 2026-11-01). Check that the solver section and the limits
   section say the same thing.
4. **Prior art (sec:prior)** was narrowed 2026-10-31 after a scan (Lesiuk, Nemec, Koridon credited). The claim of no
   prior equal-size Slater-vs-Gaussian qubit-cost comparison is a search result, not a proof; the prose must say so.
5. **R3 3d exponent rule** is an open PI decision (v5.21.28). The paper must present the tie to the 3p as a design
   flaw it diagnoses, not as a choice it defends.
6. **One geometry, one method per molecule.** Every summary keeps this cap.

## Change log

- 2026-12-01 — **loop run 1, L5 (v6.27.9) = claim-search DELTA #1 DEFECTS (surface only), RESEARCH-GRADE earned.**
  Four fresh reviewers: owner full read (0 OWNER-LARGE; every number recomputed; SMALLs to debt), claim searches on
  the DZP description, the Pauli-count convention, and the matched-accuracy / native-kit families. SURFACE-LARGE (4),
  each fixed and converted: Paper 14 l.1280 restated the count reading as fact ("does not depend on the radial shape
  at all") -> owner wording, C16 p62-count-shape-independent-p14; the website Paper 62 page and paper index were stale
  (old title, "own design rule", 9.3x, uncanonical HF count, "these two molecules") -> re-rendered from the current
  tex with the site generator's own functions (manifest read-only), and every p62 C16 entry now scans
  viz/public/papers/*.html; the numeric-registry convention for p62_dzp_fc and a test_water_ccsd.py comment said
  "cc-pVDZ's design rule" -> fixed, p62-own-design-rule widened (no "own" needed) and scans the test file; the C25
  p62-matched-accuracy-ceiling statement still said "more than the equal-size count" -> fixed. README l.9 now says
  "the cheapest contracted Gaussian basis measured". Gates green: C16 group2 and group4, C25 + selftest, C21 group2
  and group4, C11, C14, C19; Paper 14 compiles. FULL not fired (SMALL debt rules out PASS).

- 2026-12-01 — **loop run 1 resumed (v6.27.8): off-ramp 1 resolved under the PI's delegation ("use your best
  judgment"); L3 and prose follow-up CLEAN; checkpointed before L5.** Record SA (registered 55909f27 before the
  in-house computation; the cc-pVDZ count and aug ratio were already known from the L3 reviewer's PySCF route, now
  disclosed): HF counts and 1-norms in C2v-symmetry-adapted orbitals; SA1-SA4 held (37,391 for cc-pVDZ, cc-pVDZ*,
  Slater DZP; aug 328,394 = 8.78x; identical at 1 and 4 threads); Slater DZP 1-norm 0.3% ABOVE cc-pVDZ*'s (the
  canonical "0.2% lower" retired). Table tab:hf, sec:hf, abstract, conclusion, hring, synthesis, INDEX, matrix,
  registry (5 keys) and row 9 restated; C16 p62-hf-canonical-counts. HF guards rebuilt on the convention + a
  rotation-scramble test (fire-tested: canonical plant, retired constants, tol 1e-14 all fire); cc-pVDZ* asserted.
  L3 code re-check 0 LARGE (sigma_yz route gives the same 37,391). Citation round 2 (Nemec) CORRECT. Prose follow-up
  rounds 1 (1 fix-introduced LARGE: prior art "canonical orbitals of ... hydrogen fluoride"), 2 (2 LARGE: SA called
  blind; HS5 'held' unqualified), 3 = 0. Coverage 0/20. Next: L5.

- 2026-11-30 — **/qa loop run 1 (v6.27.7, PI-invoked, unseeded) = OFF-RAMP 1 at L3, no verdict.** L0: rows 8, 11,
  16-18 re-frozen to the paper; gates green. L0a (42 bibitems, one Opus reviewer): 36 CORRECT, 5 OVERSTATED fixed
  (stark RI, reinhardt, forster, lesiuk, koridon; criterion 2's Koridon premise corrected), 1 UNREADABLE (avery2006
  "several scales", deleted). L0b (three Opus chunks): 8 OWNER-LARGE families fixed, each a C16 entry
  discrimination-tested (own-design-rule, title-free-atom -> RETITLED "Slater-Type Bases Against cc-pVDZ",
  all-as-predicted, pauli-count-no-canonical, hring-these-two-molecules, exponent-choice-attribution,
  one-centre-not-bricks, more-than-equal-size); ~45 SMALL to debt. L1: rounds 4, 1, 0, 0 (C16 +3: every-kit,
  three-centre premise, shape-buys-mean-field; exponent-choice widened twice), all pre-existing or exposed, 0
  fix-introduced; diff checks + consequence readers after rounds 1-2, near-field fixes applied. L2: count mechanism
  TIERED to "read, not derived" (test owed); two unbacked asides DELETED. L3 citations: 6 re-worded sentences CORRECT,
  nemec qualifier fixed. **L3 code: OFF-RAMP 1** -- HF's Pauli counts and 1-norms depend on an arbitrary rotation
  inside degenerate pi/delta pairs; two slow HF guards fail; the reported convention needs a PI decision. Upgrades
  found (PySCF external validation of every Gaussian rung; a C2v derivation of the water count). Coverage 0/20.
  **Decisions made under the standing rule:** criteria rows 8/11/16-18 re-frozen; retitle; abstract/conclusion
  deflations listed above (each toward the body).

- 2026-11-30: **loop run 1, L0: criteria brought up to the paper (PM under the PI's standing rule).** The paper moved
  after this profile was frozen: SZ (v6.7.13), AM (v6.7.14), the v6.7.15 claim-search DELTA, and FN (v6.21.4-v6.21.5).
  Row 8 scoped to the cc-pV family; row 11 gains the ANO-R1 clause; rows 16-18 added for SZ, AM and FN. Scope figures
  re-measured. Each change narrows what may be claimed or adds a check; none loosens a row.

- 2026-11-02: rows 4 and 13-15 **approved by the PI** ("Ok, go for it", on the PM's recommendation to approve them
  as drafted). Row 14's backing gained the scored-step test the same day.
- 2026-11-02: rows 13-15 added and row 4's backing updated (PM draft, PI-directed "We should do all of these";
  **PI to approve before any run**). Sec. hring (HR, TR, SQ) postdates the 2026-11-01 draft; its abstract and
  conclusion now carry the H6 ring result, so rows 13-15 are summary-surface loci too.
- 2026-11-01: drafted (PM, PI-delegated), before any run. Backing column measured the same day, after three new
  guards (`test_paper62_dzp_headline.py`, `test_paper62_native_kits.py`) and the Stark-Zimmerman matrix row.
