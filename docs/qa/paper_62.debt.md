# paper_62 — debt (SMALL findings, owed guards, completeness gaps)

Owner of this list: the PM. SMALLs here are fixed in one scheduled sweep outside a cert cycle
(edit bar, `docs/qa/criteria.md`). Guards are written as their own activity and fire-tested.

## SMALL sweep (edit bar) -- paper_62 claim-search DELTA 2026-11-11 -- OPEN

- **Conclusion L1091-1093.** "and more than the equal-size count" is unscoped; true only for the bases tested
  (the ANO crossing between 24 and 35 functions is not located). Add "among the bases tested". (L786 is fine in context.)
- **Mechanism sentence L277-281.** "the exponential shape buys the mean-field part" is contradicted by ANO-R1, which
  recovers 21.0 of the 28.8 mHa RHF gap. Scope it "relative to cc-pVDZ".
- **Abstract L56-59.** "every twenty-four-function basis" needs "tested" / "here".
- **Prior art L986-989 (Lesiuk).** Scope the contrast to the water-tuned DZP.
- **zobel2020 (L741-743).** Cited for "ANO-R1 is a column truncation of ANO-R2"; that is our own numerical check
  (`tests/test_paper62_ano_matched_accuracy.py`). Reattribute. (Stored ANO-R2 file: O [4s4p2d1f], H [3s2p1d].)
- **HF record.** `docs/predictions/2026-10-31_hf_slater_second_molecule.md` L118-121 "the Gaussian basis needs more
  than aug-cc-pVDZ" is unscoped (cc-pV only).
- **Claim matrix row (SZ), `docs/claim_test_matrix.md` ~L898.** Says "AM ... not yet scored" (stale) and "every basis
  107,382 Pauli terms ... recomputed" (only ANO-R1's count is recomputed).
- **group2 synthesis ~L967.** Drops the "ANO-R1 falls short / crossing not located" clauses.
- **Paper 14 L1239-1243.** The equal-Pauli-count restatement lacks the canonical-orbital qualifier.
- **`docs/predictions/2026-11-01_hydrogen_ring.md` L230.** Omits HF from the molecules the ring contrasts with.

NITs: abstract L60-61 the 405-706 Ha 1-norm range includes cc-pVDZ's 674 without saying so; L32/L288
"cc-pVDZ is built for systematic convergence" uncited under a MEASURED tag (cite dunning1989); test docstrings
`tests/test_paper62_samesize_gaussian.py` L91-92 ("best same-size Gaussian" -> "tested"),
`tests/test_paper62_matched_accuracy.py` L102-103 ("the cc-pV matched-accuracy basis").

## Guards owed (separate activity; fire-test each against the wrong answer it excludes)

- `tests/test_paper62_samesize_gaussian.py` does not assert the pcseg-1 / def2-SVP Pauli counts, qubits, 1-norms or
  RHF energies (fire-test plants on those were asleep); the 21.0 mHa ANO-R1 RHF gap is unpinned.
- The "equal cc-pV Pauli counts" clause for the A35/A41 rungs is untested; A41 is pinned by C21 only (disclosed).

## OpenFermion accumulation drop (found 2026-11-11, v6.7.16; CLOSED 2026-11-13, v6.7.23)

- Audited corpus-wide and fixed in `geovac/qubit_encoding.py` (`exact_jordan_wigner`); three He counts in Paper 14
  corrected; everything else clean. Remaining: the `geovac-hamiltonians/` mirror still has the old code, and
  Paper 20's balanced QWC counts depend on round-off tie-breaks in `qwc_groups` (PI call). CHANGELOG v6.7.23.

## Surface staleness outside the paper (corpus-wide; PI call on scheduling)

- `viz/public/papers/*.html`: Paper 62's page was rebuilt 2026-11-11; the other 65 were last built 2026-11-09 and
  may carry pre-change abstracts. Five more (Papers 12, 14, 20, 23, 60) render raw `\gvq` macro text -- the builder
  fix (`debug/zenodo_manifest_build.py` `unwrap_registry_macros`) lands with v6.7.15, but their pages and manifest
  entries are not yet regenerated. Regenerating also refreshes the Zenodo descriptions the PI uploads.
- Reviewer-suggested C25 widening not yet done: scan docs/predictions Outcome sections and viz pages;
  `needs?\s+more\s+than\s+aug-cc-pVDZ\s+to\s+(match|reach)`; `brackets\s+the\s+Gaussian\s+cost` without a family name.

## /qa paper_62 loop run 1 (2026-11-30) — L0a / L0b SMALL and NIT (to the SMALL sweep)

**L0a source notes:** ema2003 "a single d for B to Ne" holds for VB1 only; nemec2010 "tuned for density-functional
work" is a gloss of ADF "general-purpose"; ollitrault2025 covers the FNO strategy, not frozen core or semicanonical
orbitals; stair2020 bib gives arXiv only (published JCP 153, 104108); the prior-art sentence orders Lesiuk 2015
"earlier" than Ema 2003.

**L0b chunk A (l.1-342):** l.238-240 "optimized on frozen-core CCSD of water, for both bases alike" (the 40.7 compares
against published cc-pVDZ polarization; equal footing is 39.5); l.286-290 "correlation is bought by the number of
correlating functions" (an untagged reading the paper's own 12 mHa and R3 data contradict); l.250 "That is why cc-pVDZ
uses general contraction" (design motive, uncited); l.279 "converged" is a 12->16 step, not a distance to the limit;
l.284 "94%" is 94.8% (about 95%); l.206-208 neon errors printed negative, test defines them positive, 16-G value READ;
l.178-181 precisions 2e-12/4e-10 beyond the guard's 1e-10/1e-8; l.115-119 "the integrals over exponential functions on
three centres are evaluated to working precision ... so the first where the question can be asked" (scope and
premise: energies use Gaussian fits; l.1073 says they were not used); l.145 "one size, one geometry and one method"
vs matched-accuracy sizes and three systems; l.37 "Every exponential kit with fixed or shared exponents loses" (the
ladder rungs share exponents and win); l.313-315 tab:samesize caption "every row 107 382" without "canonical" and a
dangling reference to tab:dzp for the counter; l.32 and l.64-68 tier tags (a design description tagged MEASURED; 3d
results without MEASURED); l.99 "tuned exponential functions" (native kits are untuned, Gaussians not exponential);
l.340 the 1.2 mHa cc-pVDZ re-opt offered as the water-tuning share of 17.1 (Slater side unmeasured; its 3d is far more
sensitive). Absences: Lesiuk/Ema credit missing from abstract, introduction, conclusion; Ollitrault FNO credit missing
from abstract, conclusion, prior art; prior art l.1036 "holds for the delocalized canonical orbitals used here" too
broad (FNO semicanonical; H6 degenerate); 17.1 margin restated without the water-tuning caveat; "contracted Gaussian
bases ... at most 4.7x" without "only cc-pV and ANO families run at matched accuracy"; FNO parent cost and RHF offset
(1.6 mHa) caps absent.

**L0b chunk B (l.343-834):** l.404 "No kit with fixed or shared exponents reaches cc-pVDZ" (R5/R5H do; scope "these four
kits"); l.829-833 1-norm observation "is the reason" Papers 14/20 report at matched qubits, "never" (unbacked; Paper 14
L805-820 states a 1-norm advantage); l.735 "lower bound" clause relies on paragraph context for the cc-pV scope;
l.384 caption "Every 24-function kit has 107 382" without "canonical"; l.673-676 mechanism stated as fact from READ
equalities; l.415 core range "7.7 to 9.3" is 6.8 to 9.3; l.563 "everything on the atom" (H set on H2); l.594 "the 3p
and 3d carry most of the correlation" unbacked; l.598 "about 80%" is 75% of the loss (78% of the correlation part);
3p/s-shift split unbacked; l.617 "one design flaw" (uniqueness); l.632 "as predicted" (direction only); l.731
"commonly quoted value" unsourced; l.827 "no Gaunt zero appears" unbacked and needs "apart from the C2v zeros".

**L0b chunk C (l.835-1145):** l.1094-1099 Limitations "the one larger-basis external check" undercounts (the H6
cc-pVTZ CCSD reproduces Magoulas to 4e-7; Solver omits it too); l.1059-1063 "they fail on the H6 ring" (the
equal-size finding does not fail; only the bar and the matched-accuracy margin); l.1131 FNO conclusion caps (now
semicanonical added; parent cost still absent); conclusion lacks "ANO not run on HF" and the STOP tier word; l.936-943
"The cause is the ring's degenerate orbital pairs" (post-hoc, untested; HF counter-case in the next sentence);
l.1036-1040 "holds for the delocalized canonical orbitals used here" (H6 violates); "not a general law, since rotations
change the 1-norm" (a 1-norm result does not support a count claim); l.1073 Paper 59 restatement drops its "does not
deliver a polyatomic energy" cap; l.997-1000 "every local slope" excludes below-floor steps; l.980 "always keeps the
same fraction" (14 cases; observation tier); l.897 "three smaller rings" (one larger, one same size); l.1066
"``Needed'' in Sec. ladder" defines a word no longer used; l.1109 "41 mHa lower" comparator (now "below cc-pVDZ");
l.1114 hydrogenic kit as evidence for "exponent choice" (deflated with the family); l.848 neon "upper anchor" without
"for the SCF part"; l.879 "0.2% lower" vs re-optimized cc-pVDZ is 0.5%; l.941 site labels "symmetry-adapted"; l.957
"new only as measurements" novelty unsearched; l.1121 "3d passenger" (~75-80%).

**L1 round 1 (2026-11-30) SMALL / UNBACKED (not in an opened unit, or logged after fix):** l.421 "an upper bound on what
the contracted set could reach" (variationally -74.757 is a lower bound on the contracted energy); l.545 "37.7 mHa"
recomputes to 37.6 from the tables; l.604 "the atom's gain cancels to 0.13" (0.13 is water's RHF net); l.616 "R4 and R5
... are untouched" (SL-3d moves R5H by ~12 mHa); l.674 count mechanism UNBACKED (equality backed, mechanism a reading;
HF matches despite degenerate pairs); l.802 "Following Ollitrault" extends credit to frozen core/semicanonical;
l.829 1-norm observation "is the reason" Papers 14/20 report at matched qubits, "never" (UNBACKED; Paper 14 states a
1-norm advantage); l.929 H6 "the cheapest Gaussian basis" (cc-pV family only; cheapest in terms, not 1-norm); l.978
"always keeps the same fraction" (finite set; observation); l.1058 "three systems" undercounts the torus/squashed
studies; l.1066 stale referent "Needed"; l.1094 Limitations "the one larger-basis external check" omits the H6
cc-pVTZ CCSD check (Magoulas, 4e-7); l.1117 conclusion "closes that gap" referent (the ladder closes the two-scale
kit's 130, not the hydrogenic/one-scale losses).

**L1 rounds 2-3 (2026-11-30) SMALL (not in a LARGE-opened unit):** abstract l.67 "the best atom-set rung" (34 mHa) is
R5H while the conclusion's "best atom-set rung" is the 3d-on-atom rung (19.0 below cc-pVDZ); abstract l.101 and intro
l.140 "the bases are tuned exponential functions" (native kits and ladder are not tuned on water); intro l.125 "the
exponential functions the one-centre framework actually uses" (two of the four kits are remedies, l.358-374);
sec:native l.407 opens with a decay-rate cause and closes "the contraction, not the decay rate" (unreconciled); the
hydrogenic mechanism is diagnosed on the free O atom at HF and summarized as the cause of the water CCSD(T) loss
(abstract l.42, conclusion) without saying so; l.824 Papers 14/20 "never" (Paper 14 l.807-819 states a 1-norm
advantage); abstract HF "re-optimized cc-pVDZ" now on both HF and H6 (standard cc-pVDZ 59.6 for HF).
- L1 round 4 SMALL: l.42/conclusion hydrogenic mechanism diagnosed on the atom, summarized as the water cause; l.284
  "94%" (94.8%); l.539 "37.7" (37.6); l.559 "the price of setting everything on the atom" (structure differs too; H on
  H2); l.728 "The lower bound needs no interpolation" holds on the measured cc-pV ladder only (PM graded SMALL: the
  paragraph is scoped to the cc-pV family and frozen row 8 permits the bracket; a one-word scope "on this ladder" owed);
  l.870 "0.2% lower" vs the re-optimized cc-pVDZ* "both" refers to (0.5%); l.1028 prior art "holds for the delocalized
  canonical orbitals used here" (H6 canonical counts differ; abstract scopes "without degenerate pairs"); l.1060
  "Needed" referent.
- L2 dispositions (2026-11-30): count mechanism (abstract l.58-60, body item 1) UNBACKED, load-bearing, BUILD fails
  (no irrep-level test, several counts READ) -> TIER as a reading, "not derived"; test owed: a C2v-irrep orbital-count
  check of every 24-function basis plus a recomputed count for each kit. "Two things the angular sparsity would have
  added" paragraph: the Gaunt-zero census and "is the reason ... Papers 14, 20 ... never" UNBACKED, not load-bearing ->
  DELETED (one sentence left: the angular sparsity plays no part).

### Loop run 1, L3 (2026-11-30): OFF-RAMP 1 item, upgrades, SMALL

**OFF-RAMP 1 (to the PI): HF Pauli counts and 1-norms are not reproducible.** HF has exactly degenerate pi/delta pairs
(gaps 1e-12-1e-14 Ha); `rhf()` returns an arbitrary rotation inside each pair, which depends on the BLAS environment.
The slow guards `tests/test_paper62_hf_second_molecule.py::test_gaussian_rungs_recompute_to_the_registered_values` and
`::test_hs_predictions_follow_from_the_recomputed_rungs` FAIL in the reviewer's environment (aug-cc-pVDZ 591,658 vs
591,674 terms; lambda 1174.3 vs 1169.9; ratio 2.715 vs 2.70); energies reproduce to 5e-6. Reviewer's in-house and PySCF
routes: HF cc-pVDZ 63,527-63,535 terms, lambda 426.9-436.9 (registered 433.6) by thread count; C2v-symmetry-adapted
orbitals 37,391 terms, lambda 422.1 (aug 328,394, ratio 8.78x vs 9.31x generic). Affects: Table tab:hf, sec:hf "same
Pauli count" and "0.2% lower", the abstract and conclusion HF clauses, synthesis, INDEX, criterion row 9. Needs a PI
choice of orbital convention (symmetry-adapted vs a pinned rotation) and a re-measurement.

**Upgrade candidates -- APPLIED v6.27.10 (2026-12-01), each with its backing test built first and fire-tested: (1) `tests/test_paper62_external_pyscf.py` (8 rungs, 5/5 plants fired), sec:solver + limitations restated, scoped to eight Gaussian bases (not cc-pVTZ, TZpol, Slater); (2) `tests/test_paper62_count_symmetry.py` (3/3 plants fired), the count 'read (not derived)' replaced by the C2v selection-rule account, scoped to the four labelled Gaussian bases (Slater kits share the shell pattern, not labelled). Original note:** (1) PySCF 2.15.1 fc-CCSD(T) reproduces
the registered energies on every published Gaussian basis (water cc-pVDZ, aug, ANO-R1, pcseg-1, def2-SVP, ANO-R2[35];
HF cc-pVDZ, aug) to <= 5e-7 Ha, so sec:solver's "none builds on the host" and sec:limits' "validated against an
external reference on STO-3G water ... no external total energy in these bases exists on the host" are stale; (2) the
water count equality derives from abelian C2v symmetry plus the irrep (shell) make-up and holds in any
symmetry-adapted orbitals (random within-irrep rotation 107,382; irrep-mixing 408,662; O[3s3p]H[3s1p] 112,350), so
the L2 TIER "read (not derived)" can be upgraded to a short derivation with "irrep make-up" in place of "orbital
count".

**SMALL:** S2 1-norm comparisons are canonical-orbital conventions (a within-irrep rotation moves cc-pVDZ lambda
674.3 -> 726.0, +7.7%, larger than the "five percent" and comparable to the 12.9% over ANO-R1); S3
test_paper62_scale_ladder.py:91-92 tolerance accepts a +0.2 mHa stored-R5 drift (R5 3.1, R5H 7.0, 34 pinned by C21
only); S4 "37.7" is the 16 G row (12 G gives 37.6); S5 "about 80%" is 75% of the loss; S6 the 12->16 G convergence
test varies valence primitives only (ng_pol=8 fixed), so "fit converged at 0.07 mHa" is valence-only; S7
tests/test_water_ccsd.py:1-13 docstring stale (no CCSD/CCSD(T) bracketing test; "all-electron throughout"; wrong data
path); S8 FNO lambda tolerance +-0.5 Ha; S9 native-kit 1-norms (405.1, 510.8, 620.0, 848.8) and pcseg-1/def2-SVP
counts unasserted. L3 citations: nemec2010 "tuned for density-functional work" fixed to "general-purpose (ADF's TZP)";
the citation round-2 re-check of that sentence is owed; lesiuk2015 bibitem title (PRA vs arXiv wording) UNVERIFIABLE.

### Loop run 1, resumed after the PI delegation (2026-12-01): record SA, L3 re-check, prose follow-up
- Record SA (HF in C2v-symmetry-adapted orbitals) done; off-ramp 1 resolved. SA provenance: the cc-pVDZ count and aug
  ratio were known from the reviewer's PySCF route when SA was registered (now disclosed in the paper and record).
- L3 code re-check SMALL: the Slater DZP's symmetry-adapted count and 1-norm, and the TZpol / cc-pVTZ counts and
  1-norms, are READ (computed once by record SA; the docstring now says so); the 2.66x 1-norm ratio mixes a recomputed
  aug value with the read DZP lambda; the scramble test covers cc-pVDZ only (aug's 9 blocks are covered by the 1 vs 4
  thread rows of record SA, not by a test); the degeneracy tolerance 1e-6 sits 3.5 orders below the smallest level gap
  (3.6e-3) on cc-pVDZ. Fixed as a guard step: cc-pVDZ* count and 1-norm now asserted (fire-tested).
- Prose follow-up NIT: the abstract's 8.8x sits under the block tag [MEASURED, pre-registered] although HS6 reported
  it and SA4's band was set around a known value (the body says so).

### Loop run 1, L5 claim-search DELTA #1 (2026-12-01): 0 OWNER-LARGE; SMALL / NIT
- Owner SMALL: l.941-942 "Water has no degenerate orbitals, which is why its canonical counts matched" (a cause stated
  for a reading; "reproducible" is what follows; two reviewers flagged, graded SMALL); abstract l.59-63 "every
  twenty-four-function basis here" (no count was measured for the ladder rungs; "counted here") and the convention
  sits on the reading clause, not the finding (the water matched-accuracy ratios carry no convention); SL-3d paragraph
  l.630-632 does not say the reported clause SL3d-H MISSED on R5d and R5Hd; abstract HF clause lacks "frozen natural
  orbitals were not run there"; abstract l.44-46 "closes that gap" (the conclusion now says the two-scale kit's 130);
  Backing section l.1148-1193 stale (HF guard recomputes cc-pVDZ* too and has the scramble test; DZP target recomputed
  by test_paper62_dzp_headline; several guards and records SA / SL-3d unlisted; chronicle stops at v5.22.2); l.732
  "The lower bound needs no interpolation" (cc-pV scope only from context); tab:samesize and tab:native captions lack
  "in canonical orbitals". NITs: l.25-26 framing "how much ... the Slater design recovers"; l.583 "a wash of -0.12"
  sign.
- Surface NIT: claim_test_matrix.md l.414, l.962 (no orbital convention), l.958 "rests on: Paper 62's design rule",
  l.959 crossing without "in the cc-pV family"; INDEX "matched-accuracy margin is not general" without cc-pV; synthesis
  l.987 the same and l.978/period_ladder l.700 FNO without "semicanonical"; period_ladder l.689 "The one
  matched-accuracy comparison" (Paper 60 now has one, not against Gaussians); test_paper62_ano_matched_accuracy.py
  l.164-168 "the cheapest Gaussian basis" without "contracted" and "ceiling" for the retired 9.2x;
  docs/qa/stamps/paper_62.plan.json key still names the old sec:dzp title (stamp hygiene). Coverage gap: no matrix
  row backs the hydrogenic-loss mechanism (atom energies -74.557 / -74.420 / -74.757).
