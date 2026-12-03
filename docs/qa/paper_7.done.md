# Paper 7 (The Dimensionless Vacuum) -- `/qa` profile

> **Inherits the shared criteria in [`docs/qa/criteria.md`](criteria.md)** (C1-C25, the verdict rule,
> surface grading, the edit bar, coverage honesty, RESEARCH-GRADE). This file supplies only the
> Paper-7 scope, deltas and watch-notes. The trunk deltas in [`trunk.done.md`](trunk.done.md) that
> touch Paper 7 (C6/C8 graph->S^3 re-pricing; C8 kappa as Observation) are restated below.

> **STATUS (2026-12-02, v6.27.17): loop run 1, L1-L3 clean; pre-L5 checkpoint.** L0a fixed the Bander-Itzykson II
> credit (continuation, normalization factor, E = 0 contraction; paraboloid, not flat space); L0b 1 OWNER-LARGE
> (Summary 'established a chain connecting the lattice') + record-vs-guard attributions fixed; L1 rounds 0, 0;
> L3 code 0 LARGE (441 passed, 27/28 plants rejected, the 28th covered two-sided elsewhere). Coverage 0/48.
> Frozen 2026-12-02 (PI-approved). ~~DRAFT (2026-12-02, PM). Not frozen; no run against it yet.~~ Paper 7 has only ever been
> reviewed inside the `trunk` target (last: FULL incremental 2026-11-03, FAIL, Paper 7 Stage-3 tier
> OWNER-LARGE, remediated; trunk not RESEARCH-GRADE). This single-paper target exists so the Avery
> reading map's opening section rests on a certified owner before the full trunk run. It does not
> replace `/qa trunk`: Papers 0, 1, 32, 38 are out of scope here.

**Scope (single-paper):**
- **Paper 7** -- `papers/group3_foundations/Paper_7_Dimensionless_Vacuum.tex` ("The Dimensionless
  Vacuum: Recovering the Schrodinger Equation on a Scale-Invariant Label Lattice"). Trunk root.
- **C9 target** = the Paper-7 footprint in `papers/synthesis/group3_foundations_synthesis.tex`.
- **C9 derived documents (contradiction check, never stamped):** the Avery reading map
  (`docs/outreach/avery_hyperspherical_map.tex`, eleven Paper 7 loci), CLAUDE.md sections 1, 1.5 and 4
  where they restate Paper 7, `docs/claims_register.md`, `papers/INDEX.md`, README, the field guide.
- **Out of scope:** Papers 0, 1, 32, 38 (canonical owners; in scope only where Paper 7 restates them,
  C7), and every other group3 paper.

**Deterministic `--gate`:** `paper_7` (added to `debug/qa/qa_scopes.py` with this draft: Paper 7 + the
group3 synthesis).

## Dimensions exercised (all, one invocation; the loop of criteria.md)

- **Code / test-backing (C1-C2)** -- `code-reviewer`, **Opus** (trunk-root code exception). Map + RUN
  the tests the paper cites: `test_fock_projection.py`, `test_fock_laplacian.py` (the 18 symbolic
  checks), `test_paper7_fock_kernel.py`, `test_paper7_graph_convergence.py`,
  `test_graph_s3_nonconvergence.py`, `test_paper7_vee_s3.py`, `test_paper7_gegenbauer_coupling.py`,
  `test_paper7_hydrogen_continuum_door.py`, `test_paper7_zero_energy_door.py`,
  `test_trunk_qa_kappa.py`, `test_trunk_qa_splitting.py`, `test_trunk_qa_c2_delta.py`,
  `test_lattice_spectrum.py`, `test_he_physical_hamiltonian.py`, `test_casimir_ci.py`,
  `test_algebraic_angular.py`, `test_paper16_nu_min.py`, `test_paper1_block_spectrum.py`,
  `test_paper11_spectral_radial.py`. Ask of each: what wrong answer would it accept? Restricted-evaluation
  mandate applies to every exactly-zero / exactly-invariant result (e.g. the kernel's l, m independence,
  the 18 checks' "limiting-case" members).
- **Claims / prose (C3, C5, C6, C8)** -- `claims-reviewer`, enumeration-forced: every bracketed tier
  tag, every item of "What is New vs. What is Known", every subsection opener, Summary of Results
  (the three Stages), Implications for the Discrete Model, Limitations, Concluding Remarks, Extension
  to Molecules, both appendices.
- **Citations (C4, C23)** -- `citation-reviewer` (24 bibitems, under the ~50 Opus threshold, but Opus
  under the trunk-root rule): Fock 1935, Bander-Itzykson (two keys), Funk-Hecke, Pauli 1926, Bargmann
  1936, Stobbe, Sommerfeld, the Parseval / momentum-space Coulomb-integral prior art, Avery (S^{3N-1}
  hyperspherical harmonics), internal Papers 0, 1, 11, 13, 16, 18, 34, 38.
- **Synthesis (C9)** -- `claims-reviewer` on the footprint above.
- **Deterministic** -- step-1 scripts, `--gate paper_7`. State the counts each examined.
- **Completeness-critic** x1 (FULL runs only).

## Branch-defining criterion (trunk root): the graph->S^3 re-pricing holds everywhere

The positive result is Fock's continuum projection (prior art) plus the exact label set with the
diagonal SO(4) Casimir n^2 - 1. The edge Laplacian D - A does **not** converge to Delta_{S^3}
(n_max disconnected l-blocks, n_max zero modes). **LARGE:** any live locus in scope asserting that
the graph Laplacian converges to, reproduces or equals Delta_{S^3} or the Rydberg ladder; an integer
or rational graph spectrum; or that `test_paper7_graph_convergence.py` backs such a convergence (it
measures lambda_max -> 2 d_max only). C16 backstops: `graph-laplacian-converges-to-s3`,
`graph-eigenvalues-integer-or-rational`.

## Paper-7-specific watch-notes (the risk surface -- ranked)

- **W1 -- title and summary surfaces vs the WALL [HIGHEST RISK].** The title says "Recovering the
  Schrodinger Equation on a Scale-Invariant Label Lattice". The recovery is carried by Fock's
  continuum projection on the label set, not by the lattice's edges. Every summary surface (title,
  abstract, Introduction, New Contributions, Summary of Results' three Stages, Concluding Remarks)
  must say which object does the work; any sentence reading as "the lattice/graph recovers the
  Schrodinger equation" is LARGE at a summary surface.
- **W2 -- what the 18 symbolic checks cover.** They audit the conformal chain from the continuum
  operator onward; ten are limiting-case, definitional or non-discriminating; the non-definitional
  step (kernel eigenvalue 2 pi^2/n, fixing p0 = Z/n) is tested in exact arithmetic for n <= 4, general
  n is Fock's. They do not touch the graph. Any restatement that the 18 checks prove the lattice's
  equivalence to S^3, or prove general n, is LARGE.
- **W3 -- the kernel is not the Green's function of Delta_{S^3}.** It is the restriction to S^3 of the
  R^4 Laplacian's Green's function, acting as 2 pi^2 (1 - Delta_{S^3})^{-1/2}. (Prior FULL-run defect.)
- **W4 -- Stage-3 tier (prior OWNER-LARGE, 2026-11-03).** Stage 2 and the bound chain of Stage 3 are
  SYMBOLIC; the continuum factor is checked numerically to 20 digits (MEASURED). Every restatement
  of the three Stages carries that split.
- **W5 -- prior-art credit.** Fock 1935 (projection, kernel, general-n eigenvalue); Pauli 1926 and
  Bargmann 1936 (SO(4)); Bander-Itzykson (the sphere / flat / hyperboloid trio and the continuum
  continuation -- the novelty withdrawn 2026-10-02 must stay withdrawn); Funk-Hecke; the Parseval /
  momentum-space form of F^0 as a single integral is [PRIOR ART], not an S^3-specific result (prior
  FULL-run defect at three summary loci); Stobbe and Sommerfeld for the continuum factor; Avery for
  the S^{3N-1} hierarchy. "New" items must survive these.
- **W6 -- lambda_max and kappa.** lambda_max -> 2 d_max = 8 at rate C_sat/n_max^2 is an [INTERNAL
  THEOREM] owned by Paper 0 section VI, and is a grid band edge carrying no S^3 information.
  kappa = -1/16 and Delta = (2/5)/Omega^4(0) are [OBSERVATION]s (coincidence, no bridge); never
  "derived", "universal topological constant", or mapping the spectrum.
- **W7 -- helium numbers.** -11/4 = -2.75 Ha (Z = 2, first-order), k* = 27/16, E* = -729/256 are
  SYMBOLIC; the n_max = 7 error is MEASURED; the retired -11/8 must not resurface. Any He comparison
  names the exact reference and says whether the figure is above or below it (the prior "do not
  bracket" defect: a non-variational extrapolation sits below exact).
- **W8 -- mirror direction (Paper 38 / Paper 0 rates).** Paper 7 points at Paper 38's operator-system
  rate. It must match Paper 38's current tiers: d_GH <= gamma_n with the Fejer moment (4/pi) log n / n
  (a kernel constant, not the rate); tapered d <= pi^2/(n+1) [INTERNAL THEOREM]; Dirac-seminorm and
  gauge-sector metric convergence OPEN. Neither "no rate proven" (too weak) nor a rate for the graph
  (wrong object). The front unit is CLAIM-MOVED on `p38-taper-rate-measured` (stamps record).
- **W9 -- the continuum and zero-energy doors (sec:continuum).** Tiers as tagged: the continuation and
  eq:continuum_factor [SYMBOLIC PROOF + MEASURED]; four-transition universality at 4e-30 [MEASURED];
  Stobbe and Sommerfeld [PRIOR ART]; the Bose-Einstein form recorded, not read; zero energy "nearly a
  corollary". The "n <= 1000" and "k >= ..." ranges must match what the tests check.
- **W10 -- N-electron section.** S^{3N-1} / SO(3N) and He on S^5 are [PRIOR ART]; what generalizes is
  the label-set and channel structure, not a graph limit. No accuracy claim beyond what Paper 13 owns.
- **W11 -- s/p node-amplitude proxy.** Closed-form value on n_max [INTERNAL THEOREM]; the 2s/2p proxy
  coincidence in the limit is a path-graph coincidence, not the continuum SO(4) degeneracy.

## C8 headlines (enumerated, with the paper's own tiers -- the frozen goalposts)

1. **Fock equivalence [PRIOR ART].** Stereographic projection makes the bound hydrogen problem a
   function of Delta_{S^3}: H = -(Z^2/2)(1 - Delta_{S^3})^{-1}, E_n = -Z^2/(2(C+1)), C = n^2 - 1; kernel
   eigenvalue 2 pi^2/n on degree-(n-1) harmonics.
2. **Graph non-convergence [WALL].** D - A preserves l; n_max disconnected l-blocks; kernel
   n_max-dimensional at every cutoff (`test_graph_s3_nonconvergence.py`).
3. **Label exactness.** Node set (n, l, m), n^2 per shell = Gel'fand-Tsetlin labels of the Peter-Weyl
   truncation; -Delta_{S^3} = L^2 + A^2 diagonal, eigenvalue n^2 - 1 (standard representation theory).
4. **lambda_max saturation [INTERNAL THEOREM, owner Paper 0].** lambda_max -> 8 at (C_sat + o(1))/n_max^2;
   band edge, no S^3 information.
5. **Integer spectrum of Delta_{S^3} [PRIOR ART; SYMBOLIC PROOF].** -(n^2 - 1), verified for n = 1, 2, 3
   by the conformal Laplacian formula.
6. **Energy shell [SYMBOLIC PROOF].** E_n = -Z^2/(2n^2) enters only through p0^2 = -2E; p0 cancels in
   the unit-sphere metric.
7. **18 symbolic checks [SYMBOLIC PROOF], scoped as in W2.**
8. **Continuum door [SYMBOLIC PROOF + MEASURED]** and **zero-energy door [SYMBOLIC PROOF + MEASURED]**
   (sec:continuum), tiers as in W9.
9. **Two-electron repulsion on S^3 [PRIOR ART; SYMBOLIC PROOF].** F^0(1s,1s) = 5Z/8, plus 1s-2s and
   2s-2s reproduced exactly; the single-integral form is Parseval's; node property vs edge property
   structural reading.
10. **N-electron hierarchy [PRIOR ART]** (W10).
11. **kappa = -1/16 and Delta = (2/5)/Omega^4(0) [OBSERVATION]** (W6).
12. **s/p proxy closed form [INTERNAL THEOREM]** (W11).
13. **Helium closed forms [SYMBOLIC PROOF]** -11/4, 27/16, -729/256; n_max = 7 error [MEASURED] (W7).

## Change log
- 2026-12-02 -- **drafted** (PM) from `trunk.done.md` (Paper 7 deltas and the FULL #9-#12 and
  2026-11-03 defect history) and a read of the paper's tier tags and cited tests. Not frozen.
- 2026-12-02 -- **frozen** by the PI ("Ok, go for it"), unchanged from the draft.
- 2026-12-02 -- **loop run 1, L0-L3 (v6.27.17), pre-L5 checkpoint.** L0 gates 14/14 PASS on scope paper_7. L0a (fresh Opus
  citation-reviewer, PM-verified against the B-I II PDF pp. 353, 356-357): item 5 and the abstract presented the
  continuation n -> iN, the normalization factor and the E = 0 contraction to E(3) as new; they are Bander-Itzykson II
  (Eq. 38, App. A5, p. 356), and their E = 0 shape is a paraboloid, not flat space -- credit added at every surface (abstract,
  item 5, sec:continuum, Summary, Paper 57 J13, claim matrix); C16 p7-zero-energy-flat-space. L0b (two Opus readers):
  1 OWNER-LARGE (Summary "established a mathematical chain connecting the discrete GeoVac lattice" -> "audited ... a chain
  connecting the label set"); record-vs-guard attributions (4e-30, 1e-33, n <= 1000) now cite the pre-registered records
  and state what the guards check; factor "vanishes" -> "departure from 1 vanishes"; Paper 38 restatement copied from
  the owner (pi^2/(n+1), matrix factor, gauge-sector metric and Dirac seminorm OPEN); k* = 27/16 derivation added.
  L1 round 1 (whole paper): 0 OWNER-LARGE, 14 SMALL, 3 UNBACKED (two mechanism readings DELETED, N-electron opener
  credited to Avery); consequence reader: item 5 double-tagged (restructured), synthesis "equivalence, established in
  Paper 7" (-> "due to Fock and audited in Paper 7"; C16 p7-equivalence-established-by-paper7). Round 2 (scoped): 0
  OWNER-LARGE; SMALLs in opened units fixed (abstract paraboloid antecedent, [MEASURED] threshold, single-channel
  phase scope, rR, Phi_2s poles). Diff checks + capped re-checks 25/25 MATCHES. L3 code (Opus): 0 LARGE; 5 SMALL to debt
  (items 14/16 same identity; one-sided 591-cutoff guard; He float guards; stale H2+ parenthetical, an upgrade).
  Coverage 0/48.
