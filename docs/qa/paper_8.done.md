# Paper 8 (Bond Sphere / Sturmian) -- `/qa` profile

> **Inherits the shared criteria in [`docs/qa/criteria.md`](criteria.md)** (C1-C25, the verdict rule,
> surface grading, the edit bar, coverage honesty, RESEARCH-GRADE). This file supplies only the
> Paper-8 scope, deltas and watch-notes. The group2 branch-defining criterion is inherited from
> [`group2.done.md`](group2.done.md) and restated below for this paper.

> **RETIRED 2026-12-02 (v6.27.12, PI-approved): Paper 8 archived and merged into Paper 60; this target is closed.**
> The off-ramp-1 item (Eq. sw_exact / thm:failure) is moot: neither is carried. Surviving claims are certified with
> Paper 60 (`docs/qa/paper_60.done.md`).
>
> *(superseded)* **STATUS (2026-12-01, v6.27.11): loop run 1 = OFF-RAMP 1 after L1 round 1, no verdict.** Eq. sw_exact's prefactor
> -Z_B/p0 has the dimension of a length, and thm:failure's LiH number rests on it; held for the PI (see the change
> log and `docs/qa/paper_8.debt.md`). L0a + L0b + round-1 owner fixes applied and diff-checked. Coverage 0/46.
>
> *(superseded)* **STATUS: DRAFT (2026-11-28, PM). Not frozen; no run against it yet.** ~~Not frozen~~ (frozen
> 2026-11-28, see the change log; re-frozen wording 2026-12-01, PM under the PI's standing rule). Paper 8 was last certified
> inside the 2026-06-28 group2 cert (now stale: banner on `group2.done.md`), last reviewed in the
> 2026-11-04 `/qa group2` FULL incremental, and changed since by v6.20.0 (He table) and v6.21.1
> (LiH beta table).

**Scope (single-paper):**
- **Paper 8** -- `papers/group2_quantum_chemistry/Paper_8_Bond_Sphere_Sturmian.tex` ("Bond Sphere:
  Diatomic Molecules as S^3 and their Natural Sturmian Basis"; merged former Papers 8 + 9).
  GUARDRAIL paper (CLAUDE.md §3.5).
- **C9 target** = the Paper-8 footprint in `papers/synthesis/group2_quantum_chemistry_synthesis.tex`
  (the structural-theorem paragraphs ~L78, ~L233-290 incl. "Scope correction (Paper 8
  rem:overlap_imposed)", ~L1049). Only those regions; the rest of the synthesis is not in scope.
- **C9 derived documents (contradiction check, never stamped):** Paper 60 (rests on Paper 8's prolate
  beta weights and cites the structural theorem's scope), `paper_fci_atoms.tex` (restates the LiH
  beta table and p0, aligned in v6.21.1), `paper_fci_molecules.tex` (the companion LCAO negative),
  CLAUDE.md §3.5 guardrail row, `docs/failed_approaches_ledger.md` Sturmian CI rows,
  `docs/claims_register.md`, `papers/INDEX.md`, README.
- **Out of scope:** the other group2 papers; trunk papers 0/1/7/14 canonical, in scope only where
  Paper 8 restates them (C7).

**Deterministic `--gate`:** `paper_8` -- **does not exist yet.** `debug/qa/qa_scopes.py` has no
`paper_8` entry; Paper 8 is reachable only through `group2`, which would run the gates over 10 other
papers and grade findings outside this target. Needed before the run (PM, not done here):
`"paper_8": {"papers": [8], "extra": ["synthesis/group2_quantum_chemistry_synthesis.tex"]}` in
`SCOPES`, plus `"paper 8"/"paper8"/"p8"` in `ALIASES`. Paper 8 stays in `group2` (like 58), so no
`GROUP_SCOPE_EXEMPT` entry is required; run the `qa_scopes.py` selftest after adding it.

## Dimensions exercised (all, one invocation; the loop of criteria.md)

- **Code / test-backing (C1-C2)** -- `code-reviewer` on Paper 8. Map + RUN:
  `test_paper8_sturmian_structural.py`, `test_molecular_sturmian.py`, `test_paper8_overlap_cross_n.py`,
  `test_paper8_sw_model_vs_genuine.py`, `test_paper8_lih_beta.py`, `test_paper8_sturmian_he_table.py`,
  `test_paper8_sigma_bond_selection.py`, `test_paper8_so4_algebra.py` (matrix: BACKED-WEAK,
  tautological). Ask of each: what wrong answer would it accept? Known: the structural test imposes
  `S_AB = f D^(n)` by construction (it proves the model, not the basis -- correct only if the prose says so).
- **Claims / prose (C3, C5, C6, C8)** -- `claims-reviewer`, enumeration-forced (every theorem /
  corollary / remark environment, every table row, every summary surface: abstract, "New
  Contributions", section openers, Negative conclusion, Conclusion).
- **Citations (C4, C23)** -- `citation-reviewer`: Shibuya-Wulfman 1965, Aquilanti 1986/1996/2003,
  Avery 2000 book (cited under two keys), Avery & Avery 2004, Avery 2004 IJQC, Red-Weatherford 2004,
  Herbst-Avery-Dreuw 2019, De Fazio 2003, Aquilanti-Capecchi 2000, Bander-Itzykson, Shull-Lowdin,
  Rotenberg, Bader, Fock; internal Papers 0/1/7/11/14/60/FCI.
- **Synthesis (C9)** -- `claims-reviewer` on the footprint above.
- **Deterministic** -- step-1 scripts, `--gate paper_8` (once added). C21 annotations present:
  `he_n2_pauli`, `he_n3_pauli`, `he_n2_lambda`, `he_n3_lambda`, `p8_sturmian_lambda_n2/n3/n3_kopt`,
  `p8_sturmian_inflation_n2/n3/n3_kopt`. State the counts examined (a gate that examines nothing prints PASS).
- **Completeness-critic** x1.

## Branch-defining criterion (inherited from `group2.done.md`): benchmarking + guardrail-negative honesty

(1) **Benchmarking rule** -- He energies name the exact reference (-2.9037 Ha) and the standard-FCI
comparator; the 1-norm comparison names its convention. (2) **Guardrail negatives stay negative** --
the Sturmian Structural Theorem is a negative *about the single-n, shared-p0 D-matrix model* (overlap
and cross-nuclear potential imposed as D-matrix elements, same-centre blocks constant); the genuine
cross-n Coulomb-Sturmian basis escapes it, and its binding is Paper 60's result. Grading the scope
statement as a weakening is wrong -- it is the theorem. The LCAO/FCI-M negative is cited as a negative.
(3) **Ceilings honest** -- the multi-electron Sturmian direction does not bypass the natural-geometry
ceilings. (4) **Positioning** -- research instrument; zero-parameter stated as exactly that.

## Paper-8-specific watch-notes (the risk surface -- ranked)

- **W1 -- structural theorem scope [HIGHEST RISK, guardrail].** Every statement of thm:structural,
  thm:failure, cor:dual_p0 and the "15 diagnostic versions" record must be scoped to the single-n
  D-matrix model with shared p0. Unscoped forms ("atom-centered Sturmian bases fail for heteronuclear
  molecules", "the Sturmian approach fails for heteronuclear molecules", "no shared p0 exists that
  represents both length scales", "the theorem extends to multi-electron systems") are LARGE at a
  summary surface. Mirror direction too: no sentence may say the genuine cross-n basis is shown to bind
  a *heteronuclear* molecule or to supply beta_k(R) in practice -- Paper 60's validated binding is H2;
  cor:binding's "supplied algebraically" is a structural statement, not a demonstrated heteronuclear result.
- **W2 -- He table (v6.20.0) and every restatement of the old energies.** tab:sturmian_he values:
  standard 1.61 / 1.51 %, Coulomb Sturmian 0.97 / 0.16 %, generalized 0.71 / 0.46 % (n_max = 2 / 3);
  Delta E -18.6 / -26.2 / -39.4 / -30.4 mHa; crossover 8.9 mHa; beta spread 0.85-2.55; "advantage 0.64 ->
  1.35 pp". Retired: 3.30/2.98, 3.17/2.06, 2.72/2.47, 26.8 mHa, 0.84-2.52. Grep the paper, the group2
  synthesis, FCI-A, Paper 14, the ledger category row (append-only: the RE-INTERPRETATION row is the
  correction), README/INDEX/claims register. Check the guard's provenance: protocol lives in
  `debug/paper8_sturmian_he_table.py` ("no original driver survives") -- C22 standing.
- **W3 -- 1-norm inflation and its protocol.** Paper's figures 2.3x / 3.2x (25.3 / 235 vs 10.8 / 72.6 Ha)
  are k = 1.812, identity EXCLUDED on both sides; 3.7x at energy-optimal k (n_max = 3). The BU-2
  protocol (k = 1.812 / 2.180, identity INCLUDED) gives 2.75x / 4.35x -- the §3 category row's
  "2.8-4.5x" is that protocol, not a conflict, but any locus quoting 2.8-4.5x next to the paper's
  convention is a defect. Pauli counts (280 / 14,047) are identity-INCLUDED in the same paragraph:
  verify each number carries its own convention. The 1-norms are at k = 1.812 while the table's
  Coulomb-Sturmian energies are at the variational k: say which k each figure is at.
- **W4 -- guardrail negatives stay negative.** No sentence re-asserts the bond-sphere D-matrix
  Hamiltonian, the dual-p0 extension, or Lowdin-orthogonalized Sturmian encoding as a working method;
  "the heteronuclear problem remains open" must not read as a promise that the single-n route can close.
- **W5 -- Paper 60 relationship.** Paper 8 credits Paper 60 for (i) the validated two-centre
  Coulomb-Sturmian H2 CI that binds and (ii) the metric-free isoenergetic posing "for atoms". Both must
  match Paper 60's current tiers and scope (molecular side = conditioning frontier, not metric-free);
  Paper 60's LiH section rests on Paper 8's prolate beta weights -- the v6.21.1 values must agree in both.
  Bibitem title must match Paper 60's current title (C11).
- **W6 -- prior-art credit.** Shibuya-Wulfman: the two-pole S^3 picture and the cross-n SW matrix are
  theirs (and Avery 2004 IJQC / Red-Weatherford supply the closed forms); Aquilanti-Cavalli: D-matrices
  and the R <-> pole-separation relation on S^3 (the gamma(R) map's novelty claim must survive this);
  Avery: generalized Sturmians, the isoenergetic secular equation, configuration-dependent beta.
  Herbst-Avery-Dreuw 2019 is atoms-only HF, cited for the cross-n overlap structure, NOT for molecular
  binding. "Neither group previously combined these bases with qubit encoding" is a C23 novelty claim to check.
- **W7 -- tier labels.** The paper carries no bracketed tier tags except [UNVERIFIED]; its tiers are
  its theorem environments. thm:lih_beta is a grid-converged *measurement* labelled Theorem (debt
  item); thm:failure has a "proof sketch" whose closing paragraph says the 15-version arc "exhaustively
  verifies this theorem"; the [UNVERIFIED] kinetic-membrane and Bader claims must stay [UNVERIFIED] at
  every surface (abstract, contributions, conclusion).
- **W8 -- graph-Laplacian / continuum precision (C6).** Casimir n^2 - 1 on the labels, not the graph
  Laplacian; the kinetic membrane uses the non-SO(4)-covariant graph Laplacian; the "18 symbolic
  proofs" / -1/16 restatements match Paper 7 / Paper 0 tiers (kappa is an Observation).

## C8 headlines (enumerated, with the paper's own tiers -- the frozen goalposts)

1. **Sturmian structural theorem [Theorem, thm:structural; NEGATIVE, guardrail].** Shared p0,
   single-n D-matrix model: H_ij = -(p0^2/2) S_ij + (1-beta_j) V_ij; whole R-dependence one orthogonal
   SO(4) congruence; eigenvalues R-independent; total energy pure 1/R, no minimum. Backing imposes the model.
2. **Scope remark [Remark, rem:overlap_imposed].** Genuine cross-n overlap breaks the congruence:
   <1s^A|2s^B> = -0.47, <1s^A|2p0^B> = -0.52, <1s^A|1s^B> = +0.35 at R = 3.015; not a no-go for Sturmian
   molecular binding. Genuine <1s|1/r_B|1s> = 0.896 / 0.610 / 0.328 / 0.125 at R = 0.5 / 1.4 / 3.015 / 8.
3. **Binding requires R-dependent coupling [Corollary, cor:binding].** In the model, needs beta_k(R);
   in the genuine basis supplied algebraically by SW (functions of s = p0 R).
4. **Dual-p0 failure [Corollary, cor:dual_p0].** v0.9.34; 1sigma' at H_1 = -2.6 Ha; p0 -> ~2.0.
5. **Atom-centered Sturmian failure [Theorem, thm:failure, proof sketch; model-scoped].** LiH
   eps_tot = +0.90 Ha at p0 = 3.168; threshold beta > p0/(2 Z_B).
6. **Sturmian diagonal [Theorem, thm:uniform].** eps_k = p0^2/2 - p0^2/beta_k, independent of (l,m), gamma.
7. **LiH molecular beta_k [labelled Theorem, thm:lih_beta; MEASURED in substance].** 1.020 / 1.941 /
   1.972 (3sigma 1.990; n = 3 > 2.3); H2+ check -1.1026 Ha vs -1.10263 (v6.21.1).
8. **sigma-bond selection rules [Theorem, thm:selection].** D^2_{10,10} = 1, D^2_{00,10} = 0 for all gamma;
   10,000-point grid < 1e-14.
9. **He Sturmian CI [MEASURED, tab:sturmian_he]** -- values in W2; ranking + n_max = 3 crossover.
10. **Gaunt sparsity basis-independent [MEASURED]** -- ERI nonzeros 107 (n_max = 2) / 3800 (n_max = 3),
    identical in both bases. Verify against the exact global-M_L rule (not a retired pair-diagonal count).
11. **Lowdin 1-norm inflation [MEASURED]** -- values and conventions in W3; equal Pauli counts.
12. **Bond-sphere geometry (gamma(R), egg, Runge-Lenz alignment) [argument]** -- representation-theory
    consequences; Runge-Lenz alignment is a physical argument, not a theorem.
13. **Kinetic membrane / Bader analog [UNVERIFIED]** -- no backing test; LiH shift opposite to Bader's.

## Seeding plan (opt-in; worktree only)

If `seeded`: K ~ 6 plants, >= 1 per dimension -- an unscoped structural-theorem summary (W1), a
retired He energy (W2), an identity-convention swap on a 1-norm (W3), a heteronuclear-binding claim
credited to Paper 60 (W5), a Herbst-Avery-Dreuw "molecular" splice (W6, citation), a synthesis drift
dropping the scope correction (C9); one code plant (loosen `test_paper8_lih_beta` to accept 1.033).
M ~ 5 controls from the headlines above. Answer key -> `debug/qa/paper_8_seed_key.json`.

## Pre-run observations (PM, 2026-11-28 -- candidate defects, NOT fixed, for the run to grade)

- Contribution 6 (L202-204) "Proof that atom-centered Sturmian bases fail for heteronuclear molecules"
  is unscoped; the theorem body is scoped to the single-n model (W1).
- L892-897: "independent of the number of electrons ... any heteronuclear diatomic" and "exhaustively
  verifies this theorem" -- unscoped / proof-by-record (W1, W7).
- L1123-1129 and Conclusion L1422-1426: "the Sturmian approach fails for heteronuclear molecules" and
  "all failed ... by the predicted mechanism" (the versions predate the theorem) (W1).
- L1298 Negative conclusion (a): "the single-electron structural theorem extends qualitatively to
  multi-electron systems" -- the He finding is an analogy, not an extension of a model-scoped theorem (W1).
- L1119-1121: "the hydrogenic basis, where the block-diagonality constraint forbids cross-n coupling"
  contradicts L375-392 and L660-667 (block-diagonality is a property of the D-matrix model).
- L1065: "Sec.~\ref{sec:heteronuclear} above" for the translation argument -- that text is in
  sec:bond_sphere.
- Corollary L887: threshold p0/(2 Z_B) = 1.581, but p0 = 3.168 gives 1.584 (1.581 is p0 = sqrt 10, the
  value FCI-A carried before v6.21.1).
- Bibliography: `Avery2006` and `avery_book` are the same 2000 Kluwer book under two keys (one keyed
  2006); `Aquilanti1990` is a 1996 paper; `Boys1970` is an orphan bibitem (BSSE mentioned at L90 uncited).
- L1450: H2+ R_eq = 2.001 bohr (0.21 %) -- check against Paper 11's current registry values
  (`p11_h2plus_req_bohr`; group2 notes exact 1.99719).
- L1259 credits the Gaunt angular sparsity structure to Paper 7; the theorem is Paper 22's.
- Debt carried from `group2.debt.md`: s-p mixing (L418/L466) vs thm:selection's "no s-p mixing";
  two beta conventions; thm:lih_beta labelled Theorem; in-text history notes; Avery2004IJQC pages.
- Ledger §3 category row still reads 2.8-4.5x (append-only; its convention is BU-2 -- W3).

## Change log
- 2026-11-28 -- **DRAFTED** by PM for PI freeze. Single-paper target; inherits criteria.md + the group2
  benchmarking/guardrail criterion. Needs a `paper_8` gate scope in `qa_scopes.py` before the run.
- 2026-11-28 -- **FROZEN (PI: "the Paper 8 criteria draft looks good").** `paper_8` scope added to
  `debug/qa/qa_scopes.py` (Paper 8 + the group2 synthesis; aliases paper 8 / paper8 / p8). Not yet run.
- 2026-12-01 -- **loop run 1 (v6.27.11, PI-invoked) = OFF-RAMP 1 after L1 round 1, no verdict.** L0 gates 14/14
  PASS (C16 scope paper_8, 460/548 entries). Plan frozen, coverage 0/46. L0a (Opus, web): no fabricated works;
  Herbst-Avery-Dreuw "cross-n overlap structure" misattributed (atoms-only, no two-centre overlap; deleted),
  Aquilanti 1986 credited for D-matrices/R<->pole it does not contain, "same mathematical structure" split into two
  programmes, Shibuya-Wulfman "two poles", De Fazio "on S^3", Capecchi subtitle, duplicate Avery book key, orphan
  Boys, Runge-Lenz and prolate-Sturmian credit added. L0b (161 sentences: 85 M / 25 O / 23 C / 17 U / 11 P):
  thm:failure quantifier (counterexample Z_A=2, Z_B=1, p0=2), corollary threshold 1.581 (mixed beta conventions,
  contradicted by test_molecular_sturmian), "exhaustively verifies"/"verified across 15 versions by the predicted
  mechanism" (deleted), cor:dual_p0 universal -> v0.9.34 LiH record, thm:uniform proof used the one-centre virial on
  a two-centre potential (PM re-derived <V> = -p0^2/(beta + R beta'); scoped to one-centre Coulomb Sturmians),
  thm:structural "orthonormal Sturmians, S = 1" -> held constant in the model, multi-electron "extends" -> analog,
  s-p cluster scoped to 2s-2p0, prolate equations restated with the bound-state signs the code uses. BUILD: H2+
  energy (independent Coulomb-Sturmian route), ERI counts 107/3800 in three builders, beta spread 0.85-2.55; all
  fire-tested. C16 gate-first: 8 p8-* entries, discrimination-tested two ways; restatements fixed in the group2
  synthesis and Paper 11. Round 1 (three lenses, whole paper): 10 OWNER-LARGE verified (abstract provenance,
  Runge-Lenz tier, gamma = 0 "edges vanish", diagonal interpretation paragraphs, matched-qubit cost verdict,
  unbacked ceilings sentence, "convergent discovery confirms canonical", conclusion "correct solution", thm:failure
  diagonal-vs-binding, Eq. sw_exact units), all fixed except the last two (held). Diff check + consequence reader:
  1 OVERSTATES + 4 BREAKS-NEIGHBOUR + 14 consequence candidates, fixed; capped re-check 0 (1 NIT fixed). Off-ramp 1:
  Eq. sw_exact / thm:failure is mathematics; recommendation to the PI in CHANGELOG v6.27.11.
- 2026-12-02 -- **RETIRED (v6.27.12, PI-approved).** Archived to `papers/archive/`; guardrail theorem (scoped), He
  Sturmian CI table + 1-norm inflation, LiH weights + H2+ check carried to Paper 60; citers repointed.
