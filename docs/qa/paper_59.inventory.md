# Paper 59 claim inventory (L0b)

Run: `/qa paper_59` loop run 3, 2026-11-23, v6.12.0 rules. Four fresh Opus claims-reviewers, one per quarter of
`papers/group2_quantum_chemistry/paper_59_elliptic_bessel_moment.tex` (lines 1-314, 315-670, 671-1028,
1029-1336, numbered as of the start of this run). Each listed every result-stating sentence with its backing and a
verdict. The PM verified every non-MATCHES row against the test, proof or record named.

**Totals as reported.** Lines 1-314: 77 rows, 13 not MATCHES. Lines 671-1028: 91 rows, 12 not MATCHES. Lines
315-670 and 1029-1336: per-row tables without a stated total; 14 and 5 rows not MATCHES respectively. The PM fixed the
verified rows where a reader would take away something the backing does not support (table below); wording-level
nits went to `docs/qa/paper_59.debt.md` as SMALL; one BUILD goes to L2 (the subordination identity); one row was
judged MATCHES after checking its record.

**Format note.** This first inventory records the non-MATCHES rows and their dispositions. The full per-sentence
tables were returned by the reviewers in-session and are not reproduced here. The next run re-inventories only the
sections whose text has changed since this file.

## Fixed in L0b (each checked against its backing before writing)

| Line | Was | Backing checked | Now |
|---|---|---|---|
| 36-39 | three centers enter as three *phases* | eq:reduced carries D1, D2 in e^{-D Delta} | one phase and the two bond lengths, not three foci |
| 48 | rational *exactly* on the diagonal | eq:curve degenerates also at c=0 | rational on the diagonal |
| 52, 357, 521 | N -> K0(D) | eq:laplace prefactor 1/sqrt(c1) | K0(D)/sqrt(c1); sqrt(c1) N -> K0(D) |
| 54-55, 375, 439, 510, 535 | roots = branch points of *the curve* eq:curve | roots +-1, +-i omega are those of Q(x), not of eq:curve's k-model | branch points of that differential / of Q |
| 61-63 | source *is not an elementary subtopology* | `test_modulus_source_is_in_module_not_period_plus_bessel`: one ansatz, one rho | lies in the module, which a period-plus-Bessel ansatz only approximates |
| 93-94 | Neumann expansion terminates | Paper 58: not at unequal exponents (same sentence's parenthetical) | clause deleted |
| 106 | LW separates | Paper 58 l.728 "at any algebraic R" | caveat copied |
| 160 | What is *new* here | l.697-701 search-negative OBSERVATION | What this paper adds |
| 188-190 | each center only a phase; three phases | as row 36 | no center is a focus |
| 247 | residual = angular and Feynman quadrature | test takes zeta-derivatives by finite differences; no attribution | clause deleted |
| 269 | K0 = the momentum-space Coulomb-Sturmian object | no backing | deleted |
| 280, 300 | genus one whenever c1 != c2; degenerate only on s=t, s=1-t | c=0 gives a conic | "and both are nonzero"; locus adds c1 c2 = 0 |
| 386 | separates only when c1 = c2 | at c1=c2 the root sqrt(c(s1+s2)) still does not factor | clause deleted; identity to L2 BUILD |
| 403-405 | regression-tested at one point each | `test_paper59_pf_dictionary_guards.py`: five points each, 1e-28 | updated |
| 415 | physical point is one Compton wavelength | a p = zeta D, = 1 only at the unit geometry | deleted |
| 421 | 1.8e-10, not regression-tested | `test_paper59_position_space_fibre`: 1e-12 at three points | updated |
| 479, 495 | closes *only* inside; *not a simpler* subtopology | one alternative ansatz | "only" deleted; not the Bessel subtopology tested |
| 553 | 14 digits | l.443 and `test_N_stokes_constants_algebraic` (1e-20) | 19 digits |
| 576 | sunrise known in *full closed form* | BMSW, as l.434: iterated integrals | closed as iterated integrals |
| 590-593 | search over Q(rho)(D), positive-control validated | tests at rho=1/5, bounded degree; control on the order-two leg only | scoped |
| 597 | excluded by the exponents alone | exponents are gauge-invariant only mod Z | as literal operators |
| 664 | shadow reading untagged | Paper 61 abstract [OBSERVATION] | tag copied |
| 694 | no chemistry reference names *an* ERI ... | l.789-791: Lesiuk-Moszynski's two-centre tetrahedron | a three-center ERI |
| 751 | momentum form = direct quadrature to 1e-14 | `test_f12_kernel_swap_and_native_geminal`: same-center 1s, 1e-10 | scoped and 1e-10 |
| 765-766 | first kind traded for third kind | double poles give second-kind parts; Coulomb 1/k^2 too | clause deleted |
| 799-800 | two test points to 1e-15 | `test_hg3_*`: Table I 1e-15, Table III printed digits | split |
| 837 | analytic ... both are the *numerical* treatments | same sentence calls Ozdogan analytic | "numerical" deleted |
| 841-847 | seven integrals to 1e-9; 6e-8 short at 18; 13 digits | `test_pairwise_general.py`: two pins at L=12 to 1e-8; one 12-Gaussian referee | scoped to the tests |
| 868 | *Only* the two hydrogen cusps | Sec. zero contact: cusp-free functions still give tails | "for 1s orbitals" |
| 998 | only finite singular point with non-integer exponent | guard scope: rational singular points only | "rational" |
| 1131 | derived (general l) | the subsection's cap: derived for l <= 2, argued beyond | cap copied |
| 1302-1305 | its operator has more than 1970 unknowns; order-41 recurrence | owner l.1003, l.1014 | owner caps copied |
| 1317 | Conclusion: radial core of (XY\|XZ) | l.814 scope | "over 1s orbitals at a common exponent" |

Surface loci of the same family fixed: `papers/synthesis/period_ladder.tex` (seven integrals),
`docs/claim_test_matrix.md` rows for §momentum and §reduction, `docs/topic_to_paper_lookup.md` (three phases);
historical lines in `docs/development_frontier_archive.md` and `docs/neumann_general_m_build_plan.md` carry the
withdrawal marker. Gate: C16 `p59-inventory-overstatements`.

## Checked, no change

- l.1274-1277 "which excludes both": record `docs/predictions/2026-11-01_integrated_class.md` erratum + addendum
  state the miss condition (a degree >= 2 factor with a non-integer exponent class, or exponents outside F_p) and
  that integer exponents are absorbed by the search's polynomial part. The inference is the standard one
  (Cluzeau-van Hoeij, cited). MATCHES.

## Run 4 delta (2026-11-23, v6.13.0 checks)

Changed sentences since run 3 (54 rows: 49 MATCHES, 3 OVERSTATES, 2 NIT), absences (16 items) and later records (1
narrowing, 5 chains clean). Fixed: the Fock Reading (Feynman-parameter family of scales, not one focal length per
density), "genus-one signature", C "at equal bond lengths" (later record 2026-10-28 landau), the abstract's
K(1-rho)/sqrt(c1), "not Fock's map itself", integrated-class hypotheses at l.128, l.315, l.824; Papers 58 and 18.
The rest logged in `docs/qa/paper_59.debt.md`.
