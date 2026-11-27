# Record MH, robustness: does the sublinear 1-norm survive a second bond length and a larger basis?

**Registered:** 2026-11-26, after scoring record MH (`2026-11-26_avery_molecular_h2.md`) and before any computation
below (PI-approved: "Approved").
**Prompted by:** MH1's falsifier outcome held: on H2 at R = 1.4 with six sigma functions per centre, ||T||_1 of
Avery's molecular generalized-Sturmian secular matrix grew as K^0.855 over K = 2..31, top local slope 0.77. One
geometry and one basis cannot tell a property of the method from a property of the setup.
**Extends:** record MH. Same model, same drivers (`debug/mh_avery_h2/avery_h2_mh_fast.py`, settings MH_R, MH_NB),
same grid ERIs and controls.
**Commit status:** this file is committed alone, before the computation that scores it.

## The question

Is the sublinear growth of ||T||_1 in K a property of Avery's molecular form, or of R = 1.4 with N_b = 3?

## What I know before computing (disclosed)

- Record MH's full table and controls (fit 0.855 over K = 2..31; 0.841 over K = 6..31; local slopes 0.875 to
  0.770; T^0 off-diagonal ratio 0.007 to 0.18; energy 20.5 mHa above exact at K = 31).
- The atomic exponent is 0.82 (Paper 60 eq:sublinear), at fixed l_max, with a local slope that falls with K.
- At R = 2.0 the H2 ground state has more left-right correlation, so the sigma_u^2 configuration weighs more; at
  N_b = 4 (ten functions per centre) the orbitals are better represented, so the T^0 off-diagonal part may shrink.
  Neither has been computed.

## Model

As record MH, at two setups, each over configurations from m = 2..10 sigma orbitals:
- **Setup A:** R = 2.0 bohr, N_b = 3 (six per centre). Near-exact electronic energy -1.638133 hartree
  (Kolos-Wolniewicz total -1.138133 minus 1/R), for orientation only.
- **Setup B:** R = 1.4 bohr, N_b = 4 (ten per centre).
Measured per setup: ||T||_1 against K, the fitted exponent over the full range and over K >= 6, the local slopes,
the T^0 off-diagonal ratio, the energy.

## Predictions

- **RB1.** At setup A the fitted exponent over the full range is below 1.0 and the top local slope is below 1.0.
  *Falsifier:* either at or above 1.0.
- **RB2.** At setup B the fitted exponent over the full range is below 1.0 and the top local slope is below 1.0.
  *Falsifier:* either at or above 1.0.
- **RB3.** The two exponents (A, B) each lie within 0.15 of MH's 0.855. *Falsifier:* either differs by more than
  0.15 (sublinear, but setup-dependent in size).
- **RB4.** At setup B the T^0 off-diagonal ratio at the largest K is below MH's 0.18 (a larger basis makes the
  truncated molecular Sturmians closer to potential-weighted orthogonal). *Falsifier:* 0.18 or above.

## Novelty status

- RB1-RB3: **NOT FOUND** (as MH1; the search was repeated at MH's scoring, 2026-11-26; repeat once more here at
  scoring).
- RB4: **NOT FOUND** for the truncated-basis size (Avery's diagonal form is for exact molecular Sturmians).

## Controls

- Inherited from MH and already measured: C1 (grid ERIs vs closed forms, 1e-11), C2 (the book's H2+ table), the
  exact-ERI mixed-scale cross-check (1.6e-10), the finer-grid route (1e-10).
- Run with the computation: the energy at each setup must lie above the near-exact value at every K (a check
  that the setup is solved, not a prediction).

## Disposition

Scored 2026-11-26 (computation after commit c7c81209). Raw rows: debug/data/mh_rb_A_R2.jsonl,
debug/data/mh_rb_B_NB4.jsonl; logs debug/mh_avery_h2/rb_A.log, rb_B.log.

| setup | K range | fit (full) | fit (K >= 6) | local slopes | T0 off/diag at top | E - exact at top |
|:--|:--|:-:|:-:|:--|:-:|:-:|
| MH: R = 1.4, N_b = 3 | 2..31 | 0.855 | 0.841 | 0.875 .. 0.770 | 0.176 | 20.5 mHa |
| A: R = 2.0, N_b = 3 | 2..30 | 0.845 | 0.839 | 0.846, 0.845, 0.886, 0.844, 0.781, 0.924, 0.830, 0.774 | 0.084 | 19.1 mHa |
| B: R = 1.4, N_b = 4 | 2..31 | 0.845 | 0.832 | 0.877, 0.837, 0.904, 0.807, 0.803, 0.830, 0.781, 0.918 | 0.074 | 19.0 mHa |

- **RB1: HELD (FINDING).** Setup A: fit 0.845, top local slope 0.774, both below 1.
- **RB2: HELD (FINDING).** Setup B: fit 0.845, top local slope 0.918, both below 1. The top slope is the highest
  of the three runs, so the trend beyond K = 31 is not settled; the claim is a fit over K = 2..31.
- **RB3: HELD (FINDING).** Both exponents (0.845, 0.845) lie within 0.15 of MH's 0.855 (within 0.01).
- **RB4: HELD (FINDING).** Setup B's T0 off-diagonal ratio at the top, 0.074, is below MH's 0.176 (it is
  2e-4 at K = 4 to 6 and 0.022 to 0.024 at K = 13 to 25, against 0.007 to 0.12 at N_b = 3).
- **Energy check:** above the near-exact value at every K in both setups.
- **Novelty search:** repeated at MH's scoring the same day (two web searches): nothing found.

## Addendum after scoring: the faithful equation (review finding, 2026-11-26)

Not a prediction; a diagnostic added after scoring, when a fresh review pointed out that Avery's eq. 12.48 reduces
to the identity form [T - p 1]B = 0 only through potential-weighted orthonormality (12.42), which in a truncated
basis holds on the diagonal only. The faithful equation is T B = p N B with N_nu'nu = beta_nu <Phi_nu'|V0|Phi_nu>
/ (2E), unit diagonal (N = T0 diag(beta) / p from the builder). Driver debug/mh_avery_h2/faithful_metric.py; rows
debug/mh_avery_h2/faithful2_*.log and tests/data/paper60_mh_ladder.json ("faithful").

| setup | fit ||T||_1 | fit ||N^-1 T||_1 | top local (faithful) | cond(N) at top | ||N^-1T|| / ||T|| at top | faithful - identity E |
|:--|:-:|:-:|:-:|:-:|:-:|:-:|
| R = 1.4, N_b = 3 | 0.855 | 0.847 | 0.771 | 1.262 | 0.985 | -1.8 to -2.5 mHa |
| R = 2.0, N_b = 3 | 0.845 | 0.841 | 0.720 | 1.236 | 0.986 | -1.3 to -1.7 mHa |
| R = 1.4, N_b = 4 | 0.845 | 0.844 | 0.906 | 1.071 | 0.995 | -0.06 to -0.12 mHa |

The faithful matrix keeps the sublinear growth in K; its metric is close to the identity and shrinks as the basis
grows, consistent with Avery's exact-Sturmian argument for the complete limit. Counted in configurations: with
K about m^2/3 for m orbitals, ||T||_1 ~ K^0.85 is roughly m^1.5, polynomial in the orbital count.

**Open cross-check (2026-11-26, not converged).** The finite-basis weights beta_j(k) of this record against the exact
two-centre molecular-Sturmian weights of Paper 8 (geovac/molecular_sturmian.py, prolate separation), H2 at
R = 1.4, k = 1, sigma orbitals. Finite basis: 0.566492, 0.914310, 1.145157 (six per centre); 0.566453, 0.914296,
1.143569 (ten). Prolate solver, by grid / inner offset: 0.568910, 0.920683, 1.195759 (1200, 1e-5); 0.568178,
0.920575, 1.193576 (4800, 1e-6); 0.568056, 0.920557, 1.193206 (9600, 1e-7). The ground weight differs by 0.3% and
the third by 4%. If the finite-basis problem is a Rayleigh-Ritz bound on beta from above, the prolate values
should lie at or below it, so the prolate solver is likely not converged in its first-order inner-boundary
offset. Not settled; not used in the paper. Using the exact molecular Sturmians (where Avery's N is the identity)
is the natural independent route.

**Cross-check RESOLVED (2026-11-26, later the same day).** The 0.3-4% gap was the prolate solver's outer Dirichlet
wall: its default xi_max = 8 squeezes diffuse orbitals (c = p0 R / 2 = 0.7 here). At xi_max = 20 (grid 9600, inner
offset 1e-7) the prolate weights are 0.566771 / 0.914336 / 1.144028 against the finite-basis 0.566453 / 0.914296 /
1.143569 (ten per centre): agreement to 0.06% or better, so the finite-basis molecular Sturmians behind records MH
and RB are confirmed by an exact independent route. (xi_max = 40 on the same 9600-point grid drifts up again,
0.567113, from the coarser grid.) The old module's docstring claim that xi_max "does not matter" held only for
H2+ at its own energy and is corrected in geovac/molecular_sturmian.py.
