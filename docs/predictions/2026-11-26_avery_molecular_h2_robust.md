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
