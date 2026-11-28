# H2 Avery L3, span-edge control: does the crossing survive a basis whose top orbitals are inside the span?

**Registered:** 2026-11-27, before the computation (PM decision under the 2026-11-27 delegation; follows from the
PI-approved H2 L3 record, "Yep, let's do it").
**Prompted by:** record 2026-11-27_avery_h2_L3.md (MIXED / CROSSING in all three setups; r falls from ~4.5 to
0.52-0.67 and crosses 1 at n_orb = 7-8). Its caveat: at n_orb = 10 the sub-spaces reach 10 of 12 orbitals (N_b = 3)
or 10 of 19 (N_b = 4), the high-|h| end of a small one-k span. Setup B (larger span) had the flatter lambda_H
(n_orb^2.66 vs 2.80) and the later, shallower crossing. Whether the crossing is partly a span-edge effect is open.
**Commit status:** committed alone, before the computation.

## Setup

One new setup, (C) R = 1.4, N_b = 5: 15 sigma functions per centre, 30 in all. Measured before registering:
- the standard one-k basis keeps 28-29 of 30 after canonical orthogonalisation (threshold 1e-8, k = 1.8-2.2), so
  n_orb = 10 is about a third of the span;
- the Avery-side configuration counts are K = 2, 4, 6, 9, 13, 18, 21, 25, 31 at n_orb = 2..10 (same as N_b = 4);
- control: geovac/avery_molecular_sturmian.py reproduces the stored N_b = 4, n_orb = 2 row of
  tests/data/paper60_mh_ladder.json to 1e-15 in E and norm1.

Everything else is identical to the H2 L3 record: cost model r = lambda_T p / lambda_H; standard side sub-space (i)
with k chosen by minimising the n_orb = 10 FCI energy on the 0.05 grid (extended at an edge), neighbour reported;
JW through geovac/avery_lih_cost.py, both routes; identity form scored at n_orb = 2..10, faithful form at 2..6.

**Avery side (computed, not stored).** MolecularSturmianH2(R = 1.4, nb = 5).solve(n_orb, grid_pair(1.4),
E0 = -1.888761 + 0.03), as the stored ladders were built. Faithful form: ||N^-1 T||_1 at the identity-form energy
for every n_orb, self-consistent faithful energy for n_orb <= 6 (as debug/mh_avery_h2/faithful_metric.py).

## Controls

- **SPa.** The two JW routes agree to 1e-10 relative at every n_orb (as H2L3b).
- **SPb.** Avery-side self-consistency converges (|dE| < 1e-8 Ha) at every n_orb.
- **SPc.** The Avery energy at N_b = 5 is not above the N_b = 4 energy by more than 1 mHa at any n_orb (a larger
  one-electron basis should not raise the variational-like ladder materially). *Falsifier:* a larger rise, which
  would point at a grid or root-selection problem; scoring then stops and is reported.

## Decision rule

The L3 rule (AVERY-CHEAPER / STANDARD-CHEAPER / MIXED / CROSSING) is scored as before. The span question is scored
on the identity form at k_best:

- **CROSSING SURVIVES** if r < 1 at n_orb = 10 and r falls over the top three points.
- **CROSSING WEAKENED** if r < 1 at n_orb = 10 but r at n_orb = 10 is above setup B's 0.673, or r is flat or rising
  over the top three points.
- **CROSSING DOES NOT SURVIVE** if r >= 1 at n_orb = 10.

Also reported: lambda_H's growth exponent against N_b = 3 (2.80) and N_b = 4 (2.66); the crossing point; the
energies of both sides and the 20 mHa accuracy flag.

**What follows (stated now).** CROSSING SURVIVES: the H2 crossing goes into Paper 60's H2 paragraph with a guard
test, scoped to the measured range, the cost model and the sigma-only space; the H2 sentence of the Avery letter
draft is corrected. WEAKENED: Paper 60 states the crossing with the span dependence measured here. DOES NOT
SURVIVE: Paper 60 keeps "a property of the matrix, not a cost comparison" and the L3 record gains this result.

## Novelty status

NOT FOUND (inherited from LiH L3).

## Disposition

(appended after scoring)
