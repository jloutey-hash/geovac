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

Scored 2026-11-27 (computation after commit 6c9272d7). Drivers debug/mh_avery_h2/avery_h2_nb5.py (Avery side, one
n_orb per process) and debug/mh_avery_h2/h2_L3.py R1.4_nb5 --rescore; data debug/data/h2_nb5_avery_<n>.json,
debug/data/h2_L3_R1.4_nb5.json (standard side alone in ..._std.json). The k grid (0.70-2.40) needed no extension:
k_best = 2.25, neighbour 2.20; canonical orthogonalisation kept 29 of 30 at both. (Small k is ill-conditioned:
the FCI energy jumps by 6 mHa between k = 0.80 and 0.85. It is 1.4 bohr^-1 away from k_best and scores nothing.)

**Controls.**
- **SPa HELD.** The two JW routes agree to at most 3.2e-15 relative at every n_orb, at both k.
- **SPb HELD.** Avery-side self-consistency residual at most 1.7e-9 Ha at every n_orb.
- **SPc HELD.** The N_b = 5 Avery energy is BELOW the N_b = 4 energy at every n_orb (by 0.03 to 0.23 mHa), never above.

**Table (R = 1.4, N_b = 5, k = 2.25, identity form).** Electronic energies in Ha; gap = Avery minus standard, mHa.

| n_orb | K | E Avery | E std | gap | lambda_T p | lambda_H | Paulis | r |
|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| 2 | 2 | -1.85568 | -1.80056 | -55.1 | 6.55 | 1.476 | 14 | 4.436 |
| 3 | 4 | -1.86667 | -1.85816 | -8.5 | 12.06 | 3.492 | 61 | 3.454 |
| 4 | 6 | -1.86751 | -1.85828 | -9.2 | 16.94 | 7.141 | 192 | 2.372 |
| 5 | 9 | -1.86834 | -1.86175 | -6.6 | 24.45 | 14.062 | 443 | 1.739 |
| 6 | 13 | -1.86942 | -1.86180 | -7.6 | 32.94 | 20.991 | 918 | 1.569 |
| 7 | 18 | -1.86951 | -1.86935 | -0.2 | 42.60 | 33.751 | 1701 | 1.262 |
| 8 | 21 | -1.86952 | -1.87059 | +1.1 | 48.44 | 47.867 | 2912 | 1.012 |
| 9 | 25 | -1.86953 | -1.87109 | +1.6 | 55.53 | 65.431 | 4707 | 0.849 |
| 10 | 31 | -1.86991 | -1.87255 | +2.6 | 66.55 | 90.182 | 7146 | 0.738 |

Faithful form (n_orb = 2..6): r = 4.436, 3.454, 2.372, 1.739, 1.569, within 1e-4 of the identity form; the
faithful energy lies 0.06-0.09 mHa below the identity form (cond(N) <= 1.04 at the top).
Neighbouring k = 2.20: r = 4.446, 3.504, 2.422, 1.778, 1.606, 1.293, 1.034, 0.870, 0.756 (at most 3% from k_best).

**L3 rule: MIXED / CROSSING** (both forms, both k). **Span rule: CROSSING WEAKENED.** r < 1 at n_orb = 10 and r
falls over the top three points (1.012, 0.849, 0.738), but r(10) = 0.738 is above setup B's 0.673.

**Span dependence across the three R = 1.4 setups (identity form, k_best):**

| setup | functions kept | k_best | lambda_H exponent | crossing between n_orb | r(10) | E std(10) | gap(10), mHa |
|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| P (N_b = 3) | 12 | 1.45 | 2.80 | 6 and 7 | 0.534 | -1.87451 | +6.3 |
| B (N_b = 4) | 19 | 1.85 | 2.66 | 7 and 8 | 0.673 | -1.87391 | +4.1 |
| C (N_b = 5) | 29 | 2.25 | 2.59 | 8 and 9 | 0.738 | -1.87255 | +2.6 |

**Reading, and what it does not settle.**
- **The crossing remains, but it moves out as the span grows.** Each larger span flattens lambda_H, moves the
  crossing up by about one orbital, and raises r(10). The rise in r(10) shrinks (+0.14, then +0.07), but three
  points do not fix a limit. Whether a crossing exists in a complete basis is open.
- **The standard side's k_best rises with the span** (1.45 to 2.25). This is because k is chosen to minimise the
  n_orb = 10 energy. At fixed n_orb = 10 the standard energy rises by 2 mHa from P to C, while the Avery energy
  falls by 1.7 mHa. So part of the change in r comes from the standard side being posed differently, not from the
  span alone.
- **Accuracy at the crossing.** Above the crossing the standard CI is still 1.1-2.6 mHa lower, so the cheaper
  posing is also slightly the less accurate one. The gap narrows with span. Both sides are about 15 mHa or more
  above exact (sigma-only).
- **What follows (as registered):** Paper 60 states the H2 crossing with this measured span dependence. It is not
  stated as a cost advantage beyond the measured range. The Avery letter draft's H2 sentence is corrected the
  same way.

*Re-scored 2026-11-30 (record 2026-11-30_avery_symmetric_cost.md):* under the Pauli 1-norm on both sides r at
n_orb = 10 is 0.036 / 0.043 / 0.047 at N_b = 3 / 4 / 5; it still rises with the basis, but there is no crossing
to move out.
