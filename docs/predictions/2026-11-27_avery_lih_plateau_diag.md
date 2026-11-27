# LiH Avery-form energy plateau: constraint or orbital space? (diagnostic)

**Registered:** 2026-11-27, before the computation (PM, under the PI's standing delegation; follows record L2).
**Prompted by:** record L2 (`2026-11-27_avery_lih_L2.md`): Avery's isoenergetic form on LiH (sigma molecular
Sturmians, N_b = 4) plateaus 110-125 mHa above the exact -8.0705 Ha, still above the HF limit (~ -7.987); K = 50
-> 105 gains 9 mHa. The L2 reading -- the single shared weight beta_nu per configuration forces the orbital
energies to sum to E and distorts core and valence together -- is untested.
**Commit status:** committed alone, before the computation.

## The question

Is the plateau the isoenergetic constraint (Avery's form) or the orbital space (four-electron sigma
configurations over the lowest n_orb sigma orbitals of the N_b = 4 two-centre Sturmian basis)?

## Method

Standard (non-isoenergetic) configuration interaction on the SAME one-particle space: the full sigma span of
the N_b = 4 two-centre basis (both centres, l < n, m = 0), canonically orthogonalised, with the exact LiH
Hamiltonian (kinetic, -3/r_A - 1/r_B, 1/r12 by the L2 grid engine), four-electron 1Sigma+ singlets. Two
sub-spaces: (i) the lowest n_orb = 6 sigma orbitals of a one-electron diagonalisation (the L2 orbital count),
(ii) the full sigma span (FCI limit of the basis). Reported against Avery's n_orb = 6 energy (-7.94508 identity,
-7.96061 faithful) and the exact -8.0705.

## Decision rule (no numeric prediction is made: the controls are what is unknown)

- **CONSTRAINT** if standard CI on sub-space (i) lies more than 50 mHa below Avery's n_orb = 6 energy: the
  isoenergetic weight constraint, not the space, costs most of the gap.
- **SPACE** if standard CI on (i) lies within 20 mHa of Avery's energy: the sigma-only six-orbital space is the
  ceiling, and Avery's form loses little on it.
- **MIXED** otherwise; the split is reported.
- Sub-space (ii) separates the n_orb truncation from the sigma-only restriction (pi orbitals are absent in both).

## Controls

- H2 at R = 1.4 with the same code: standard CI in the same basis against the L2 code's two-electron limit and
  the known sigma-only H2 CI (Paper 12's sigma-basis value; cite at scoring).
- Li+ (two electrons, Z = 3, one centre) reproduces geovac.lattice_index-type exact-integral CI to 1 mHa in a
  matched one-centre basis (or a documented reference), so the four-electron machinery's one-body part is right.

## Disposition

(appended after scoring)
