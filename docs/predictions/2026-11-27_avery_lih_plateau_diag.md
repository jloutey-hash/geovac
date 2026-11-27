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

Scored 2026-11-27 (computation after commit a9869d8a). Module geovac/sturmian_sigma_ci.py (new; imports the L2
grid engine and the sigma basis, modifies neither); driver debug/mh_avery_h2/lih_plateau_diag.py; data
debug/data/lih_plateau_diag.json; logs lih_plateau_diag_{controls,scan,full,gridcheck}.log beside the driver;
guard tests/test_lih_plateau_diag.py (5 tests, 14 s; fire-tested, 8 plants, all FIRED).

**Setup as run.** One common scale k for all 20 functions (N_b = 4, both centres, l < n, m = 0); canonical
orthogonalisation at 1e-8 relative (no function dropped on LiH for k >= 1.2, cond S <= 9e6); kinetic energy from the
Sturmian equation, nuclear and 1/r12 on the L2 grid pair with the L2 Richardson step; M_S = 0 determinant FCI in
the spin-flip-symmetric sector (singlet), ordinary Hermitian eigenproblem. Sub-space (i) = lowest six eigenvectors
of the one-electron (bare-nucleus) Hamiltonian. k scanned 1.2-2.2 in steps of 0.05 and the minimum reported. Avery's
orbitals take a different k per configuration, so the two spaces are matched in basis family and orbital count,
not identical.

**Controls (measured first).**
- FCI engine against a brute Fock-space diagonalisation (random 8-fold integrals, 4 e in 5 orbitals): 3e-14.
- Li+ (centre A only, Z = 3, m = 0 Sturmians) against geovac.sturmian_solver.SturmianCI restricted to m = 0 (analytic
  one-body, Slater R^k, independent integrals): 5-8 microHa at N_b = 2, 4 and k = 2.5, 3.0 (HELD, bar 1 mHa). HF
  -7.23635, above the HF limit -7.236415; the m = 0 FCI -7.26002 is 20 mHa above the exact -7.27991 (no m != 0 pairs).
- H2, R = 1.4, N_b = 4, full span: FCI falls monotonically to -1.161206 at k = 1.6, 0.10 mHa above Paper 12's
  sigma-only value -1.161304 (R = 1.4011, prolate (j,l) = (3,3) basis, a different basis; read as the sigma-only
  floor, HELD). HF -1.133606 at k = 1.5, 0.02 mHa above the HF limit. Avery's form in the same N_b = 4 basis
  (record robust, setup B) sits 19.0 mHa above exact, i.e. about 6 mHa above this standard CI.
- Unregistered, found by the H2 control: with the one-electron threshold CANON_TOL = 1e-12, H2 at k = 1.2
  (cond S 3.5e11) gives an FCI energy of -7.5e5 Ha while HF is unaffected (grid error amplified through X^4); 1e-8
  drops one near-dependent function and returns -1.160733. The diagnostic runs at 1e-8.
- Grid: at k = 1.7, nt 2401/4801, Lmax 36, neta 128 moves HF by 5e-10 and (i) by 4e-10.

**Results** (total energies; exact -8.0705).

| method | space | best k | E total | vs exact (mHa) | vs Avery identity -7.94508 (mHa) | cost |
|:--|:--|:-:|:-:|:-:|:-:|:-:|
| RHF | full span (20) | 1.75 | -7.97149 | +99.0 | -26.4 | <1 s |
| standard CI | (i) six h1 orbitals, 225 dets | 1.70 | -7.95043 | +120.1 | -5.3 | ~15 s per k |
| standard CI | (ii) full span, 36100 dets | 1.80 | -8.01514 | +55.4 | -70.1 | ~2 min, 0.6 GB |
| (unregistered) standard CI | six RHF orbitals | 1.75 | -7.98220 | +88.3 | -37.1 | ~15 s |

k sensitivity: (i) -7.94799 / -7.95043 / -7.94612 / -7.91644 at k = 1.6 / 1.7 / 1.8 / 2.0; (ii) -8.01062 / -8.01464 /
-8.01514 / -8.00839 at the same k. Sub-space (i) lies 21 mHa above RHF in the same basis: the six lowest bare-nucleus
orbitals are a poor many-electron space.

**Verdict: SPACE.** Standard CI on sub-space (i) lies 5.3 mHa below Avery's identity-form n_orb = 6 energy (and
10.2 mHa above the faithful form, -7.96061): within 20 mHa of both. The isoenergetic constraint costs little on this
space; the L2 reading (shared beta per configuration distorting core and valence) is not supported as the main
cause. Sub-space (ii) separates the rest: the n_orb truncation is worth 65 mHa (six h1 orbitals -> full span), and
the full sigma span of the one-k N_b = 4 basis still leaves 55 mHa, shared (not separated here) between the
sigma-only restriction (no pi pairs) and the single-scale basis (its RHF lies ~16 mHa above the LiH HF limit,
~ -7.987). Caveat: the spaces are matched in
family and count, not identical (Avery's are multi-k), and one geometry, one basis.
