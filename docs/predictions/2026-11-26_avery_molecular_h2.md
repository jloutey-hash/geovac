# Avery's molecular generalized-Sturmian secular matrix on H2: does its 1-norm keep the atomic sublinearity?

**Registered:** 2026-11-26, before any Step B computation (PI-approved: "I'll go with your recommendation").
**Prompted by:** Paper 60 leaves the molecular isoenergetic 1-norm open (sec:molecular, "Where it is open" in the
Avery reading map); the atomic secular matrix has ||M||_1 ~ K^0.82 (helium, eq:sublinear), and the one molecular
1-norm measured so far is from an ordinary two-centre CI (polynomial, ~ n_orb^2.2).
**Extends:** Paper 60 sec:manyelectron and sec:molecular; Avery and Avery (2017), Ch. 7 "Molecular spectra",
eqs. (12.36)-(12.51).
**Commit status:** this file is committed alone, before the computation that scores it.

## The question

Avery's molecular form builds each two-electron configuration from molecular Sturmian orbitals, exact
eigenfunctions of the two-centre one-electron problem [-1/2 nabla^2 + beta_nu v - eps_j] phi_j = 0 with
v = -1/r_A - 1/r_B, choosing beta_nu so that the two orbital energies add to E. Then the nuclear-attraction
matrix T^0 is diagonal, p/beta_nu (eq. 12.51), and the secular equation is [T - p 1] B = 0 (eq. 12.50). Does the
entrywise 1-norm of T grow more slowly than the number of configurations K, as the atomic one does?

## What I know before computing (disclosed)

- Step A (2026-11-25/26): the fixed-R Galerkin posing (Paper 60 eq:sw) reproduces the book's three-function
  H2+ table at all eleven R (tests/test_paper60_avery_h2p_table.py). The one-electron solver used below is that
  posing, with nuclear charge beta on both centres (geovac/sturmian_sigma_basis.build, Z = beta).
- Guardrail (CLAUDE.md sec. 3.5): Papers 8-9's no-binding theorem covers a single-centre shared-p0 basis in the
  single-n D-matrix approximation and exempts the genuine cross-n overlap (Paper 8 sec:structural_theorem). The
  molecular Sturmians here are two-centre eigenfunctions with the genuine cross-centre overlap, so the
  investigation is outside its scope.
- Why the atomic norm is sublinear (Paper 60): T^0 is diagonal and falls with excitation, and the angular
  selection rules keep T' sparse. At two centres l is not conserved (Papers 14, 58), so T' is expected denser.
  That is the basis of prediction MH1's direction. Nothing about the molecular T has been computed.
- Paper 60 shows the atom-centred (fixed-R, p-scaled configuration) posing loses the diagonal T^0; whether
  Avery's molecular-Sturmian form keeps it numerically in a truncated basis is untested.

## Model

- H2 at R = 1.4 bohr. One-electron basis: sigma Coulomb Sturmians, n <= N_b, l < n, m = 0, on each centre
  (N_b = 3: six per centre). Orbital j at charge beta: the j-th generalized eigenvector of (W, S) at the
  self-consistent scale k_j (top-down order), eps_j(beta) = -k_j^2 / 2. All sigma orbitals (g and u).
- Configurations: singlet Sigma_g^+ spatial pairs (i <= j) with the same inversion parity, built from the lowest
  m orbitals; families K(m) for m = 2, 3, ... as far as the basis supports. beta_nu solves
  eps_i(beta) + eps_j(beta) = E. Phi_nu normalised so that <Phi_nu|V0|Phi_nu> = 2E / beta_nu (eq. 12.42).
- Matrices on a prolate-spheroidal grid: V0 (nuclear attraction, both electrons) and V' = 1/r12 by the Neumann
  expansion (engine of record: xi = 1 + e^t trapezoid with Richardson, controls below).
  T = -(1/p) <Phi|V0 + V'|Phi>, computed in full (T^0 not assumed diagonal), p = sqrt(-2E); the eigenvalue of
  T B = p B made self-consistent in E.
- Measured: ||T||_1 = sum |T_nu'nu| at the self-consistent p, for each K; the fitted exponent of ||T||_1 against
  K over the full K range (at least a factor three in K) and the local slope at its top; the off-diagonal size of
  T^0 relative to its diagonal; the energy against the near-exact H2 electronic energy at R = 1.4,
  -1.888761 hartree (Kolos-Wolniewicz), for orientation only.

## Predictions

- **MH1 (main).** ||T||_1 grows at least linearly in K: fitted exponent >= 1.0 over the measured K range.
  *Falsifier:* a fitted exponent below 1.0, with the local slope at the top also below 1.0 (the atomic
  sublinearity survives in Avery's molecular form: a finding).
- **MH2.** Avery's diagonal nuclear attraction (eq. 12.51) holds in the truncated basis to within 1e-2 relative:
  max |T^0_offdiag| / min |T^0_diag| < 1e-2 at N_b = 3. *Falsifier:* a larger ratio (the truncated molecular
  Sturmians lose the potential-weighted orthogonality, so the metric returns through T^0).
- **MH3.** The self-consistent energy lies above the near-exact value at every K, and within 0.1 hartree of it at
  the largest K (sigma-only, small basis). *Falsifier:* an energy below -1.888761, or a gap above 0.1 at the
  largest K.

## Novelty status

- MH1: **NOT FOUND.** No growth law or 1-norm for Avery's molecular generalized-Sturmian secular matrix in the
  Avery canon (2017 book read at source, Ch. 7-9; memory of the 2026-09-11 scans: Aquilanti / Cavalli /
  Coletti / Calderini, Shibuya-Wulfman lineage, Herbst-Avery-Dreuw text-searched) or in the quantum-algorithm
  literature scanned for Paper 60 (rajchel2025, the DF/THC/plane-wave resource papers). Repeat the search at
  scoring.
- MH2: **PROBABLY KNOWN** in its exact form (eq. 12.51 is Avery's, for exact molecular Sturmians); the
  truncated-basis size is not found.
- MH3: **KNOWN** in kind (a variational-type orientation check, not a finding).

## Controls (measured before registering)

- **C1, the ERI engine.** Two-centre 1s Slater (zeta = 1) at R = 1.4: (aa|aa) = 5/8 and the closed form
  (aa|bb) = 1/R - e^{-2R}(1/R + 11/8 + 3R/4 + R^2/6) are reproduced to 2e-10 and 1e-10 (nt = 1201/2401
  Richardson) and to 1.3e-11 and 6.4e-12 (nt = 2401/4801), with the orbital norm exact to 1e-13.
  Measured 2026-11-26.
- **C2, the one-electron solver.** The book's H2+ three-function column at all eleven R, within one unit in its
  fourth decimal (largest difference 5.3e-5 Ha); the book's fixed-S posing misses by 3.8e-3 to 0.15 Ha.
  Measured 2026-11-25/26; guard tests/test_paper60_avery_h2p_table.py.
- **Negative control (to run with the computation).** One T' entry perturbed by 1% must change the
  self-consistent energy and the fitted exponent; a configuration set with the parity rule broken (g x u pairs)
  must give a Sigma_u energy above the Sigma_g one.

## Disposition

(appended after scoring)
