# HF qubit costs in C2v-symmetry-adapted orbitals (record SA)

Registered 2026-12-01, before any symmetry-adapted count is computed. PI direction: "use your best judgment" on the
/qa paper_62 run 1 off-ramp 1 (v6.27.7).

## Why

Hydrogen fluoride's canonical RHF orbitals include exactly degenerate pi and delta pairs. `rhf()` returns an arbitrary
rotation inside each pair, set by the BLAS environment, so the frozen-core Jordan-Wigner Pauli count and 1-norm of
Paper 62's Table tab:hf are not reproducible: the reviewer measured 63,527-63,535 terms and lambda 426.9-436.9 for
cc-pVDZ by thread count (registered 63,535 / 433.6), and the two slow guards of
`tests/test_paper62_hf_second_molecule.py` fail. Water has no degenerate orbitals and is not affected.

## Convention adopted

Inside every block of canonical orbitals whose energies agree to 1e-6 Ha, rotate to eigenvectors of the reflection
sigma_xz (the molecule lies on z; every AO is a Cartesian or real-spherical function centred on the axis, so it has a
definite y-parity and sigma_xz is diagonal in the AO basis). This makes every orbital a pure C2v irrep (pi -> B1/B2,
delta -> A1/A2) and fixes it up to sign, which the counter cannot see. Nothing else changes: energies are invariant,
non-degenerate orbitals are untouched, the frozen core and the 1e-10 counter tolerance are as before.

## Systems

HF at R = 1.7325 bohr: cc-pVDZ (published), cc-pVDZ with polarization re-optimized on HF (cc-pVDZ*), aug-cc-pVDZ, and
the Slater DZP at 12 Gaussians per function (exponents from `tests/data/paper62_hf_2026_10_31.json`, builder of record
HS). Control: water cc-pVDZ. Driver: `debug/p62_hf_symadapt.py`; rows `debug/data/p62_hf_symadapt.jsonl`.

## Predictions

- **SA1 (control).** Water cc-pVDZ in symmetry-adapted orbitals gives 107,382 terms and lambda 674.3 (+-0.1), as in
  canonical orbitals (no degenerate pairs). Failure voids the run.
- **SA2 (reproducibility).** For HF cc-pVDZ, the symmetry-adapted count is the same integer and lambda agrees to 1e-6
  relative at 1 thread and at 4 threads.
- **SA3 (equal count).** cc-pVDZ, cc-pVDZ* and the Slater DZP, which share the [3s2p1d/2s1p] shell make-up, give the
  same symmetry-adapted count, in the band 36,000-39,000 (the reviewer's PySCF estimate for cc-pVDZ was 37,391).
- **SA4 (cost ratio).** aug-cc-pVDZ over cc-pVDZ* symmetry-adapted terms lies in 8.4-9.2 (reviewer estimate 8.78).
  Reported, not predicted: the 1-norm ratios, and the Slater DZP's 1-norm against cc-pVDZ*.

## Decision rule

- SA1 fails: void; nothing is restated.
- SA1 and SA2 hold: Table tab:hf and every HF Pauli count / 1-norm in Paper 62, its syntheses, INDEX, the claim matrix
  and the numeric registry are restated in symmetry-adapted orbitals, with the convention named.
- SA3 holds: "the same Pauli count" for HF stays, scoped to symmetry-adapted orbitals. SA3 fails: it is withdrawn and
  the counts are stated separately.
- SA4 holds: "about nine times the terms" stays with the measured ratio. SA4 fails: the measured ratio is stated.
- The guards of `tests/test_paper62_hf_second_molecule.py` are rebuilt on the symmetry-adapted values as a separate
  step and fire-tested, including against the thread-count dependence they missed.
