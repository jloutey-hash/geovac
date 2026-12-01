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

## Disposition (2026-12-01, after computing; rows `debug/data/p62_hf_symadapt.jsonl`)

| HF basis (fns) | canonical terms / lambda (this run) | symmetry-adapted terms / lambda | blocks |
|---|---|---|---|
| cc-pVDZ (19), 1 and 4 threads | 63,535 / 430.63 | 37,391 / 422.08 | 5 |
| cc-pVDZ* (19) | 63,535 / 433.00 | 37,391 / 425.19 | 5 |
| cc-pVDZ+TZpol (27), reported | 290,731 / 1087.67 | 158,859 / 1056.24 | 8 |
| aug-cc-pVDZ (32), 1 and 4 threads | 591,658 / 1174.32 | 328,394 / 1134.37 | 9 |
| Slater DZP (19, 12 G) | 63,535 / 436.09 | 37,391 / 426.42 | 5 |
| cc-pVTZ (44), reported | 2,096,366 / 4433.89 | 1,104,686 / 4060.75 | 14 |

Control: water cc-pVDZ 107,382 / 674.295, no degenerate block, identical canonical and adapted. Every adapted
orbital has definite y-parity (mixed_after = 0 in every row). This run's canonical values differ from the registered
ones (433.6, 591,674, 432.6), as the off-ramp found.

- **SA1 HELD** (107,382 / 674.3).
- **SA2 HELD** (identical integer and lambda at 1 and 4 threads, cc-pVDZ and aug-cc-pVDZ).
- **SA3 HELD**: cc-pVDZ, cc-pVDZ* and the Slater DZP all give 37,391, inside 36,000-39,000.
- **SA4 HELD**: aug-cc-pVDZ over the 19-function count 8.78, inside 8.4-9.2.
- Reported: aug-cc-pVDZ 1-norm 2.66x the Slater DZP's (was 2.70 canonical); the Slater DZP's 1-norm is 0.3% above
  cc-pVDZ*'s and 1.0% above cc-pVDZ's, so the canonical "0.2% lower" was rotation noise and is retired.

Paper 62 Table tab:hf, sec:hf, the abstract, the conclusion, the hring cross-reference, the group2 synthesis, INDEX,
the claim matrix, the numeric registry (p62_hf_pauli_fc, _aug_pauli_fc, _dzp/_ccpvdz/_aug_lambda_fc) and criterion
row 9 restated per the decision rule; C16 `p62-hf-canonical-counts` blocks the canonical figures.

**Provenance note (added 2026-12-01 after the /qa prose follow-up).** SA3 and SA4 were not blind for the Gaussian
bases: the L3 code reviewer had already computed the symmetry-adapted cc-pVDZ count (37,391) and the aug-cc-pVDZ
ratio (8.78) through PySCF integrals and the in-house counter before this record was written, and the bands were
placed around those values. For those two numbers the in-house run is a second-route confirmation, not a prediction.
Unknown when registered: the cc-pVDZ* and Slater DZP symmetry-adapted counts (SA3), SA2's thread-independence, and
every symmetry-adapted 1-norm and the TZpol / cc-pVTZ counts (reported).
