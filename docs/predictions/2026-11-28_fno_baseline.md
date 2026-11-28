# Pre-registered prediction: a frozen-natural-orbital Gaussian baseline for Paper 62's water result (FN)

**Registered 2026-11-28**, before any truncated frozen-natural-orbital (FNO) energy from the scored parent basis is
computed. PM-drafted on PI direction (Phase 1: draft + measured controls, stop before scoring).
**Commit status:** to be committed on its own, before any computation it scores. Not committed by the drafter.
**Rests on:** Paper 62 Tables matched and ano (registry `p62_dzp_fc` -76.281739, `p62_dzp_pauli` 107,382,
`p62_dzp_lambda_fc` 706.3, `p62_ccpvtz_fc` -76.332191, `p62_ccpvtz_rhf` -76.057162, `p62_a35_pauli_fc` 505,467,
`p62_a35_lambda_fc` 1632.9); records MA, SZ, AM (`docs/predictions/2026-10-31_matched_accuracy_gaussian.md`,
`2026-11-11_samesize_gaussian_control.md`, `2026-11-11_ano_matched_accuracy.md`).

## Why

Paper 62's matched-accuracy statement is that the cheapest Gaussian basis measured to reach the Slater DZP
(the 35-function ANO-R2 truncation) costs 4.7x its Pauli terms and 2.3x its 1-norm, so the matched-accuracy
Gaussian cost is "more than the equal-size count and at most 4.7 times it". Every Gaussian side in that bracket
is a contracted atomic basis. Ollitrault et al. (arXiv:2509.05733, JCTC 2025) show that MP2 frozen natural
orbitals from a larger parent basis give an orbital set that is smaller at the same accuracy, with the 1-norm cut by
up to 80% and the orbital count by up to 55% (their Fig. 3, cc-pVQZ-derived NOs against cc-pVTZ). This is the
strongest Gaussian-side baseline Paper 62 has not faced. If an FNO space reaches the Slater DZP at or below 23 active
orbitals, the lower side of Paper 62's bracket fails.

## The recipe (fixed before any scored run)

Ollitrault Sec. 3.2: MP2 natural orbitals in a larger basis, virtual space truncated by NO occupation, "removing as
many orbitals as possible" while the CCSD(T) correlation energy stays within 1 mHa of the target. Their parents are
cc-pVXZ (no augmented sets); their 1-norm is the double-factorized norm. Here, in Paper 62's conventions:

- **Molecule, geometry, solver:** water, R_OH 1.809 bohr, 104.5 deg (`w.water_nuclei`); own RHF + fc-CCSD(T)
  (`tests/test_water_ccsd.py`), O 1s frozen in the Fock operator exactly as in `w.run`.
- **Parent basis (scored):** cc-pVTZ, 58 spherical functions (`debug/data/basis/cc-pvtz_H_O_Ne.json`, the file of
  record MA). aug-cc-pVTZ is out of scope for this record (not on disk; see wall time below).
- **Natural virtuals:** frozen-core MP2 over the canonical RHF orbitals; unrelaxed virtual-virtual density
  D_ab = 2 sum_ijc t_ij^ac (2 t_ij^bc - t_ji^bc); eigenvectors ordered by decreasing occupation; keep the first n_v.
- **Semicanonicalization:** the kept virtuals are rotated to diagonalize the Fock operator in their span; occupied
  orbitals stay canonical. CCSD(T) and the Pauli count are both evaluated in this orbital set.
- **Energy:** parent RHF + CCSD(T) correlation in [4 valence occupied + n_v virtuals]. **No MP2 correction for the
  discarded virtuals** (it is classical post-processing, not part of the Hamiltonian the qubits carry).
- **Qubit cost:** MO integrals over [O 1s, occupied, kept virtuals], `w.freeze_core(nfc=1)`, `w.jw_pauli_stats`:
  Jordan-Wigner, identity counted in N_Pauli and excluded from the 1-norm, |c| > 1e-10. Qubits = 2(4 + n_v).
  This is Paper 62's counter (v5.20.11; openfermion-validated). QWC groups are not counted (Paper 62 reports none).
- **Symmetry purity:** every kept orbital is checked to be an eigenvector of both C2v reflections (largest
  off-diagonal leak and |character| - 1 both below 1e-8). A mixed orbital would destroy C2v zeros and inflate the
  count; a run that fails this check is VOID, not scored.
- **Scan:** n_v = 1 .. 53 (every value), one row each. Driver `debug/fno_baseline_driver.py score ccpvtz <registration hash>`
  (refuses to run without the hash). Rows to `debug/data/fno_baseline_scored.jsonl`.

Notation: D = -76.281739 (Slater DZP fc-CCSD(T), 23 active orbitals, 46 qubits, 107,382 terms, 1-norm 706.3).
E(n_v) = FNO fc-CCSD(T). **n\*** = the smallest n_v with E(n_v) <= D; the "FNO point" is that row. n_act\* = 4 + n\*.
**n\*_1** = the smallest n_v with E(n_v) <= D + 1 mHa (Ollitrault's tolerance, reported, not gated).

## Measured controls (non-scored, 2026-11-28; `debug/data/fno_baseline_controls.jsonl`)

**C1. Pipeline reproduces Paper 62 (cc-pVDZ parent, every virtual kept).** RHF -76.026795, fc-CCSD(T) -76.241025,
107,382 Pauli terms on 46 qubits, 1-norm 674.29 Ha: `p62_ccpvdz_fc`, `h2o_ccpvdz_pauli` and
`p62_ccpvdz_lambda_fc` to every printed digit. The FNO-all row equals the canonical row to 1e-14 Ha in energy, in
count exactly, and to 1.5e-12 in the 1-norm. Active irreps A1 10, A2 2, B1 7, B2 4; symmetry leak 3e-13.

**C2. Truncated pipeline on the cc-pVDZ parent (cannot reach D: canonical cc-pVDZ is 40.7 mHa above it).**
mHa = above the canonical cc-pVDZ energy. Every row symmetry-pure (leak <= 2.5e-11).

| n_v | Active orbitals | Qubits | fc-CCSD(T) | mHa | N_Pauli | 1-norm (Ha) |
|:--:|:--:|:--:|:--|:--:|:--:|:--:|
| 19 (all) | 23 | 46 | -76.241025 | 0.00 | 107,382 | 674.3 |
| 18 | 22 | 44 | -76.240849 | 0.18 | 89,211 | 620.6 |
| 17 | 21 | 42 | -76.240632 | 0.39 | 73,244 | 558.3 |
| 16 | 20 | 40 | -76.238210 | 2.82 | 59,673 | 492.4 |
| 14 | 18 | 36 | -76.233724 | 7.30 | 39,535 | 385.2 |
| 12 | 16 | 32 | -76.228484 | 12.54 | 24,201 | 281.1 |
| 9 | 13 | 26 | -76.216299 | 24.73 | 10,660 | 161.3 |

Full table (n_v = 1..19) in the controls file. Ollitrault's 1-mHa rule on this parent keeps 21 of 23 active
orbitals, at 68% of the terms and 83% of the 1-norm: the recipe behaves as published at the DZ level.

**C3. Parent sanity point (cc-pVTZ, every virtual kept).** RHF -76.057162, fc-CCSD(T) -76.332191 (CCSD
-76.324547): `p62_ccpvtz_rhf` and `p62_ccpvtz_fc` to every printed digit (-76.3321907). FNO-all equals the
canonical row to 1e-14 Ha; 57 active orbitals (A1 22, A2 7, B1 17, B2 11), symmetry leak 5e-12. Pauli count on
114 qubits 3,983,652, 1-norm 7653.5 Ha (canonical and FNO-all identical; new numbers, not in Paper 62).
Frozen-core MP2 correlation -261.47 mHa; 53 natural virtuals, occupations 0.0245 down to 5.8e-6.

**C4. Natural-virtual occupations, cumulative fraction of the total (measured; no truncated energy computed).**
cc-pVDZ parent: 0.910 at n_v = 8, 0.950 at 9, 0.975 at 12. cc-pVTZ parent: 0.901 at n_v = 9, 0.911 at 10,
0.935 at 13, 0.953 at 16, 0.971 at 20, 0.980 at 23. The TZ tail is long (53 virtuals, the last 30 holding 2.0%).

## What I know before scoring (disclosed)

- The cc-pVTZ parent is 50.5 mHa below D. In correlation terms (parent RHF -76.057162), D needs
  E_corr <= -224.6 mHa, which is 81.7% of the parent's fc-CCSD(T) correlation (-275.0 mHa).
- On the cc-pVDZ parent (C2), the fraction of that parent's correlation kept is 99.8% at 21 active orbitals, 96.6% at
  18, 94.1% at 16, 88.5% at 13 and 79.5% at 12. If the TZ NOs kept the same fraction of their parent's correlation
  at the same orbital count, 81.7% would be reached at 13 active orbitals; the TZ parent spreads its correlation
  over more virtuals (53 against 19), so that transfer is not one to one. Reading instead by occupation fraction
  (C4): on DZ, 79.5% of correlation came at occupation fraction 0.910 and 88.5% at 0.950; on TZ those fractions are
  reached at n_v = 10 and 16, i.e. 14 to 20 active orbitals. Both readings put n_act* below 23. the TZ parent spreads its correlation over more
  virtuals (53 against 19), so the transfer is not one to one and I do not trust it.
- The term count falls steeply with truncation at fixed parent (C2: 107,382 at 23 active, 59,673 at 20, 24,201 at
  16), roughly as n_act^4.

## Predictions

- **FN1 (gated).** n_act\* < 23: an FNO space from cc-pVTZ reaches the Slater DZP with fewer active orbitals than the
  Slater DZP. Probability 0.8.
- **FN2 (gated).** N_Pauli(FNO point) < 107,382: fewer terms than the Slater DZP at matched accuracy.
  Probability 0.75.
- **FN3.** 1-norm(FNO point) < 706.3 Ha. Probability 0.7.
- **FN4.** N_Pauli(FNO point) <= 505,467 (the measured 4.7x ceiling holds as an upper bound on the Gaussian cost).
  Probability 0.98.
- **FN5 (reported).** n\*_1 and its counts; E(n_v) monotone non-increasing in n_v over 1..53 (yes/no).

Gate: GO if FN1 and FN2 both hold.

## What each outcome means for Paper 62

- **GO (FN1 and FN2 hold):** a Gaussian-derived orbital set reaches the Slater DZP on fewer qubits and fewer terms.
  The lower side of Paper 62's matched-accuracy bracket ("more than the equal-size count") fails against an
  FNO baseline; the qubit statement becomes: contracted Gaussian bases need between 1x and 4.7x the terms, a
  correlated-orbital Gaussian space needs fewer. Raised to the PI as a deflation of the abstract and conclusion.
  The fair follow-on (not scored here) is FNO on the Slater side from a larger Slater parent.
- **FN1 holds, FN2 fails:** fewer orbitals but more terms (the FNO space loses C2v zeros or its integrals are less
  sparse); Paper 62's term-count statement survives with an FNO caveat.
- **FN1 fails, FN2 holds:** not expected (the count rises with orbital count at fixed pattern); reported as found.
- **Both fail:** the lower side of the bracket survives the strongest Gaussian baseline tested; Paper 62 adds the
  FNO row and the n\* it measures. If n_act\* lies between 23 and 34, the ceiling tightens below 4.7x; Paper 62
  restates it at the measured ratio.
- **FN3 alone fails or holds:** the 1-norm statement (2.3x) is restated at the FNO ratio either way.
- **FN4 fails:** FNO is a worse Gaussian route than the ANO truncation; the 4.7x ceiling stands from record AM.

## Ambiguities in the comparison (stated before scoring)

1. **Orbital-rotation dependence.** N_Pauli and the Pauli 1-norm are not invariant under rotations inside the
   kept virtual space. Paper 62 counts in RHF canonical orbitals; the nearest FNO analogue is semicanonical, which
   is what is scored. The NO basis itself is not scored.
2. **"Reaches" is E <= D** (Paper 62's reading in record AM), not Ollitrault's 1-mHa tolerance; both are reported.
3. **Asymmetric compression.** FNO compresses only the Gaussian side. The Slater DZP is an uncompressed 24-function
   basis; an FNO space from a larger Slater parent would be the like-for-like comparison and is not run here.
4. **Molecule-specific information on both sides.** The FNO space uses water's MP2 amplitudes; the Slater DZP's
   polarization exponents were optimized on water's fc-CCSD (Paper 62). Neither is a transferable atomic basis.
5. **Classical cost is not priced.** The FNO space requires a full parent-basis RHF + MP2; Paper 62 compares qubit
   Hamiltonians only.
6. **Reference orbitals differ.** The FNO occupied orbitals are cc-pVTZ RHF orbitals (RHF 1.6 mHa below the Slater
   DZP's -76.055573); that RHF advantage is part of what the FNO space inherits.
7. **1-norm convention.** Ollitrault's 80% figure is a double-factorized 1-norm; Paper 62's and this record's is the
   Pauli-LCU 1-norm. Their percentages are not directly comparable to FN3.

## Wall time for scoring (measured on the controls)

- cc-pVTZ parent integrals: 1768 s (measured, C3). Cached to the scratchpad as `water_ccpvtz.npz` (91 MB,
  `FNO_CACHE`); if the cache is gone they are recomputed.
- fc-CCSD(T) at all 57 active orbitals: 100 s; Pauli count at 114 qubits: 4 s (measured, C3). At n_act = 23:
  about 2 s (C1).
- The full scan n_v = 1..53 costs about sum (n_v/53)^4 x 100 s, about 20 min, plus counting (under 2 min).
  **Total: about 20 min with the cache, about 50 min without.** Peak memory 5.5 GB (spin-orbital tensors at n_v = 53).
- aug-cc-pVTZ (92 functions; not on disk) would cost roughly (92/58)^4 x 1768 s, about 3 h of integrals, and the
  canonical CCSD(T) in `w.ccsd` would need about 8x the memory (about 40 GB, above this host's 34 GB); it needs
  the lean solver of the H-ring record. Not in this record.

## Disposition (scored 2026-11-28 against registration d5cd11a0; PM)

Scored run: `python debug/fno_baseline_driver.py score ccpvtz d5cd11a0...`, all 53 n_v rows C2v-pure (largest
symmetry leak 4.0e-10), output `debug/data/fno_baseline_score.log`. E(n_v) falls monotonically over 1..53.

| n_v | active | E - E(Slater DZP) (mHa) | qubits | Pauli terms | 1-norm (Ha) |
|---:|---:|---:|---:|---:|---:|
| 12 | 16 | +8.32 above | 32 | 25,473 | 309.3 |
| 13 | 17 | +3.51 above | 34 | 32,676 | 363.4 |
| **14** | **18** | **0.89 below** | **36** | **39,535** | **419.0** |
| 15 | 19 | 5.71 below | 38 | 48,334 | 486.6 |
| 53 (full cc-pVTZ) | 57 | 50.45 below | 114 | 3,983,652 | 7653.5 |

n\* = 14 natural virtuals (18 active orbitals). Under the 1 mHa tolerance n\*_1 is also 14 (n_v = 13 is 3.5 mHa short).

- **FN1 HELD.** 18 < 23 active orbitals (36 vs 46 qubits).
- **FN2 HELD.** 39,535 < 107,382 terms (0.37x).
- **FN3 HELD.** 419.0 < 706.3 Ha (0.59x).
- **FN4 HELD.** 39,535 <= 505,467.
- **FN5.** n\*_1 = 14, same counts; monotone: yes.

**Verdict: GO.** A frozen-natural-orbital space cut from cc-pVTZ reaches the Slater DZP energy on fewer orbitals,
fewer Pauli terms and a smaller 1-norm. The lower side of Paper 62's matched-accuracy bracket fails against this
baseline: at matched accuracy a correlated-orbital Gaussian space is cheaper than the Slater DZP on every count
measured here. Ambiguities 3 and 4 above stand and cap the reading: only the Gaussian side was compressed, and the
FNO space uses water's own MP2 amplitudes. The like-for-like follow-on (FNO from a larger Slater parent) is not run.
Paper 62 is deflated accordingly (PM, evidence-backed call under the 2026-11-27 delegation; reported to the PI).
