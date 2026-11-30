# Avery's molecular-Sturmian form vs the standard Hamiltonian: the cost comparison redone with one norm on both sides

**Registered:** 2026-11-30, before any LiH computation. PI-approved 2026-11-30 after /qa paper_60 run 3 stopped at
off-ramp 1.
**Prompted by:** /qa paper_60 loop run 3 (v6.27.2), L3 code check. Records L3 (LiH) and L3/L3_span (H2), all
2026-11-27, compared r = lambda_T p / lambda_H with lambda_T the ENTRYWISE sum |T_mu nu| and lambda_H the
identity-excluded Jordan-Wigner Pauli 1-norm. The two norms differ in kind. Entrywise sums count every matrix element.
Pauli norms let terms cancel. So the comparison over-counted the Avery side.
**Commit status:** committed alone, before the computation.

## What is already seen (declared, not blind)

During the QA run the PM rebuilt T for the H2 setup P (R = 1.4 bohr, N_b = 3, identity form) at n_orb = 2, 3, 4, 6,
8 and computed the identity-excluded Pauli 1-norm: r = 0.50, 0.35, 0.37, 0.16, 0.08. Nothing else under the new norm
has been computed: not H2 n_orb = 5, 7, 9, 10, not setups B, C, A, no faithful form, and no LiH point. For LiH the
PM computed only an encoding-free floor that uses norms including the identity term: r >= p^2 / lambda_H = 0.75 at
n_orb = 6. That floor does not bound the identity-excluded norm used here.

## The question

On the same orbital space, with the same kind of norm on both sides, is Avery's K x K secular matrix cheaper or
dearer than the standard second-quantised Hamiltonian for estimating the ground-state energy?

## Cost model (stated, not derived)

LCU / qubitization cost to energy precision eps is proportional to (Pauli 1-norm) / eps of the operator whose
eigenvalue is estimated. The identity term is excluded on both sides, because it only shifts the spectrum by a known
amount.

- **Standard side:** lambda_H as in the earlier records (identity-excluded Jordan-Wigner 1-norm, same orbitals, same
  k). Reused from the stored records, not recomputed.
- **Avery side:** M is the estimated matrix: T = T0 + T' (identity form), or N^-1 T (faithful form, the matrix whose
  eigenvalue is p; it is not symmetric). M is zero-padded to D = 2^ceil(log2 K). Then
  lambda_T^P = sum over non-identity Pauli strings P of |tr(P M)| / D. Precision eps in E needs eps / p in p.
- **Compared quantity:** r_P = lambda_T^P p / lambda_H, with p = sqrt(-2 E_electronic).
- **Reported, not scored:**
  - lambda_T^P with M padded by its mean diagonal instead of zeros;
  - the maximum column sum of |T|;
  - the floor (lambda_max - lambda_min) / 2 of T, which no encoding of T can beat. It is computed with T's padding
    eigenvalue excluded.
  - Each of these is also given as a ratio to lambda_H.

## Method

- **Avery side:** T is rebuilt by ONE call to `secular()` at the stored self-consistent energy, with no new solve.
  - LiH: `geovac/avery_molecular_sturmian_n.py`, R = 3.015 bohr, N_b = 4, with the energies of
    debug/data/lih_L2.json, n_orb = 3..6, both forms.
  - H2: `geovac/avery_molecular_sturmian.py`, setups P / B / C / A (tests/data/avery_h2_l3.json), n_orb = 2..10,
    identity form. The faithful form is run where the stored records give its energy.
- **Pauli 1-norm:** fast Walsh-Hadamard transform. For each X-pattern x, the vector v_b = M[b, b XOR x] is transformed
  over Z-patterns. |coefficient| = |WHT(v)[z]| / D.
- **Standard side:** lambda_H from the stored records. LiH uses k = 1.70 (record L3); H2 uses k_best per setup.

## Controls (run first)

- **S1.** The rebuilt T reproduces the stored entrywise norm (norm1, and norm1_NinvT for the faithful form) to 1e-8
  relative at every point. *Falsifier:* larger difference. If it fails, stop: the rebuilt matrix is not the
  recorded one.
- **S2.** The Walsh-Hadamard 1-norm equals the brute-force Kronecker route (all 4^q strings, explicit trace) to 1e-10
  relative, on (a) H2 setup P, n_orb <= 6, and (b) three random complex 3-qubit and 5-qubit matrices.
  *Falsifier:* larger difference.

## Decision rule (per system, per form; scored on r_P with zero padding)

- **AVERY-CHEAPER** if r_P < 1 at every n_orb.
- **STANDARD-CHEAPER** if r_P > 1 at every n_orb.
- **MIXED / CROSSING** otherwise. Report where r_P crosses 1.

The trend of r_P in n_orb (rises / falls / non-monotone) and fitted exponents are reported, not scored.
Matched-accuracy flags (energy gap > 20 mHa) are carried over from the earlier records unchanged.

## Predictions

- **P1 (H2, setup P, partly seen):** AVERY-CHEAPER, r_P < 1 at every n_orb = 2..10.
- **P2 (H2, setups B, C, A, unseen):** AVERY-CHEAPER in each.
- **P3 (LiH, both forms, unseen):** STANDARD-CHEAPER. r_P at n_orb = 6 lies in [3, 15].
  - Basis for the range: on H2 P, the Pauli-to-entrywise ratio was 0.09-0.17. Applied to LiH's entrywise
    r = 64, that gives about 6-11.
- **P4 (unseen):** for LiH, the floor ratio (lambda_max - lambda_min) / 2 * p / lambda_H exceeds 1 at n_orb = 6.

## What follows from each outcome (declared now)

- Paper 60 reports the symmetric figures: abstract, the cost-comparison body text, conclusion, criteria items 30-31,
  and the C21 keys p60_avery_lih_r_matched_low/high and p60_avery_h2_r10_nb3/4/5.
- The entrywise ratios are retired from the paper's claims. They are blocked in C21 as retired values and in C16
  wherever they are worded as a cost comparison.
- If LiH comes out MIXED or AVERY-CHEAPER, the "standard form is cheaper at matched accuracy" sentence is withdrawn,
  not hedged.

## Novelty status

NOT FOUND at L3 (2026-11-27). No re-search: the question is unchanged; only the norm convention changes.

## Disposition

(appended after scoring)
