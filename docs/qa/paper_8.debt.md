# paper_8 — debt (SMALL findings, owed guards, completeness gaps)

Opened 2026-12-01 by /qa paper_8 loop run 1 (stopped at off-ramp 1 after L1 round 1).

## Held for the PI (off-ramp 1)

- **Eq. sw_exact prefactor and thm:failure.** The single-n model element is printed
  <S^A|-Z_B/r_B|S^A> = -(Z_B/p0) D^(n)(gamma). Z_B/p0 has the dimension of a length; carrying the same-centre
  potential through the rotation with the paper's own Eq. sturmian_orthog (<1/r> = p0/n) gives -Z_B (p0/n) D.
  thm:failure's LiH number rests on the printed form: +0.90 Ha. With the dimensionally consistent element the model
  diagonal is 5.02 - 3.17 - 9.50 = -7.65 Ha (the conclusion flips); with the genuine two-centre integral
  <1/r_A> = 1/R - (p0 + 1/R) e^{-2 p0 R} (= 0.33167 at LiH) it is +0.855 Ha, and since <1/r_A> < 1/R exactly the
  bound p0^2/2 - Z_B p0 - Z_A/R > 0 suffices. thm:structural is unaffected (any constant times D). Recommendation in
  the CHANGELOG v6.27.11 entry.

## SMALL sweep (edit bar: not opened by a LARGE fix this run)

- L206/L843/L871: p0 = 3.168 has no stated provenance (not sqrt(-2E_Li), not Z_A); thm:lih_beta writes
  p0 = sqrt(-2E_mol) without printing it.
- thm:failure "the basis does not bind that center" goes from a diagonal sign to an eigenvalue statement; the proof's
  last paragraph ("wrong spatial extent ... the molecular Sturmian is needed") argues the older, broader claim. (Part
  of the held item above.)
- L454 Runge-Lenz parity formula (-1)^{n-1+l+|m|}: the gamma = pi test checks unitarity only.
- L528 "unequal pole weights break SO(4) to SO(2)" vs L402 (the second nucleus breaks it); Delta_asym undefined.
- L579 Fiedler sentence states the Bader analogy without the [UNVERIFIED] tag its summaries carry.
- L666/L697 "origin of the sin gamma form factor in the current SW module": no derivation; "current" stale.
- L710 intermediate-value-theorem fixed point: limits and continuity not shown.
- L735 "All single-atom results are the n-resolved limit" (section title "Special Limit").
- cor:binding / abstract "binding would require beta_k(R)": the theorem shows sufficiency of R-independent blocks;
  rem:overlap_imposed names R-dependent same-centre blocks as another escape.
- cor:dual_p0 record numbers (H_1 = -2.6 Ha, p0 -> ~2.0) and its mechanism ("inherently delocalized") rest on one
  v0.9.34 run, no test.
- L1121 "Tracks BU-1/BU-1b tested this for helium": an atom cannot test R-independence.
- L1221 "no variant tested overcomes the fundamental tradeoff".
- L1400 / L90: `loutey_fci` (the atomic FCI paper) cited for the molecular LCAO/FCI-M material; no FCI-M bibitem.
- Section title / abstract "selection rules for sigma-bond formation" now rest on two D-matrix identities only.
- He table: the k of the Coulomb-Sturmian energies is unstated (the 1-norms are at 1.812); the standard FCI uses an
  optimized Z_eff (unstated); Sturmian Pauli counts (280 / 14,047) unregistered.
- Bibliography: keys Aquilanti1990 (1996), Aquilanti2001 (2003), Avery2006 (2000) carry wrong years in the key only;
  Biedenharn1981 content unverified; credit for the two-term identity (Avery's weighted Sturmian equation) unread.
- L85 "complete for single atoms" (one-electron); L317 p_R "momentum conjugate to R" is a definition; L1387
  "geometrically consistent"; L1405 "18 symbolic proofs" vs "checks".
- L1449 H2+ "machine precision" sits next to R_eq (Paper 11's machine precision is the energy; R_eq 1.9973).

## Outside this paper (PI-owned)

- CLAUDE.md section 3.5 guardrail row says Herbst-Avery-Dreuw 2019 is "cited for the cross-n overlap structure";
  the source has no two-centre overlap content and Paper 8 no longer cites it (C16 p8-herbst-cross-n-overlap).
