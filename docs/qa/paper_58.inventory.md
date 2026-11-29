# Paper 58: claim inventory and source notes

Written by `/qa paper_58` loop run 1 (2026-11-28). The next run re-checks only rows whose sentence changed.

## L0a source notes (2026-11-28)

A fresh Opus citation reviewer read the primary sources: Pachucki arXiv:0905.1635v3 (all 14 pp.), Lesiuk–Moszynski I
and II (arXiv:1410.6112, 1410.6113), Peng arXiv:2607.25245, Marruzzo et al. arXiv:2509.12680v1, DLMF §30.3, and the
publisher abstracts of Roothaan 1951 and Silverstone 1967. The rest were checked against bibliographic records and
abstracts. 44 external bibitems: no fabricated work or wrong ID.

What the main sources cover:
- **pachucki2009.** Master integral with a single negative power of every distance (w1 = 0, no r12 exponential);
  second-order ODE in r, Eq. (29). Eq. (16) is first order in w1 (= Eq. (42)). Eq. (48) is the general r12 recursion,
  dividing by factors that vanish at the exchange point. Sec. VII: the exchange master f(r) = int_r^inf F^(-1)(r')/r'
  dr', Eqs. (62)-(63), with six Ei terms and logs and prefactor 1/(2(u^2-w^2)); Eq. (64) recursion dividing by
  (u^2-w^2)^2. Lines 416-418 and 453-463 CORRECT.
- **lesiuk2014a.** Coulomb and hybrid STO integrals. The overlap-like remainder is done by 1-D quadrature "to avoid
  severe digital erosion connected with the straightforward use of the alternative analytical formulae". The
  analytical formulae exist (also Barnett–Coulson 1951 Part II; Ruedenberg–Roothaan–Jaunzemis 1956, bibliographic
  level only).
- **lesiuk2014b.** Neumann expansion of exchange; the series is in general infinite and finite at beta = 0; explicit
  forms credited to Maslen–Trefry.
- **marruzzo2025.** Direct non-orthogonal JW gives up to M^3/M^6 strings; biorthogonal recovers M^2/M^4 "with a
  slightly higher overhead due to the increased number of one- and two-electron integrals".
- **grozdanov_solovev1991.** Dynamical adiabatic states, one-electron collisions, straight-line trajectories; O(4)
  enters in the separated-atom (crossed-field) limit.
- **thom2009, sundstrom2014.** NOCI over multiple HF solutions / state-specific excited determinants; neither is
  about fragment-native orbitals.

Non-CORRECT rows and their fixes (PM-verified against the quoted source text, fixed before L0b):

| line (before) | verdict | fix applied |
|---|---|---|
| 376-377 | OVERSTATED, **LARGE** (novelty claim its own source contradicts) | "we did not find its closed form stated" replaced by Lesiuk's own reason for quadrature; C16 `p58-hybrid-closed-form-unstated` |
| 383-384 | OVERSTATED (wording) | master integral described as Pachucki's (electron-nucleus exponentials, single inverse powers) |
| 606-611 | OVERSTATED (credit placement, W12) | iterated-integral form credited to Pachucki Eqs. (62)-(63); [SYMBOLIC PROOF] tag moved to the closed form and the non-membership argument |
| 794 | WRONG pairing | "Mulliken/Ruedenberg" -> "Mulliken/Roothaan" |
| 1090-1091 | OVERSTATED (mild) | hidden-crossings sentence restated to the source's scope |
| 1355-1360 | OVERSTATED | biorthogonal overhead in the source's words; "the cost moved, not removed" (our reading) deleted |
| 1456 | scope | NOCI cites attached to "non-orthogonal CI" only |
| 1460-1461 | uncited external value | the Clementi -161.12 comparison deleted; the converged-fit value carries the argument |

UNREADABLE (primary not reached; nothing upgraded on plausibility): sugiura1927 (formula content), artacho1991 ("not
Hermitian conjugates"), west_ruedenberg2013 (principal angles), solovev2005, huang2010 (15815 +- 5 cm^-1),
silverstone1967 (the odd-term family), ruedenberg1951 and mulliken1949 (record level), the pre-1960 classics
(curie1894, bethe1929, mulliken1930, mulliken1932, neumann_wigner1929, herzberg1950).

For the SMALL debt: Walji–Sentjens–Le Roy, JCP 142, 044305 (2015) gives NaH D_e = 15797.4(4.3) cm^-1, 10-18 cm^-1
below Huang 2010 and Chu 2018; the table caption calls Huang's "the primary spectroscopic determination".

## L0b claim inventory (2026-11-28; two fresh Opus claims reviewers, chunk A lines 1-760, chunk B 760-end)

MATCHES rows are recorded by line range with their backing in the two reviewer reports (summarized here): abstract
and introduction mechanism and census figures; the exchange-operator records EX, EXb, exchange_l1, exchange_d_pp;
the l <= 2 panel; master weight f0; the decided (AA|BB) block; the decompactification front; DLMF dictionary;
coherence two-orbital limits; Obs. 4/5; NaH table and fixed-R figures; QFD; closed-form H2 E(R); Scope non-claims.

Non-MATCHES rows, verified by the PM against the text and backing:

| id | line (before) | verdict | grade | disposition |
|---|---|---|---|---|
| A1 | 46 | OVERSTATES (abstract "settle ... necessary"; body settles the untransformed route) | LARGE | fixed to the body's scope; C16 `p58-overclaims-loop1` |
| A3 | 52-53 | UNBACKED headline maxima 0.80 Ha / 0.52 | LARGE | BUILD (test owed, L2) |
| A12 | 245-257 | reported UNBACKED | -- | not a defect: backed by `debug/archive/misc/poly3_genuine_polyatomic.py` + `debug/data/poly3_genuine_polyatomic.json` (7.38, 1.40, 10.0, 8.77, 2.46, 106.27 all match); claim-matrix row 614 OWED migration |
| A24 | 731-737 | OVERSTATES the obstruction (nonzero entries certifiable by bounded evaluation) | LARGE | fixed; synthesis twin fixed; C16 |
| A25 | 750-751 | OVERSTATES ("unconditional" against its own conditional backing) | LARGE | fixed; synthesis twin fixed; C16 |
| L1 | 1333-1339 | OVERSTATES ("never possessed"; "mis-posed") | LARGE | fixed to the abstract's "at least partly already owed"; C16 |
| L2 | 1028-1036, 1689-1691 | CONTRADICTS Part (iii) limits (corollary unscoped) | LARGE | scoped to cross-centre continuous labels; Scope restatement fixed |
| L3 | 1537-1538 | UNBACKED/false ("qubit register only ever represents a truncated space") | LARGE | replaced by "such as a few-determinant ansatz"; C16 |
| L4 | 914-917 | OVERSTATES (Thm 1(ii) "every admissible l couples") | LARGE | "generically in R (zeros only at isolated R)" |

SMALLs fixed inside opened units: A5-A7 abstract (D_e caveat not added; 195/195 scoped; [OBSERVATION] on the Lowdin
reading), A16, A17, A18 (four loci "reads as apparent"), A19, A20, A26, the census-maxima history note, S3, S5, S6,
S7 (electronic label), S16, S17. All other SMALLs (A2, A4, A5 D_e caveat, A8, A9-A11, A13-A15, A21-A23, A27, S1,
S2, S4, S8-S15, NITs) go to `docs/qa/paper_58.debt.md`. Upgrade candidates logged there: A24 certified evaluation
of the cross-class entries; A20 s-type hybrids decidable; A9; (AA|BB) DECIDED row in tab:backing.
Criteria note: headline 2 freezes "0.19-0.80 Ha" as a range; the paper states maxima. Re-frozen (see done file).

## L0b scoped re-inventory (2026-11-29, loop run 3; one fresh Opus claims reviewer; the 33 hunks changed since loop run 1 + absences + later records)

MATCHES: 79 rows across 25 touched paragraphs (abstract x4, generation-2 bullet, decided block, seed independence,
Gaussian corroboration, Thm 1 and proof of (ii), prior art, front criterion, Obs. cost_conservation, NaH table text, QFD,
Scope). NaH fixed-geometry percentages recompute from test_paper58_nah_ladder.py; 63.5% matches Paper 17.

Non-MATCHES, verified by the PM:
- A7 (l.691) OVERSTATES, LARGE, fixed: the Gaunt-zero row lost its "forced" disclosure in run 2
  (test_paper58_zero_gaunt_zeros_is_forced_not_measured asserts no m-conserving quartet of the basis is Gaunt-forbidden).
- A11 (l.881) OVERSTATES, LARGE, fixed: "no symmetry forces" -> "the molecular symmetry group forces no" (Thm 1(ii)).
- B-a (abstract l.101, body l.1405) LARGE under W5, fixed: the NaH demonstration carried "minimal-basis" only in a caption.
- B-e: W2's "small-system line" was deleted in run 2; W2 re-frozen to the Scope distinction (standing rule).
- SMALL to debt: A3 (swap Pauli ratios and mechanism untested), A24 ("every integral" at 1e-61; exchange only),
  B-b (abstract QFD no credit), B-c (Thm 1 no inline tier tag), B-d (Scope/Intro mechanism without credit), NITs.
- Source-note correction (run 3, round 3): silverstone1967 is not UNREADABLE for the odd-term family; loop run 2's L3 citation
  check confirmed it from the source text (CHANGELOG v6.24.0). The round-3 UNBACKED on l.398 was rejected on that record.

## Run 4 L0b (2026-11-29; scoped to the run-3 L1 hunks, 13 paper + 4 synthesis, plus absences and later records)

35 rows MATCHES. Non-MATCHES rows, verified by the PM:
- l.1125 heading "analytic, with a bounded rate" and l.1178 "rate-bounded interpolation": OVERSTATES (the note, l.1186: the
  bound is verified numerically on the oblate branch, on the grid) -> LARGE, fixed (heading "The continuity is analytic.";
  "what happens between them is analytic in $c^2$").
- l.1138 "Three consequences ..., all verified against the solver": CONTRADICTS (four items; the analyticity item is a
  citation) -> SMALL in the opened unit, fixed ("Four consequences follow:").
- l.1384 "supplying genuine end-to-end integrals should bind NaH": OVERSTATES (basis changed too, l.1403) -> LARGE, fixed
  (names the basis).
- tab:nah caption "minimal-basis error": CONTRADICTS the seven-orbital label -> SMALL in the opened unit, fixed.
- Abstract l.113 "the diatomic integrals are made quadrature-free": absence (sec:qfd l.1590: the closed forms are classical)
  -> LARGE, fixed ("evaluated quadrature-free from their classical closed forms").
- l.1234-1242 front residuals: UNBACKED as stated (registry-only; test bar 0.01 vs printed 0.006) -> SMALL, debt (test owed).
