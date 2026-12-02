# Paper 60 — QA debt

Created 2026-11-22 by /qa paper_60 FULL #3 (unseeded). Edit bar: SMALLs are fixed in one scheduled sweep, not inside
a cert cycle. Line numbers are the pre-remediation snapshot (HEAD 5b1dfd63); search by quoted text.

## SMALL sweep (FULL #3, 2026-11-22)

Owner, atomic half (l.1-740):
- Abstract l.29-31 and Conclusion l.1679-1680: "over every basis we can compute, and more slowly as the basis grows" /
  "increasingly so" is false on the full-shell family (local slope 0.867 -> 0.911); scope it to the fixed-l_max rule.
- l.438-444: "one of them supplies an external test of Eq. (scale_lock)" (a relayed consultation is not a test);
  l.396-408 measured posing costs sit under an [ESTABLISHED, from Avery] tag with no [MEASURED].
- l.87, l.527-529: the s-only exponent 0.73 "on matched windows" names no window (window-naming rule).
- l.48-49 and l.408-410: "a ground-state pathology rather than a property of the method": the posing cost is nonzero
  at all four roots and the 2^1S floor is above chemical accuracy; "largest for the ground state" is what is shown.
  Headline 11 uses the same wording: PI item.
- l.518: "Neither T' grouping is superlinear" with local slopes above 1 below K~37 and K~91 (the second inside the fit
  window); l.522-523 the 64.9% -> 57.0% share is diag(M), not T0 (T0 alone is 73.9% at K=74).
- l.542-544: the T0_closed "local" values 0.709/0.705/0.662/0.603 are chords over unstated windows (local: 0.708,
  0.703, 0.640, 0.598; the 74-164 fit is 0.7061).
- l.623-625: the free-scale K^2.75 depends on the whitening (Cholesky 2.76, canonical 2.11); add the caveat.
- l.656: query count ~2x10^5 fits ||M|| at K=164 while the gaps are from K=452 (~5x10^5 there, unverified).
- Tier: the bare -4 Ha and the 1s^2 value -729/256 are exact (SYMBOLIC), tagged [MEASURED] (upgrade).
- Upgrade: the Sylvester count plus Hylleraas-Undheim-MacDonald proves every isoenergetic root k bounds the
  exact (k+1)-th 1S level; state it (the 2^1S/3^1S numbers rest on it).
- NITs: l.85 "computed range K=74-164" is the fit window; l.490 "every exponent ... for helium" (only the atomic
  1-norm ones); l.625 "5x10^3 at K=136" no referent; l.672 "free-floor"; l.684 "below" -> "above"; l.713 "fixed-size";
  l.231 "worst" of two; l.387 add \eqref to the proof; l.1694 "the open question" (several); l.1691 uncited
  "always been strongest".

Owner, molecular half (l.741-1750):
- l.1198-1199 and abstract l.106-108: "no preconditioner of that kind exists ... the reason is exact" is proved only
  for centre-block-diagonal P; the per-l / per-shell / band-Toeplitz / deflation legs are measured, with NO test
  (re-measured by the code reviewer: they hold). Scope the wording and add a test (coverage gap, load-bearing).
- l.1228-1233: canonical orthogonalization "through 36 functions per center", "undropped exceeds 10^15" (past the
  ~1e14 float floor), "thresholds 1e-2..1e-4 stall" are driver-backed; test covers N=5, tau=1e-2 only. Loss at N=6
  is ~1.0e-7, not "below". Per-l tri(1,2,1) makes cond 2-5x WORSE; "constant factors at most" hides the direction.
- Abstract l.108-109: canonical-orthogonalization remedy carries no Avery credit and drops "threshold must fall".
  Citation reviewer: Avery's PhD thesis (averyphd sec. 14.1) states the small-R overcompleteness of the
  Shibuya-Wulfman pencil directly and gives a K-formulation remedy, not eigenvector phasing; cite averyphd there and
  check the avery2013/avery2017 "phasing out" wording against the books (PI item, Avery-facing).
- Abstract l.128: "removes the conditioning cost outright" -> the depth/kappa goes flat, the penalty goes n^3 -> n.
- l.1556: "at the sweep's N=12, d_inv 862->17" is N=10 (N=12 gives 1234 -> 22).
- l.1166 vs l.1431-1450: water N convention (N = 3n vs 2n) undeclared; N^3.79 window (N=24..192; 3.62 on 12..192)
  and l.1305 "N^1.85 on this window" unnamed; l.1439 "independently" is the same construction.
- l.1297-1298 + abstract l.124: gerade 10^3-10^4 excludes the table's own 1.8x10^4; l.1302 "~4x the SW prefactor"
  is a cond ratio (prefactor ratio ~9.2); l.1316-1317 least eigenvalue bounded by 0.783 (2.555 is the cond).
- l.1497 vs l.1547: "constructs it" vs "not laid out here" (the circuit is cited, not constructed).
- l.1379, abstract l.138, conclusion l.1722: "locality cost is capped" reads as bounded; b grows 27 -> 141.
- l.1561: [MEASURED] probes backed only by CHANGELOG v4.105.0; l.1556/1559 large-R and Gaussian figures untested.
- l.1649-1654: the shortcut's p_kappa = 2k vs sqrt2 k and the R->inf / R->0 validation have no test.
- Abstract l.123-124: Gaussian 10^3-10^4x drops ratio-2 scope and "production Gaussian absorbs the overlap" (l.1308).
- l.1300 "~N^6" vs tracked N^6.30 / ratio-3 N^1.54 (done.md branch criterion 4 debt; matrix row 412 pins 6.3/1.57).
- Abstract l.140/135 tier tags (the [OPEN] at l.135 heads measured sentences). l.140 fixed by FULL #3.
- l.745 "bounded" M; l.1056-1060 "is why" before "not settled"; l.1153/l.120 "flat at ... 2.555" is a limit/bound;
  l.1154 "~2x" vs abstract "~60x" unreconciled; l.1204 partial translation-reading credit (NITs).
- Appendix A: l.1758-1759 n/a is the peak only for nodeless orbitals (s lobes reach ~2n^2/Z), so the factor 3 is
  ~1.5x for s; the guard test_peak_radius_is_n_squared_R_nu asserts only the algebra. l.1766-1768 fixed-domain
  figures, "c=1 falling", "+-0.001 / 1e-4", "2.7% at n=14" unbacked; the 2.15e-7 domain (l_max=1, n_max=8) unstated.
  l.1759 drops 1/p_kappa. l.1775 version-chronicle sentence (de-versioning).
- Upgrades: Acks omit the SW-metric symbol identification and the qubit price (headlines 27, 14); abstract l.125
  [MEASURED] -> [SYMBOLIC + MEASURED] for non-compounding; the (u,+-v) lemma needs only identity intra blocks (also
  proves uniform banding useless for H2+ s-sector).

Citations (all OWNER, SMALL):
- liang2022 / baek2023 (l.185, l.761): neither uses block-encoding; reword "the metric conditioning that
  generalized-eigenproblem quantum solvers must handle".
- lowchuang2019 for Q ~ (pi/2) lambda/eps (l.1253): add Babbush et al. PRX 8, 041015 (2018) / Berry et al. / Poulin.
- averyphd also contains the own-centre-weighted SW nuclear-attraction form (14.1.13): add it beside avery2017.
- NITs: avery2017 is dated Jan 2018 on the flyer; avery1989 single-author; Boettcher-Widom hypothesis is on b's
  coefficients and the OTAA volume is 2006; slater_koster1954 Loewdin link unverifiable.

Code and tests:
- tests/test_sturmian_exact_slater.py imports debug.* (the exact-route backing of the l.728-733 "two independent
  routes on every leg" assurance and of eq:T0_closed); only a K=9 cross-route test exists. Promote the exact route
  to geovac/ and add a cross-route test at a published K (coverage, load-bearing).
- Guards on truncated domains: test_paper60_lgt0_angular_correlation_and_sublinear (R=70 at n_max=6),
  test_sturmian_secular::test_onenorm_sublinear (60-bohr, band accepts retired 0.842),
  test_paper60_split_is_box_sensitive_and_ordering_is_not asserts the 60-bohr p_off > 1.0; geovac/sturmian_secular.py
  R_MAX = 60.0 default is the retired box.
- test_state_dependence_at_largest_computed_basis_k452 leg (b) omits the p^-1 prefactor (discriminates a builder bug).
- Loose tolerances: eq:pw off-diagonal < 2e-3 vs prose 1e-6; cond(S) +-25%; eq:blowup bands +-0.2-0.3; H2+ band
  -1.11..-1.02 vs 1.3%; n_orb^2.2 band 1.9-2.6; sigma_law window 1.70-1.95 on N=4..24 (registry window N=12..16).
- No test: T' independence of p_kappa (verified 1.8e-8); local-slope sequence, Z-dependence, eq:sublinear_split
  values and crossings; cond(S) 23.5/56.3; posing-cost K-trend; 1.64 mHa; 58%; obstruction fixed-R/fixed-S numbers;
  non-collinear M=3 in general (water only; scalene/equilateral re-measured bounded); tau off-diagonal weights.
- Registerable now: the water 19.9 -> 698 N^1.97 probe IS tracked-reproducible (done.md debt note is stale); the
  sigma-basis cond ladder is reproducible quadrature-free (pin it).
- geovac/sturmian_secular.py l.39-41 docstring "exhibit its ill-conditioning" (zombie of p60-l2-metric-diverges;
  C16 does not scan geovac/ for it); l.4 "three" claims lists four.
- docs/claim_test_matrix.md rows 687-689 point to debug/ paths now under debug/archive/; row 699 repeats the App. A
  peak premise.

Synthesis and map (SURFACE, SMALL/NIT):
- Synthesis l.935-936, l.1057-1058, l.1274-1276: the cross-n binding mechanism and "algebraically" are Paper 8's
  (cor:binding), not Paper 60's; cite Paper 60 only as "exhibits binding" (check Paper 8).
- Synthesis l.911 "basis-independent" (s-sector), l.916 n^3 -> n drops [RESOURCE MODEL], l.925-927 omits the
  canonical-orthogonalization remedy.
- Map l.130 "no overlap matrix and no outer energy search" (say for atoms); l.186-190 / row l.293 phasing-out drops
  its price and "within 1e-7" should be "accuracy loss below 1e-7"; l.160-161 "we did not find the upper bound in your
  books or theses" overstates the basis (a consultation; theses inaccessible); l.248-249 tied-scale phrasing.
- Map l.185 could add the measured per-l / band-Toeplitz leg (upgrade).
- viz/public/papers/paper_60_sturmian_secular_quantum.html is a stale web copy (PI-gated public layer).

Self-check additions (FULL #3):
- The [INTERNAL THEOREM] tag at "Where the floor comes from" covers the eq:W_diagonal step, which the body frames as
  Avery's potential-weighted orthogonality; scope the tag to eq:scale_lock and the bound. Headline 11 lists W_diagonal
  under [INTERNAL THEOREM] (criteria re-freeze, PI item).
- Headline 3 ("unreachable at any K or selection") is now stronger than the corrected paper ("within computed
  families"); re-freeze (PI item).
- Branch criterion 2 ("Molecules are polynomial, and the paper must say so") reads against headline 10 (OPEN);
  re-freeze as "the one measured molecular 1-norm (Loewdin CI) is polynomial and the paper says so" (PI item).
- Owner tension: Conclusion l.1681-1685 says the sublinear growth "is paid for by an accuracy floor", while l.624-626
  says the sublinearity belongs to the growth rule and only the advantage over a freed scale comes from the lock.
  papers/INDEX.md row 112 follows the Conclusion ("paid for by an accuracy floor").

## /qa paper_60 loop run 1 (2026-11-24, v6.14.x)

### L0a sources first: open items (SMALL)
- avery1989 (J. Avery alone, hyperspherical harmonics) cited at l.158 for "the generalized-Sturmian method of Avery
  and Avery"; drop it there or call it hyperspherical background.
- l.288, 774, 804, 842: avery2017 substance also confirmed in averyphd (Ch.6; Eqs. 14.1.13-14.1.18); add averyphd.
- The in-out / split-shell account credited to Avery (body ~l.395, ~l.611, ack, Avery map l.158, l.327) is in no
  readable Avery text; source is a PI-relayed source with book access (2026-09-08). PI ITEM (Avery-facing).
- Uncited "classic" / "standard" / "always been strongest" (l.~1300, ~1546, ~1671); "apparently novel quantum secular
  equation" (Conclusion) unscoped to the triple.
- Metadata: BDGY journal version (SIMAX 41, 199 (2020)); Boettcher-Widom OT volume; rokob2008 issue/pages; 15
  first-page-only page ranges; Monkhorst-Jeziorski title "or many-center" vs CHANGELOG/P63 "and multi-center", and
  l.284 "verified at source" vs CHANGELOG "verbatim strings remain unread".

### L0b inventory: SMALL / NIT / UNBACKED, not fixed in-cycle (edit bar)
UNBACKED [MEASURED] figures (disposition owed: BUILD where cheap, else TIER or DELETE; none load-bearing):
- l.~472 Z = 1/2 and Z = 30 window exponents (0.947, 0.717); l.~464 "c K^p log K fits an order of magnitude better,
  for every norm family"; l.~504 T0 share 64.9% -> 57.0%; l.~316 "diagonal to ~1e-6" (test asserts 2e-3);
  l.~1215 kR = 8 "1.2 -> 3.3e9"; l.~1195 soft vectors "none more than 75% one l"; l.~1541 Gaussian "~2e3" at large R;
  l.~1613 (AA|BB) "~1e-4 at R in {1.4, 2.0, 3.0}" (test: 3e-3, R = 1.4, 2.0); l.~1643 <1s|1/r_B|1s> to ~1e-4;
  l.~1755 exponents to +-0.001 / 1e-4; l.~1763 "2.7% of its norm"; l.~1633 non-interacting limit (record only);
  l.~1585 "8x, 9x" (test pins only orderings); l.~290-302 H2+ 3- and 15-function and R = 8 values.
CONTRADICTS / OVERSTATES (SMALL):
- l.~1243 "lambda_eff = k_max ~ 1.7" vs the sigma_g root 1.475 in the same sentence (caption Q ~ 2.5e3 follows);
  verify against the driver.
- l.~1298 "least eigenvalue bounded below by ... 2.555" (2.555 is the condition-number limit; the eigenvalue -> 0.783).
- l.~1538 "the sweep's N = 12" (test uses N = 10).
- l.~1478 "the rest of this subsection constructs it" (it constructs B, not the encoding).
- l.~845 cond(S) N^1.85 "essentially the same rate as" L2 N^1.71: different objects (two-centre SW vs one-centre L2).
- l.~850 "all three cross-check ... to ~1e-10" while the 2D grid is at 1e-3 (l.~827).
- l.~1131 "cond(S) -> 1 rapidly ... L2 cannot follow": at fixed basis only (eq:sigma_law grows with n at every R).
- l.~1043 / l.~1059 "known in a stronger form" / "confirms a theorem" vs the same paragraph's "does not put our
  matrices inside it".
- l.~829 "within-center disaster" vs Sec. obstruction's "ordinary, not ill-conditioned".
- l.~1125 "mitigated, not dissolved" vs l.~1335 "too pessimistic on the conditioning axis".
- l.~186-189 Introduction "depends entirely on how the basis is posed" (align with the growth-rule statement).
- l.~709-714 "all values ... two independent routes ... every leg" (two routes recorded for p60_onenorm/T' only).
- l.~245-247 "cond(S) ~ 0.12 K" vs 4.07 at K = 10 (affine, not proportional).
- l.~501-503 "Neither T' grouping is superlinear" vs local slopes > 1 below K ~ 91.
- l.~407 / abstract / Conclusion "a ground-state pathology rather than a property of the method" (posing cost is
  non-zero at every root; criteria #11 freezes the wording).
- l.~618-620, abstract l.~49, l.~689, Conclusion "costs the same" (block-encoding only; state-prep differs, l.~638).
- l.~1666-1669 Conclusion floor "6.8 mHa" is the K = 452 error, not the floor bracket; the 4.3/3.0/2.6 are posing costs.
- l.~1671 Conclusion "a real operating point" drops the body's [OPEN] state-preparation question.
- Conclusion axis list omits the amplitude floor and the Avery credit for dropping redundant directions; abstract /
  Conclusion uncredited: canonical orthogonalization (Avery), l-sparsity (Loewdin / Slater-Koster), band-Toeplitz
  (Serra), translation reading (Shibuya-Wulfman); missing tags on the scale-lock iff and "apparently novel".
- Sec. quantum l.~740 "cost risks absent in the atomic case" drops the scale-lock qualifier (exact != accurate).
- Title main clause "Block-Encodes Without a Metric" unscoped (atoms only; subtitle scopes it).
- Retraction markers [retracted ...: p60-l2-metric-diverges] (l.~244) and [...: p60-tprime-superlinear] (l.~716) are
  plain text and print in the PDF.
- Non-paper: numeric_registry p60_window_richardson_pi2 says "two routes" (paper: a change of representation);
  test_paper60_kms_attribution.py l.117 docstring "stationary phase"; test_paper60_sigma_law docstring window.
- NITs: l.1249 N = 20 (test N <= 16); l.1347 "exactly where it was"; l.1496 "exactly"; l.1683 "excited/ungerade";
  l.1739 r_pk (p_kappa = 1 implicit); l.920 "switches on exactly"; l.1012 "exactly orthogonal"; l.1079 "predicts";
  l.1020 sqrt(pi) "M2-side" tag; l.1040 "measured position"; l.929 N = 16 (test from 32); l.473 "every exponent";
  l.336 "never present"; l.230 "the worst"; l.219 "sublinear-vs-superlinear contrast"; l.665 "below" -> "above";
  abstract "uniformly better", "2.555 independent of basis size" (a limit), "N^1.97" (1.96 for this construction),
  "validated two-center CI" without the toy qualifier, [OPEN] tag placement.

### L1 round 1 (2026-11-24): 3 OWNER-LARGE (growth-trend scope, pre-existing + one fix-introduced inversion; floor
"ground-state pathology", pre-existing; tab:resource outer loop over k, pre-existing), fixed + C16
SMALL / UNBACKED logged:
- l.~376, l.~541 "not a deficiency of the span" / "neither angular truncation nor the span": free-scale CI over the
  same span still 1.28 mHa above exact at K = 130 (lock carries ~83%); "dominantly the lock".
- Sec. quantum l.~743 "a single figure of merit, the 1-norm" (state-prep and precision costs, l.~629-641); omits the
  floor and the growth-rule qualifier.
- Introduction l.~184-188 "keeps lambda bounded" (it grows as K^0.82); "depends entirely"; "cheap" omits the floor.
- Abstract l.~64-71 Q^3.3 vs Q^1.2 drops the owner's "controlled s-sector helium construction" scope.
- Abstract / title / Conclusion omit the metric-free molecular fixed-S posing (l.~286-303), which pays in accuracy.
- Conclusion open question stale vs body l.~677-685 (Fock mapping; second OPEN on state-prep dropped); Conclusion
  omits the molecular N-electron OPEN status and the polynomial lambda (branch criterion 2).
- Conclusion "reframes the on-device-generation intuition ... into a characterized boundary" (loading never measured).
- l.~163-164 Papers 58, 59 cited for the graph reading of the angular skeleton (home: Papers 0/7).
- Abstract lead paragraph carries the scale-lock iff and measured numbers without inline tier tags (C3).
- UNBACKED: l.~168 I/O bottleneck (uncited); floor brackets [6.47, 6.62] / [1.647, 1.676] values driver-backed
  (matrix PARTIAL); l.~708-712 "two independent routes ... every leg" (no tracked closed-form Slater route found);
  l.~787 full-V0 intra block 1.16 (no tracked code or test; C8.13 relies on it); l.~1642 lambda ~ n_orb^2.2 (no test
  measures it; C17 checks only consistency); l.~1209 canonical orthogonalization "through 36 functions" (test: 15);
  per-l / per-shell / band-Toeplitz "through 21 functions" (no test); l.~1541-1563 probe paragraph (driver-only,
  drivers archived) tagged [MEASURED]; l.~1146 water probe extras (R^2, 19.9 -> 698, 1.12x, c_sym, PR ~ 7, Woodbury).
- l.~1568-1571 molecular-Sturmian equation "standard" while two-centre T0 is p_kappa-dependent (l.~1626): standard in
  the no-metric sense only; l.~1632 "diagonal-T0 structure does not transfer" unscoped (Avery's form keeps T0
  diagonal; abstract carries "in the configuration-scaled form").
- l.~1593-1599 decompactification front "fixes" / "only through screening": Paper 58's "at the one-percent level" and
  "s-only, two electrons" scope dropped; [MEASURED] is Paper 58's.
- l.~1645 "large-R measured on the s-sector only" vs sigma-basis large-R (l.~1213); list omits the preconditioner.
- l.~1250 "register halved" (dimension halved; one qubit saved); visible retraction ids in prose (l.~1025).
- claim_test_matrix row 700 full-shell slopes 0.849 -> 0.911 vs paper 0.867 -> 0.911.
- Upgrade candidates (strengthening = PI): the [OPEN] "any V_0 preserving the Fock mapping" may be answered by the
  Fock rigidity theorem (Paper 23 / Paper 24 Thm 3) -> WALL with a named mechanism; the weight-insensitivity is
  measured on the actual non-tau, non-banded matrices ("confirms on our matrices the analogue of a known tau result").

### L1 round 2 (2026-11-24): 4 OWNER-LARGE, all pre-existing ("opposite of the naive inflation" across axes;
rank(PD_2P) "full rank M-1" false for M >= 5 / coplanar M = 4; abstract "removes the conditioning cost outright";
two-centre obstruction without "configuration-scaled form"), fixed + C16. Count 3 -> 4: the one allowed rise.
SMALL / UNBACKED logged:
- l.~385-388 [INTERNAL THEOREM] bound stated before eq:scale_lock with "E_iso is the lowest root" as premise
  (C8.16; contradicts l.~596); l.377-407 duplicates l.582-614.
- l.~615-617 "it is free ... only the delivered accuracy differs" vs state-prep cost l.~635-641; l.~635 "modest"
  vs l.~682 [OPEN]; Conclusion "real operating point" takes the stronger side.
- Abstract l.~99 "uniformly better than L2" (one basis size; exponents 1.85 vs 1.71 would cross near N ~ 50).
- Abstract "dropping the redundant directions ... is what works" drops the owner's "threshold must fall with the
  basis".
- l.~432-441: "102 isoenergetic configurations ... [avery2006]" and averyphd's "different generalized Sturmian basis":
  both Avery's words (averyphd reprint p.12); cite averyphd at the first quote too.
- UNBACKED: l.~438 "1.64 mHa at K = 100"; l.~529 "6.78 mHa at K = 514"; l.~429 "58% omit 1s^2"; l.~184 plane waves
  "pay a large lambda"; Conclusion "literature has always been strongest".
- Large-R paragraph l.~1535-1539: N = 12 vs test N = 10; "R = 1.4 larger still" inference; Gaussian "~2e3" unbacked;
  no inline s-sector scope.
- l.~1568-1585: "molecular Sturmians" names both Avery's exact molecular Sturmians and the Galerkin S_SW eigenvectors.
- Acknowledgments' own-results list omits the T-H identification, the l-vs-m application, the flat limit, the
  amplitude floor and direct encoding (filed under "smaller observations").
- Conclusion omits the amplitude floor (end-to-end O(n)) and the eigendecomposition cost of dropping directions.
- tab:resource caption: Q common to "every row" includes the atomic row (different lambda_eff).
- Test-side: tests/test_paper60_sturmian.py l.650 comment and test name
  test_paper60_manyelectron_metric_does_not_compound carry the withdrawn C8#8 reading (rename owed).
- NITs: abstract "4.28x above chemical accuracy" wording; abstract "removes ... cost outright" companion fixed;
  l.391 "postings"; l.723 "pure-number matrix M" (only T' is); l.1250 "previous paragraph" (other section); abstract
  [MEASURED] on a derived {0,2} sentence; abstract KMS sentence drops the hypothesis caveat; "The cheap rule also
  carries an accuracy floor" (the floor is the lock's).

### L1 round 3 (2026-11-24): 2 OWNER-LARGE, pre-existing (unscoped "fixed rank-(M-1) rotation removes it", missed by
the round-0 family sweep; Conclusion "a real operating point" vs the body's [OPEN]) + 1 SURFACE-LARGE ("the overlap
metric never disappears", stronger than Paper 58 obs:cost_conservation), fixed + C16. Rounds 3, 4, 2.
"Molecular Sturmians" naming at l.~1585 graded SMALL (l.~795 defines the term as exact) and fixed in the opened unit.
SMALL / UNBACKED logged:
- l.~1282 "~4x the SW prefactor": test_paper60_owed_guards.py says ~4.2x is the condition-number ratio at N = 16;
  prefactor ratio ~9.2.
- l.~1464-1494 route table: the alpha column mixes ||S^{-1/2}||, ||X|| and the encoding subnormalization of G; the
  n^3 -> n^2 -> n middle rung rests on it (verify against test_paper60_direct_encoding.py).
- l.~1572 "T' pure numbers are lost (see below)": the text below shows only T0 losing diagonality.
- l.~1333 / l.~1357 / Conclusion: "not dissolved" narrowed to two axes; the amplitude floor (alpha ~ n) is the third
  surviving cost (abstract carries it, Conclusion does not).
- Abstract l.~144, body l.~1643 lambda ~ n_orb^2.2: no measurement (the backing test is a 2-orbital CI); the
  acknowledgments' "headline numerical claims validated against ... a regression test suite" is stronger for it.
- Acknowledgments list eq:scale_lock as ours; the forward direction (kinetic cancellation at the isoenergetic E) is
  Avery's construction; narrow to the "iff" and "the lock is not the variational optimum" (verify vs averyphd).
- l.~395-407 and l.~608-614 near-duplicate paragraphs; the first carries measured posing costs under
  [ESTABLISHED, from Avery].
- l.~244 "the same point" (registry: N = 8, K = 100); l.~659 "every window" lists 3 of 21.
- NITs: "only for a non-collinear M=3 or a non-coplanar M=4" (M=2 trivially too); BDGY "l=2" collides with angular l;
  abstract n^3 -> n is M = 2 / H2+ only; l.~47 "because" does not support state-dependence; l.~50-54 floor vs posing
  cost in one sentence.

### L1 round 4 (2026-11-24): 3 OWNER-LARGE (two fix-introduced: "leading-order derivation" left by the L0b fix, and
the Conclusion calling K = 452 errors "the floor"; one pre-existing: "uniformly better than L2"), fixed + C16,
UNREVIEWED. Rounds 3, 4, 2, 3: second rise, loop stopped at the non-convergence off-ramp (no verdict).
SMALL / UNBACKED logged:
- l.~376 "converging toward the exact -2.90372 Ha" vs l.~527 "does not converge to the exact energy" (W6).
- Abstract l.~37 / Conclusion: the floor attributed to the cheap growth rule (it is the scale lock's).
- Abstract l.~72 "[ESTABLISHED, from Avery] ... removes this obstruction for atoms" (the 1-norm result is ours).
- Abstract / Conclusion "none of the preconditioners tested helps" vs owner "constant factors at most".
- Abstract l.~30 "over every basis we can compute": slopes reported from K = 35 / 100 only.
- l.~1362 / l.~1376 [MEASURED] on symbolic arguments (under-tier; upgrade); l.~1366-1370 "What is ours ... symbol
  point" (p plays the RBF shape parameter's role; narrow to the Toeplitz-symbol identification); l.~1383 orders
  "4, 6, ..., 2(M-1)" tested only to M = 4; "only for a non-collinear M=3 or non-coplanar M=4" excludes M = 2.
- l.~1040-1057 "known in a stronger form" / "confirms a theorem" vs "does not put our matrices inside it".
- Abstract / Conclusion / l.~1247 gerade constant "flat at ... 2.555" (a limit; table 2.383 -> 2.554; kappa 2.3).
- tab:resource: atomic row is the kappa = 1 counterfactual, not an H2+ calculation; "10^3-10^4" vs 1.8e4; ratio-3
  N^1.6 vs tracked 1.54; l.~1478 "constructs it"; l.~1618 why Avery's diagonal-T0 route does not escape is unstated.
- Conclusion "Two questions stay open" lists atomic questions only (molecular N-electron OPEN and n_orb^2.2 absent).
- Upgrade (strengthening = PI): Fock rigidity (Paper 23, [PRIOR ART]) may close the [OPEN] V_0-shape question.

### Rule change + loop resumed (2026-11-24, v6.15.0, PI-directed)
PI: a +1 step is a fluctuation, not a rise. Under it run 1 (3, 4, 2, 3) never rose; the loop resumes at round 5.

### L1 round 5 (2026-11-24): 1 OWNER-LARGE (fix-introduced residue: eq:sigma_law still "derived" at l.869-877,
l.1284, l.1542, with "+o(n^{-2})" beside "remainder not bounded"), fixed (equation now "\simeq", "reads 2",
"leading-order reading"); C16 `p60-sigma-law-exact-derivation` widened; topic_to_paper_lookup "exponent exactly 2"
fixed. Rounds 3, 4, 2, 3, 1.
SMALL / UNBACKED logged:
- Abstract l.~121 / Conclusion l.~1676 gerade "flat at" 2.555041: a limit and a bound (table 2.383 -> 2.554; the
  resource table charges kappa 2.3); "bounded by and tending to".
- Abstract l.~99 / Conclusion l.~1670 / l.~827 "better than L2 at every separation measured": one basis size (6);
  SW N^1.85 vs L2 N^1.71, so the margin shrinks with N.
- l.~1384 "only for a non-collinear M=3 or a non-coplanar M=4" excludes M = 2 (rank 1 = M-1).
- l.~497 bold "Neither T' grouping is superlinear": off-diagonal local slope > 1 below K ~ 91, inside the K = 74-340
  window.
- l.~1477 "the rest of this subsection constructs it" vs l.~1529 "circulant embedding ... not laid out here"; table
  row "G direct" encodes B != G.
- l.~1361 bold "The lever reaches the polyatomic case" (water A_1 only; scoped in the next sentence).
- l.~1420 "reproduces the N^1.97 of the probe above independently": only the exponent; raw series differ (183 vs
  ~78 at N = 12).
- l.~230 "the Sturmian basis is the worst" of two bases.
- l.~1276 / abstract l.~125 ranges "10^2-3x10^2 / 10^3-10^4" fit kappa (217, 8.7e3), not d_inv (314, 1.8e4).
- l.~912 "switches on exactly when L_max exceeds the bond length" (smooth law; NIT).
- UNBACKED: l.~705-710 "all values ... two independent routes ... every leg": the criteria record two routes for the
  2026-09-07 exponent legs only.
- Upgrades (strengthening = PI): (U1) cond(G) <= sup(f/g)/inf(f/g) = 2.2296 at kR = 2 at every n (both I-C and
  tri(1,2,1) are sine-space compressions of multiplication operators), and cond(I+C) <= 2.555 at every n; (U2) the
  exponent 2 is provable from lambda_min(P) = 4 sin^2(pi/2(n+1)) times [inf f/g, sup f/g]; the constant stays measured.

### L1 round 6 (2026-11-24): 2 OWNER-LARGE, both pre-existing (Introduction thesis "keeps lambda bounded" /
"depends entirely on how the basis is posed", logged SMALL at L0b and round 1, graded LARGE as the paper's stated
question-and-answer; abstract [PRIOR ART] clause presenting exponent 2 as the KMS asymptotic for this symbol), fixed;
C16 `p60-intro-lambda-bounded` new, `p60-sigma-law-exact-derivation` widened. Rounds 3, 4, 2, 3, 1, 2 (+1 =
fluctuation under the v6.15.0 rule).
SMALL / NIT logged (new beyond round 5's list):
- Conclusion l.~1670 "genuinely better-conditioned than the L2 overlap" drops "at every separation measured" (one
  basis size); round 4's LARGE was the "uniformly" form.
- Conclusion l.~1677 "growth is confined to the excited/ungerade states": the lever is a sector property (ungerade).
- Abstract l.~140 "Its remaining question": the V_0-weighted N-electron metric question is also open.
- Scope l.~689 "LCU 1-norm ||M||_1 of a fixed-size ... matrix as K grows": entrywise bound; "fixed atom".
- l.~432 "102 isoenergetic configurations" cited to avery2006; criteria item 3 locates the wording in averyphd.
- d_inv "16-18 independent of basis size" (l.~1246) vs rising cond 2.383 -> 2.554.
- NITs: l.~341 "never present" (present and cancelling); l.~825 "within-center disaster" vs l.~227; l.~633
  "state-independent through 4 1S" (eps_p varies ~20%); l.~1324 d_inv ~16 vs ~17; l.~1144 "homonuclear-diatomic
  (equivalent-center)"; abstract "is what works" drops the falling-threshold caveat; l.~1633 Paper 59 scope (XY|XZ).

### L1 round 7 (2026-11-24): 1 OWNER-LARGE, fix-introduced (l.~607 "The sublinearity itself is not [a consequence
of the lock]: its strength depends on the growth rule", L0b residue, now contradicting the round-6 Introduction
thesis and the free-scale K^1.95 / K^2.75 data), fixed ("The strength of the sublinearity is not"); C16
`p60-sublinear-not-construction` widened. Rounds 3, 4, 2, 3, 1, 2, 1.
SMALL / NIT logged (new beyond rounds 5-6):
- l.~843 "essentially the same rate as the L2 overlap's N^1.71": 1.71 is the one-centre helium L2 overlap
  (registry p60_l2_overlap_exponent), 1.85 the two-centre SW metric; feeds "only modest at bonding distance".
- Conclusion l.~1665 "falling by 4.3x, 3.0x, 2.6x" attached to "the error"; the ratios are of the posing cost.
- l.~744 "a single figure of merit, the 1-norm" vs l.~637 state preparation as the remaining cost.
- l.~306 "The metric-free posing exists ... pays ... by orders of magnitude": the fixed-S Monkhorst-Jeziorski posing,
  not the paper's metric-free sense.
- NITs: l.~664 "comparisons below" (above); l.~1251 "previous paragraph" (sec:molecular l.~1135).

PI decision (2026-11-24): rounds 5-7 are counted as rounds 1-3 of loop run 2 (started under the +1 rule), so the
8-round cap counts from the restart. Run 2 tally so far: 1, 2, 1.

### Loop run 2, round 4 (2026-11-24): 2 OWNER-LARGE, both pre-existing and logged SMALL in rounds 5-7 (regraded:
abstract/Conclusion "flat at 2.555041 ... does not grow" states the limit as the value, table rises 2.383 -> 2.554,
tab:resource charges 2.3; "The third row is not hypothetical: the direct encoding exists ... constructs it" vs the
Scope's "not laid out here"), fixed (bounded, tending to; resource model) + body restatements l.~1133, l.~1145;
Conclusion "excited/ungerade states" -> "ungerade sector" (in the opened unit); claim matrix row 685 reworded;
C16 `p60-gerade-flat-at-constant`, `p60-direct-encoding-constructed` new. Run 2: 1, 2, 1, 2 (+1 fluctuations).
SMALL logged (new beyond rounds 5-7):
- l.~702-706 normalization open check (L2-normalized vs potential-weighted) vs l.~576 derivation; the abstract and
  Conclusion omit this open item on the headline exponent.
- l.~617 "it is free" vs state-preparation cost l.~637.
- l.~972 "The constant nevertheless holds" (measured; "is confirmed numerically").
- l.~402 / l.~614 "for any weighting potential" justified for separable V_0 only.
- l.~1660 "strongest under the fixed-l_max rule" (two rules measured); l.~1545 [MEASURED] on a resource-model
  sentence; water "not flat like the H2+ gerade sector (cond~2 throughout)".

### Loop run 2, round 5 (2026-11-24): 1 OWNER-LARGE, fix-introduced (Conclusion attaches the K = 105 posing-cost
ratios 4.3x / 3.0x / 2.6x to "the error"; logged SMALL in round 7, regraded), fixed ("the posing cost falls ...
across the first four roots"); C16 `p60-conclusion-floor-at-k452` widened. UNBACKED -> TIER: l.~708 "All values
above ... two independent routes ... every leg" narrowed to the 1-norm values and exponents (the only legs the
2026-09-07 two-route record covers); C16 `p60-all-values-two-routes` new. Run 2: 1, 2, 1, 2, 1.
SMALL logged (new beyond earlier rounds):
- l.~1248-1253 "independent of basis size" / "does not grow with basis size": same family as the round-4 LARGE,
  so FIXED under the families rule ("bounded in basis size", "stays bounded as the basis grows"); C16
  `p60-gerade-flat-at-constant` widened, fired on l.1250 and l.1253 before the fix.
- l.~1124 "mitigated, not dissolved ... cannot simply be transformed away" vs l.~1335 "too pessimistic on the
  conditioning axis" (later revised in place, earlier sentence left).
- Abstract l.~64-71 Q^3.3 vs Q^1.2 drops the "controlled s-sector helium construction" scope (again).
- NITs: l.~1238 "The algorithm binds" (classical solve); abstract l.~53 "first three rungs" (four roots).

### Loop run 2, round 6 (2026-11-24): 2 OWNER-LARGE, pre-existing (Conclusion "genuinely better-conditioned than
the L2 overlap" on one basis size, with the body setting the two-centre SW N^1.85 against the ONE-centre helium L2
overlap's N^1.71 (registry p60_l2_overlap_exponent convention); bold "The lever reaches the polyatomic case the
gerade lever cannot" vs "established for M = 2 and water's bent A_1; the collinear case is open"), fixed (scoped to
the basis size measured; the mismatched comparator deleted; "reaches water's bent A_1 block"); C16
`p60-uniformly-better-l2` and `p60-noncollinear-m3-established` widened. Run 2: 1, 2, 1, 2, 1, 2.
Owed (not done; test-or-tier would BUILD): the two-centre cond(L2) growth at R = 2 for N = 12-16 is never
measured, so whether SW stays better past N = 6 is open.
SMALL logged (new beyond earlier rounds):
- l.~1497 "alpha = 0.372 rather than the composed 3196. That recovers exactly the factor": the table's direct alpha
  is 125.5 (factor ~25), 0.372 is B's subnormalization alone.
- l.~443 "The machinery is correct, including the higher-l angular correlation": no backing named.
- l.~473 "Every exponent in this paper is quoted for helium" (molecular exponents are H2+, H2, water).
- Conclusion gerade sentence lacks an inline s-sector qualifier (criteria item 7 form).
- NITs: abstract l.~134 raw N^1.97 vs grid N^1.96; l.~1143 Hartman-Wintner cited for a Toeplitz-minus-Hankel C;
  abstract l.~48 "because" explains equal cost, not which state is largest.

### Loop run 2, round 7 (2026-11-24): 0 OWNER-LARGE. Run 2: 1, 2, 1, 2, 1, 2, 0. No edits this round.
SMALL logged (new beyond earlier rounds; the rest repeat):
- l.~1042 / l.~1059 "confirms a theorem instead of establishing one" understates: the W-invariance is measured on
  the actual (non-tau) problem (upgrade direction, PI).
- Abstract l.~147 / l.~1649 "measured molecular savings are the metric levers (...)" omits dropping redundant
  directions (measured l.~1206-1211).
- Conclusion "Two questions stay open" omits the atomic normalization open check (l.~704); abstract K^0.82 lacks it.
- Acknowledgments' own-results list omits the finite-section identification, the l-block specialization and the
  symbol-point realization (understatement).
- l.~306 the fixed-S molecular posing called "metric-free"; l.~1546 two tiers on one sentence.
- NITs: l.~1383 collinear formula assumes equal spacing; abstract l.~137 [OPEN] tag on a non-open sentence.

### Loop run 2, round 8 (2026-11-24): 0 OWNER-LARGE. Run 2: 1, 2, 1, 2, 1, 2, 0, 0 -> L1 CLEAN.
SMALL logged (new beyond earlier rounds):
- l.~619 "only the delivered accuracy differs" vs l.~637 state-preparation cost (self-contradiction).
- Abstract l.~112 smoothness hypothesis attributed to KMS; the body (l.~950) says it is Boettcher-Widom's (written
  by the round-6 fix; sent to the L3 citation lane).
- Abstract l.~109 "Avery and Avery's remedy" (body: their remedy for the density expansion, applied to the metric).
- l.~1541 "the R = 1.4 figure is larger still, so the lever is stronger" (no N = 16 values given).
- l.~1669 "Read as a ground-state route to chemical accuracy it is not one" invites an excited-state upgrade.
- NITs: l.~85 "over the computed range K=74-164" (fit window; computed to 514); l.~1476 d_inv ~ n^2 (n^2 log n);
  l.~1551 "8-10x" vs 7.7x chain; l.~1147 "homonuclear-diatomic" narrower than the equivalent-center argument.

### L2 (2026-11-24): nothing to build. The n_orb^2.2 "UNBACKED" (rounds 1, 3) was wrong:
tests/test_sturmian_molecular_lambda.py fits it over n_orb = 2, 4, 6, 8. Other UNBACKED rows were tiered in-loop
(the provenance sentence) or are not load-bearing (SMALL debt).

### L3 citation round 1 (2026-11-24): 2 verified (1 WRONG, 1 OVERSTATED), fixed. Code unit: no tests/ or geovac/
change beyond a docstring (run 1), no code reviewer dispatched.
- WRONG: abstract + l.~886 gave "our symbol does not meet [KMS's] smoothness hypothesis" as the reason KMS does not
  cover eq:sigma_law. KMS 1953 Condition B (p.785) is local at the extremum (the symbol appears to meet it); the gap
  is Toeplitz minus Hankel vs Toeplitz sections (owner l.~1050). Fixed by that owner wording; C16
  `p60-kms-smoothness-hypothesis`. Written by the round-6 fix.
- OVERSTATED: Ahmad et al. give NUMERICAL EVIDENCE (abstract, PM-verified; arXiv 2203.11338: "such a theory is not
  available in the preconditioning setting"); "known --- in a stronger form" / "as an asymptotic expansion" /
  "confirms a theorem" fixed; claim matrix row 702 likewise; C16 `p60-ahmad-theorem`.
SMALL logged:
- l.~969-971 "what diverges is sum_j j|c_j|, which is the hypothesis Boettcher-Widom state": BW's condition is
  sum |k||b_k| on the cofactor b = a/|1-t|^2, not on the symbol's c_j (presumably also violated; not shown). l.~950
  "our symbol does not satisfy the smoothness hypothesis under which [BW] state the constant" rests on it.
- l.~436: also cite averyphd for the -2.90250 figure (quoted wording and number are printed there, p.12).
- avery2017 (Acknowledgments credit) UNREADABLE this round; Hartman-Wintner primary paywalled (secondary agrees).

### L3 citation round 2 (2026-11-24): 0 verified -> L3 CLEAN. KMS (full scan, Ch. III Toeplitz forms; Hankel term
absent from both its matrix classes) and Ahmad et al. (open-access PDF: eq. (1) stated experimentally; Appendix
Thm 1 proves order zero; eqs. (20), (22) give the tau identity) support the rewritten sentences.
SMALL logged:
- l.~1051 "tau membership requires the coefficient sequence to terminate, which the matching polynomial's does":
  per Ahmad et al. eq. (20), T_n = tau_n + H_n with Hankel corners at both ends; a sine section c_{i-j} - c_{i+j}
  removes only one, so termination is necessary, not sufficient. Check how the matching-polynomial and "genuinely
  tau" control matrices are built in code before rewording.
- Optional: cite Bini-Capovani 1983 for the tau algebra; Ahmad et al. prove the order-zero case (paper understates).

### Prose follow-up round 1 (2026-11-24): 0 OWNER-LARGE -> prose follow-up CLEAN.
SMALL / UNBACKED logged (new):
- l.~1076 "not by any momentum-space weight multiplying it" vs the paper's own control W = 1 + cos chi (0.828);
  "any smooth positive" weight, and two of four tested weights are not smooth at the poles.
- UNBACKED l.~1078 "the L2 overlap degrades with the same exponent but a constant larger by ~1.4, which is what a
  non-multiplication metric is expected to look like".
- Abstract / l.~886 name only the Toeplitz-minus-Hankel reason; l.~950 adds the BW hypothesis (and l.~979 leaves a
  weaker hypothesis open). Possible UNDERCLAIM: "the growth law is not new" (no cited theorem covers this class).
- l.~1141 Hartman-Wintner applied to a T-H matrix without the caveat (true as a compression of a multiplication op).
- l.~797 "[ESTABLISHED, from Avery] Molecularly there is no closed-form counterpart": Avery give weights "found
  numerically", which does not establish non-existence.
- l.~636 query count "state-independent" (eps_p varies 1.2x); l.~389 lowest-root premise before the inertia proof.
- Paper 58 l.~1599 "moves only through screening": confirm against Paper 58.

### L5 claim-search DELTA (2026-11-24): DEFECTS. 1 OWNER-LARGE + ~25 SURFACE-LARGE, fixed -> return to L1 once.
Five fresh reviewers (owner full read; claim search on p60-sublinear-growth-rule, p60-sigma-law-reading,
p60-gerade-bounded, p60-lever-scope; all four registered in C25 first, discrimination-tested both ways).
- OWNER-LARGE (pre-existing; logged SMALL in round 7): abstract l.~96, Sec. 5 l.~810 and Conclusion l.~1673 said
  for molecules the SW metric returns / the problem is again generalized, unscoped; the body (l.~287-307) gives a
  metric-free fixed-S posing (standard Gram eigenproblem) at an orders-of-magnitude convergence cost. Scoped to
  the fixed-R atom-centred posing; C16 `p60-molecular-metric-returns` (also INDEX, synthesis, Avery map).
- SURFACE (STALE/STRONGER), fixed: group2 synthesis x8 (sublinearity "not part of that identity"; KMS "is the";
  "basis-independent" gerade; "removes the conditioning cost"; direct encoding unscoped; "no preconditioner of
  that kind exists"; T0 obstruction unscoped; metric returns); Paper 34 l.~189 T0 unscoped; claim matrix rows
  684, 685, 690, 696, 700, 702, 705, 706, 712, 714; walls register l.103, l.109, l.117 (x2); INDEX row 60;
  certified_reference_values (md + json + generator entries_anchors.py: "exactly 2", "flat ... is this exact
  constant"); docstrings geovac/sturmian_sigma_law.py, geovac/sturmian_molecular_lambda.py, tests
  test_paper60_full_shell_family.py (wrong answer (a) named the owner's thesis), test_paper60_sigma_redundancy.py,
  test_sturmian_molecular_lambda.py, test_paper60_sigma_law.py, test_paper60_sturmian.py (x2); numeric registry
  p60_l2_overlap_exponent convention. Owner "flat" residue l.944, 1136, 1147, 1174 fixed under the family rule.
- C16: 2 new (`p60-molecular-metric-returns`, `p60-no-preconditioner-of-kind`), 9 widened (files lists now cover
  the tests/, geovac/, benchmarks/ and docs/walls/ loci); fired on 46 old loci, silent after.
SMALL logged: test name `test_paper60_gerade_sector_flat_conditioning` and its assert message still say "flat";
claim matrix 674 "carried by the NUCLEAR DIAGONAL" (row already RETIRED-flagged); 688 "IS the KMS" (names owner);
code_architecture.md:66/69 unscoped; tests/test_paper60_contraction_window.py:9 "any smooth positive radial weight";
claims_register.md:52 drops "helium"; owner l.1002 "b = 1 case of the same theorem" applies KMS to a T-H matrix;
l.933 / l.1372 "rank-(M-1)" for water (the A_1 rotation is rank one); l.287 provenance from an unread body;
l.1077 "predicts ... agrees" cannot fail. Upgrades (PI): cond(G) <= 2.2296 and cond(I+C) <= 2.555 at every n.

### L1 return round 1 (2026-11-24): 2 OWNER-LARGE (one pre-existing: the bold resolution at l.~283 said the
block-encoding requirement alone converts the degeneracy into a resource multiplier, while the paper's own fixed-S
posing is a standard eigenproblem that inverts nothing; one fix-introduced: the L5 Conclusion edit wrote "fixed-R"
without "atom-centred", wider than the body since Avery's molecular-Sturmian identity form is fixed-geometry and
metric-free). Fixed (the requirement together with the fixed-R posing chosen for accuracy; "atom-centred" added);
criteria item 27 re-frozen under the standing rule (deflation, old text struck); C16
`p60-encoding-requirement-alone` new, `p60-molecular-metric-returns` widened.
SMALL logged: l.~296 "a search is not what distinguishes the two posings" vs the PES case; abstract fixed-S clause
lacks "H2+, one sigma basis, one-electron"; l.~1143 Hartman-Wintner reason (T-H); abstract l.~148 savings list omits
canonical orthogonalization; gerade numbers 2-2.6 vs 2.0-2.4 vs 2.3 vs bound 2.555 ("2.6" fixed to 2.55).

### L1 return round 2 (2026-11-24): 0 OWNER-LARGE. No edits this round.
SMALL logged: l.~284 the rewritten resolution omits "atom-centred" and "not the basis" can be read against
l.~785 (fix: "atom-centred"; "not the degeneracy itself"); l.~1295 "precisely the cost of the on-device angular
generation" (add "in the fixed-R posing"); "fixed-S" uses S for kR, undefined in the abstract (S is the metric
elsewhere); l.~748 "a single figure of merit" vs state preparation; NITs l.~1551 two tiers, l.~1654 lever sections,
l.~639 "state-independent", l.~669 "below", l.~729 "pure-number M".

### L1 return round 3 (2026-11-24): 1 OWNER-LARGE, fix-introduced (the round-5 TIER of the provenance sentence,
"The 1-norm values and exponents above ... two independent routes ... every leg", still covered the full-shell,
Z-scan and s-only legs, which are single-route: test_paper60_full_shell_family.py docstring, CHANGELOG
"Re-measured (n = 3..10)"). Fixed: scoped to the fixed-l_max family; C16 `p60-all-values-two-routes` widened.
Return tally: 2, 0, 1 (+1 = fluctuation).
SMALL logged: l.~705 normalization caveat vs the l.~575 derivation (the open point is that ||M||_1 is not
similarity-invariant); l.~345 "never present" vs "cancels identically"; l.~834 "within-center disaster";
l.~886 "the N^1.81 ... in the sprint record" (uncited); l.~1556 Theorem 73 credited for the interpolation family;
abstract "~60x" without "at N = 16".

### L1 return round 4 (2026-11-24): 1 OWNER-LARGE, fix-introduced (the round-3 scoping "the fixed-l_max 1-norm values
and exponents above" still covered the Z-scan and the out-of-window ||T'|| local slopes, single-route). Fixed by
naming the recorded legs (helium exponents of eq:sublinear and eq:sublinear_split on K = 74-164 and 74-340, and the
||M||_1 local slopes over K = 100-514); C16 widened. Return tally 2, 0, 1, 1: under the old rule OFF-RAMP 3; the PI
then widened the clean rule (v6.16.0: zeros with only 1s between them count as consecutive; near-clean tail).

### L1 return round 5 (2026-11-24): 0 OWNER-LARGE -> L1 CLEAN (2, 0, 1, 1, 0). No edits this round.
SMALL logged: bold lever sentence names a necessary condition ("direction geometry-independent", also true for
linear polyatomics) as "the structural reason" (scope kept by l.~1379 / l.~1409); provenance "converged quadrature
on a graded mesh" (record names no mesh; check the 2026-09-07 driver); abstract canonical-orthogonalization clause
drops "the threshold must fall with the basis"; NITs l.~1552 two tiers, Conclusion "no tested preconditioner helps"
vs "constant factors at most".

### L5 claim-search DELTA #2 (2026-11-24): owner CLEAN (0 OWNER-LARGE); 1 SURFACE-LARGE fixed.
New C25 claim `p60-molecular-posing` (discrimination-tested). Owner full read: 0 LARGE. Claim search: Avery map
l.262 "For molecules, the cost moves into the Shibuya--Wulfman metric" (STALE, unscoped) fixed to the atom-centred
(fixed-R) posing + l.243 and the section heading; C16 `p60-molecular-metric-returns` widened (fired on l.262,
silent after). Code dimension = scoped docstring check (new v6.17.0 rule; docstring-only diff): round 1 found 3
minor mismatches in my own docstring rewrites + the certified entry's "=" (fixed); round 2 found my two NEW
pointers wrong (test_sturmian_secular is a nested-l_max ladder; test_paper60_preconditioner tests a lever that
helps on the s-sector) -> both deleted; what remains is the text round 2 verified OK, so no third round (PM call,
recorded here; the PI may overrule).
SMALL logged: owner l.~1528 "directly-encoded ... O(1)" (resource-model tier carried two lines later); l.~301
fixed-S accuracy mechanism unbacked; abstract l.~28 "the same basis" (same family); l.~284 "fixed-R posing we use
for its accuracy" compared on the sigma basis only; Avery map heading/§7 l.243 UNSCOPED forms fixed in-unit.

### Strengthening (2026-11-24/25, v6.17.1, PI-approved): every-n compression bounds DONE.
The upgrade candidates logged in rounds 5-8 and the DELTAs (cond(G) <= sup r/inf r; cond(I+C) <= 2.555; the order
of eq:sigma_law two-sided at every n) are now [SYMBOLIC] in the paper (abstract, after eq:sigma_law, gerade
paragraph, sec:resource preconditioner paragraph), backed by tests/test_paper60_compression_bounds.py (12 tests,
fresh code review: proof sound, 12/13 plants fired, survivor benign; cancellation-safe r; 2.2298 pinned;
independent quadrature check of C). Criteria items 15 and 21 upgraded (PI-approved strengthening). A fresh prose
review found 0 OWNER-LARGE and ~12 sentences now understating the result, aligned. Correction: the PM's first
numerical check reported inf r slightly below 1/6 at kR = 2; that was cancellation noise near chi = pi; inf r = 1/6
exactly there (bound 2.229792), while at kR = 3, 4 the infimum is interior.
Further upgrade candidates (PI): cond(G) and cond(I+C) are non-decreasing in n (nested sine spans, Cauchy
interlacing), which would make "approaching from below" and the 2.555 limit [SYMBOLIC]; where inf r = (kR)^2/24
(kR <= ~2) the lower bound gives a one-sided bound on the KMS constant, (1 - sigma_max)((n+1)/kR)^2 >= pi^2/24 *
[sinc(pi/2(n+1))]^2.
SMALL logged: credit R. H. Chan (IMA J. Numer. Anal. 1991) for the f/g band-preconditioner bound (unverified, PM to
read before citing); the finite-section spectrum-inside-the-symbol-range fact is uncredited (Grenander-Szego type);
Scope l.~1555 and Conclusion "structural and measured" do not separate proved M = 2 from measured water.
SMALL logged: Conclusion gerade sentence lacks an inline "s-sector"; "flat in basis size" for cond(G) (2.096 ->
2.229) and water (38.45 -> 44.06), same shape as the gerade LARGE but criterion 15 freezes "FLAT in n" (a criteria
wording question, PI); l.~1256 "register halved"; l.~902 "and nothing else".


### Loop run 3 (2026-11-30), L0a + L0b SMALL / NIT
- L0a: hartman_wintner1954 page range 867-882; serra1997 651-665 (bibitem metadata). l.1640 cite placed after
  "T^0 included" can read as attributing the full off-diagonal T^0 assembly to Avery (NIT). l.1645-1647 could say
  the faithful equation is eq:general_v0 normalized (optional SMALL).
- L0b: "cond(N) rises with K within each" (abstract l.155, body l.1651) is non-decreasing only at 4 decimals (dips
  ~1e-6: R1.4_nb3 n=3->4; R2.0_nb3 n=3->4, 8->9; R1.4_nb4 n=7->8->9). Abstract l.153-155 and Conclusion l.1860
  drop "evaluated at the identity-form energy" for the faithful norms (owner l.1650).
- NIT: l.1651 "within 1.5%" (1.53% at R1.4_nb3); l.157 "costs 50-64x the 1-norm" (cost model, not raw 1-norm);
  l.1872 "beyond the range measured" understates LiH; intro roadmap l.212-218 omits sec:manyelectron;
  l.1641-1643 two mixed-scale ERI checks record-only; l.1760 Paper 58 pointer drops the multi-zeta 1s scope.
- Record docs/predictions/2026-11-27_avery_h2_L3.md l.157 carries "14-21 mHa" (setup A is 11-12); dated record,
  left as is; the paper is corrected.

### Loop run 3, L1 round 1 (2026-11-30): 0 OWNER-LARGE, 6 OWNER-SMALL (to debt)
- Abstract l.153 "and so does that of its faithful form": drops "evaluated at the identity-form energy" and the
  non-symmetric-N cap (owner l.1650, l.1664-1666); same family as the L0b SMALL.
- Abstract l.165 and body l.1809-1810 "the metric levers ... are the measured molecular savings" reads as exclusive
  beside the H2 crossing (r = 0.53-0.74 at ten orbitals, range-bound, receding, standard CI 1-8 mHa lower). Move
  the two copies together in a sweep (e.g. "the measured molecular savings that hold across the bases tested").
- l.1626 cites averyphd for the molecular identity-form equation; body l.808-810 and acknowledgments credit
  avery2017 (L0a notes: averyphd's molecular N-electron equations carry a metric). Citation key, credit stays Avery's.
- l.1791 "a faithful 1-norm of that form" reuses "faithful" (defined l.1645 for TB = p N B, measured) for the
  unmeasured configuration-scaled form; referent ambiguity.
- l.1851/1857 Conclusion "Established ... on water's bent A_1 block" / "removable" without the abstract's
  [MEASURED on water] split (water backed by N = 12, 48, 192 only); criterion 17's own wording is "established".

### Loop run 3, L3 code SMALL (2026-11-30)
- l.1682 "off-diagonal part ... local exponent about 1.25 at the top" is the 3-point fit over K = 20-105; local
  exponents 1.80, 1.40, 1.07 (record docs/predictions/2026-11-27_avery_lih_L2.md l.91 carries the same label).
- l.1714 "four-electron singlet sector": code and test use N = 4, S_z = 0 (avery_lih_cost.sector_lowest).
- Record-only, no test: l.1673-1675 beta_j vs exact prolate separation (4e-5 / 1e-5); l.1641-1643 two of three
  mixed-scale l <= 2 ERI checks; l.1723 faithful-tracks-identity 1.3% and neighbouring-k verdict; l.161/1727 the
  1-8 mHa gap (data support 1.6-7.9).
- Printed H2 exponents/slopes/cond(N) are bounded (slope < 0.9, cond < 1.3), not pinned; tests/data/paper60_mh_ladder.json
  and avery_h2_l3.json carry no sha pin (LiH data do); setup C (0.74) has no second copy.
- l.1692 guard list omits tests/test_paper60_avery_lih_headlines.py (the test that pins 0.970 and 50-64).

### Loop run 4 (2026-11-30), L0b NIT + L1 round 1 OWNER-SMALL (to debt)
- Abstract l.159 / Conclusion l.1876 "a ratio flat in the orbital count": flat under zero padding only; mean-diagonal
  padding gives 0.89 at n_orb = 3 and 1.88 at 6 (body l.1715-1716). Verdict direction holds either way.
- Abstract l.162 H2 "at every orbital count from 2 to 10": no accuracy condition stated; body confirms energies within
  10 mHa only for n_orb >= 3 (Avery's form 34-55 mHa LOWER at n_orb = 2).
- l.1740 Caps "from n_orb = 7 ... the cheaper posing is also slightly the less accurate one" vs l.1733 exception
  (Avery's form lower by 0.2 mHa at one point, setup C n_orb = 7).
- l.1817 molecular discussion: LiH "about 2x" lacks one geometry/one basis/sigma only/stated cost model; H2 lacks sigma
  only and the open complete-basis question (both point to Sec. manyelectron, so SMALL).
- Abstract H2 sentence lacks sigma only, one molecule/two geometries, 11-21 mHa above exact; l.150 "two sigma basis
  sizes" (1-norm work) vs three for the cost comparison (ambiguous, not wrong). Conclusion LiH lacks "cost model
  stated, not compiled"; Conclusion H2 lacks sigma only / two geometries.
- NIT: record 2026-11-30_avery_symmetric_cost pre-registration prints the setup-P n_orb = 2 point as 0.50; data
  0.4948 (paper 0.49 correct).
- Pre-existing UNBACKED (re-surfaced): l.1893 acknowledgments credit the split-shell / in-out account to the Averys
  with no readable source (L0a UNREADABLE, raised to PI 2026-11-24, still open).

### Loop run 4, L3 code SMALL (2026-11-30)
- Untested secondary literals in the cost paragraphs (all correct on recompute): "1.88 at n_orb = 6", "at k = 1.75 too",
  "6 to 29 times / 14 to 64", "agree to 0.005", H2 exponents 1.15-1.26 and 2.80/2.66/2.59, "within 3%", "0.036 at R = 2.0"
  (not \gvq-wrapped).
- Faithful N^-1 T is not Hermitian (asymmetry up to 1.7e-4): its Pauli 1-norm is not directly a Hermitian block-encoding
  cost; effect on r negligible; at most a one-clause caveat.
- Prose follow-up NITs: the 2.7-7.9 mHa range is the identity form's (faithful 1.1-2.3 at n_orb = 3-6); the "less accurate"
  lists are not exhaustive (setup P n_orb = 5 by 0.09 mHa); abstract "up to 8 mHa" sits beside n_orb = 2 where accuracy
  is not matched (Avery 35-55 mHa lower).
- Run 4 L5 consequence-reader NITs: the conclusion "up to 8 mHa lower from seven orbitals" drops the body's 0.2 mHa
  exception (setup C, n_orb = 7); the abstract and the group2 synthesis \gvc span give "up to 8 mHa lower" with no
  onset (seven orbitals; three at R = 2.0). The H2 energy gaps have no asserting test (record + frozen data only).
- Run 4 L5 LiH claim search NITs: Paper 60 l.1670 "(below) costs less at matched accuracy" without caps (names its
  owner); Avery map l.341 LiH drops one geometry/one basis/sigma.
- Run 4 return-L1 round SMALLs: n_orb = 2 is an unmatched-accuracy point (Avery 35-55 mHa lower) that the body's
  "r < 1 at every point" and the abstract never flag; "on the same orbitals" (LiH) vs Caps "matched in basis family
  and orbital count, not identical" (l.1692-1693) and l.1821 contrasting LiH with H2 on that ground; "the H2 ladders
  above" (l.1726) defines only six/ten functions per center while the comparison uses fifteen too; l.1629 cites
  averyphd for the molecular identity form (inventory: avery2017; acknowledgments agree); setup P n_orb = 5 standard
  lower by 0.09 mHa, an exception to "from n_orb = 7".
- Run 4 return-L1 round 2 SMALLs: "at matched accuracy" (abstract l.159, discussion l.1822, conclusion l.1880) never
  states the tolerance (energies within 20 mHa, l.1709-1711; more than ten times chemical accuracy); conclusion and
  l.1822 "standard CI lower from seven orbitals" drop the 0.2 mHa exception; conclusion l.1864-1870 "Established" /
  "bounds it flat" for water's A_1 against the abstract's [MEASURED on water], bounded at 44 to N = 192 (run 3 debt
  family).

### Loop run 4, second L5 (2026-11-30) SMALL / NIT
- Owner: the H2 step counts (three steps at n_orb = 2-4; 22-28 at ten; abstract and Caps) are zero-padding figures;
  under mean padding n_orb = 4 needs four and ten needs 22-29 (milder on Avery's form; say "with zero padding").
- LiH cost paragraph does not disclose the missed pre-registered range (record P3: r_P at n_orb = 6 in [3, 15],
  actual 2.19) or P4, while the H2 paragraph discloses its own miss.
- Avery map l.264-267 and l.342, INDEX row: H2 restatements drop "complete basis open" (NIT; map l.341 LiH drops one
  geometry/one basis/sigma, SMALL since that sentence names no owner).
- Paper 60 l.1670 "(below) costs less at matched accuracy" without caps (NIT, names its owner; not seen by the C25
  mention regex); conclusion LiH lacks "stated, not compiled" (criterion 30 lists the cost-model scope).
- docs/one_norm_conventions.md does not list the zero-padded Pauli 1-norm of the secular matrix (kind 2) or the
  retirement of the entrywise-|T|-vs-lambda_H comparison.
- geovac/avery_lih_cost.score() applies the L3 rule ("all r > 1 and not falls"), which on the Pauli r sequence
  would return MIXED; the live verdict is the 2026-11-30 record's rule. One docstring line owed.
- Code: H2 stored scores for most (setup, n_orb) points are sha-pinned, not rebuilt (live: P at n_orb = 2, and 10
  under --slow); the n_orb = 5 boundary check is a minimum over setups (tight at 1/3, as the paper needs).

## Loop run 5 (2026-12-02) SMALL / NIT
- Abstract, introduction roadmap, conclusion's molecular paragraph and the acknowledgments' list of results do not
  mention the merged D-matrix guardrail (sec:dmatrix_model) or the He Sturmian CI (sec:he_ci). CLAUDE.md 3.5 now
  points agents at sec:dmatrix_model directly.
- sec:dmatrix_model: "A cross-n overlap breaks the shared congruence" is an inference (the structural test's control
  breaks it with a within-block term); "the two-center Coulomb-Sturmian H2 CI below binds" does not say whether that
  CI is the shared-p0 cross-n basis; the two-distance congruence is literally blockdiag(1, D(g2) D(g1)^T).
- Two generalized-Sturmian He ladders are printed (tab:sturmian_he -2.8831 / -2.8903; sec:atomic -2.8745 / -2.8964)
  without a bridging sentence beyond the new implementation note.
- (run 5 L5) Abstract 'first three rungs' vs the body's four roots (three ratios); l.1969 Conclusion 'the systems where
  the encoding is demonstrably cheap are small' (no matched-accuracy cheapness shown); 1.999 asserted as the table's
  optimum only as a local minimum (E(1.999) vs -2.8992 not asserted); the guardrail's binding pointer goes to
  Sec. resource (H2+ one R) rather than the interior-minimum H2 in Sec. manyelectron; Eq. blowup's 'larger 1-norm'
  holds for Q > 2 only; synthesis drops the examples list of encodings built on the D-matrix approximation (CLAUDE.md
  3.5 still carries the trigger terms).

