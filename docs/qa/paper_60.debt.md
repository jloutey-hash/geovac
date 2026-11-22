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
