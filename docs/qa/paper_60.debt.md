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
