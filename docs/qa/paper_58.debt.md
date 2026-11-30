# Paper 58 — SMALL debt from /qa paper_58 FULL #3 (2026-11-20, seeded)

Edit bar: fixed in one scheduled sweep, not inside the cert cycle. SMALLs in units a LARGE fix opened were fixed
with it (CHANGELOG v6.8.1). Guard items are guard-writing work (separate pass, fire-tested).

## SMALL sweep — paper text
- l.~46 abstract "We settle the question of whether that trade was necessary": say the group-theoretic necessity.
- l.~233-237 W1e "replacement rather than a correction": add "on this system" (abstract qualifier).
- l.~183 "GeoVac adds nothing to that continuous apparatus": the paper does add the R-operator orders and the
  master-integral weight; restrict to "the integrals themselves".
- l.~215, 223-225 the l-selection "still holds / exact by construction" for generation 2: scope to the two-body tensor
  (the builder's h block has no l-zeros beyond the m rule); l.~324-325 "its zeros there are threshold decisions".
- l.~228-229 "The sparsity was never a discovered property": say "the l-generated sparsity".
- l.~176-178 "standard Coulomb--Sturmian practice" for two-centre evaluation: general two-centre Slater practice.
- l.~328-331 "no two-center electron-repulsion engine exists ... no ERI was numerically evaluated": stale against
  l.~347-356 and l.~784 (the census predates the engine; say so).
- l.~329, 854 "per-side Gaunt feasibility removes 5.6%": the 176 removals are the L-overlap condition (l.~842).
- l.~385-386 "order = number of distinct decay rates": scope to the exponential-only classes.
- l.~404-405, 484-485 "every finite nonzero singular point is apparent": "reads as apparent" (mod-p reading).
- l.~425-429 the nine-function independence lemma is a hand proof (reviewed): say so inline, as l.~545 does.
- l.~528-529 s-type pair elementary: pre-registered P3b missed on case H9; disclose next to "pre-registered panel".
- l.~598-599 "the constants cancel, because f0(0)=0": justify f0(0)=0 or cite the check.
- l.~672 "none of the 625 is Gaunt-forbidden": counted over the 195 m-passing quartets.
- l.~687 "node-bearing n_max=3 sample ... 195/195": block size differs at n_max=3.
- l.~749 "exactly a complete elliptic integral" vs l.~763 numerical identification.
- l.~751-753 Paper 59 restated without its tier.
- l.~756-759 "no pi, no dilogarithm" as two-centre properties: scope per Neumann term.
- l.~770-776 "(AA|BB) carry no transcendental seed": say no special-function seed.
- l.~801, 818 "missing Neumann engine / awaits the engine": stale against l.~356, 783.
- l.~851 "corroborated below" -> "above".
- l.~1015-1023 Corollary point_group: scope to cross-centre label-generated sparsity (same-centre Gaunt survives,
  l.~912-920); add a tier tag and a tab:backing row.
- Thm (ii) l.~902-904 "every admissible l couples": no l-selection rule; nonzero at generic R.
- l.~1058 "factors of 3.4 and 5.4 for the m-rule": these are dense/genuine; the m-rule factors are 3.2 and 5.0.
- l.~1129 "predicts exponent 1/2" mixes R*(n) and n*(R).
- l.~1204-1208 DLMF top point c^2 = 300 at the double-precision floor (true local slope -1.87 vs -1.89; prefactor
  c^2.12 vs 2.07): drop the point or recompute at 40 digits; the verdict holds (asymptotic constant ~31).
- l.~1267-1268 "Screening moves the front; nothing else does": tested on H2/HeH+ only; scope it.
- l.~1325-1366 Lowdin and cost-conservation inference untagged; "currency / invariant" law language in an Observation.
- l.~1446 "correlation cannot have been what was missing": add "on this system".
- l.~1454-1459 NaH exponents "optimized on the isolated Na atom": E(Na) not stationary at the production shapes
  (dE ~ 0.5-2.7 mHa for 0.02 shifts); say "set on the isolated atom".
- l.~1508, 1526 LiH 53% and 15.0% have no test here; l.~1541 -8.887049 is an electronic energy (label it).
- l.~1537-1538 the twelve-electron leg is pinned by test (the paper says driver); tab:backing row Obs truncation.
- l.~1587 "variational zeta = 1.197" is the HF optimum; the FCI optimum is 1.2005.
- l.~1658 hybrid domain: "two independent quadratures <= 7e-12 on twelve cases" backed on four cases, one quadrature.
- Table tab:backing: rows missing for Thm (iii), the Corollary, the H2 closed-form PES, the DLMF dictionary and rate
  bound, the many-electron and coherence fronts, the Ei-domain engine finding; caption "see Sec. scope" dangles.
- NaH table "-38.0 %" for an unbound row without its R.
- Bibliography: lesiuk2014a cited as source of the (AA|BB) closed forms (it is a pointer); NOCI "fragment-native" gloss.

## SMALL sweep — derived documents
- group2 synthesis: "conservation law" stated flat (l.~762, 935, 1208); [OBSERVATION] dropped (l.~757);
  13.8x density tier is COUNTED (l.~737); abelian-residue scope statements dropped (l.~87-91, 749); NaH R_eq
  qualifiers (l.~769); currency gaps: QFD, exact-order results, one-centre root proof, Obs truncation; open questions
  omit the a > b weight, the form of f0, fixed-R values.
- field guide l.~469, 737; synthesis l.~781: weight-two restatements drop "seven integrals" / "0<a<b".
- docs/chemistry_period_inventory.md: row 3a Gaps cell stale (understates); row 3b omissions; row 8 EQ entry.
- docs/claims_register.md row 22 tier understates (abelian residue is INTERNAL THEOREM); row 5 qualifiers.
- docs/certified_reference_values.md l.~125-127 weight-two clause unscoped.
- docs/claim_test_matrix.md: rows 912/913 still say exactly 9 is not proved; row 607 BACKED-SOUND and OWED at once;
  rows 613/629 point to scripts now in debug/archive/misc/; row 614 "no pi / no dilogarithm two-centre-only" stale;
  row 600 "Exact decidability needs the general-m Neumann build" stale.
- Paper 32 l.~5354 drops "on this system".
- geovac/two_center_eri.py l.~1254-1256 "sigma != 0 ... ARGUED, not verified" vs l.~1279 and the sigma-pole test.
- Test docstrings: test_paper58_pachucki_exchange.py l.27-28, test_paper58_pachucki_extension.py l.34-35, 1005 say
  exactly 9 is not proved; test_paper58_noci_engine.py l.20 stale; test_paper58_nah_ladder.py l.25 "against experiment";
  test_paper58_census.py l.104-107 mis-cites 195/195 for the S/h decision.

## From the self-check (round 2), not fixed
- Weight-two restatements dropping "for 0<a<b" / the seven-integral scope: Paper 34 l.~1319, Paper 18 l.~363, Paper 57
  l.~158, field guide l.~469 and l.~737, group2 synthesis l.~782. One-centre restatements dropping "at rational exponents".
- Paper 57 l.~161 "decided pi-free by Lindemann-Weierstrass" (LW decides vanishing).
- Paper 59 l.~99-101 "the Neumann expansion terminates" (not at unequal exponents); l.~109 per-term dilogarithm claim.
- Paper 32 l.~5354 "(the neglected inter-center overlap)"; Paper 58 l.~1684 "whose neglected overlap is the subject".
- Paper 58 l.~459-461 the exchange-point value written before "at the exchange point"; l.~144-149 Paper 14 exponents
  without "matched qubits, not matched accuracy".

## Guard pass (separate, fire-tested)
- Many-electron front: the four front residuals, the zeta_eff trajectory, basis doubling and the coherence shifts are
  asserted nowhere; the slow test runs quick mode at tolerance 0.01 against the paper's 0.006, and depends on debug/
  (debug/aha_t1_core.py restored 2026-11-20; the 2026-11-08 sweep had archived it and the test errored).
- m != 0 exchange: 47 digits at the unused point (guard 1e-29 / 1e-19); a > b 34 digits (guard ~32.3).
- R^9 ln R coefficient: the power of a is untested (a = 1 at both pairs); the reviewer derived the onset coefficients
  for all seven integrals symbolically (upgrade candidate).
- Operator precisions above their guards: 10^-81, 6e-79, 3e-75; "121 orders" vs N_SLOW = 64; "degree 60" vs 40;
  "recovered on a further prime" unguarded.
- exact_order C1: R values not asserted distinct; strengthen to gcd degree 0 after stripping t, t-1, t+1.
- master_weight D2 tolerance 1e-3 (160x slack); l.106 tautological half; self-pinned literals l.288/295.
- 3ddel Q(t) frozen and checked at five ratios only; the 576-index runs pass outside pytest only.
- hybrid_every_ratio main file l.~186 checks Z positivity at u = 1 only (panel file is right); V tie point-sampled;
  24 of 30 panel region forms not tied to the evaluator (verified by the reviewer to 90-100 digits).
- bra/ket certificate: I_A never computed on the census configuration; blind to a uniform scale.
- (AA|BB) 5x7 grid and n_max = 3 sample: driver only; four-entry test.
- QFD: tau termination asserted numerically (fires at 1e-45, not 1e-70); certified R = 1.6, 2.0, zeta = 1.197 rows
  absent from benchmarks; "dps 60 vs 90 agree to 6e-85" untested.
- 38/38 panel order = rates checked on ~10 cases; swap Pauli ratios untested; LiH truncation values unpinned.
- NaH zeta provenance test accepts re-stored molecule-tuned values.

## /qa paper_58 loop run 1 (2026-11-28) -- SMALL debt (several items above were fixed by this run; re-check before sweeping)
Fixed by loop run 1: the "settle" sentence (scoped), the l.~215 threshold-decision clause, the stale "no ERI engine"
wording, "per-side Gaunt" 5.6% (now same-center L-overlap, of m-permitted entries), order = rates (scoped), "reads
as apparent", and the Thm 1(ii) item from the earlier list.
Open SMALLs:
- l.~49 / 286-288 certificate "holding entrywise" / "on every entry of the census configuration": tested on a six-case
  panel only (guard owed, or scope the sentence).
- l.~105 / table NaH "+4.8%": 3.736/3.5667 = 4.75%; check the unrounded R_eq.
- abstract: the D_e 55% / minimal-basis caveat (W5) is not carried; the Peng 2026 M_L-block credit is not carried.
- l.~183 "GeoVac adds nothing to that continuous apparatus" (paper adds operator orders, master-integral weight).
- l.~228 "The sparsity was never a discovered property": "the l-generated sparsity".
- l.~268-271, 321-322 "computed as exact rationals" / "exact rational arithmetic": "exact rational coefficients".
- l.~292-293 "four independent quadrature cross-checks at ~2e-16": no test.
- l.~688 "none of the 625 is Gaunt-forbidden": the test establishes it for the 195 m-permitted.
- l.~700-708 5x7 robustness grid: debug driver only; the n_max=3 sample cannot be "195/195".
- l.~719, 784, 866 "20.5% of the tensor": of the permitted entries (6.0% of all 10,000).
- l.~935 Thm 1(ii) proof "infinitely many l >= |m|" does not by itself exclude a selection rule; and (ii) quantifies
  over every invariant O (a projector imposes l = 0): state as "the symmetry forces no l-selection rule".
- Corollary (linear molecules) has no tier tag or backing-table row.
- l.~1146-1148 DLMF lead-in "this fixes its rate" vs l.~1207-1210 "verified numerically ... rather than cited".
- l.~1236 "Mixed-n pairs are near-orthogonal at every R": no test; likely false at intermediate R.
- l.~1264-1294 screening / coherence front: H2 and HeH+ only (s-only, two-electron); scope the bold sentences.
- l.~1393 "The abelian residue ... is what can be exploited": tab:swap exploits the Hopf Z2 and l-parity.
- l.~1416-1433 NaH demo: integrals and basis changed together; the attribution to genuine integrals is not separated.
- Obs. truncation box: scope "on NaH and LiH".
- tab:backing: Prediction tier "UNTESTED (not on the composed builder)"; NaH-minima "driver" -> OWED; rows for
  headlines 15-17 and the H2 curve constants; S row may support DECIDED (cross-centre exact, same-centre analytic).
- LiH 30 digits "net of an explicit tail bound" (abstract l.~121, body): the bound rests on measured tau-ratios.
- LiH fixed-geometry numbers (-8.887049, +1.32, +40.52, 30.6x, ...) unpinned; 40.52/1.32 = 30.7.
- tests/test_paper58_nah_ladder.py docstring still says "the 35 mHa gap to Clementi".
- Upgrade candidates: certified evaluation of the cross-class entries at the census configuration (would decide
  most of the 79.5%); the s-pair hybrids are exponential-only, so Lindemann-decidable.

## Loop run 2 (2026-11-28) -- L0a/L0b SMALLs (not fixed in the cycle; edit bar)

- L0a: ruedenberg1951 credited (l.376) for the 1s exchange closed form; primary unreachable, secondary sources credit Ruedenberg with the Neumann-expansion scheme only. Safe form: Sugiura alone for the 1s closed form. (UNREADABLE, not WRONG.)
- l.40-42 abstract: 838 (identity-included) beside "exactly linear in Q" (non-identity 27.90 x 30 = 837). NIT, mixed convention.
- l.236-239 "a replacement for it rather than a correction to it" reads stronger than sec:nah's demonstration-only scope (W5).
- l.329 "the zeros come from symmetry": same-centre S zeros include radial-orthogonality zeros.
- l.349 "partially supplied" vs l.358 "All four classes therefore have closed-form machinery".
- l.367 table, l.725, l.749: the Eq. (16) condition on the m != 0 exchange pair dropped (owner l.582, 624, 1712 carry it).
- l.703-709 n_max=3 sample described as "195/195" (the test docstring separates it); grid backed by a debug driver only (also run-1 S4).
- l.717-719 20.5%/79.5% "of the tensor": of permitted entries (l.862 says so).
- l.792-802 Gaussian convergence sequence and S/g agreement figures: no test pins them; "exact in-basis" corroborated to ~1e-6.
- l.804 "Subject to that distinction": dangling referent.
- l.1043-1046 Prediction "abelian of order 2^k ... k-bit": needs "elementary abelian (Z_2^k)" (C4, S4 give one Z_2).
- l.1485-1487 NaH 45% deficit called minimal-basis incompleteness: about 5 points of it is 3-det vs FCI truncation.
- l.1683 tab:backing caption points corroboration to sec:scope (it is in sec:census).
- Abstract l.115-119 quadrature-free H2: drops sec:qfd's prior-art qualifier (Sugiura).
- Scope l.1662-1664, intro l.227-229, intro l.171: tier tag / credit not carried on the restatement (NITs; each names its owner).
- Group2 synthesis l.750 "abelian residue of the molecular point group": looser than Thm 1(iii)'s common axial subgroup (C_inf_v is non-abelian).

## Loop run 2 (2026-11-28) -- recurring SMALLs from L1 and the prose follow-up (edit bar; not fixed in the cycle)

Raised in three or more rounds (fix these first in the sweep):
- ~~Abstract NaH tag [PANEL-VERIFIED]: the body and tab:backing say MEASURED/MEAS.~~ CLOSED 2026-11-28 (PI-directed):
  headline 5 and W5 re-frozen at MEASURED, the tier the paper gives it; abstract tag now [MEASURED].
- Abstract "This localizes W1e to the Hamiltonian specification" vs intro l.~159-162 (Papers 19/20 localized it; this
  paper corroborates on NaH). Also "once the integrals are genuine": the demonstration changes basis as well.
- Intro l.~144-150 Paper 14 restatement: no matched-qubits condition; the basis exponent (a small-basis fit) led with
  in O() notation instead of the exact Q-linearity.
- Intro l.~235-238 "a replacement for it rather than a correction": drops "on this system".
- Abstract l.~114 "the diatomic integrals are made quadrature-free": shown for minimal s-type bases only.
- Abstract/body LiH "30 digits net of an explicit tail bound": the bound rests on measured monotone tau-ratios.
- Abstract l.~40 838 (identity-included) beside "exactly linear in Q" (27.90 x 30 = 837, non-identity).
- Intro l.~231 "The sparsity was never a discovered property ...; it was a property of declining to evaluate the bond":
  the m-rule and same-centre Gaunt survive.
- l.~184 "GeoVac adds nothing to that continuous apparatus": understates (the order-9 proof, f0, Pachucki weighted master).
- l.~178 the two-centre practice credited to Avery's Coulomb-Sturmian programme; this paper's lineage is
  Mulliken/Roothaan/Ruedenberg/Barnett-Coulson.
- Abstract l.~57 / l.~848: "the n_max = 2 figure is independently corroborated" (the corroboration is of the genuine
  density, in a different basis, not of the builder count or the 13.8x ratio).

Once each:
- l.~402 "no logarithm survives there" referent reads as the exchange equal-exponent case.
- l.~775 "narrower" has lost its antecedent.
- l.~1369 area (permutation): fine now; l.~1648 linear-scaling sentence uncited (textbook).
- l.~767 "two linked densities ... leave the polylogarithm hierarchy": Paper 59's wording; check against its scope.
- Citations UNREADABLE at the primary (secondary support consistent): artacho1991 (S^-1 clause unsourced), bethe1929,
  herring1962 / herring_flicker1964 ("rather than by any mean radius" is our gloss), sugiura1927 formula content.
- tests/test_paper58_eri_census.py docstring: mention the >75% cross-centre assertion; "generically" -> "at this
  configuration". tests/test_paper58_decided_census_full.py is conditional on aabb_closed_form (disclosed).
- docs/failed_approaches_ledger.md row "Non-orthogonal fermionic encoding": "densifies as badly (M^2/M^4)" misreads
  Marruzzo (M^2/M^4 is the orthogonal count the biorthogonal form recovers).
- Group2 synthesis l.~89, l.~1082 and Paper 58 l.~228 "only the axial m-rule survives": scope to the per-centre labels.
- Workflow note: qa-round's lookup dropped a finding on a markup variant (fixed: now kept and flagged).

## Loop run 3 (2026-11-29) -- L0b SMALLs and NITs (edit bar; not fixed in the cycle)
- A3: swap row (abstract l.95-99, body ~1335): BeH2 Hopf+l 12->9 pinned only in sign, Pauli ratios 2.3-3.6x only as ">",
  the "because ... merges into joint stabilizers" mechanism untested; tab:backing says MEASURED live.
- A24: l.~1546 "Every integral matches an independent literature closed form to ~1e-61": only the exchange integral (Sugiura,
  test at 1e-38; certified record 3.1e-61); S, T, V better than 1e-40; no literature check for (AA|BB) or hybrids.
- B-b: abstract QFD paragraph carries no prior-art credit (body l.~1593 does).
- B-c: Theorem 1 environment has no inline [INTERNAL THEOREM] tag.
- B-d: Scope l.~1633 and Intro l.~169 restate the mechanism without the Curie/Bethe/Pontryagin credit.
- NITs: l.705-706 tense "finds ... attributed" and a logic slip (29.8% measured > 29.4% counted); l.810 "generically" understates
  the entry-wise result; l.1210-1215 [SYMBOLIC] on "monotone for every t" sampled at four t; Obs. title "has not reduced it" vs
  item 2 open; "What is new here is the census" reads as exclusive; +4.8% vs 3.736/3.5667 = +4.75% (check the unrounded R_eq);
  l.981-989 shibuya_wulfman corroboration is same-centre pairs with an off-centre nucleus, not cross-centre functions.
- Run 3 L1 round 1 SMALLs (verified SMALL; lines as of 2026-11-29): title "Angular Sparsity Is an Atomic-Sector Property" vs
  Thm 1(i) axial survival (16); novelty statements disagree across 83 / 1104 / 1593 (83); abstract swap figures vs unnamed
  Hopf+l baseline (95); W1e localization credited to this paper (109; recurring); Paper 14 restatement without matched-qubits
  (144; recurring); "the framework neglects the overlap" (builders only, 162); "GeoVac adds nothing to that continuous apparatus"
  understates Sec. census (181); "sparsity was never a discovered property" (229); intro NaH drops minimal basis (232); weight-one
  filtration "for every Neumann term" untagged (606); "the build" / "that distinction" dangling (773, 796); "only axial" vs sigma_v
  (823); R_inf = 289777/18471 as "Hence" from a fitted polynomial (840); shibuya_wulfman corroboration is same-centre (981);
  continuity heading states the rate bound the paragraph calls numerical (1124); front "only by changing the decay length" (1226);
  coherence front numbers 0.006 / 23% / 9% not asserted by the quick-mode test (1242, 1254); "exactly one place" (1271);
  NaH = "item 4" of cost conservation (device-measured, 1397); FCI D_e "not at all" (1417); orthogonalization Observation stated
  universally on two systems (1481); QFD "did not previously exist in the engine" vs l.537 (1519); tau-tail "explicit" bound
  rests on extrapolated ratios (1550).
- Run 3 L1 round 2 SMALLs (new ones; recurring ones above): "Every previous GeoVac molecular builder" vs Papers 11/12/60 (192);
  W1e re-read generally from one NaH run (236); "Every pi cancels" for the class on three integrals (648); decided census
  "no threshold is involved anywhere" beside a 1e-40 positive witness (701; the decision itself is exact); exchange closed
  form at unequal exponents is term-by-term (716); stale "the exact statement still awaits the engine" (815; engine supplied,
  l.358/783); "the +-1" with no visible term (837); undefined "W1d" (862); "decay-length law" credited as an addition vs
  "inherited, not new here" (1059); DLMF 30.3.4 downgraded on the oblate branch (1147); slope "rises" from -1.69 to -1.89
  (1168); cited identity and a measured collapse "both pinned" alike (1175); "inputs ... uses neither" and t_c as "fitted"
  (1217); item 3's backing is an R_eq error, not a measured cost (1322); Scope pointer to the corroboration (1648); polyatomic
  scope numbers backed by test_paper58_polyatomic_scope.py but no tab:backing row, and "matched minimal basis" is size-class
  only (249).
- Run 3 L1 round 3 SMALLs (new ones): "The answer is no" rests on a COUNTED census (169; Scope l.~1620 same reach); a_d, a_c
  used before definition (401); credit sentence points to proof step (i) for the descent reading, which is step (iii) (947);
  l.976 drops "cross-center"; "the framework's reported H2O geometry error" vs the 106.3 deg angular build (1016); the
  many-electron front paragraph names no backing and its test is slow, debug-driver, skip-if-missing (1235); "~15x" mixes the
  n_max=2 (13.8x) and n_max=3 (15.0x) counts (1291).
- Run 4 L0b: promoted to OWNER-LARGE and fixed (same families run 3 graded LARGE): the NaH-demo attribution to genuine
  integrals (l.~1416-1433 above; now names the basis too), the abstract "made quadrature-free" (l.~114 above; now "from
  their classical closed forms"), and the synthesis l.750 "abelian residue" (above; now copies the owner's per-center
  wording). New SMALLs: the bold front bound "nothing else moves it by more than 1.2%" is pinned only by registry entries
  `front_resid_*` from a debug driver, and `test_ladder_quick_h2_pointwise_residual` asserts |dcos| <= 0.01 against the
  printed 0.006 (test owed: pin the four front residuals); synthesis l.639 "and given a group-theoretic mechanism" (Thm 1
  explains the sparsity loss; W1e is read as the construction's cost, l.236); synthesis l.640 "(Papers 19 and 20; Ref.
  loutey_paper19)" cites one of the two (no Paper 20 bibitem); synthesis l.1217 DMRG parenthesis is Papers 19/20 evidence
  beside Paper 58's "corroborates".
- Run 4 L1 round 1 SMALLs (new ones; recurring ones above): "We give the mechanism [INTERNAL THEOREM]" beside "the
  mechanism is classical, not ours" (61); swap-cost Observation's N2/F2 values, 2.3-3.6x and merging mechanism not asserted
  (test pins the BeH2 sign only) (95); Paper 14 restatement without "matched qubits, not matched accuracy" (144, NIT,
  names owner); "The sparsity was never a discovered property" beside the census's 70% label-forced zeros (229); "matched
  minimal basis" across different radial families (247); "the next two paragraphs" inside one LaTeX paragraph (440, 502);
  "a closed form now exists for every class" at unequal exponents (717); E1-value / gamma open-problem statement uncited
  (729; cite e.g. Lagarias 2013, Bull. AMS 50, 527 after checking it); "narrower" comparison displaced (774); "that
  distinction" referent (797); stale "the exact statement still awaits the engine" (814); "only axial" vs sigma_v (826);
  Thm 1(iii) no inline tag, no tab:backing row (897); same-centre S zeros include radial orthogonality (906); m<=2 checked
  with only the m=0 dictionary derived (1141); analyticity moved from A to "the coupling" (1149); slope "rises" while the
  values fall (1166; recurring); DLMF 30.3.4 on the oblate branch may follow from Hellmann-Feynman (1186; upgrade
  candidate, needs a proof); "[MEASURED]" compound-matrix extension on two-electron systems only (1221); Lowdin covalent
  row -38.0% with no R_eq vs -153% at R = 3.5 (1447); +4.8% vs 3.736/3.5667 = +4.75% (1453, headline 5 rounding; check
  the unrounded R_eq); Obs. truncation as a general law on LiH and NaH (1477); truncation test pins only an inequality
  (1491); "every integral matches an independent literature closed form" named for two (1540); tau-tail bound assumes
  the ratios keep decreasing (1547); tab:backing caption points corroboration to sec:scope (1644; recurring).
- Run 4 L1 round 2 SMALLs (new ones; recurring 61/144/169/236/247/797/824/897/1148/1221/1287/1476/1545 above): 838
  (identity-included) beside the identity-excluded 27.90 Q linearity, neither convention named (39, 143); the
  inflation limit "saturates rather than diverging" for all n_max rests on unproved count identities and a fitted
  quasi-polynomial (841); the decay-length law listed as an addition of the front vs "inherited" (1059; recurring); seed
  e^a E_1(a) attributed to sec:qfd, which never introduces it (1116); "did not previously exist in the engine" beside
  sec:census's exact two-centre S and h (1513); "[SYMBOLIC] ... all tau > 2 are exact zeros" with a test comparing
  tau_max 2 vs 5 at one precision (1529); "status" sentence beside the minimal-basis model constants (1587). Round-2
  UNBACKED "This is bond-order collapse---the k-th compound" DELETED (no derivation; 2nd compound of the 2x2 overlap is
  1 - S^2, not the HL S^2).
- Run 4 L3 citation caveats (verdict on the abstract's "classical closed forms": CORRECT): the hybrid row's classical
  status rests on "analytical formulae, which exist [barnett_coulson1951]" (Barnett-Coulson not fetched; UNVERIFIABLE)
  while census l.372 tags only the first and last rows [PRIOR ART]; l.1513 "did not previously exist in the engine;
  they are derived" reads as a new derivation (it is the credited Mulliken route); Lesiuk I's "elementary functions"
  wording for the Coulomb integral not found in pp.1-4 (UNVERIFIABLE).
- Run 4 L1 round 3 SMALLs (new ones): "fewer correlation degrees of freedom than the runs that failed" vs the
  single-determinant explicit-core HF among them (106; sec:nah limits it to FCI/DMRG); "The framework neglects the
  overlap" drops "the builder" (161); l.372, 658, 1108, 1126, 1507, 1659 consistency NITs (see round-3 record).
- Run 4 L5 DELTA SMALLs/NITs: matrix row 595 "Argument tier, not theorem tier" vs the owner's [INTERNAL THEOREM] with
  proof (no test either way); l.873 "surviving abelian and dying non-abelian parts" (loose); synthesis l.89 "abelian
  residue of the molecular point group"; synthesis l.60/1081 "only the axial m label is exact (Paper 0)" vs Paper 11's
  exact separation constant (Paper 0 claim, out of family); l.236 "replacement rather than correction" from one system;
  l.1024 Pred. angular "k-bit grading" holds for Z2^k only (C4, S4 cyclic); abstract "net of an explicit tail bound"
  (measured monotone tau-ratios); l.797 restore "counted"; tab:backing has no Thm 1(iii) row; test_paper58_nah_ladder
  l.25 "percentage figures are quoted against" experiment (caption: in-basis FCI); test_paper58_qfd l.22-24 "reproducing
  it in-suite is too slow" (test_paper58_lih_certified.py does); Paper 18 l.328 / Paper 34 l.1307 "native closed-form
  evaluation of all four" without "classical"; synthesis l.1068 NaH sentence without basis or cost.
- PI items (not PM calls): (1) Paper 19's dated W1e subsections (l.2164, 2193-2195, 2360-2364) still give the
  pre-localization "deep / multi-determinant correlation" diagnosis with no pointer to Paper 20 l.1156's localization;
  Paper 19 is out of this target. (2) DLMF 30.3.4 on the oblate branch: Hellmann-Feynman gives dlambda/dgamma^2 =
  <z^2> - 1 in (-1, 0) for every real gamma^2, so the rate bound could move from "verified numerically" to proved, with
  dA/d(c^2) = <eta^2>; a new proof, so it needs the PI and a guard test first.
- Run 4 return-to-L1 round 1 SMALLs (new ones): exchange row tagged [PRIOR ART] "known" includes this paper's weight-two
  master-integral clause (372); 743, 774, 836, 844 (inflation limit tier; recurring), 982, 1115, 1126, 1388, 1504, 1639,
  1656 consistency/tier NITs (see round record).
- Run 4 return-to-L1 rounds 2-5 SMALLs (new ones; recurring 61/144/169/236/797/1183/1473/1542/1640 above): abstract
  same-centre Gaunt "persists" without "in g and S" (h keeps only m) (75); Lowdin re-reading abstract generalizes to the
  heterogeneous-nested experiment the body does not address (87); "which attribute" credits Maslen-Trefry to both
  Lesiuk papers (376; only lesiuk2014b); "GeoVac adds nothing to that continuous apparatus" under-claims the body's
  exchange-order and weight-two results (182; two-way); polyatomic comparison does not state the bases (M = 7 FCI vs
  Paper 17's composed basis) (248); "six of the ten" vs "every L >= 1 hybrid of the panel" (588); gamma assigned to
  exchange only, hybrids carry gamma_E + ln R at a_d = a_c and Ei at a_d > a_c (725); abstract swap numbers mix the
  Hopf-only and Hopf + l baselines (96); 838 identity-included beside 27.90 Q identity-excluded (40; recurring);
  [COUNTED] tag on the fit extrapolation (842; NIT); 1579 Newton precision statement tier; synthesis l.993 keeps
  "angular sparsity" for the one-centre asset (legitimate; NIT).
- Run 4 second L5 SMALLs/NITs: synthesis l.1213 "lost under genuine two-center evaluation, where only the abelian (m)
  residue survives" (scope to the cross-center per-center labels); title "$l$-Selection Sparsity" vs the h block,
  where one-center products also lose l-selection (true for g and S; scope "two-body and overlap" if retitled again);
  README l.249, geovac_positioning l.21, Paper 20 l.141 "the genuine cross-centre tensor is l-dense" (counted; same-
  centre residual); synthesis l.90 "abelian residue of the molecular point group" (recurring); synthesis l.1172 "small
  systems"; certified_reference_values l.895 "60-digit claim is campaign-level" (test now pins 1e-55; understated);
  Paper 57 l.356 "explicit non-selection theorem ... the W1e period-class diagnostic" vs its own l.696 "empirical"
  (Paper 57's own sentence); test_paper58_coherence_front quick test |dcos| <= 0.01 at one R vs the prose 0.006 and
  four residuals (recurring; test owed); DLMF 30.3(ii) cited on the oblate branch while 30.3.4 is withheld (see the
  Hellmann-Feynman PI item).
- PI item (3), widened from (1): the W1e "deep / multi-determinant correlation wall" reading survives in the dated
  W1e paragraphs of Paper 17 (l.913-923, 939-942), Paper 34 (l.7160-7167, 8090-8093, 8135-8136, 8169-8171) and Paper 19
  (l.2164, 2193-2195, 2360-2364), none pointing to Paper 20 l.1156's localization or Paper 58's NaH result. Co-owner
  historical records outside the paper_58 target: whether to add forward stamps is a PI call.
- For the next run's L0b (found by the final consequence reader, after the off-ramp): l.165 "its same-center
  construction ... is what preserves the sparsity" and synthesis l.774 "the sparsity and the atomic-sector evaluation
  are the same choice" are kin of the deleted "declining to evaluate the bond" sentence (the m-rule and same-centre
  Gaunt sparsity survive genuine evaluation); test_paper58_coherence_front comment now says the quick test checks the
  pointwise claim at 0.01 while the paper states 0.006 with a >1% support condition (test owed).
- 2026-11-29 W1e pointer sweep (PI delegated, decision 2): the stale "deep / multi-determinant correlation" verdicts in
  Papers 17, 19 and 34 now give Paper 20's localization and Paper 58's NaH result. Left for Paper 19's own /qa (its
  argument, not a pointer): the Class-3 "multi-determinant correlation" partition (l.2360-2372) whose only chemistry
  witness was W1e, with its "because they project onto the zero-entropy submanifold" rule; the closure candidates
  "fully-correlated all-electron treatment" and "acceptance of scope" (l.2257-2262); l.2065-2067 "addressed only by F4"
  vs F4 RULED OUT; the H1-class reading (l.2298). Paper 34 l.7170 "the bridge to W1e is the deepest cross-domain
  pattern in the multi-focal-composition arc" and l.8169 "second-row binding energetics" as calibration data.
- Run 5 first L5 SMALLs/NITs: l.236-239 "W1e ... the accumulated cost of that construction" (W1e was named after the
  opt-in cross-block h1 was added, Paper 19 l.1977; the reading now leans on "two-body atomic-sector"); synthesis
  l.1213 and l.1241 ("past two centers is the open polyatomic question": the route is measured as scope, the open item
  is the three-centre class); tab:backing caption legend defines "owed" with no owed row and not "proof sketch";
  matrix rows 617 ("driver-level ... 30-digit LiH", now rebuilt in-suite) and 608 ("OWED" beside the migrated test);
  test_paper58_eri_census.py:146 "the cross-center tensor is dense" (counted); atlas door 11 survivor column omits
  sigma_v; claims_register row 22 tier "MEASURED + SYMBOLIC" (owner: INTERNAL THEOREM); Paper 14 l.1729 "100% of its
  m-conservation limit (LiH)" vs the 5.6-6.3% same-centre Gaunt removal (different object? reconcile); Paper 34
  l.8162 and Paper 19 l.2282 "does not autonomously generate ... second-row binding energetics".
- Run 5 return rounds 3-6 SMALLs (not fixed): l.40/143 838 is identity-included beside 'exactly linear'; l.144 exponent comparison has no matched condition; l.177 credit to Avery vs the Slater two-centre tradition the census uses; l.238 'replacement' from one system; l.251 polyatomic comparison at unmatched basis; l.278 'the reason this census can make a claim about exact zeros'; l.353 'partially supplied' vs 'all four classes'; l.404 a_d = a_c undefined at first use; l.46 'We settle' over a COUNTED g row; l.117 'explicit tail bound' rests on a measured monotone trend; H2 guard d_h/d_g margin 240 vs asserted 100.
- Run 5 second L5 SMALLs/NITs (not fixed): l.969 'the one rule that organizes the connections is the non-crossing rule' (one-electron diatomics cross; suggest 'for many-electron states'); l.368 hybrid row gamma 'at equal rates' omits the second coincidence; synthesis l.720 and l.1206 drop 'untransformed'; synthesis l.775, field guide l.468, P18 l.328/362, P34 l.1307, P57 l.158, forced_free_seam J1 drop '0<a<b' or the prior-art credit; period_ladder l.545 tag [SYMBOLIC] vs owner [SYMBOLIC + MEASURED], l.777 'decide which integrals vanish' without (AA|BB); docs/chemistry_period_inventory.md rows 3b ('closed form not found stated') and 3c ('no closed form') stale; claim matrix l.586 hybrid seed set, l.608 'OWED' stale, l.617 'driver-level' LiH stale, l.623 attribution; claims_register row 22 tier column 'MEASURED + SYMBOLIC' vs INTERNAL THEOREM; README l.16 routing line; Paper 60 l.250 restates Obs. cost_conservation as a law; 'l-dense' paraphrase at P20 l.141, README l.249, positioning l.21, claims_register row 19.
- PI item (title): 'atomic sector' is defined at l.193 as each product on a single nucleus, which includes (AA|BB), a class with no l-selection zeros (l.858); the title is true in the single-center sense of l.1620. Reviewer graded NIT.
- Run 6 L5 #1 SMALLs/NITs (not fixed): l.165 "keeps the Gaunt rule by construction, which preserves the sparsity" (the builder's sparsity vs the genuine tensor comes from omitting the cross classes; the 176 Gaunt removals are in both columns, l.345-348); l.251-255 R_eq references unnamed (BeH2 is a computed r_e, test l.40); l.756 "the first object a polyatomic requires" (three-centre nuclear attraction and (AA|BC) are needed too; Paper 18 l.379 copies it); l.1624 "closes the one route the roadmap had left" vs Obs. cost_conservation "open"; sec:nah never says the basis differs from the failing runs' hydrogenic basis (only "in the basis below"); synthesis l.1214-1219 drops the Paper 20 credit and says "genuine-integral construction recovers"; synthesis l.1066 "NaH binds with genuine two-center integrals" without the basis; synthesis l.1239 "extending the genuine-integral route past two centers is the open polyatomic question" (understated: the polyatomic route is measured as scope); done.md W7 still joins the FCI anchors to the RHF ladder and points at l.188-198; claim_test_matrix l.614 "at the paper's one-decimal precision" while tests/test_paper58_polyatomic_scope.py:167/179/183 assert +-0.1 windows (tighten to round(x,1) after measuring the angle's centred fit); the H2O test never asserts len(orbs) == 19; claim_test_matrix l.608 "OWED" vs tab:backing LIVE; Table II caption "finer grid shifts the 3-det value to 3.72 a0" is docstring-only.
- Run 6 L1 return round 1 SMALLs (not fixed): l.89 abstract Lowdin re-reading compares a Pauli-count inflation with a counted ERI ratio without saying the metrics differ; l.728 "standalone Euler gamma that survives assembly at every tau" vs the QFD section's tau=1, tau>2 exact zeros; l.768 "With two linked densities the radial core leaves the polylogarithm hierarchy" (scope to (XY|XZ)'s radial core, Paper 59); l.777 "What the build does settle is narrower" has no antecedent; l.801 "Subject to that distinction" has no referent; l.818 "the exact statement still awaits the engine" (the engine is supplied; the re-census is what is owed); l.982 shibuya_wulfman "independently corroborated" (a hard-coded rule on same-centre orbitals is not the cross-centre case of Thm 1(ii)); l.1123 "The smoothness asserted above" (the analyticity proof covers A(c^2), not the companion curves); l.1482 observation box generalizes from two systems; l.1521 "one-electron two-center closed forms did not previously exist in the engine" vs l.269-296, 541-545.
- Run 6 L1 return round 2 SMALLs (not fixed): l.253 H2O bond angle 106.3 deg has no stated treatment/rung (RHF at M=19 per the test); l.365 table cell drops "as functions of R" and "a>b not checked", and "the seven integrals of the text" collides with l.523's different seven; l.621 "weight two, not one" is proved against the exp/ln/Ei atom class only; l.786 "confirming the native value is the exact in-basis one" from a convergence sequence (exactness is Sec. qfd's); l.1020 Pred. angular "abelian of order 2^k admits a k-bit grading" holds for elementary abelian Z2^k only (also l.1632); l.1053 "adds ... a measured decay-length law" vs l.1092-1096 Herring credit; l.1372 "The underlying obstruction has been characterized" above the Observation tier; l.1607 "native block matches literature closed forms to 60 digits" (only the exchange integral is matched to Sugiura; the one-electron block has no literature comparison recorded).
- Run 6 L1 return round 3 SMALLs (not fixed): l.61 abstract tags the mechanism [INTERNAL THEOREM] beside "the mechanism is classical, not ours" (tag the census/assembly, not the mechanism); l.154 provenance "CHANGELOG v2.19.4--v3.87.0" (no v2.19.x entry exists) and DMRG "bit-identically" (record: ~6e-13 Ha agreement; neither Paper 19 nor 20 reports the DMRG run); l.170 "The answer is no" unqualified (g row COUNTED, corroborated at n_max=2 on one configuration); l.399 a_d = a_c used in the exchange paragraph before the hybrid rates are defined; l.568 singular-point structure untagged after a [SYMBOLIC PROOF] block (panel finding, mod primes); l.656 hybrid class "{E1, ln}" vs table l.364 "{E1, Ei, ln}; gamma at equal rates"; l.696 "genuinely nonzero" decides the implementation's closed forms (8 sampled entries checked independently; the Gaussian entry-by-entry check partly closes it) -- state the limit; l.1163 rate bound stated for decompactification in general (proved homonuclear); l.1242 coherence front 0.006 and the bold 1.2% rest on the driver (test asserts 0.01 at one R, quick mode); l.1542 = A24 (recurring); l.1576 "certified" R_eq, D_e, k at 45 digits from dps 45/60 agreement (test pins 1e-27).
- Run 6 L1 return round 4 SMALLs (not fixed): l.646 "A_j rational functions" (mixed principal quantum numbers put a square root in; "every rational coefficient" at l.682 over-general; the decision survives over algebraic coefficients); l.661 "this paper's own sector" points at the atomic sector the paper contrasts itself with; l.742 m!=0 exchange membership in the nine-function span stated without "given Pachucki's Eq. (16)"; l.841 [COUNTED] tag on the fit extrapolation R_inf (recurring; MEASURED/fit); l.926 and abstract l.75 "same-center blocks retain Gaunt selection" (two-body and overlap only; the h row is m-rule only); l.1208 tail-law figures 2/9/24/62% and "dense scan" vs the test's 3%/12%/15%/30% at four points; l.1394 NaH "item 4 of Obs. cost_conservation" (item 4 is device-measured overlaps); l.1511 seed content omits Ei for the hybrid class; l.1574 and abstract l.116 "exactly the atoms ... and nothing else" (the root of the 2x2 and the 1/(1+-S) normalizations); l.1664 Pred. angular UNTESTABLE "needs angular build" vs the Sec. I.A bent-H2O build; l.1674 Obs. truncation tab:backing MEASURED vs the Observation's general wording. UNBACKED l.1633 (linear-scaling distance sparsity): cited Goedecker, Rev. Mod. Phys. 71, 1085 (1999).
- Run 6 second L5 SMALLs/NITs (not fixed): Paper 58 l.151 the PK cross-center barrier predates the W1e name (it attacked the W1c residual; "the second-row binding failure, whose inner-region residual is named W1e"); l.235 "the corresponding gain" (residue of the integrals-alone attribution; basis also changed); l.1404/1446 "FCI (91 det)" counts every M_s sector (singlet space 49; say "complete 12-in-14 spin-orbital space"); l.1084 "lies in 2.12-2.19" (table spans 2.13-2.19; band includes n=5,7 not tabulated); abstract l.107 "which is what makes the inference go through" forward reference; Paper 57 l.78 and l.258 "six independent sprint attempts" (owner count: five, Paper 17 l.966 / Paper 19 l.2249; F1 opened W1e, basis enlargement = F6 double-counted); group2 synthesis l.1206-1210 places the sparsity-vs-physics trade "at the second-row wall W1e" (follow the abstract's new wording); synthesis l.1234-1236 "the genuine two-center construction of Paper 58 crosses it (NaH binds at +4.8%)" drops the basis and "on this system"; group4 synthesis l.325-332 gives no pointer to Paper 58's NaH result; Paper 34 l.1344 catalogue tag "{E1, ln, gamma_E} at weight one" without "per Neumann term"; claim_test_matrix l.118 Paper 18 row "at transcendence weight one" without "term by term"; period_ladder l.249-252 "that describes the integrated value"; field guide l.472 cites Paper 12 for the weight-two sum; restatements dropping "as functions of R" / the m!=0 Pachucki condition (Paper 58 l.365, synthesis l.778, field guide l.472/741, period_ladder l.197, Paper 34 l.1323, Paper 57 l.158, README l.236, seam J1 "weight-1" column).
- Run 7 L5 SMALLs/NITs (not fixed): title "Multi-Center Bonding" while Thm 1 is stated for two nuclei on the z-axis and the polyatomic reading is Pred. angular (conditional, UNTESTABLE) -- joins the open PI title item; abstract l.100-105 and intro l.234-237 give 91.1% of in-basis FCI binding without the body's D_e caveat (55% of experiment retained, l.1455); Scope l.1620 premise "the one route the roadmap had left" has no body locus (recurring); abstract l.68 "Of the per-center angular labels" drops "continuous" (restored l.73); synthesis l.1206-1219 credits the recovery to the "genuine-integral construction" without the basis change (recurring); Paper 32 l.5446 "which claims no sparsity-preserving route around it" (say "which makes no sparsity claim"); synthesis l.1066 NaH without the seven-orbital basis; "as a function of R" dropped at Paper 58 l.364, Paper 34 l.1322, Paper 57 l.158, atlas l.19/39, seam J1 (and its "weight-1" class cell without "per Neumann term"), README l.236, Paper 18 table l.333-337; Pachucki Eq. (16) premise dropped at chemistry_period_inventory row 3c ("label 39": confirm the arXiv numbering), P18 l.363, P59 l.99, field guide l.471/741, synthesis l.778, period_ladder l.197; synthesis l.60/1079/1098 "only the axial m label is exact" (attributed to Paper 0; drops same-centre Gaunt and sigma_v).
- Run 7 regrade note: synthesis l.1234-1236 ("crosses it") and claims_register row 22 tier were logged SMALL by runs 6 and 5; run 7's reviewers showed each STRONGER than the owner (the wall as a class; MEASURED + SYMBOLIC over an INTERNAL THEOREM proof sketch), so they were graded SURFACE-LARGE and fixed with C16/C25 entries.
