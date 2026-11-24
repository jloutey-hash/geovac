# Paper 59 — QA debt

Created 2026-11-22 by /qa paper_59 FULL #5 (unseeded; the first run under authoring conventions 14-19). Edit bar:
SMALLs are fixed in one scheduled sweep, not inside a cert cycle. Line numbers are the reviewed snapshot (tag
v6.8.10); search by quoted text.

## Open PI decisions (added 2026-11-24 after run 5, PI-directed)
These are the PI's calls, not sweep items. Each is logged in full below; this list gathers them in one place.
1. **Title scope.** "Two Linked Two-Center Densities Give an Elliptic Radial Core" states a general law, while the
   body's radial-core analysis is for 1s orbitals at a common exponent, and the elliptic class is an
   [OBSERVATION] "on every instance tested" (l.307). Options: keep it, or add the scope (e.g. "... for 1s Orbitals
   at a Common Exponent"). PM recommendation: add the scope. That would be a deflating edit, but titles stay with
   the PI. (Logged at run-3 and run-4 B1 and in the run-5 L0b notes below.)
2. **Tag upgrades (strengthening; PM recommendation: leave as is).** Five results carry a weaker tag than they
   could earn:
   (a) the subordination identity, derivable in three lines -> [SYMBOLIC];
   (b) the Borel transform psi and the Stokes amplitude a_*^2, re-derived exactly;
   (c) the cusp constant, exact;
   (d) eq:besselmoment, classical Parseval -> [SYMBOLIC]; L(0,rho) = K(1-rho) is exact;
   (e) the D ln D coefficient 1/sqrt(rho), now [MEASURED] with a test, follows from the E_2 tail -> [SYMBOLIC].
   Each needs a written derivation plus a guard before its tag moves. They are optional: no claim is wrong as
   it stands. (Run 5 L1 round 1 and FULL code notes below.)

## SMALL sweep (FULL #5, 2026-11-22)

Owner, front matter to sec:reduction (l.1-431):
- l.310-311 "The two two-center negatives---no pi, no dilogarithm---are genus-zero properties": the dilogarithm is
  itself genus zero and the diagonal period is pi/(2 sqrt c); say "weight statements inside genus zero". Watch-note
  W4 asks for the current wording (criteria re-freeze, PI item).
- l.302-304 "degenerate only on ... s=t or s=1-t" omits s,t in {0,1} (c=0).
- l.379-380 the characteristic roots are branch points of y^2=Q(x), the x-model, not of eq:curve in k.
- l.249-251 the 1.8e-6 residual is the finite-difference zeta-derivative (h=2e-3; measured 1.82e-6, 3.7e-7 at
  h=1e-3), not "angular and Feynman quadrature" (RULE-14 cause sentence); eq:reduced prints Delta without zeta.
- l.209-211 4.3e-7 is measured against the 8-Gaussian value; against the Slater value it is 5.0e-7.
- Reading paragraph l.417-427: "one Compton wavelength" holds only at zeta D = 1; "third centre enters only through
  space" (D2 is the third centre's position); "the three cusps" has no referent since the move to Paper 61.
- l.147-148 "the production baseline for any cost claim below": no cost claim remains (rewrite residue).
- Abstract l.60-65 the obstruction sits under [OPEN] (it is SYMBOLIC + MEASURED); l.53-56 "characteristic exponents"
  means characteristic-polynomial roots; l.78-80 lists "a fourth center" among rungs (it adds no genus).
- l.162-164 "What is new here is the reading" flat, and "hence ... a molecular integral" drops the radial-core scope
  (headline 6 integral-level: PI item with the title).
- Conclusion: "Two centers close at genus zero over {E1, ln, gamma}" drops "term by term" and the unequal-exponent
  master caveat (Paper 58); eq:pf attributed to the radial core rather than the one-mass slice N(D); "the one
  frontier that remains" beside the undecided class at one geometry; "to our knowledge" paraphrases the body hedge.
- Two-way upgrades: l.409-411 "regression-tested at one point each" (test_paper59_pf_dictionary_guards: five points,
  1e-28); l.427 "not regression-tested" (guarded at 1e-12); eq:K0 "[MEASURED, 6e-18]" (witnessed 1e-35, classical);
  L(0,rho)=K(1-rho) quoted at 19 (l.449) and 14 (l.560) digits, exact by substitution.

Owner, sec:obstruction to sec:f12:
- l.520-521 "cannot reach N(D)" vs l.581-585 the Laplace route ("directly in D").
- l.571-573 "local at the irregular point (hence algebraic)": locality does not imply algebraic Stokes data (RULE-14).
- l.556-558 "the entire trans-series ... algebraic connection data" from one sector measured.
- l.545-546 Borel-Pade "confirms" runs on the closed-form psi (tautological), tolerance 2.5% vs "~1%", -1-2i unchecked;
  l.552-555 Stokes amplitudes "1e-37" tested at 1e-30, one sign, rho=1/5 only.
- l.610 eigenring "robust across pole windows": one window tested; l.661 "topological invariant" from two rho.
- l.805-806 "the same-pair collapse is a property of the Coulomb kernel" (symmetric patterns still collapse).
- l.817 [OBSERVATION + PRIOR ART] tag with no citation in the paragraph; the paragraph is a reading (RULE-18).
- l.811-813 "two test points ... to 1e-15": Table III matches its printed digits only; HG3 scored after disposition.
- F12 tests: 1e-14 claimed, 1e-10 tested, R=0 only; the multicentre test's geminal half is a weak discriminator.
- Paper 61 pointer l.669-672 sits under [SYMBOLIC + MEASURED]; the placement is [OBSERVATION] in Paper 61.
- Upgrade candidates: "N(D) is not a period of a Fuchsian connection" is provable from irreducibility plus the e^{+D}
  solutions; eq:inmodule existence is automatic for the rank-four module (only deg P_k = 2 is measured).
- No test: D ln D (re-measured, coefficient rho^(-1/2)), eq:laplace slice, large-order constants, rho = 1/4 switch.

Owner, sec:scope:
- Heading "The integrated value leaves the two-center class" and loci l.130-131, l.315-316, l.832-833 drop the
  linear-independence assumption (the abstract and conclusion keep it); the assumption is "over Q" at l.1033 and
  "over Qbar" at l.1268 (say why, once).
- Record-only legs not marked as such beside guarded ones: the l = 1000 constant scans, the l = 220/580 exponents,
  the equal-arm 17 constants, the l = 300 decay, the order-9 division and the 1970-unknown bound; guards one prime.
- l.1140 "(derived; ...)" for degree-l harmonics: matrix row 897 says "argued" beyond l = 2.
- l.1154-1155 "within 1.8e-10 (tolerance 1e-10 at the first two geometries ...)": give the maximum per geometry.
- l.1293-1294 "the open problem below" poses only the radial core's question.
- l.1285 "record IC's addendum", "record IN's check": code names undefined in the paper.
- Water: "~1e-9 by L ~ 12" (max 5.4e-9); O 1s "6e-8 short at 18 Gaussians" and "stable to thirteen digits" are
  CHANGELOG-only; hydrogen p "within 0.002" (PB-U 0.00203); alpha7+alpha9 "1e-4 at l = 60" (guard: l = 40, 1.5e-3);
  zero contact "0.5-1.9% at l = 35, four cases" (guard: one case, l = 30, 2%); "each piece alone ~ l^-2" (NA piece
  only tested); C|Y-Z|^7 with its D1 = D2 constant stated without "at equal lengths".
- RULE-17 history lines: l.903-904 "Our earlier literature search ... missed it", l.995 "we looked for it";
  RULE-18 unlabelled readings: l.890-891 (Tan), l.958, l.976-977, l.988, l.1311.
- Two-way upgrades: p_pi / odd 3d amplitude ratios extrapolate to the derived value within 1% (prose gives raw
  l = 220 ratios); "x* has no 5/2 exponent" needs no minimality hedge; water one-sign holds from l = 0.

Citations:
- ozdogan2012 described as "expansion or one-dimensional numerical quadrature" (the source is analytic, one
  expansion) and called both "analytic" and one of "the numerical treatments" (l.117-119, l.848-849).
- bbbg2008 Eq. 30 carries a cos(wt) factor; it is not the p1 = p2 = 0 case of M (l.339).
- broadhurst2016's main results are non-critical L-values (l.690 "reach critical L-values").
- novosadov2025 DOI does not resolve; add mathnet mm4599 or Math. Models Comput. Simul. 17(4), 435-441 (2025).
- Metadata: hofmann2013 PRB 87, 235125; lairez_vanhove2023 article number; harris_michels1967 pages.
- katz1990: add the pinpoint (2.10.2). Silverstone 1967 PNAS content UNVERIFIABLE (paywalled): if it already gives
  (AA|BC) coefficient by coefficient in closed form with a fixed constant set, the 21-constant result overlaps it.
- bibitem test_routeC still annotates test_paper59_corner_sigma2.py with Paper 61 claims.

Code and tests:
- tests/test_paper59_operator_exponents.py and test_paper59_contact_amplitudes.py read debug/data at test time
  (tracked, hash-pinned); move the files to tests/data/ before the next debug/ archive sweep.
- test_paper59_pinch_germ.py header says it guards a sentence "PROPOSED ... not in the paper".
- test_routeC_momentum.py:135 docstring "the integrated value's class is open" is stale.
- Six test_paper59_* files carry "Paper 59 sec:density_ring" docstrings for content now in Paper 63.

Coverage gaps (load-bearing; PI items) -- the first two CLOSED 2026-11-22 (v6.8.12, PI-approved): tests/test_paper59_landau_pinch_amplitude.py and tests/test_paper59_integrated_class_full.py, each fire-tested and separately reviewed (ACCEPT WITH FIXES, fixes applied); the count of six stays record-backed:
- The unequal-length Landau-pinch amplitude Phi (3.2e-5 in four registered cases) has no test and no matrix row.
- The integrated (XY|XZ) class: the guard checks one component, one geometry, one prime, on a stored sequence; the
  prose states six of 31 components at two geometries and two primes (record-backed). An NA-style fresh-prime
  recompute of all six components at both geometries would close it.
- The Gaussian crossover l* (self-described as not new) has no test or row.

Synthesis, front door and other owners (SURFACE, SMALL/NIT):
- group2 synthesis l.845-848 "The gate is therefore set by the densities" (residue of the deleted F12 claim);
  l.821-825 "The exception is" (two kernel-moves-the-class cases) and the dropped "master's operator, not the
  physical integrals" cap.
- period_ladder l.605-606 "The message of that paper is a relocation, not a solution" (an owner reading the owner
  no longer states).
- Integrated class restated without the independence assumption: group2 synthesis l.807-808, group3 synthesis
  l.1478-1479, field guide l.472-474 and l.738-739, INDEX row 59, claims_register row 23, atlas rows 19 and 39,
  Paper 18 l.400-401, Paper 34 l.1356, Paper 58 l.776.
- Paper 58 l.768-770 attributes the Gamma(2) family to Paper 59 (Paper 61's).
- Paper 57 J9 "rational kernel ... test-backed at several": the geminal is tested at zero and two two-centre
  densities only; the owner now scopes the observation to the Coulomb kernel.
- docs/walls/register.md points to "Paper 59 sec:beyond" (no longer exists).
- The Paper 59 \date (August 16, 2026) predates its revisions.

Self-check additions (FULL #5, rounds 1-2):
- Abstract l.72-75 "its bond-angle operator ... keeps a piece of order six": the integral's own operator was not
  found; the operators of its 31 constant components were built (say so); name "(XY|XZ)" there too.
- Bond-angle operators subsection: "the constant components alone carry seven distinct operators of orders 6 to 13"
  is reported-only in record AO3 (one geometry, one prime, L <= 1000; five components with no operator to R = 24);
  "the first on floating-point data" reads as the exact search (name the floating-point search).
- l.714-715 the Paper 63 pointer sits on c_{3,0} = int K0^3 only; the chi_{-4} twist and level-12 form rest on LMFDB.
- l.1289-1290 "the open problem below" vs the subsection's "one remaining question" (N(D)'s closed form).
- l.782 "(the observation closing this section)" points weakly at the kernel-mass evidence (the geminal paragraph).
- Paper 57 l.158 "the class leaves the polylogarithm tower" (say "the radial core").
- Paper 18 l.404-407 "the reason Gaussian orbitals ... displaced Slater orbitals" (RULE-14 cause sentence; the same
  sentence was deleted from Paper 59 in v6.8.10).

PI items (FULL #5) -- the title and headline 6 DONE 2026-11-22 (v6.8.12, retitled; headline 6 re-frozen); the third round replaced by a claim-search DELTA (PI-approved):
- Title and headline 6. The main title "The Three-Center Electron-Repulsion Integral Is an Elliptic Bessel Moment"
  says more than the body (the radial core of (XY|XZ); (AA|BC) stays genus zero; the integrated value's class at one
  geometry is undecided) and is the likely source of the Avery-map error. Frozen headline 6 uses the same
  integral-level wording. Recommendation: retitle to the radial core of (XY|XZ) and re-freeze headline 6 to match.
- Watch-note W4 asks for "the two-center negatives are genus-zero properties", which is not literally true (the
  dilogarithm and pi are genus zero); re-freeze to "weight statements inside genus zero".
- A third self-check round on sec:f12 (the round-2 fix), or leave it to the next DELTA.

Claim-search DELTA additions (2026-11-22):
- "too" with an unclear referent after the exchange sentence: abstract l.72, Conclusion, Paper 18 l.400, Paper 34
  l.1356, claims register l.48, atlas l.19, seam l.145.
- Paper 57 J3 (l.163) and seam J3 (l.151) file the genus-one fibre under "third nucleus" with no note that J1's
  exchange shares it; the seam's P column mixes integrated-value classes (J1) with fibre classes (J3, J4, J6).
- group2 synthesis heading "The transcendence frontier at the third center" (body scoped).
- topic lookup l.408-409 name the integral where the owner names the one-mass slice or radial core; Paper 61's title.
- docs/neumann_general_m_build_plan.md l.1157, l.1332 "the third centre is ELLIPTIC" (historical plan; archive or point).
- No test builds the exchange specialisation (Z = Y) of eq:reduced; tests/test_routeC_momentum.py checks the curve only.
- Paper 59 l.1031 vs l.1264: independence over Q vs Qbar; sec:f12 cites Paper 58 now, other loci cite Paper 18.
- Paper 18's "two-centre negatives ... are genus-zero properties" (l.400) and "the first object a polyatomic requires".
- PI item: the door tables (atlas, field guide, period ladder) now name both the elliptic radial core (door 11's exchange
  shares it) and the bond-angle class result at door 13; whether to move the elliptic price to door 11.
  DONE 2026-11-23 (v6.8.14, PI-approved): door 11 carries the exchange fibre, door 13 the bond-angle class.

Claim-search DELTA #2 additions (2026-11-23; SMALL, units not opened by a LARGE fix):
- sec:reduction Reading block (l.407-421): "the genus jump is a mass-splitting phenomenon" (gloss); "the three cusps"
  (Paper 61's modular content, undefined here); "the physical point is one Compton wavelength of Euclidean-time
  displacement" (the line's own a_i p_i = zeta D_i gives zeta D_i, e.g. 2 at the reference geometry; check, likely
  delete); a [MEASURED 1.8e-10] result inside the Reading block (rule 18).
- sec:obstruction l.513-515 "the Fuchsian elliptic-polylogarithm machinery ... cannot reach N(D)" vs l.575-579, which
  proposes reaching N(D) by Laplace-transforming that solution; l.668 "the one problem that remains open".
- Section 1 heading "The two-center class, and the wall beyond it" (the wall is not defined there).
- Paper 59 l.311-312 restates the integrated class without "six of 31" / "minimal operators not certified" (names
  sec:scope: NIT). Independence field: "over Q" (l.1027) vs Qbar elsewhere. "14 digits" (l.554) vs "19 digits" (l.443)
  for sqrt(c1) N(0) = K(1-rho). Heading "The channel expansion converges" omits its seven-integral scope.
- docs/chemistry_period_inventory.md rows 4 and 5 drop the independence assumption; row 5 "IC guard covers 1 of 6
  components" is stale (tests/test_paper59_integrated_class_full.py covers all six).
- Paper 61 l.109-113 "the three-center fibre ... leaves that tower" without the exchange-fibre qualifier (its l.80 has
  it); Paper 34 l.1355 omits "which still closes term by term"; claim matrix l.640 "0/1/2 two-center densities ->
  genus 0/0/1" omits the same-pair exchange clause; Avery map l.230-234 stages the genus rise at three centres.
- Paper 18 l.398-399 and Paper 63 l.2188-2189 "closes at genus zero" for the exchange class (owner: "closes term by
  term in the two-center seed set"; both name Paper 59: NIT). Field guide l.471 "make the radial core an elliptic
  period" (NIT under the rung vocabulary).
- Citations (all UNVERIFIABLE, NIT): Ozdogan-Ruiz cited for "or a one-dimensional numerical quadrature" (the abstract
  supports one infinite expansion only; Grotendorst-Steinborn is the quadrature source); the Catalan-absence search
  negative (abstracts only); the chi_{-4} twist attached to c_{3,0} (LMFDB confirms 48.3.e.a is the twist of 12.3.c.a,
  but no fetched source attaches c_{3,0} to the twisted form -- near MATERIAL: cite the source or tag it as this
  paper's computation); Avery 2013 page range and the "without the genus reading" negative.
- No test or body sentence states the (AA|BC) radial core is genus zero on its own; it rests on the sec:f12
  [OBSERVATION]. The C25 statement now says so.
- PI item: the seam's P column still reads weight one for J1 and elliptic for J3 (gated by tests/test_atlas_register.py);
  whether to move the elliptic entry to J1 as the door tables did.
- PI item: the title "Two Linked Two-Center Densities Give an Elliptic Radial Core" states as a law what the body tags
  [OBSERVATION] on the instances tested (the (XY|XZ) instance is MEASURED / classical). Accept as headline compression,
  or tie it to the instance.
- PI item (done file): criteria item 2 is still titled "Genus jump"; item 9 says the one-electron integral is "one
  geometry decided" while the body now decides both (record IN). Both need a re-freeze.

**/qa loop run (2026-11-23), round-1 SMALLs outside opened units (edit bar):**
- l.1047 sec:scope (AA|BC): "Its minimal operator (not certified) ... has order 14" asserts minimality inside the hedge;
  copy the criteria wording "operator of least order found (not certified minimal)".
- l.1027 sec:scope (operators in the bond angle): the no-operator-below-~1970-unknowns cap assumes independence "over Q";
  the integrated-class subsection and the IC record need "over Qbar". Copy "over $\overline{\mathbb{Q}}$".
- l.824-825 sec:scope: "a value that is part closed-form and part numerical is neither more accurate (the Gaussian fits are
  already exact to fit quality)" is contradicted by l.845-848 (the channel sum beats the Gaussians for the O 1s core).
  Delete the parenthetical or scope it to the momentum reduction's value.
- l.661-666 sec:obstruction: the Paper 61 placement sentence sits inside a [SYMBOLIC + MEASURED] paragraph; Paper 61's
  not-cusp-form part is [OBSERVATION] (Paper 61 l.741).
- For Paper 61's own QA (not Paper 59's owner text): Paper 61 abstract l.61-62 says the radial core is "past the reach of
  the elliptic-dilogarithm mechanism" (Paper 59 shows that for the D_2 = 0 slice N(D) only); Paper 61 l.390 calls N(D)
  "only its rho -> 0 slice" of the scale-integrated fibre, which needs checking against N(D)'s rho-dependence.

**/qa loop run, round-2 items outside opened units (edit bar):**
- l.1254-1262 sec:scope integrated value: "its operator in w factors completely" holds for the MINIMAL operator only; a
  non-minimal annihilator can stop at a spurious factor after two first-order steps. Name minimality as a second
  assumption in the "therefore" sentence, or restrict to the components that stop after zero steps (check record IC).
- l.549-552 sec:obstruction: "the entire trans-series ... has algebraic connection data" goes past what was measured (the
  Borel transform of the e^{-D} sector); scope to the Stokes data out of that sector. Needs a check of the record first.
- l.694-697 placement: "no chemistry reference names an electron-repulsion integral as a Bessel moment" sits beside
  sec:f12's credit of Lesiuk-Moszynski 2012 for the same operator; check lesiuk2012 for a Bessel-moment / tetrahedron
  reading (citation reviewer) and add the pointer if needed.
- Upgrade: the resurgence series (sec:obstruction, now written with ~) follows symbolically from the binomial expansion
  and int_1^inf e^{-Dx}(x^2-1)^{n-1/2} dx = (2n-1)!! K_n(D)/D^n; it could carry [SYMBOLIC] with a test.
- PI item: the title states "Two Linked Two-Center Densities Give an Elliptic Radial Core"; the D_2 = 0 slice (one
  two-center density, the third center on the shared one) still has an elliptic fixed-Feynman-parameter fibre. The
  genus grading counts the natural representation of each density; whether the title should say so is the PI's call.

**/qa loop run, round 3 (2026-11-23): stopped at an off-ramp. Open items:**
- OFF-RAMP (PI): F1 - what N(D) is. At fixed Feynman parameters the D_2 = 0 slice has no physical geometry of its own:
  at |X-Z| = 0 the integral is (XY|XX), a two-center hybrid that closes in the genus-zero class (intro l.94-97; the
  sec:genus [OBSERVATION]); the c_2 = t(1-t) factor is a Feynman-parameter artifact the t-integration removes
  (l.244-245). Round 2 asked for the gloss "(the third center on the shared one)"; round 3 says the gloss ties the
  irreducible fibre to a genus-zero geometry. Options: "the slice p_2 = 0 of M (a fixed-Feynman-parameter fibre; the
  (s,t) integrations can lower its class)", or keep the geometric gloss with that caveat.
- OFF-RAMP (PI, criteria): F2 - "one level above the elliptic-dilogarithm tower / the sunrise" (abstract l.64-65,
  body l.498-502) rests only on "the sunrise is Fuchsian, N(D) is not"; the body's own K_0 example (irregular, genus
  zero) shows irregularity does not grade transcendence upward. The reading is frozen in done-file headline 4
  ("=> one level above the sunrise"), so changing it is a criteria edit.
- SMALL: abstract "characteristic roots are exactly the four branch points of the curve (eq:curve)": the roots are
  the zeros of Q(x), a different genus-one curve under the 2:1 map x = sqrt(c_1 k^2+1); copy l.646 "of y^2 = Q".
- SMALL: abstract "[MEASURED] ... is not an elementary subtopology" / l.479 "only inside": one VoP ansatz failing to
  saturate rules out that ansatz; "is not the tested elementary Bessel subtopology".
- SMALL: abstract "What remains---the radial content---is a two-scale Bessel moment": add "at fixed Feynman parameters".
- SMALL: l.443 "L(0,rho) = K(1-rho) to 19 digits" vs l.554 "exactly (14 digits)", same identity.
- SMALL: l.532 "Equivalently the D -> infinity expansion": a different expansion; "Separately".
- SMALL: l.1032 (AA|BC) "reduces to the one-electron integral above": copy "the nuclear-attraction integral minus two
  Yukawa-screened analogues".
- SMALL: l.1303 "its operator in x has more than about 1970 unknowns": copy l.1003-1005 (no operator found below,
  2001 coefficients, two geometries, two primes, STOP).
- SMALL: l.414-416 "one Compton wavelength of Euclidean-time displacement": the twist is zeta D_i wavelengths.
- UNBACKED: l.381-386 subordination identity casting N(D) as a two-scale sunrise integral: no tag, derivation, test or
  citation, yet l.575 reuses it. BUILD candidate (finite: a numerical identity at stated rho, D).

**/qa loop run 2 (2026-11-23), round 1 SMALLs (edit bar):**
- Abstract l.48 "rational exactly on the diagonal" / l.300 "degenerate only on ... s=t or s=1-t": the curve also drops to
  genus zero at c_i = 0 (rho -> 0, infinity; l.412-413). Delete "exactly" and "only", or copy "(rho -> 0, infinity)".
- l.321 "before the elementary j_0 and d_zeta wrapping": the j_0 smearing is an integral over b (l.418-420), not shown
  elementary; only the d_zeta's are (l.242). Delete "elementary" before j_0; the abstract's slice could say "(before
  the j_0 wrapping)".
- Abstract l.61-63 and Conclusion "lies in the integral's own Gauss--Manin D-module": automatic from rank 4 plus
  irreducibility, so not evidence for the obstruction; what was measured is the shape of eq:inmodule. Delete from the
  abstract and the Conclusion; keep eq:inmodule as the measured shape. (Upgrade: membership itself is a theorem.)
- l.1132 "(derived; tested at equal arms, below)" for every degree l; the caps (l.1245-1247) and done item 16 say
  derived for l <= 2, argued beyond. Copy the caps.
- l.698-699 "via the Fock projection" and l.258 "Fock's substitution": the derivation is a plain Fourier transform plus
  Feynman parameters (l.131 "not new machinery"). "in momentum space"; the phrase is in done headline 6, so the
  criterion is re-worded with it (standing rule).
- l.161-162 "We work throughout with 1s orbitals at a common exponent" vs sec:scope's other exponents and p/d
  functions; copy l.815 "The demonstration is for 1s orbitals at a common exponent".
- Recurrences of logged items: "branch points of the curve (eq:curve)" also at l.375-376 and l.535-536; "the radial
  content" without "at fixed Feynman parameters" also in the Conclusion's first sentence; the Paper 61 placement at
  l.1307 has its [OBSERVATION] on the cusp-form clause only.
- Upgrade: the D ln D term (l.388-390, [MEASURED]) follows from the exponents {0,1,1,2} [SYMBOLIC PROOF] and M_0's
  single 2x2 Jordan block.

**/qa loop run 2, round 2 SMALLs (edit bar):**
- Abstract l.64 "is therefore an elliptic transcendent of a different type" and l.498 "N(D) is thus of a different
  type": the type rests on the operator's irregularity (l.502-512 [SYMBOLIC]), not on the failed route; delete
  "therefore"/"thus". Done headline 4 carries the same arrow; re-word it with the fix (standing rule).
- l.514 "cannot reach N(D) directly" vs l.574-578 "route to N(D) is to Laplace-transform that solution directly"
  (fix-introduced collision); the route paragraph also conflates the differential with the solved sunrise integral.
  Delete the "A concrete route from the solved dual" paragraph or show the transform. The abstract's "does not reach"
  lacks "directly".
- l.503-505 \cite{bonisch2021} sits on a claim about N(D) that only this paper's obstruction backs; move the cite to
  "elliptic-polylogarithm tower" as a definition or delete it.
- l.825-826 "an accurate, geometry-native evaluator" for the reduction: its residuals are 4.3e-7 / 1.8e-6 against a
  7e-8 Gaussian fit; the accurate evaluator in the body is the channel sum. Criterion 3 says "accurate evaluator"
  (re-word with the fix).
- Abstract l.49: "the two-center exchange class builds the same curve and still closes term by term" sits under
  [MEASURED / classical]; the body holds it at [OBSERVATION] (l.309-311, l.766-771). Give it its own tag.
- UNBACKED, not load-bearing: l.269-270 "a Bessel K_0: the momentum-space Coulomb--Sturmian object"; momentum-space
  Coulomb-Sturmians are rational times Gegenbauer (l.150-152). Delete the gloss or derive it.
- Check (F1 follow-up): whether rho = 1 has non-symmetric solutions in the five exponents (would test the Conclusion's
  old "only").

**/qa loop run 2, round 3 SMALLs (edit bar):**
- sec:f12 l.791-792 "as it goes to zero, rho -> 0": false for the symmetric patterns, where s2 == 0 and rho = 1 for
  every geminal exponent; scope to s2 != 0 or delete.
- sec:f12 l.773-776 "[OBSERVATION] ... the curve of a two-electron integral is built by the densities, not by the
  operator between them": the geminal master's quartic has its top term only through the kernel mass w1 (l.783-791);
  delete "not by the operator between them" or scope to the Coulomb kernel and the tested multicentre instance.
- UNBACKED, not load-bearing: sec:obstruction l.551-556 "The one genuinely elliptic ingredient enters only at the
  boundary ... an elliptic-period K(1-rho) normalization": the D ln D term suggests second-kind periods in the higher
  constants at D = 0; nothing computes the local expansion. Delete the gloss, keep sqrt(c_1) N(0) = K(1-rho); or
  compute the local basis to order D^2.
- Recurrences of the logged Fock item: abstract l.36-38 "the Fock projection under which Coulomb--Sturmians become
  hyperspherical harmonics" and sec:f12 l.759 "a Fock dispersion factor"; "in momentum space", "a dispersion factor".

**/qa loop run 3, L0b claim inventory (2026-11-23): verified wording nits not fixed (edit bar), and record notes.**
Fixed rows are in `docs/qa/paper_59.inventory.md`. Line numbers are start-of-run. Resolved from earlier blocks by the
inventory fixes: the l.269-270 Coulomb-Sturmian gloss (deleted).
- Stated precisions vs guards: 31 digits (abstract, l.285) vs a 1e-30 guard; 3e-10 (l.201) vs a 1e-9 guard;
  6e-18 (l.258) understated (guard 1e-35).
- Integrated-class restatements at l.128-129, l.311-312, l.820-821 keep only "assuming its constants linearly
  independent"; each names Sec. scope. Copy "over Q-bar; minimal operators not certified" if touched. Also: l.1026
  says independent over Q, l.1093/1253/1259 over Q-bar; check whether the two assumptions are meant to differ.
- Upgrades (deflation-safe to leave): l.388-390 D ln D is [MEASURED] but follows symbolically (exponents {0,1,1,2}
  plus the single Jordan block); l.498-505 "[OBSERVATION] N(D) is not a period of a Fuchsian connection" follows
  from irreducibility + irregularity (a Fuchsian annihilator would have L as a right factor).
- l.490-494 "never saturating" generalizes from the fit degrees tried; l.546-547 "confirmed ... by singularity
  analysis" is driver-only; l.603 "robust across pole windows" is driver-only (test: one window).
- Citation checks for the citation reviewer: BBBG Eqs. 19/30 unshifted (l.333-336); Pachucki "second-order ...
  Bessel" (l.379-381); BMSW "all orders in epsilon" (l.433-436); bonisch2021 relevance (l.505); Sabbah "local, hence
  algebraic" (l.563-566); Silverstone attribution while the full text is unread (l.880-881 vs l.893-894).
- l.688-693 drop the intro's qualifiers (Ozdogan "linear conformations", Avery "inferred from the published
  abstracts"); l.745/748 uncited "standard" and "first workaround"; l.788 "the Laplace image of a maximal cut with
  exponent -1/2" is an untagged reading.
- l.792-794 "the same-pair collapse is a property of the Coulomb kernel": the symmetric same-pair patterns still
  collapse with the geminal; scope to generic exponents.
- l.965-966 "Gaussian functions have no cusp, so the contact reading says ... no power-law tail": cusp-free Slater
  functions keep tails (Sec. zero contact); the operative property is that Gaussians are entire.
- l.1018-1020 "carry zero weight" is inferred from a finite measurement (matrix row: PARTIAL, declared).
- Guards weaker than prose, records carry the rest (no action unless a record is lost): constant sets to l = 1000,
  decay at l = 220, the 17-constant equal-arm set (record only, no test), 1e-4 at l = 60 (guard 1.5e-3 at l = 40),
  the Gaussian crossover l* (record only), the order-9 division and the 1970-unknown bound (matrix gap row).
- l.574-575 "N(D) is the Laplace transform of the sunrise elliptic differential" rests on the subordination identity
  (l.381-386), which goes to L2 as a BUILD.

**/qa loop run 3, round 1 SMALLs (edit bar; line numbers as of round 1):**
- Irreducibility statements (abstract, l.633, l.1287, Conclusion) omit rho != 1: at rho = 1 the L coefficient
  -D(1-rho) vanishes and eq:pf factors through d/dD; the FL argument needs four distinct branch points. Add "for
  rho != 1" at l.633.
- l.382-383 subordination: "whose sqrt(linear form) is the genus-one signature" -- the square root of a linear form is
  also there on the genus-zero diagonal; write "whose sqrt(s1 c1 + s2 c2) with c1 != c2" or delete the gloss.
- l.415-416 "the third centre enters only through space": Z enters through D2 = |X-Z| too; l.833 has it right ("the
  third center enters only through the relative orientation"); write "the bond angle".
- l.240-243 "the transcendental content enters through the radial factor": sec:scope shows the integrated value
  leaves the class through the angle sum; delete the clause.
- l.1038-1039 "Its minimal operator (not certified) ... order 14": copy frozen item 16, "its operator of least order
  found is order 14 (not certified minimal)".
- l.1294-1295 and l.995: the 1970-unknown negative also rests on 1s functions and the independence assumption (cap
  l.1018); append them.
- l.198-199 prints 3e-10 against a 1e-9 guard (comment 2.7e-10); tighten the guard separately or print 1e-9.
- Fock attribution (already logged): add l.254 "Fock's substitution k sqrt(c) = m sinh(theta)" (uncited; not Fock's)
  and l.693 "via the Fock projection". Frozen headline 6 names the Fock projection, so the abstract wording is a
  criteria-level decision.
- l.657-660, l.1298-1299 Paper 61's Eisenstein/CM placement is restated without its [OBSERVATION] tier (frozen item
  8); move the tag before "places".
- l.499-501 \cite{bonisch2021} backs a statement about N(D) (already logged in run 2).
- l.127-128, l.309, l.814-815 integrated-class restatements drop "over Q-bar; minimal operators not certified"; l.1018
  says over Q where others say Q-bar (already logged).
- l.144 "that is the production baseline for any cost claim below": no cost claim follows; delete.
- l.835-837 names O 1s/2s/2p orbitals; the two pinned integrals use O 2p and H 1s only.
- UNBACKED readings: l.405-410 Kallen-Lehmann / two-particle cut / mass-splitting gloss (only a >= 2 zeta is checked);
  l.872-873 Silverstone attribution stated as fact while l.885 says the full text was not read.
- Upgrade candidates: eq:inmodule existence may be provable (twisted de Rham rank 4, the FL rank fact), leaving only
  deg_D P_k = 2 measured; sqrt(c1) N(0) = K(1-rho) is classical.

**/qa loop run 3, round 2 SMALLs (new; repeats of logged items omitted):**
- l.587 "A search over the base field Q(rho)(D) at rho = 1/5": at fixed rho the field is Q(D).
- l.792-794 "(AA|AA) and (AB|AB) classes give rho = 1, the equal-scale collapse of Eq. curve": rho here is the
  geminal master's operator parameter, not the exchange fibre curve (which l.49/308/1317 say keeps genus one); write
  "give rho = 1 in the master's operator".
- Abstract l.29-32 opening drops the body's l.97-99 caveat (at unequal exponents the exchange series does not stop;
  its sum carries the master integral). "Term by term" keeps it literally true.
- l.689-692 the Averys' route "with no genus reading our search could find" drops l.159-160's "inferred from the
  published abstracts".
- l.380-385 the subordination sentence says "the same object" right after N(D); the formula is M(D1, D2). Write
  "casts M as".
- l.864-866, l.871-872 the cusp-cusp coefficient C is the equal-length value (l.907, l.918 say it does not carry
  over); add "at equal bond lengths". Borderline LARGE by the round-2 reviewer; logged earlier as SMALL.
- l.664 "the one problem that remains open" -> "the one problem about N(D) that remains open".

**/qa loop run 3, round 3 SMALLs (new):**
- l.1300-1302 open problem: "the one-electron analogue obeys an operator of order 8, though its Legendre coefficients
  obey a recurrence in ell of order 41" -- "its" reads as the one-electron integral's; the order-41 recurrence is
  (XY|XZ)'s (l.1009-1011). Write "though the (XY|XZ) Legendre coefficients obey". (Text the loop wrote.)
- l.659-664: "[OBSERVATION] ... Paper 61 places the object ... The differential-Galois reducibility question is
  thereby settled" -- the settlement is the FL argument and the monodromy, not the Paper 61 sentence; delete
  "thereby"; "places the object" -> "places the radial core" (Paper 61 l.61; P59 l.1303).
- Abstract l.52-53 "and to the complete elliptic integral K at zero separation": body has sqrt(c1) N(0) = K(1-rho)
  at D = 0; copy "and at D = 0 to K(1-rho)/sqrt(c1)".
- l.997-998 "the integral is analytic at both" names three points; "at all three".
- NIT l.188 "and there is nothing to diagonalize" is an unbacked gloss; delete.
- Understatement: l.1303 B = pi Omega sits under [OBSERVATION]; Paper 61 has it [SYMBOLIC].

**/qa loop run 3, round 4 SMALLs (new):**
- l.101-104 "they sit at transcendence weight one, and no dilogarithm appears" can read as the whole two-center
  class; Paper 58 l.618-620: the unequal-exponent exchange integrals have weight two. Add "term by term" or "(the
  master integral is weight two, Paper 58)".
- l.380-385 subordination: the "two-scale sunrise integral" label is untested (the test backs the identity for M
  with D1, D2 >= 0.5 only); l.399-400 calls M "the two-propagator correlator", and l.571 leans on the sunrise label.
  Check the label against the primary literature; otherwise "casts M (D1, D2 > 0) as a two-parameter Schwinger
  integral" and drop or tag "sunrise". UNBACKED.
- l.1263-1264 "whether the blocking piece is elliptic is a reading of local data": record IC-3 reads the six stuck
  pieces as "other", not elliptic. Write "the six order-6 pieces are not classified" or delete the clause.
- Conclusion l.1320-1321 "the radial core is an instance of the modern theory of elliptic Feynman integrals" is
  untagged; the abstract (l.56) and l.696 hold this placement at [OBSERVATION].
- Test-side NIT: `tests/test_paper59_pf_dictionary_guards.py` l.178 comment "Paper 59 prints 1.8e-10" is stale
  (the paper now quotes the 1e-12 guard).
- Inventory-process note: the L0b reviewer graded l.999-1001 ("seven distinct operators of orders 6 to 13") MATCHES
  against record AO3 alone; round 4 found the later record IC (cited by the paper) contradicts it. An inventory row
  backed by a record should also be checked against later records on the same object.

**/qa loop run 4, L0b delta inventory (v6.13.0 checks) -- fixed and logged.** Fixed: the Fock Reading (each
density carries a Feynman-parameter family of scales, not its own focal length; the mismatch is s vs t), "genus-one
signature" deleted, C "at equal bond lengths", the abstract's D = 0 value K(1-rho)/sqrt(c1), the abstract's "not
Fock's map itself", the Q-bar / not-certified hypotheses at l.128, l.315, l.824; Papers 58 and 18 "densities
Fock-project onto spheres of different radii" replaced (C16 `p59-run4-inventory`). Logged (absences, NIT):
- B1 title "Two Linked Two-Center Densities Give an Elliptic Radial Core" is a law-form of the l.307 [OBSERVATION]
  ("for the Coulomb kernel, on every instance tested"); the title is the PI's (open PI item).
- B5/B6 Conclusion: the integrated-class sentence lacks [MEASURED]; "a bridge a targeted search found undrawn" lacks
  [OBSERVATION].
- B7 the abstract's and l.696-698's search-negatives lack l.157-160's "inferred from the published abstracts".
- B9 the abstract's LM identification sits under [SYMBOLIC + MEASURED]; owner l.785 is [PRIOR ART + SYMBOLIC].
- B10-B13 [SYMBOLIC + MEASURED] tags without PRIOR ART on the claim itself, credit given later in the same
  subsection: the cusp term (Matuzas, Silverstone, Tan), the unequal-length Phi (Matuzas), the p-function decay laws
  (Matuzas's power rule; Weniger), (AA|BC) (Silverstone's Legendre series).
- B14 l.81-82, l.163-165 restate Paper 63's dictionary without its PRIOR ART tag.
- B15 independence field: Q (l.1027) vs Q-bar elsewhere vs unspecified (open problem); each restatement should copy
  its own owner's field.
- B16 N(D) restated without "at fixed Feynman parameters" in the open problem.
- C2 the Landau-pinch search-negative rests on the 2026-10-28 search the paper records as having missed Matuzas.
- eq:K0 "[MEASURED, 6e-18]" understated (test 1e-35); eq:reduced 1.8e-6 printed vs a 5e-6 guard.

**/qa loop run 4, round 1 SMALLs (new; ~45 logged repeats confirmed still present):**
- "Modulus" vs "parameter": eq:period is right only with K(m) = int_0^{pi/2}(1 - m sin^2)^{-1/2} (parameter
  convention); l.301, l.307-308 say "modulus m", l.420 calls rho "the elliptic modulus", l.447 "moves with the
  modulus rho". Write "parameter m" with the integral, and "rho" / "complementary parameter".
- Run-4 Reading (l.274-276): "s and t vary independently, so their two scales cannot be straightened together"
  names the wrong cause; the obstruction holds at every fixed (s, t) with c1 != c2, independence only makes c1 != c2
  generic. Write "their two scales differ wherever c1 != c2 (generic, since s and t vary independently), and two
  different scales cannot be straightened together".
- l.157-159 Avery: "the same momentum-space starting point on the same objects" -- avery2013 treats molecular
  Coulomb-Sturmian repulsion integrals; "on related objects".
- l.768 "a Fock dispersion factor" (logged run 2) now sits against the run-4 Reading; fix with the Reading: "a
  dispersion factor".

**/qa loop run 4, round 2 SMALLs (new):**
- l.313-314 [OBSERVATION] "genus zero ({E1, ln, gamma}) when at most one two-center density is linked": the seed set
  is the integrated value's; the exchange class has a genus-one core and still closes in it (l.317-319). Delete the
  parenthetical.
- l.291-293 "At D1 = D2 = 0 the radial integral is exactly a complete elliptic integral": eq:period is the radial
  factor without the j0 kernel; write "the radial factor (before the j0 smearing)". NIT.
- l.674-675 "the one problem that remains open~\cite{test_routeC}": a test suite cannot back an open-status
  sentence; move the cite to the irreducibility/monodromy clause.
- l.1264-1266 "leaves the two-center class, and with it the class of iterated integrals of exponentials and rational
  functions": l.1259-1260 defines the class as exactly that; delete the restatement. NIT.
- UNBACKED (to the citation reviewer, L3): l.148-151 Novosadov 2025 "drop the cross term ... estimates, not exact
  closed forms".

**/qa loop run 4, round 3 (after the L3 citation fixes):** 1 OWNER-LARGE, fix-introduced ("one-dimensional
quadrature" credited to Grotendorst-Steinborn, who give two- or three-dimensional; fixed; C16 `p59-run4-round3`).
The Ozdogan narrowing was re-checked against the primary text (arXiv:1209.3755 abstract + ar5iv full text): only
[aa,bc], [bb,ac] are reduced, formally, radial part, linear conformation; [ab,ac], [ab,bc] ("hybrid-exchange", the
paper's (XY|XZ) class) are deferred. The sentence now says so. The 2026-10-10 CHANGELOG line and the registered record
`docs/predictions/2026-10-27_water_angle_singularities.md` l.32 ("treat three-centre Slater repulsion integrals
analytically for LINEAR geometries") read the abstract too broadly; left as dated records.
SMALLs: l.839-842 "the infinite series of the standard treatments" cites Barnett-Coulson only, and its [MEASURED] tag
sits on a prior-art sentence (move it to "On the water geometry"); l.363-364 safouhi2001 is three-center
nuclear-attraction integrals (write so); Novosadov bibitem: add the English version once checked (Math. Models
Comput. Simul. 17(4), 435-441 (2025), doi:10.1134/S2070048225700176, unverified).

**/qa loop run 4, round 4:** 1 OWNER-LARGE (abstract presented the Fourier-transform-with-Feynman-parameters route
without the credit the body gives it; fixed; C16 `p59-run4-round4`). Verified: Ozdogan-Ruiz Eq. (79) expresses the
[aa,bc] integral as a linear combination of three-center overlap integrals (the intro's wording stands). SMALLs:
the intro's (AA|BC) history omits Silverstone 1967 PNAS (Legendre series, closed-form terms, general bond angle;
add it); l.573-574 fresansabbahyu2023 is "Quadratic relations between Bessel moments", not the irregular-Hodge paper
on Kloosterman connections (citation reviewer; deflate to "treated via its period pairings"); l.843 credits Loewdin
by name with no bibitem (cite or drop "/ Loewdin alpha-function"); l.840 "The infinite series of the standard
treatments is ... the multipole expansion" also equates Ozdogan's and Silverstone's series with it ("One infinite
series ..."); Novosadov volume/issue/pages unverified.

### Run 5 L0a + L0b (2026-11-24) SMALL
- sec:scope "an accurate, geometry-native evaluator" carries no credit that the low-dimensional reduction is the
  Fourier-transform method's standard output (owner sec:reduction).
- Open problem: "the rank-four irregular connection eq:pf" without the Lesiuk-Moszynski credit (owner sec:reduction,
  sec:f12; the conclusion carries it).
- Conclusion: "an instance of the modern theory of elliptic Feynman integrals" untagged (owner [OBSERVATION]).
- Abstract and Sec. 1 dictionary sentence drop Paper 63's hypothesis "rational kernels" (names its owner).
- Open problem "no operator ... fewer than about 1970 unknowns" sits beside the IC record's per-component operators
  of orders 6-20 (not stated in the paper); narrows, does not contradict.
- FSY scope at l.574: the moments are periods of Sym^k Kl2, not Kl2 (citation reviewer A).
- BBBG: the Parseval route to Eq. (19) is theirs; optionally "(derived there by the same Parseval step)" at l.305.
- Katz pinpoint "(2.10.2)" optional at l.637.
- l.798 "the same-pair collapse is a property of the Coulomb kernel" leans past the l.802 cap; held by "for this
  operator".

### Run 5 L1 round 1 (2026-11-24): 1 OWNER-LARGE (pre-existing), fixed
- FIXED: l.610-613 "every invariant subspace is isotropic" (false: the symplectic complement of an invariant line is
  invariant and 3-D) -> "W cap W-perp is invariant, so every minimal invariant subspace is isotropic"; the iff
  stands. C16 `p59-run5-round1`.
- Dismissed after check: Bouferguene-Jones "logarithmically convergent" (primary text read at L0a; the term is the
  convergence-acceleration sense, successive-term ratio -> 1, not slow); Gram-determinant sentence l.794 (backed by
  `test_paper59_h2_geminal_master.py::test_delta_is_four_times_the_on_shell_gram_determinant`).
- NIT: rho means the modulus ratio, the distance ratio (l.955-957, l.1018) and the densities (l.177); "one-mass
  limit" (l.367).
- Upgrade candidates (strengthening = PI call, not applied): subordination identity derivable in three lines
  ([SYMBOLIC]); Borel transform psi and the Stokes amplitude a_*^2 re-derived exactly; cusp constant exact.

### Run 5 L1 round 2 (2026-11-24): 0 OWNER-LARGE
- l.761-764 sec:f12 example identity is the point-density case (kernel only); "e.g. for point densities" or delete.
- l.870-879 cusp paragraph cites no test; guard exists: `tests/test_paper59_water_cusp_term.py` (append it).
- l.900-901 "what is left falls like l^-4": only relative to the leading term; "relative to the leading term".
- l.891-892 NIT: "rho^l l^-4, rho = D_</D_>" for "l^-4 times the distance ratio below".
- l.537-540 NIT: coefficient is a rational times rho^n K_n(D)/D^n; truncation "n ~ 1-3, a few digits" names no
  (rho, D) and has no backing.

### Run 5 L1 round 3 (2026-11-24): 0 OWNER-LARGE (loop clean: rounds 1, 0, 0)
- l.614-621 the reducibility "iff" uses two premises established at rho = 1/5 only (base-field scan, E(L) = C) and
  is applied at rho = 1/3 (l.663-665); conclusion stands by the FL leg and M0. Fix: "Hence, at rho = 1/5, ..." or
  let M0 exclude invariant lines.
- l.985, l.1000-1002 the 3/2 exponent at x* and its Poisson mechanism lack the PRIOR ART pointer to Matuzas
  (credited at l.889-891); append "(the 3/2 power is Matuzas's~\cite{matuzas2026sc})".

### Run 5 L5 claim-search DELTA, owner read (2026-11-24): CLEAN-DELTA, 0 OWNER-LARGE
- Summary surfaces (abstract l.35-36, Sec. 1 l.134-143, literature l.694-698) credit the Fourier-transform route to
  Trivedi-Steinborn/Grotendorst-Steinborn but never name Silverstone 1967 PNAS, which used the Fourier convolution
  theorem analytically on (1s_a1s_a|1s_b1s_c) = (AA|BC) (read from the scans this run); add it to the lineage
  sentence, scoped to (AA|BC). Extends the logged run-4 item "intro's (AA|BC) history omits Silverstone".
- l.163 "What this paper adds is the reading" understates the body's proof/obstruction/integrated-class results;
  scope it to the method lineage ("Relative to this method, ...").
- L5 bibliography check: Trivedi-Steinborn "Feynman's identity" UNREADABLE to that reviewer; CORRECT from the abstract
  per two earlier reviewers this run.

### Run 5 FULL certifying run (2026-11-24): 0 OWNER-LARGE; SURFACE-LARGE fixed and converted
SMALL / NIT logged, not fixed in-cycle (edit bar):
- Claims: abstract l.68-69 and conclusion l.1332-1333 give "monodromy admits no invariant coordinate subspace" as a
  reason without the torus step that makes it sufficient (body l.613-615). Upgrade candidate: eq:besselmoment is
  classical (Parseval), could be [SYMBOLIC].
- Code: tolerances looser than printed residuals (true-Slater 1e-6 vs 4.3e-7; eq:reduced 5e-6 vs 1.8e-6; pairwise
  1e-9 vs 3e-10; Borel-Pade 0.05 absolute vs ~1%; zero contact one case vs four; (AA|BC) sum one geometry to L=60
  vs two to 240; 21 constants at four L). Default-tier monodromy test checks a hardcoded matrix (numerical one slow).
  Stokes residue test 1e-30 at rho=1/5 vs prose 1e-37; no test of the rho=1/4 switch (now derived inline). Gevrey-one
  backed by `test_paper59_resurgence_corner.py`, uncited, no matrix row. Gaussian crossover l* record-only. Matrix
  row 411 still "1.8e-10" (paper now 1e-12). `test_pairwise_general::test_angle_enters_only_through_legendre` is
  tautological (no claim rests on it). Upgrades: eq:K0 tested to 1e-35 (prose "6e-18"); L(0,rho)=K(1-rho) exact;
  D ln D derivable (E_2 tail).
- Citations: Barnett-Coulson 1951 cited for three-center series (their Parts I-II are the zeta-function method and
  two-centre integrals; Silverstone JCP 48, 4098 (1968) is a three-centre application); blochvanhove2015 co-cited at
  l.441 for the unequal-mass variation-of-constants solution (ABW's; BV is equal mass); silverstone1967 "non-analytic
  family" clause beyond its abstract; McMurchie-Davidson and Loewdin named without bibitems; costin2008 imprint
  2009; chen2013desing ISSAC; Katz pinpoint (2.10.2).
- C23 (inverse citation): eq:modpf is the Gauss hypergeometric equation for K (DLMF 15.10.1, 19.5.1); x* and the
  Legendre-decay locating of singular points are in Matuzas Sec. 1.1 (and Bernstein); the exponent counting rule
  parallels Matuzas's Fourier-weight power count; "algebraic Stokes data" follows from Watson's lemma (DLMF 2.3(ii));
  eq:K0 is a table integral (Gradshteyn-Ryzhik 3.961.2, entry unverified); NITs: DLMF 10.32.10, 10.32.8, EqWorld.
- Numeric pass: l.1043-1044 "each piece alone decays like l^-2" (record: W decays l^-3); l.898-899 "1e-4 at l=60"
  (record E2: 1.74e-4); l.1105-1106 PA referee 1e-10 not 1.5e-10. Owner l.1027 "over Q" vs Qbar elsewhere.
- Surfaces (NIT/SMALL): Paper 57 abstract l.69 and J9/J3 caps; Paper 60 l.1652 "two-center integrals close" without
  "term by term"; Paper 56 l.1732 "the three-center integral reduces"; Avery map l.233, l.331 say nothing of the
  Fourier-transform route; field guide l.474, l.724, l.741 drop two integrated-class caps; period ladder door-13 row
  and prior-art list (no Trivedi-Steinborn/Grotendorst-Steinborn; needs bibitems); topic lookup l.407 leading
  clause unscoped; atlas l.39 "leaves the polylogarithm tower" untagged; INDEX row 44 status stale; Paper 63 l.2249
  and Avery map l.356 "genus jump" (Paper 63's reading); Paper 32 l.1920 credits Paper 59 for Paper 61 content;
  test_routeC_momentum.py docstrings (three phases, Fock substitution, Fock scales, shared hypersphere).
