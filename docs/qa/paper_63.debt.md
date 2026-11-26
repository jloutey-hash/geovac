# paper_63 — debt (SMALL findings, owed guards, completeness gaps)

Owner of this list: the PM. SMALLs are fixed in one scheduled sweep outside a cert cycle (edit bar,
`docs/qa/criteria.md`). Guards are written as their own activity and fire-tested.
Source run: `/qa paper_63` FULL (first cert, unseeded), 2026-11-06, snapshot 5a1a5b17
(worktree `../geovac-qa-p63`).

## Owed mathematics (PI call)

- **The rung bound beyond s-type trees.** RESOLVED for trees of s-type densities on the one-scale slice at the
  holomorphic-period level: prop:tree_bound (record RB 2026-11-06, guard `tests/test_paper63_tree_bound.py`), with
  attainment for n <= 8 when the period is nonzero (PI-approved 2026-11-06 after FULL #2; Basset guard). Still open:
  rings, l > 0 (momentum factors carry directions), other slices (cyclicity of K_0(b_2 x)...K_0(b_n x) in the tensor
  product of Bessel modules), the fibre, the real 3-D integral.

## Owed guards (the planned guard pass; fire-test each against the wrong answer it excludes)

- **Headline 6, record-only clauses. PI disposition 2026-11-06: accepted as a disclosed coverage gap; the guard is
  written in the guard pass.** The order-nine annihilators, composition series and K3 maps at gamma = 2
  (exponential), 1/2 and 3 (mechanism), and for the cusp-correct geminal at 3/2 and 2 are on the record only (said
  inline); the K3 rung at gamma = 1 and 3/2 is guarded (slow). Owed: a K3-map guard per gamma.
- **Dictionary three-density check (code D7).** `_w` hard-codes the Delta^-3 / Delta^-5 weights; compute the Euler
  image instead. The "contains only K and E" assertion is automatic.
- **Fuchs bound equality** (`test_fn_operators_irreducible_by_fuchs`): a `<=` -> `<` plant does not fire; add a control
  at margin 0.
- **F_5 operator on quadrature** (`_annihilation_residual(5, ...)`), re-verified by FULL #2 to 1e-15 / 4e-20.
- **Six `tests/test_paper59_*` guards backing Paper 63** (`correlated_triangle_g32`, `c2b_elliptic`,
  `offslice_y_operator`, `gaussian_fit_geminal`, `c2b_feynman`, `c2b_feynman_g2`): rename or re-point their
  docstrings ("Paper 59 sec:density_ring") and cite them in the prose they back (code D5).
- The tree identity with non-1s weights is guarded only for the chain of three; prop:tree_bound uses it at every n.
- Pricing: the evaluator's "a thirteenth" and the ~500x speed test, the fit law, the plain/weighted fit numbers have no
  guard (tagged [MEASURED], one machine).

## SMALL sweep

**Swept 2026-11-06 (v6.4.5):** Monkhorst-Jeziorski title; Remiddi title; Ising L-values now cited as guarded;
"opens no new transcendence class" scoped to the holomorphic period; "the one this paper was written on";
[MEASURED / classical] -> [MEASURED + PRIOR ART]; quadric counts "one in the guard"; bubble check "two in the
guard"; the g32 sentence moved back to the gamma = 3/2 paragraph; pricing fit errors "relative"; GF1's miss
disclosed; conjecture (i) appositive scoped to n <= 5; status "onto the Bessel-moment family"; placement "1s" and
[OBSERVATION] on the causal reading; "the P3e-2 basis"; prop:rung deg P <= m; abstract correlated-triangle gamma
scope, [MEASURED] on the attainment observation, "all s-type", the dictionary cap; intro "all s-type"; group2
synthesis "climb further" scoped and "rungs of more linked densities"; field guide reading path -> Paper 63; group3
synthesis "1s densities" and the gamma = 1 mechanism cap; Paper 18 "rungs of more linked densities"; Paper 59 :869
re-pointed to its sec:genus; Paper 57 J8 and J10 "1s" and the path reduction; seam md J8, J10 and the header;
matrix Hamiltonian row "over s-type orbitals".

**Still open:**
- lem:integral proof (~:220-227): termwise dominated convergence fails for l >= 3 and centre derivatives of the
  Yukawa; the lemma is classical (Weniger); replace the justification with a correct one (blocked on writing it).
- Conclusion carries caps one and three; caps two, four and five are in sec:scope and the abstract.
- :1460 calls eq:tree proved while its tag is [SYMBOLIC + MEASURED] (tag upgrade candidate); :1517 "The operators
  of the ladder are known" unscoped (true for F_n's operators).
- Abstract "on every slice tested the three-electron fibre is a K3 function integrated once" drops the proved /
  mod-p split.
- mg_mechanism guards more than its clause says (kite order, pair-mass singular points).
- The kite's critical-point counts (22 / 21 / ten drop points) and their relation to the eighteen masters (one
  sentence owed); the 41/29/18 fit vs the guard's 53 rate sets; the ring's -0.161 / -2.33, 191 / 8.9, -9216 t^2;
  the rejected j-families and the Frobenius non-isogeny.
- C5 scorecard: GY3 and GF1 now disclosed; MP1-2, PF1/3/4, GR1/4 not yet reconciled.
- group3 synthesis: pricing sentences drop the one-machine / own-grid caps; "elliptic squared" and the CY operator
  carry no Bailey/BBBG/AESZ credit; the intro roster of reconvergence papers omits Paper 63.
- `docs/claims_register.md` has no Paper 63 line.

## Citations left UNVERIFIABLE (not fetched; never upgraded on plausibility)

Bonisch et al. 2021 "Eq. (3.7)"; Fresan-Sabbah-Yu parity of the pairing; Avery & Avery 4-centre "App. B" and the
2018 book's specifics; Davydychev-Delbourgo Sec. 5.1 recovering Nickel (nickel1978 bibitem lacks a title);
Lim-Tu-Yu specifics; Kutzelnigg 1994 / Braess 1995 claims (Braess pages 93-103); Vanhove annihilation (the paper's
own check); hehre1969; chetyrkin_tkachov1981; remiddi1991 lacks a title (Sims-Hagstrom 2003 report misprints in
Remiddi's eq. 33; the paper uses the PPR2004 form).

## From /qa paper_63 FULL 2026-11-21 (unseeded) — SMALL debt
Paper text (units not opened by a LARGE fix):
- Abstract l.~48, 73-75 and Scope l.~2192: the order bound restated without the slice (t;1,...,1).
- Abstract l.~80-83 tags the genus-zero reading of the Averys' route [PRIOR ART]; the owner (l.~2172) says [OBSERVATION].
- Abstract l.~49-50 and Conclusion l.~2229 "any tree of n linked two-center densities has the same period": the owner says 1s densities.
- Abstract l.~63-64 "operators follow from integration by parts on the kite and the tetrahedron": Y at gamma = 1, 2 fitted from series.
- l.~1300 "sits on a rung" defined as an upper bound only, against prop:tree_bound's "at or below / on".
- l.~1902 "eighteen masters" vs l.~1909 "22 at generic z, 21 there" — reconcile or delete the "equals the number of masters" clause.
- l.~2115-2118 the integrated three-centre value cited as consistent with part (iv): Paper 59 shows only that it leaves genus zero.
- l.~1346 "one step above the weight-one two-center seed set" — per Neumann term (C16 two-centre-weight-one-whole-integral; add Paper 63 to cited_by).
- l.~1759 "equals the guessed one exactly" at four gamma: guard at gamma = 3/2 modulo a prime; the rest on the record.
- l.~720-724 path-of-four integrand "checked to 20 digits": no guard (reviewer re-derived it, 1.6e-9); l.~583-585 second-slice fibre agreement unasserted; l.~643-644 F_n quadrature 1e-28 "each": guard n = 4 (+ 6-8 slow).
- [MEASURED] side clauses quoting more cases / tighter precision than their guards: prop:tree_bound (4e-38, nine products), prop:tree_rung (m <= 4, 1e-27), prop:odd_banana (lambda = 3 unguarded, 2e-31), prop:star_attain (2e-16 at 40 digits; C to 1e-11 for nine trees), prop:tree_attain_hom (eleven mod-p trees; 1e-11 for nine), prop:tree_rung_l (6e-17 traces to debug/).
- l.~1068-1074 history prose ("An earlier version of this proof"); l.~847 [MEASURED] on exact identities; l.~1061 exponent tables for n = 6-8 not printed; l.~692 "(for l>0 this is not shown)" partly stale (n = 2 bounded); l.~2209 "open even for s-type trees" — name the Slater weights.
- B3: prop:tree_attain_hom step (ii)'s local rule is now written into the proof (2026-11-21); prop:star_attain (ii) still cites "the local rule stated after the conjecture".
- l.~640 and prop:tree_rung's Sym^m Bessel module construction: no citation at the locus (BBBG / Fresan-Sabbah-Yu).
- Bibliography: monkhorst_jeziorski1979 title is "No linear dependence or many-center integral problems ..."; l.~2180 claim unverified; weniger2005 venue; nickel1978 title.
Derived documents and infrastructure:
- viz/public/papers/paper_63_density_graph_ladder.html (generated from the Zenodo manifest) is stale against prop:tree_reduction and the attainment results: rebuild with debug/build_paper_pages.py at the next Release (the manifest is PI/release territory).
- .zenodo.json description ("a tree ... is annihilated") — refresh at the next Release.
- papers/INDEX.md row 63 omits the proved fibre propositions; group3 synthesis l.~1509 "every computed case" drops "s-type"; Avery map l.~346 same; period_ladder l.~296/390 "sits on" definition; inventory row 40 omits tree_attain_hom; docs/topic_to_paper_lookup.md has no Paper 63 row; CLAUDE.md section 6 tiers omit Paper 63 (PI-editable section? no: section 6 is PM-editable).
- docs/claim_test_matrix.md rows 175, 906 partly stale; row 906 cites a debug/ memo; mg/ib rows 195/214 contradict each other.
- check_retracted_terms.py notes at l.~9387 and l.~9479 describe pre-proof states (history; patterns unaffected). p63-tree-bound-level may trip on a correct future restatement of prop:tree_rung (mirror direction).
- docs/qa/paper_63.done.md caps 2 and the fibre half of 3, criterion 5 and W1 contradict the current owner: re-freeze with the PI at the next run.
- Unsent Avery draft (docs/outreach/avery_message_draft_2026_11_06.md, uncommitted): stale on attainment and "are the banana integrals" — fix before sending.
Guard pass (separate, fire-tested):
- The Pi != 0 extension (wrong answer to reject: a root nabla^2 evaluated as 1, giving pi instead of 5 pi/2); mixed-degree step (i) at n >= 5.
- Record-only mod-p legs (fork5_root0, path5_centre, seven second-prime results); five-star amplitude guard at 15% (1.12 C5 not caught).
- mg kite guard compares stored data only (a perturbed operator passes); ga1 distinctness accepts a rescaled operator; geminal_shapes a < n vs "most primes"; pricing figures (timings, 2e-69 two routes, M13 five t, the plain and weighted fit figures).
- test_paper63_four_centre_matched.py and test_paper63_fxk_per_key.py import debug/ modules and skip silently if debug/data files vanish.
- Tautological asserts: tree_rung:122, odd_banana:409-410, tree_attainment:406/411; literal pin odd_banana:401.

## From /qa paper_63 FULL #4 2026-11-21 (unseeded) — SMALL debt and PI items

PI decisions (raised, not acted on):
- Upgrade candidates: the s root over two p_z leaves (Pi = 1/3) and the d root over p_z, p_z (Pi = 8/15) are instances of
  prop:tree_attain_hom at n = 3; five loci (abstract l.48, intro l.142, l.303-341, conclusion, open list) still call them
  branch-only. Also: atlas door 20 / seam J10 / Paper 57 J10 call the star and path reductions measured, while
  prop:star_attain now proves F_4 in their module (minimality and "no K3 piece" stay measured); eq:tree to SYMBOLIC PROOF.
- Whether prop:tree_rung_l (any degree in d/da) already gives the Coulomb rung bound at Slater weights (Scope's open
  list names it open; needs a check that every s-type Slater weight is a polynomial in d/da on the slice).
- The Coulomb ring at unequal scales (a, b, t): rung undetermined (code reviewer: Mellin operator order 11, non-minimal).
- Paper 63 has no Acknowledgments / AI-workflow disclosure (five group3 papers carry one).

SMALL (owner):
- l.485-487 "the coefficients are exact ... the known identities" vs body "mod two primes ... the IBP identities".
- l.2179-2184 Avery short-range difficulty stated as "where the series confronts the genus jump" (reading, not shown).
- l.2146 "The operators of the ladder are known" unscoped (n = 2..5).
- conj:tree_attain l.1121 "which covers every homogeneous tree" -> "every homogeneous tree satisfying the hypothesis".
- prop:tree_attain_hom: <.> is the sphere average there and a full integral elsewhere (l.537, 1312); define it. sigma_v sign
  convention (formula right because odd total degree averages to zero). Pi undefined in the abstract / used at l.296.
- l.298 odd-piece sentence says "at the fingerprint weights" while citing tree_rung_l.
- l.660 mirror map "integer coefficients" (finite check, matrix row 187 gap); l.643 "to 1e-28" with no n range; l.649 AESZ #58
  credit 560 lines after the operator; l.673 irreducibility n = 6..8 provenance (guard exists); l.691-693 "stay on the
  elliptic rung" -> "at or below"; l.703 star_attain restatement drops the slice; l.1283 threshold reading vs its n = 8 cap.
- l.1596-1613 gamma = 1 mechanism stated flatly under [SYMBOLIC + MEASURED], own cap says not derived.
- Missing references: Newton shell theorem (prop:tree_reduction PRIOR ART tag), Roothaan-Ruedenberg (l.100), Hobson,
  Lee-Pomeransky, McMurchie-Davidson; Gegelia-van Straten table numbers follow the HTML render.
- Matrix row 180 Monte Carlo figure (1.5e8, 1.25 SE) vs owner (2e7, 4 SE).
- atlas door 18 price cell "the four-density rung of door 20" drops 1s / holomorphic period.

SMALL (guards / tests):
- MEASURED prose quotes record coverage the named guards do not rerun: tree_bound (9 products, 4e-38 vs 4 at 1e-15),
  tree_rung (m <= 4, 1e-27 vs m <= 3, 1e-18), star_attain (transfer 2e-16 at 40 digits; C for nine trees vs six; mod-p
  stored subsets), tree_attain_hom (eleven mod-p trees vs four stored; nine top constants vs three).
- generic_slice no-split guard cannot fail on its search box (plant Bp,a,Dg = 0,0,2 did not fire); Slater-slice no-split
  record-only under [SYMBOLIC + MEASURED]; mg gamma = 1 kite: no annihilation or Legendre-map guard (operator checked
  independently, residual 1e-11).
- mpmath global dps leaks: tree_rung.py:161, odd_banana.py:245,307,319,327. attainment_l2 slow tier reads debug/data.
- test_paper59_c2b_feynman_g2.py (cited at l.1593) keeps its Paper 59 name/docstring and was not run this cycle;
  test_paper59_h2_geminal_master.py not run; fxk_per_key's four ~2000 s slow cases not finished.
- Self-check round 2 SMALLs: cap three "observed, not proved" understates the l>0 n = 3 trees where tree_rung_l (bound)
  and tree_attain_hom (attainment) both apply (PI item, frozen wording); cap three cites star_attain in a sentence about
  general-orbital fibres; l.1716 / l.1725-1727 Coulomb-ring lines unsliced (covered by the l.1736 cap); abstract l.78 and
  cap four say the Coulomb triangle was tested only at the fibre on one slice, but it also has one-centre closed forms
  ("as a rung reading" would be exact).

## From /qa paper_63 claim-search DELTA 2026-11-21 (unseeded) — SMALL debt and PI items

PI decisions:
- Paper 57 / seam J4 "(F, pre-registered and confirmed)" rests on Paper 63 sec:four_centre, tagged [MEASURED] ("a calibration
  rather than a hard test"). Either upgrade the owner tag (the kernel step is derived) or re-tag J4 (Paper 57's forced count
  moves). Predates this cycle.
- Owner wording: prop:tree_rung / tree_rung_l are titled "rung bound" but prove an ORDER bound; Scope lists "stays at or below
  its graph's 1s rung" as open "even for s-type trees". Retitle "order bound" or say which weights Scope means.

SMALL (owner):
- l.580-583 "on a one-parameter slice it is a K3 function integrated once" (two slices computed).
- Intro l.143 / conclusion l.2245 "the correlated triangle sits with the chain" without gamma (abstract: 1, 3/2, 2).
- l.1430 "The same holds for the physical weights" now reads as the ring; the chain is meant.
- Abstract l.63-64 "its operators follow from integration by parts on the kite and the tetrahedron" (kite at five gamma; Y
  only at gamma = 3/2 and off the slice).
- l.2104, l.404, l.857, l.2203: star_attain restated without the one free scale. l.399, l.700 tree reduction without "s-type".
- l.2242-2243 conclusion "stay elliptic at the fibre" -> "at or below". l.2107 "collapses onto K3 periods" flat vs [OBSERVATION].
- Abstract l.49 / conclusion l.2236 "the same period" for trees drops "1s"; l.1080-1086 the tree of five listed twice;
  l.1199 "exactly" ambiguous (star-of-five amplitude was BORDERLINE); [ARGUMENT] l.1187 understates the proved L-independence.
- Abstract l.59 / period_ladder l.448: the slice before a colon can read as governing the general uniqueness step.

SMALL (surfaces, NIT unless noted):
- Paper 57 J11 "this falsified its own registered prediction" antecedent; J11 "operator factors into elementary, algebraic and
  elliptic pieces" (elementary is the source term); J9 drops "at the fibre"; J9/J11/l.158 cite the correlated triangle at
  gamma = 1 only; abstract "with dilogarithms at one centre" ambiguous; J8 understated (tree_reduction, star_attain).
- Seam md J9 (l.157) and the sub-domain J header (l.145): Coulomb ring without the slice.
- Website pages viz/public/papers/paper_63_*.html and paper_57_*.html carry the pre-v6.8.3 abstracts (rebuild at Release;
  C16 `files` does not cover viz/).
- Synthesis/doc loci: group3 synthesis l.1509 and claim matrix l.175 "every computed case" drops "s-type"; group3 synthesis
  l.1527-1529 drops 3 <= n <= 8 on the Pi clause; period_ladder l.47-51 and field guide l.727 drop "1s"; field guide l.746
  credits the tree identity to Paper 57 J10; tests/test_paper63_fibre_l1.py:2 stale "One l > 0 shape reaches its rung";
  tests/test_paper63_star_attainment.py:1 drops "s-type, fingerprint"; Avery map l.346 "every case computed" drops "s-type".
- DELTA self-check round 2 SMALLs: "attainment" means the period at l.292-294 and a nonzero fibre branch coefficient at
  l.305 (rename one); l.316 / l.341 "attainment for that shape only" understated (prop:tree_attain_hom covers both Pi != 0
  shapes; PI upgrade item); l.305 / abstract / conclusion "no operator computed" vs l.1170-1172 (step-(i) operator computed
  for an s root over p_z leaves and a d root) -- say "no minimal operator".

## From /qa paper_63 claim-search DELTA #2 2026-11-21 (unseeded) — SMALL debt and PI items

PI decisions:
- Code unit `code:paper_63` still CHANGED (stamp 2026-11-06): FULL #4 reviewed the tests but did not run
  tests/test_paper59_c2b_feynman_g2.py (cited l.1593), its helper test_paper59_c2b_elliptic.py,
  test_paper59_h2_geminal_master.py (cited l.2056), or the four ~2000 s fxk_per_key slow cases; code units are never
  stamped from --unchanged-since. RESEARCH-GRADE needs every owner unit stamped.
- Possible upgrade: the cancelling root (Pi = 0, n = 3) has a derived nonzero eps^-1/2 branch (amplitude 3/(8 pi)); with
  steps (i) and (iii) of prop:tree_attain_hom that may prove attainment for this one Pi = 0 tree (needs: non-holomorphy on
  every branch from the next-order term; the odd-sqrt(eps) coefficients are fitted).
- Atlas door 27 "the same at gamma = 1/2 and 3" (K3 piece): owner prose gives order nine at both and the K3 piece explicitly
  at gamma = 3 only; matrix row 214 has the K3 piece at both (RECORD ONLY). Owner upgrade or trim.
- Conjecture falsifier l.2053-2055 / l.2130-2132 "a Slater-geminal integral whose class does not change at an equal-mass
  value": read as the rung, the triangle meets it (K3 at gamma = 1 and 3/2); say "whose operator does not degenerate".

SMALL:
- Paper 57 J8 "sits on the four-density rung of J10" at the bridge's generic scales (the identity gives the period; the rung
  is read on the one-scale family; the owner's bridge line is [OBSERVATION]); Paper 57 J9 "the kernel's mass and shape move
  the correlated triangle's class (Paper~59)"; seam md J8 class column "CY-type ... (via J10)".
- Paper 63: open list l.2216-2218 undersells the order bound; ninth-point novelty stated twice (l.1939, l.1958); l.76,
  l.933, l.295 and Scope l.2203 drop "degree at most two" (l.933 also 3 <= n <= 8); conclusion l.2245 "A Slater geminal is
  an imaginary external momentum" (abstract: "acting as"); title "Climb the Banana Ladder" unscoped (PI).
- Surfaces: README l.241 and INDEX l.77 drop "degree <= 2" (the C25 p63-dictionary-module statement does too; add it);
  INDEX l.77 "geminal triangle sits with the chain (K3)" drops "exponential" and gamma; INDEX l.77 "trees of n densities =
  Legendre * banana" drops 1s; atlas door 20 "whatever the tree's shape" (1s holomorphic period only) and the r12 bridge
  example; atlas door 27 "is the equal-mass degeneration" drops its cap; atlas l.19 triangle at gamma = 1 only; story l.46
  "share a ladder" without prior-art credit, l.45 "collisions" (the banana integrals are self-energies); README l.9 points to
  claims_register.md, which has no Paper 63 row; Paper 59 l.800 "class ... move with the kernel's mass"; group3 synthesis
  l.1535 "is a two-dimensional bubble"; Avery map l.335 drops 1s, l.338 "Hadamard the ... integral" (operator).
- Tests/docstrings: test_paper63_mg_mechanism.py:1 "drops at gamma = 1"; tree_attainment_l.py:1 "homogeneous ... part of
  conj:tree_attain" (now proved); tree_rung_l.py:1, inventory l.40, matrix l.905 "rung bound" (follows the titles).
- C25 gaps: p59-tree-banana-hadamard mention misses "banana Feynman integrals", "Legendre ⋆", "same rungs"; the
  p59-correlated-triangle-k3 qualifier accepts its own words (K3|chain); no C25 entry for the tree identity's 1s scope.

## PI items worked 2026-11-21 (v6.8.6, PI-approved) — dispositions and new SMALL

Resolved: code unit (all cited tests run, stamped); the two n = 3 upgrade candidates (prop:tree_attain_hom,
Pi = 1/3, 8/15); the Pi = 0 cancelling root (cor:cancelling_root); Slater weights (cor:slater_order, s-type);
"rung bound" titles; Acknowledgments; atlas door 27 (owner now states the gamma = 1/2 K3 piece); J4 (owner tag
split, F stands); the falsifier's "class"; title scope. Left open (PI): the Coulomb ring at unequal scales (now on
the open list). Not raised this round: atlas door 20 / seam J10 / Paper 57 J10 calling the star and path reductions
measured while prop:star_attain proves F_4 in their module; eq:tree to SYMBOLIC PROOF.

New SMALL (code review): g2 target operator a stored literal (disclosed); h2 master guard does not back "loses
order" (rests on mg_mechanism); cancelling-root proportionality test is affine (shares the zero only) and the
exponent rule is checked at n = 3, j = 1 only; slater_order has no computed instance through nabla^2 or a nontrivial
P(L^2); fxk slow tier reruns the scored code path and run files skip rather than fail when missing.
New SMALL (self-check): l.935-936 and l.295-299 omit cor:cancelling_root (understatement); abstract caps sentence
l.75 drops the slice; possible upgrade: l <= 1 Slater weights with no Delta^-1 part may already sit inside
prop:tree_rung_l (PM check before any wording).

## FULL #5 (2026-11-21, unseeded) — SMALL sweep list and gaps

Owner SMALL (not in a unit the LARGE fixes opened, or left out to keep the diff minimal):
- Ring unit: l.1783-1784 and l.1793-1794 state the Coulomb ring's drop without the slice (1,1,t) (the cap sits in
  the same paragraph); l.1420-1421 "weight-one two-center seed set" without "per Neumann term" (W9), and check
  l.2191-2192 "closes at genus zero" against Paper 58's unequal-exponent master integral; l.1676-1681 "no factor is
  lost", "present at both values", "colliding thresholds remove nothing" rest on order-nine minimality that the record
  bounds by search only, and on one collision.
- Normalisation of S(eps): l.330 gives the d root amplitude 1/(12 pi) "through S" while l.1264 uses "1/(8 pi) in the
  normalisation of S"; test_paper63_attainment_l2.py scales S1 by 2/3 per Legendre component and S2 by 4 pi/3. Both
  right in their own normalisation; the paper defines neither (a reader re-deriving 3/(8 pi) from l.330 is off by 5/3).
- prop:tree_reduction is tagged [... + PRIOR ART] with no citation at the locus (only Newton's shell theorem named);
  locate the credit (Brown 2015 per CHANGELOG v6.7.20) after checking it is prior art for the reduction.
- Conclusion l.2313 "The operators are known;" carries no n = 2..5 scope in its own sentence.
- Bibitems: monkhorst_jeziorski1979 title is "No linear dependence or many-center integral problems ..." (bibitem
  "and multi-center"), and its use for "the overcompleteness itself is older" is unverified; bourjaily2019 title is
  "A (Bounded) Bestiary of Feynman Integral Calabi-Yau Geometries". AESZ entry #39 for F_5 unverified.
NITs: falsifier tests an equal-mass drop conj:ladder does not state; "What is proved" and the falsifier omit the slice
and cor:slater_order; [ARGUMENT] pointer to cor:cancelling_root attached to the wrong clause; eq:tree tagged
[SYMBOLIC + MEASURED] while "proved for all n"; abstract under-tags the l > 0 branch result ([MEASURED] vs body
[SYMBOLIC + MEASURED]); "the referee's integrand" (l.339); the abstract attainment clause could attach centre
derivatives to Slater weights; eq:four_density_op lacks its AESZ #58 cite at the locus; the proof of
cor:cancelling_root leaves implicit that the tail's asymptotic series equals the formal solution one order on.
Surface (NIT/SMALL): group3 synthesis l.1525-1529 drops the slice and "degree <= 2"; l.1509 drops "s-type"; l.1510 and
period_ladder l.252 tag the four-centre result [MEASURED] (owner now [SYMBOLIC + MEASURED]); period_ladder l.470-473
drops "at the fibre"; neither synthesis mentions cor:slater_order; Paper 59 l.175-178 "curve unchanged"; claim matrix
row 176 [MEASURED], row 179 lists the 1/Delta tree constant as guarded (only the Delta^-3 analogue is), row 907
"rests on the local rule"; C16 p63-dictionary-attainment note stale ("proved in none"); done.md headline 4 tier.
Upgrades to check: odd-piece identification at Slater weights (n <= 7) via cor:slater_order; the [ARGUMENT] tag
understates the proved L-independent leading constant.
Gaps: docs/claims_register.md has no Paper 63 row; headline 8's 21% LiH share unguarded; headline 15 mixed-degree checks
records only. Process: the v6.8.6 "code 1/1" stamp was taken before the last prose edits, and
test_paper63_local_rule.py's paper-text pin failed at HEAD 8b3d3e11 (re-pinned and fire-tested 2/2 in FULL #5).
Self-check round 1 (0 LARGE), new SMALL: "fingerprint fibre" names the 1-D 1s model at l.617-619 and the 3-D
Delta^-3 fibre at l.708 and l.1422 (say "at the fingerprint weights" at the latter two); the defining locus l.755 does
not say the fingerprint weight is the Delta^-3 transform, not the 1s weight (only l.947 does). NITs: the cap names the
slice two ways (l.75, l.77); the Pi = 0 example could name the s-type tree at the true 1s weight (P_v = 1 - nabla^2,
Pi = 0); l.396-398 "same composition factors as the chain at the fingerprint weights"; period_ladder l.782 uses
"fingerprint weights" undefined in the synthesis.

## Claim-search DELTA #3 (2026-11-22, unseeded) — SMALL sweep list

Owner (paper_63_density_graph_ladder.tex), none LARGE:
- l.304-306 "(attainment here)" uses attainment in the branch-coefficient sense for two shapes; l.343 and
  cor:cancelling_root use it in the D-module sense for the third. One word for two things.
- l.1230-1232: the cor:cancelling_root pointer hangs on "even if the principal-symbol average does not"; the
  corollary's tree has both averages zero (already noted above, l.256 item; repeat finding).
- l.1237-1238 [MEASURED] "For a star of pure harmonics a vanishing angular integral makes the fibre vanish
  identically" is a family statement; l.1268 says no other Pi = 0 tree is computed. Tag it [ARGUMENT] or say computed.
- l.395-398 (and l.143, 2196, 2274, 2283, abstract l.49): "the 1s rung" is read through the fingerprint chain;
  define it as rung n, that of the 1s holomorphic period.
- Abstract l.49: the attainment clause names no weight; say "center derivatives of the fingerprint weight".
- l.1153 "which covers every homogeneous tree" holds only under the conjecture's hypothesis (nonzero integral).
- l.1122-1123: some n = 5 checks of step (i) are also modulo primes.
- l.406, 707, 859, 2170: prop:star_attain restated without its slice.
- Abstract l.81-84: the genus-zero reading is [OBSERVATION] in the body, not [PRIOR ART].
- S normalisation (l.327 vs l.1264), already listed: the two S's are normalised differently; say so.
- Possible upgrade: Scope cap three's "observed, not proved" for the Slater chain (at-or-below half derived).

Tracking and tests:
- docs/qa/paper_63.done.md criterion 5 and headline 18 read the cor:cancelling_root tree as a case of the
  conjecture; it lies outside it (principal average zero). PI item (criteria file).
- tests/test_paper63_cancelling_root.py docstring l.12-13 "the corollary's rule" (no rule is stated now).
- tests/test_paper63_local_rule.py l.494 "'second shape'" (now "third"); ~l.640 comment "none computes an operator".
- The paper-text pin does not cover cor:cancelling_root's proof (C16 covers the retired sentence).
- C16 p63-pi0-general-coverage matches only the literal `$\Pi=0$` and "a tree"; widen to spaced forms and
  every/any.
- The derivative-transfer boundary terms in cor:cancelling_root's proof (l.1256-1257) are untested.
- tests/test_paper63_fibre_l1.py:2 quotes a heading that no longer exists; test_paper63_star_attainment.py:1 and
  tests/_tree_attain.py:1 omit "at the fingerprint weights".
- docs/chemistry_period_inventory.md l.40: attainment in two senses; omits "fingerprint weights" in the p/d row.
- docs/claim_test_matrix.md:909 "n <= 8" lacks 3 <=.
- docs/predictions/2026-11-17_paper63_attainment_l2.md l.144, 196-198: "attained" in the branch sense (frozen
  record; chronicle, leave or add an erratum line, PM/PI call).

## Loop run 1 (2026-11-25, PI-invoked) — L0a/L0b, stopped at off-ramp 1 (mathematics)

**OFF-RAMP 1 (PI items, not fixed):**
- **lem:integral proof gap (SYMBOLIC PROOF, C8 headline 1).** (a) `I^(1s)` carries one center per nucleus while each `D_e` differentiates its own line's center; two lines on one nucleus need a center per line, then restriction. (b) The 1s integral is not smooth where per-line centers coincide (one-center Yukawa overlap ~ (e^{-bR}-e^{-aR})/R, odd powers of R). (c) "Derivatives of every order dominated by integrable functions" is false from order two: d_i d_j (e^{-zs}/s) carries x_i x_j / s^5 ~ s^-3 terms (PM-verified). Statement plausibly true (momentum-space route); proof as written does not establish it for l >= 2 or shared nuclei.
- **prop:rung fibre clause / prop:tree_bound premise.** "A density built from s-type orbitals enters through its dispersion root alone", hence a weight P(L^2) Delta^-(2m+1) with deg P <= m, is asserted, not derived (PM reconstruction: zeta-derivatives act on Delta^-1 through c, each d_c adding L^2 Delta^-2; not checked). tree_bound's "s-type transforms are combinations of K0 and xK1" rests on it.

**SMALL sweep list (not fixed this run):**
- Bib: weniger2005 journal ref; nickel1978 title; vanhove2014 and brown2015coaction published versions.
- UNREADABLE sources logged: Beukers–Heckman (Levelt content), Braess 1995 (weighted-norm bound), Kutzelnigg 1994 ("the cusp sets" the law), Bailey 1936 (via BBBG), cydb (via Gegelia–van Straten); avery2013 / avery_avery2015 / avery_avery_4center bodies.
- D12: part (iv) restatement drops Paper 59's MEASURED tier, two geometries, 1s, "over Q-bar"; the neighbouring exchange-class clause drops its OBSERVATION tag.
- D13: Conclusion "a Calabi–Yau threefold at four" (body: rung / operator entry).
- D14 and A: novelty lists include "the dictionary" while lem:orbital is PRIOR ART ("the assembled integral-level statement").
- A11: intro Paper 59 sentence drops "1s at a common exponent"; "the two scales differing" generic only.
- A13: intro Hadamard/banana identification credits only Bönisch at the claim (Almkvist–Zudilin, Vanhove).
- A14: intro "second coordinate ... dimension of the Calabi–Yau variety" unbacked; tension with n = 5 "no new type".
- A17/A18: abstract OBSERVATION tag lacks PRIOR ART; "imaginary external momentum" is a reading inside a SYMBOLIC + MEASURED span.
- A19: "holonomic" asserted without argument; A20: lem:orbital triangular cancellation shown only for l <= 2 (classical via Weniger); A21: l.346 drops prop:tree_rung_l's slice/weights scope.
- B4: l.861 drops the slice; l.937 drops 3 <= n <= 8 and degree <= 2.
- B7: MUM, conifold exponents and mirror-map integrality unguarded (prior art for AESZ #58; attach the citation at l.660).
- B8: "the momentum form" could read as the Feynman-parametrized form; B9: tree-identity guard 1e-5 vs prose 4e-9..2e-7.
- C2 (fixed by deletion of "which equals the number of masters"; 18 vs 22 convention still unexplained in the record).
- C10: "differ at most good primes" — test asserts only some good prime; C13: six residues — test drops poles, not each residue.
- Precision NITs: l.1397 (1.2e-12 vs test 1e-8), l.1410 (2e-21 vs 1e-12..1e-15), l.1443 (18 digits vs 1e-9), l.1592 (3e-14 vs 1e-8), l.1544 (q > 5 guarded from t = 7/2, not 3.42); l.1546 amplitude untested.
- Placement: Davydychev–Delbourgo and Remiddi/Fromm–Hill absent from the prior-art list (not exhaustive; NIT); "either program" ambiguous.

## Proof repair (2026-11-25, PI-approved after the run-1 off-ramp)
- lem:integral: the 1s integral now has a centre per orbital line; s-type orbitals pointwise (exponent derivatives, dominated); general orbitals as tempered distributions in the centres when the momentum integrand converges absolutely (momentum-space proof). "holonomic" dropped.
- prop:rung: the s-type weight form derived from the Feynman form 2 pi M^-1 Delta^-1 (odd polynomial in 1/Delta). New guard tests/test_paper63_dictionary_weights.py (15 checks; fire-tested 6/6 after a fresh review found two plants surviving the first version).
- Fresh review: three derivations re-derived sound; 6 SMALL fixed (two proof steps, one parenthetical, two summaries, the guard).

## Loop run 2 (2026-11-25, PI-directed restart after the repair)
L0a/L0b carried from run 1; the dictionary section's inventory redone by the repair review.

**Round 1: 2 OWNER-LARGE (1 fix-introduced, 1 pre-existing).**
- (fix-introduced) prop:rung and four restatements dropped the lemma's convergence hypothesis. Fixed in the lemma (hypothesis restated as absolute convergence of the momentum integrand), prop:rung, abstract, intro, "does and does not say", conclusion; C25 `p63-dictionary-module` updated first, INDEX + Avery map + group3 synthesis swept; C16 `p63-dictionary-unconditional`.
- (pre-existing) conjecture part (iv) "consistent with every instance": Paper 59 shows only that the integrated three-centre value leaves the two-centre class. Now "an open test of part (iv)". C16 `p63-part-iv-every-instance`.
- SMALLs fixed in opened units: abstract coefficients "depending on the exponents and the Feynman parameter"; abstract IBP "where it was run"; imaginary momentum "on the elliptic piece"; caps "every tree of s-type densities"; Conclusion "operators of the ladder"; Conclusion novelty hedge.
- Words: about +260, -120.

**SMALL sweep list (round 1, not in an opened unit):**
- Sp4/SL4 step: cite the classification of irreducible groups with a regular unipotent; "no invariant quadric" is not what was counted (quadratic relations) and is redundant; l.696 exponents (0,1,1,2) are the conifold's, not the MUM point's; l.714 "the same count shows ... irreducible" is the Fuchs argument.
- Four-centre: "product-rule" vs "integration-by-parts identities" (one name); "exact" vs "computed modulo two primes".
- Four-centre tier: paper [SYMBOLIC + MEASURED] vs done-file headline 4 [MEASURED] (criteria record).
- U3: mirror-map integrality unguarded.
- Placement: "tree identity that makes the holomorphic period of 1s densities depend on n alone" (n and the scales; independent of shape); Broadhurst mechanism credit (s_pm) missing from the Placement summary.
- Kite: s_3 description vs record "pole of the two-particle cut as the rung mass goes to 0"; Eq. (24)-(25) vs record Eq. 25.
- Bloch–Vanhove analogy ("as in the equal-mass sunrise") to verify at source.
- "The chain's result holds at the physical weights": no-split there is a mod-prime search; "Both annihilations are derived" cap 40 lines later.
- Molpro: [MEASURED] on a manual reading, no bibitem; "production codes" from two codes.
- Gaussian-fit paragraph: e^{-b sqrt n} "the cusp sets" vs "set by how far out the fit is trusted, not by the cusp".
- Avery paragraph: "an elliptic period is not a finite combination of genus-zero terms" holds as functions; numbers are period-conjecture level.
- Geminal as line mass (conjecture) vs imaginary external momentum (conclusion) not reconciled.
- "on both one-parameter slices computed": three slices computed.
- Engine attribution Paper 12 vs Paper 19 (NIT); period_ladder.tex l.409/776 and Paper 59 l.82/167 restate the dictionary without the convergence hypothesis (name their owner; NIT).

**Round 2: 4 OWNER-LARGE (1 fix-introduced, 3 pre-existing; two of those in loop-edited sentences). Step 2 -> 4 is the loop's one allowed rise.**
- (fix-introduced) lem:integral and the abstract asserted "as it does for the trees and the triangle computed here" with no argument: deleted; the s-type clause now says "with no such hypothesis".
- (pre-existing) lem:orbital's triangular argument covered only l <= 2. Replaced by the explicit identity Y_lm(r-A) s^j e^{-zeta s} = Y_lm(-nabla_A)(-d_zeta)^{j+1}(zeta^-1 d_zeta)^l g_zeta (s^-1 d_s and zeta^-1 d_zeta commute; (s^-1 d_s)(zeta^-1 d_zeta) g = g; Hobson). Guard: tests/test_paper63_dictionary_weights.py `test_orbital_identity_every_l` (l <= 4, j <= 3) + a rejection control; fire-tested 2/2.
- (pre-existing, loop-edited sentence) Conclusion dictionary sentence lacked "with Coulomb or Slater-geminal kernels" (Gaussian geminals are outside the lemma).
- (pre-existing, loop-edited sentence) Conclusion "acts as an imaginary external momentum on this ladder": the body shows it on the correlated triangle's elliptic piece only. Fixed; period_ladder.tex aligned (it copied the abstract's old form).
- SMALLs fixed in opened units: abstract novelty "absolutely convergent orbital integral"; prop:rung "at fixed Feynman parameter"; caps "on the slice (t;1,...,1)"; Conclusion "at the geminal exponents computed".
- Words: about +170, -90.

**PI item (strengthening, not applied):** the Gaussian-geminal statement "at the level of one function" understates the body: the full triangle at gamma = 1 has a minimal annihilator of order nine whose two pieces are both irregular at infinity (caps: irreducibility by bounded searches; minimality assumes one constant irrational).

**SMALL sweep list (round 2, not in an opened unit):**
- Section title "every exponential-orbital integral is a derivative of a 1s Yukawa integral" lacks the convergence hypothesis / distribution sense.
- l.442 / l.743 "the real three-dimensional integral of every tree ... reduces": prop:tree_reduction is about the fibre.
- Four-centre "coefficients ... are all positive": no range or guard.
- Sp4/SL4: "identity component (up to scalars)"; "quotient of a subgroup of a product of SL2's".
- 1-D transform normalisation 2c^{-1/2}K0 vs K0/(pi sqrt c): conventions unstated.
- "falls off as (e^{-bR}-e^{-aR})/R" is the exact form, not a fall-off.
- Abstract "annihilated by an operator ... which is the Hadamard product": it is the operator of g with y = 1/(16t^2).
- l.1333 Broadhurst "random walks" redundant.
- "The chain's result holds at the physical weights": one slice (t;1,1); mod-prime no-split.
- Molpro claim uncited, under [MEASURED].
- "The operators of the ladder are known" (Placement, Conclusion): n = 2..5 scope.
- Placement: AESZ tables are four authors (Almkvist, van Enckevort, van Straten, Zudilin).
- Conjecture status: order bound omits cor:slater_order (an underclaim).
- l.2144 "lifts Paper 59's same-pair master to genus one": Paper 59 scopes to (AA|BB), (AA|AB) at generic gamma plus one unequal-exponent point; classifies the master's operator only.
- Falsifier "a Slater-geminal integral whose operator does not lose order at an equal-mass value" tests the pattern paragraph, not parts (i)-(iv).
- l.1701 drop mechanism tagged [SYMBOLIC + MEASURED] and "is the equal-mass degeneration" vs its cap "not derived" (frozen headline 6).
- Thresholds t >= 3.42 / 5.32 vs guarded 7/2 / 11/2; "has neither property" wording.
- Synthesis l.1509 and period_ladder l.778 "places every orbital" without the hypothesis (name their owner; NIT).

**Round 3: 2 OWNER-LARGE (0 fix-introduced, 2 pre-existing). Counts so far 2, 4, 2.**
- Conjecture part (i) asserted an F_n factor for every tree; the paper records a pure-harmonic star whose fibre vanishes identically. Part (i) now requires "whose fibre is not identically zero" (a narrowing of the conjecture; standing-rule deflation, reported). C16 `p63-part-i-nonzero-fibre`.
- Status paragraph: "the composition factors of part (i) at n = 3, derived on the Slater slice"; the annihilation is derived, the K3 piece's presence measured. C16 `p63-slater-slice-derived`.
- SMALL fixed in the opened unit: status paragraph's dictionary restatement carries the convergence hypothesis.
- Front half: 0 OWNER-LARGE; the new orbital identity, lem:integral's momentum proof, the weight form and the guard all re-derived sound.

**SMALL sweep list (round 3):**
- Abstract "every absolutely convergent orbital integral": owner says "whose momentum integrand converges absolutely" (loop-written).
- lem:integral last step: the equality with position-space I_Gamma needs the momentum (Parseval) representation; "Fubini" is the wrong name.
- Sp4/SL4: "no quadratic relation" measured, not "no invariant quadric" (redundant hypothesis); identity component up to scalars/finite extension; classification uncited.
- Hobson's theorem uncited.
- prop:tree_reduction statement lacks the decay hypothesis the Fubini step uses; prop:odd_banana (iii) vacuous at m = 2; abstract centre-derivative clause scope carried from the sentence start.
- Molpro claim (cite or scope to Molpro and Psi4); kite "complete drop locus" / "exactly ten drop points" modulo one prime; Broadhurst s_3 description vs record ("pole of the two-particle cut"); Conclusion "correlated triangle sits with the chain" lacks "exponential geminals"; "operators of the ladder are known" n = 2..5; "proved at the level of the holomorphic period for all n" vs irreducibility n <= 8; part (ii) "both one-parameter slices" (three computed); Conclusion "the class climbs only" (at the fibre); part (iv) restatement drops Paper 59's "minimal operators not certified"; Scope cap two prop:tree_rung_l weight; "runs to infinity" rests on unrun NM3.
- PI upgrade candidate: the Conclusion's [OBSERVATION] that s-type Hamiltonian integrals stay elliptic at the fibre: "at most elliptic" may follow at n = 2 from cor:slater_order + prop:tree_rung (presence not proved).

**Round 4: 1 OWNER-LARGE (fix-introduced in round 1; borderline, graded LARGE as the abstract's novelty sentence). Counts 2, 4, 2, 1.**
- "every absolutely convergent (orbital) integral" (abstract novelty sentence; group3 synthesis; Avery map) read as position-space convergence; the lemma's hypothesis is momentum-space. All three now copy "whose momentum integrand converges absolutely". C16 `p63-absolutely-convergent-swap`.
- SMALL fixed in the opened unit: abstract IBP "gives its operators where it was run" (off the slice IBP produced the operator).
- Back half: 0 OWNER-LARGE.

**SMALL sweep list (round 4):**
- Intro "at the three geminal exponents computed": five were computed (K3 present at all five; loop-written count).
- Scope cap three understates: for the three l > 0 shapes (n = 3 centre-derivative chains at fingerprint weights) "sits on rung 3" is proved (tree_rung_l + odd_banana(i) + tree_attain_hom / cancelling_root); only the s-type Slater chain's attainment is measured (upgrade candidate).
- Falsifier "Slater-geminal integral whose operator does not lose order at an equal-mass value" has no matching conjecture part.
- Conjecture section: "so for Coulomb integrals the density topology alone sets the rung, as Paper 59 states" reads as a deduction; Paper 59 states an instance-level Observation.
- Placement lists "the readings of the ring" as new while the ring paragraph says no literature search was made for eq:ring_op.
- Chen: named as the dedicated code to time the slice table against, while called "a different object" elsewhere.
- Conclusion "it" (Gaussian leaves the elliptic piece?) should be "the ladder"; "the class climbs only" not confined to s-type.
- Section heading lacks the hypothesis; four-centre lead "depth two" unscoped (2 <= l <= 1500, two geometries), "exact" vs modulo primes; three-electron "on a one-parameter slice" (two computed); prop:tree_bound does not say what is held fixed along t; l.389 drops prop:tree_rung_l's scope; star_attain "nine larger rooted trees" wording; Placement credit "random walks" redundant; l.659 also depends on scales; l.726 "or their derivatives"; l.596 [MEASURED + PRIOR ART] understates (eq:tree at n = 3 is SYMBOLIC).
- Mirror-map integrality unguarded (prior art AESZ #58).

**Round 5: 1 OWNER-LARGE (pre-existing; the Conclusion locus loop-edited). Counts 2, 4, 2, 1, 1.**
- "The operators of the ladder are known" (Placement, Conclusion) and the abstract's "[PRIOR ART] The operators are known in the mathematics of Bessel moments ..." credited prior art for every n; the credits cover n = 2..5 (AZ/AESZ #58, #39; Vanhove; the Hadamard/banana identification), and F_n's operator for n >= 6 is built here. Scoped at all three loci. C16 `p63-ladder-operators-known-all-n`. Conclusion "it" -> "the ladder" (SMALL, same sentence).
- Front half: 0 OWNER-LARGE (all repaired proof steps re-derived).

**SMALL sweep list (round 5):**
- Intro "at the three geminal exponents computed" is false: five computed (K3 at all five). Upgrade candidate (PI): abstract/intro/criterion 4 could name all five gamma values.
- Abstract order-bound sentence: "tree" missing; "with Coulomb kernels" attaches to the fingerprint clause only; drops tree_rung_l's "any degree in d_a" (upgrade). Abstract caps "center-derivative trees with Pi != 0" drops degree <= 2.
- Hobson's theorem and Newton's shell theorem uncited; regular-unipotent classification uncited; "same count shows ... irreducible" is the Fuchs argument; mirror-map integrality uncited/unguarded; "the residual is the fit gap" asserted.
- Intro "depends only on n" (also the scales); convergence hypothesis attached to the s-type clause in abstract/intro (understatement); lem:orbital momentum sentence for mixed (l,m) is a sum.
- Status paragraph: part (i) "proved for all n" needs F_n irreducible (n <= 8) or the module reading; n = 4 clause reads as Slater slice (fingerprint); star_attain clause lacks kernels/slice; order-bound list and falsifier omit cor:slater_order (understatement); (t;1,2) annihilation numerical; part (iv) drops "minimal operators not certified", "1s"; "lifts Paper 59's same-pair master to genus one" drops generic-gamma / operator-only; falsifier "class depends on anything but the density graph" needs "at the fibre".
- Placement "What is new" lacks the search hedge and the convergence scope; abstract/Conclusion "the integral sits on it" (the fibre); gamma = 1 mechanism tier; Molpro uncited; SE planted relation only at T1, 460 digits unnamed; Psi4 three-way cusp ranking unbacked; Scope cap two tree_rung_l weights.

**Round 6: 1 OWNER-LARGE (pre-existing; a propagation miss of round 3's fix). Counts 2, 4, 2, 1, 1, 1 -> OFF-RAMP (two consecutive steps with no decrease).**
- Abstract "We state it as a bounded conjecture. Trees sit at rung n" kept the unnarrowed part (i); now "Trees whose fibre is not identically zero sit at rung n". C16 `p63-part-i-nonzero-fibre` widened (it matched only the body wording).
- Family completion of round 1 (not counted as a round-6 finding): four restatements of the dictionary without the momentum-convergence hypothesis (Paper 63 conjecture preamble and Placement; group3 synthesis; period_ladder) fixed; C16 `p63-dictionary-unconditional` widened.
- Back half: 0 OWNER-LARGE.

**SMALL sweep list (round 6, new):** "holomorphic period" used in two senses (s-type tree with non-1s weights vs the weight-independent one); four-centre "one branch point at each moving contact" (dominant contact, one geometry each); l.555 Legendre-coefficient sentence drops Paper 59's caps; Sturm threshold q >= 5 at t = 3.42 rests on unprinted terms (two-term value 4.74); gamma = 1/2 composition series 1,1,1,1,2,3 (record MG1) not given (understatement); "does not drop" (rung) vs "order drops" (order); Conclusion [OBSERVATION] tag spans ring/triangle sentences whose body tier is SYMBOLIC + MEASURED; "the other runs to infinity" unrun (NM3) or uncited; Kutzelnigg "the cusp sets" vs "not by the cusp" unreconciled.

## Loop restarted 2026-11-25 (PI: round count restarted; v6.18.0 rules: steady 1s do not stop; body-backed strengthenings are the PM's)

**Round 1: 3 OWNER-LARGE (1 fix-introduced, 2 pre-existing).**
- (fix-introduced, by the v6.18.0 strengthening) "K3 rung at gamma = 1/2, 1, 3/2, 2 and 3": at gamma = 3 the order-nine annihilator's minimality was never searched (record MG2; MG1 searched it at 1/2). Now "on the K3 rung at 1/2, 1, 3/2, 2, and at 3 its order-nine annihilator carries the K3 piece (minimality not searched)" in the abstract, intro, Conclusion, group3 synthesis, period ladder; C25 p59-correlated-triangle-k3 restated first; C16 p63-triangle-k3-three-gammas retargeted to the overstrong form.
- (pre-existing) abstract novelty sentence lacked "exponential-type-orbital ... with Coulomb or Slater-geminal kernels"; family closed at "does and does not say", the status paragraph, Placement, both syntheses; C16 p63-conclusion-kernel-scope widened.
- (pre-existing) abstract caps "center-derivative trees with Pi != 0" lacked degree <= 2. C16 p63-abstract-caps-degree.

**Strengthening candidates (logged, not applied mid-loop):** abstract/intro attach the convergence hypothesis to the s-type clause (lem:integral needs none); l.598 [MEASURED + PRIOR ART] for the V3 reduction (eq:tree at n = 3 is symbolic); the Hamiltonian [OBSERVATION]: at the holomorphic-period level and on the one-scale slice the two-density case is proved (eq:period + eq:euler_weights; cor:slater_order + tree_rung + odd_banana(iii)); kite z_9 formula matches Broadhurst's analytic s_3.

**SMALL (round 1, new):** section heading lacks hypotheses; prop:rung coefficient ring (Q[zeta^-1]) and Feynman-parameter dependence; l.693 "checked to 1e-28" which n; Scope cap two drops "at the fingerprint weights" on tree_rung_l; Paper 12 vs Paper 19 attribution of the non-separable class; l.1867 ring operator listed as new with no literature search.

**Round 2 (restarted count): 2 OWNER-LARGE (1 a family miss of round 1's gamma = 3 fix, 1 pre-existing). Counts 3, 2.**
- Body gamma-mechanism paragraph treated the gamma = 3 order-nine annihilator as Y's minimal operator; now "the annihilator found ... (its minimality was not searched)", "no factor of that annihilator is lost", the K3 piece "in Y's minimal operator at gamma = 1/2 and in the annihilator found at gamma = 3", gamma = 1/2 "minimal by a bounded search"; abstract and both syntheses add "(minimality by bounded searches)" at 1/2..2. C16 p63-gamma3-body-uncapped.
- Placement "What is new here is the route ..." lacked the search hedge while the body says no search was made for eq:ring_op; hedged. SMALL in the same sentence: the tree identity makes the period depend on n and the scales, not on the tree's shape. C16 p63-placement-novelty-unhedged.
- Front half: 0 OWNER-LARGE.

**SMALL (round 2, new):** threshold naming (t > gamma-1 "pseudo-threshold" vs gamma = t+1 "threshold" vs |t-1|); abstract Gaussian drops "minimality assumes one constant irrational"; part (ii) "340 and 400 digits" omits the 460-digit reappearance rule; Bloch–Vanhove + Vanhove joint cite for "massive lines elliptic"; abstract star/path "no K3 piece" drops "minimality bounded"; l.341 tree_rung_l scope; l.1284 "a star of pure harmonics ... vanishes identically" needs one sentence of argument; abstract novelty "the dictionary" vs classical lem:orbital (name the assembly).

**Round 3 (restarted count): 2 OWNER-LARGE (1 family miss of the gamma = 3 fix, 1 pre-existing). Counts 3, 2, 2.**
- The mechanism ("the drop at gamma = 1 is the equal-mass degeneration") rested on Y's gamma = 3 annihilator, whose minimality was never searched; it now rests on the kite (order six at gamma = 3) and is "read as" for Y. Synthesis, atlas (two loci, incl. "the same at gamma = 1/2 and 3" for the K3 rung) aligned; done-file headline 6 re-frozen under the standing rule. C16 p63-mechanism-unconditional.
- Novelty: "as far as a targeted search found" implied searches for every item; only the route was searched. Abstract, Placement and Conclusion now say "what this paper adds", with the route search stated; the ring reading notes no search was made for its operator. C16 p63-novelty-search-scope.
- Front half: 0 OWNER-LARGE.

**SMALL (round 3, new):** S(epsilon) normalisation (two integrals in the record; d-root 1/(12 pi) vs per-channel 1/(8 pi)); "differential Galois group" -> identity component, "subquotient"; l.565 "holonomic in the angle" unargued; l.1357 "sits on the rung of the banana with n+1 propagators" unstated check / n = 5 "no new type"; l.2152 "geminal's mass equals that of a density pair" (a density's mass); l.2149 Paper 59's "on every instance tested" dropped; l.2061 "the other runs to infinity" (attribute to Broadhurst; NM3 unrun); Matuzas's cyclic rings not in part (iii) status; tree identity has no prior-art pointer (W10 Brown 2015); novelty lists differ across abstract/Conclusion/Placement.
**Strengthening candidates (logged):** body could state the bounded minimality searches at gamma = 3/2 and 2 (records g32, c2b_g2); order bound at Slater weights (cor:slater_order) at l.450/751.

**Round 4 (restarted count): 0 OWNER-LARGE. Counts 3, 2, 2, 0.** No unit opened; text unchanged into round 5.
- Back-half candidate (Conclusion [OBSERVATION] "stay elliptic at the fibre for every molecule" vs the open list) graded SMALL by the PM: each ERI links two densities; "at most elliptic" on the fibre is proved for two s-type densities by cor:slater_order (any two scales rescale to the one-scale slice); the tag matches Scope cap three. The open list's "open even for s-type trees" is the stale side (needs "off the one-scale slice").

**SMALL (round 4, new):** Intro "depends only on n" (family miss of the Placement fix); l.642 "5e-33" drops the record's 2.8e-29 at t = 0.5; l.487 four-centre at unit exponents unstated; abstract novelty omits the Matuzas narrowing of the F_4 finding; l.372 "angular weight vanishes" (principal weight only); l.366 "so no l > 0 density sits at an internal vertex" non sequitur; mirror map order unstated; l.1395 "the threshold reading ... is what the ladder adds" unsearched; gamma paragraph's Y clauses at gamma = 3 add no evidence (delete); "Y's minimal operator at gamma = 1/2" drops "bounded"; gamma = 2 body lacks the bounded minimality clause; falsifiers "operator does not lose order" / "class depends on anything but the graph" test the pattern, not parts (i)-(iv); part (iii) geminal loop also on one slice; IBP prior art omits Lesiuk–Moszynski; tree identity is "the standard position-space banana form" (record PL1); "every valid search" for part (ii); kite singular points at gamma = 2 rational roots only.
**Strengthening candidates (logged):** Gaussian one-function irregularity rigorous (I_0 companion solves every annihilator); IBP master drop 9 -> 3 at gamma = 1 is a derived kite-level confirmation; "Sp4 or SL4" -> Sp4 (CY condition).

**Round 5 (restarted count): 0 OWNER-LARGE. Counts 3, 2, 2, 0, 0 -> L1 CLEAN.** Novelty search verified on record (2026-10-21_four_density_star: "Paper 59's targeted search found no source ..."; search repeated at scoring).

**L2:** nothing queued.

**L3 (code + citations), 3 rounds, ended clean.**
- Code round 1: test_paper63_dictionary_weights.py re-derived (l = 5, 6; full 3-D at l = 2, 3); 4/5 plants fired; the shifted-Hobson plant survived (radial test assumes Hobson). Added the full 3-D test (literal centre derivatives); round 2: sound, both new plants fired; coverage extended to two harmonics at l = 2, 3 and j <= 3 (49 checks, 24 s).
- Citations round 1: 0 WRONG; fixed: closure per Neumann term credited to Paper 59 (Roothaan/Ruedenberg/RRJ for the integrals); PKP's differential equation not theirs (Pachucki PRA 80, 032520) -> credit removed; "squared lines" removed from the novelty (inside PKP's integer indices); "as checked here" on s_3 = lim s_+; Molpro "weighted fit". Round 2: two residuals fixed (Neumann scheme = the exchange integrals; PKP "uses such an equation"). Round 3: both CORRECT.

**Prose follow-up:** round 1, 0 OWNER-LARGE in both halves -> done.

**SMALL (L3 + follow-up, new):** Broadhurst "without naming it" (he names s_3; say he does not identify it as a singular point) and "Eq. (9)" -> "Eqs. (8)-(9)"; "as checked here" rests on the model curve (mod primes); abstract IBP credit drops PKP; l.1467 "raises the weight from zero to two" (mixed weight; top weight two); l.725 "the same count shows ... irreducible" is the Fuchs argument; l.1369 n = 6-8 exponent tables unstated (name the guard); star_attain symbol argument order (X, Theta) and c reused; intro closure drops Paper 59's unequal-exponent caveat; l.743 "stay on the elliptic rung" -> "at or below"; Sp4 vs "symplectic for n even"; l.1073 V_3 irreducibility unargued.

## L5 claim-search DELTA (2026-11-25, fresh reviewers) = DEFECTS -> return to L1 once
Dimensions: owner read (2 halves), claim search x3 (dictionary + Hamiltonian; correlated triangle/gamma/Gaussian; conjecture/novelty/Avery/kite), code, citations. Code CLEAN (78 pass; plants fired). Citations CLEAN (no WRONG; metadata correct).
**OWNER-LARGE: 1.** Conclusion "[OBSERVATION] ... stay elliptic at the fibre for every molecule" vs Scope "open even for s-type trees" (two fresh reviewers flagged it; the PM had graded it SMALL in round 4). Both now match cor:slater_order: s-type Hamiltonian ERIs stay AT OR BELOW the elliptic rung at the fibre (any two scales rescale to (t;1)); the open item is off the one-scale slice. Owner l.743, Conclusion, Scope; field guide, period ladder, group3 synthesis; C25 p63-hamiltonian-elliptic-stype restated first; C16 p63-hamiltonian-stays-on-elliptic.
**SURFACE-LARGE: 5, each fixed and guarded.** walls register MG row ("because" equal masses; "at gamma = 3 it does not") -> read as, gamma = 3 annihilator only (C16 p63-mechanism-because-equal-mass); group3 synthesis + atlas credited the massless-rung limit to Broadhurst -> Paper 63's check (C16 p63-kite-limit-credited-to-broadhurst); Avery map "genus jump at short range" -> "reaches the genus-zero class only as an infinite series" (C16 p63-avery-genus-jump-short-range); claim matrix "locally integrable: every tree" -> owner's hypothesis (C16 p63-matrix-every-tree-integrable); INDEX + registry + group3 synthesis "centre derivatives with Pi != 0" -> "of degree at most two" (C16 p63-abstract-caps-degree widened).
**Also fixed (SMALL, opened units or outbound):** conjecture failure list no longer tests an unstated clause; massless-sunset citation placement; abstract "the dictionary (classical in its parts)"; Avery map triangle/Gaussian scope, dictionary hypothesis, "every s-type case", "Ch. 9" (App. B dropped); period ladder "operators ... for n = 2 to 5"; Paper 59 dictionary hypothesis (abstract, l.165) and "move an operator" at the fibre; Paper 57 J9 "class" -> operator order; walls falsifier; matrix mechanism row; C25 p59-correlated-triangle-k3 statement R3~ R1~.
**SMALL (L5, to the sweep):** BV analogy "as in the equal-mass sunrise of Bloch and Vanhove" (BV show no order drop; MSWZ 2012 does); Bönisch CY credit "as developed in"; Molpro manual cite; section title hypotheses; g_zeta is 4 pi x the Green's function; (e^{-bR}-e^{-aR})/R wording; prop:rung coefficient ring; "depends only on n" (and scales); "for exponential periods" is a reading; four-centre tier in the done file; Matuzas narrowing in the abstract; l.601 V3 tag; Brown 2015 credit for the tree reduction; S(epsilon) normalisation; INDEX hypothesis order; dictionary restatements without "as a distribution" naming the owner; the 9300 s extrapolation; "only it lowers the rung" (one ring, one slice); master-count 9 vs 18; test coverage (8 of 14 derivative pairs; "1s.2s" is Yukawa x 2s; matrix "two harmonics each").

### L1 return (after L5), round 1: 3 OWNER-LARGE (1 fix-introduced by the L5 fix, 2 pre-existing/family)
- (fix-introduced) the L5 fix's "at or below the elliptic rung" rested on cor:slater_order, which gives only order <= n; identifying the order-two factors needs prop:tree_rung's even-lambda equivalence and prop:odd_banana(iii), stated at the fingerprint weights only. Hamiltonian observation, Conclusion and the three syntheses now say "have composition factors of order at most two at the fibre"; the open item reverts to "open even for s-type trees" (the original was right); C25 p63-hamiltonian-elliptic-stype restated; C16 p63-hamiltonian-stays-on-elliptic retargeted.
- "The class climbs only in correlated integrals" was not confined to s-type, against "(for l > 0 this is not shown)"; now "Over s-type orbitals the class climbs only ..." (observation and Conclusion). C16 p63-climbs-only-unscoped.
- Abstract attainment clause at l.52 dropped "degree at most two" (family miss of the caps fix). C16 p63-abstract-caps-degree widened.
- SMALL fixed in opened units: Coulomb falsifier "fibre class"; Placement and Conclusion "the dictionary (classical in its parts)".
- Strengthening candidate (not applied; needs the odd-lambda identification at Slater weights, i.e. a proof): s-type ERIs at or below the elliptic rung at the fibre via cor:slater_order + tree_rung + odd_banana(iii).

### L1 return, round 2: 2 OWNER-LARGE (pre-existing). Return counts 3, 2.
- Failure item "a Coulomb-only integral whose fibre class depends on anything but the density graph" (and the pattern paragraph's "the density topology alone sets the rung" / its falsifier) ignored the density masses (equal scales collapse the fibre) and zero fibres; now "the density topology and the density masses set the rung at the fibre, as Paper 59 records on the instances tested", failure item "whose nonzero fibre has a class depending on anything but the density graph and the masses on its lines". Claim matrix and walls register (three loci + the dispatch rule) aligned. C16 p63-topology-alone-sets-rung.
- Abstract [SYMBOLIC PROOF] sentence on factor orders and attainment omitted "tree" (read literally the Coulomb ring met it, against the ring sentence); now "the fibre of a Coulomb tree of n densities" and "trees of center derivatives". C16 p63-abstract-fibre-not-tree.
**SMALL (round 2):** S(epsilon) normalisation (two integrals; 1/(12 pi) vs per-channel 1/(8 pi)); "depends only on n" (and scales; intro l.150, l.664); abstract novelty drops "as a distribution"; section title; Matuzas absent from summaries; unhedged body novelty (l.611 V3 reduction "this paper's", l.1328, l.1400); l.556 "every coefficient" (computed); l.1175 n = 5 checks also mod p; abstract "Trees ... sit at rung n" indicative (W8); Conclusion "a Calabi-Yau threefold at four" vs body "entry #58 of the CY tables"; intro "the banana carrying a CY (n-1)-fold" vs Bönisch's (l-1)-fold for an l-loop banana; "with massive lines it is elliptic" -> "three massive lines"; gamma = 2 body lacks the K3-need/minimality clause; Paper 12 vs Paper 19 LiH engine; "lifts ... to genus one" at a generic exponent; four-centre "all positive" unguarded.
**Strengthening candidate:** the order-two bound on s-type Hamiltonian ERIs at the fibre is a direct corollary of cor:slater_order (could carry [SYMBOLIC PROOF]; "climbs only" stays an observation).

### L1 return, round 3: 2 OWNER-LARGE (family misses). Return counts 3, 2, 2 (one step without a decrease).
- Pattern falsifier and the "every instance" sentences (abstract, pattern paragraph) lacked "nonzero fibre" (a pure-harmonic star's fibre vanishes while the s-type star of the same graph reaches rung 4) and covered the Gaussian geminal the body excludes. Now "every instance with Coulomb or Slater-geminal kernels ... the class of a nonzero fibre"; falsifier "whose nonzero fibre has a class depending on ..."; period ladder and walls falsifier aligned. C16 p63-topology-alone-sets-rung widened.
- Placement "every orbital integral" lacked "exponential-type" (Gaussian orbitals are outside the lemma); conjecture preamble lacked the kernel scope. Group3 synthesis and period ladder aligned. C16 p63-conclusion-kernel-scope widened.
- SMALL fixed in the opened pattern paragraph: Paper 59 attribution "for its two-density instances"; "In two-electron integrals a Slater geminal keeps the curve".
**SMALL (round 3, new):** Hamiltonian observation covers the electron-repulsion integrals, not one-electron ones; cor:slater_order and the rescaling do not say the P coefficients are held fixed along t; abstract "every factor" vs "every composition factor of the minimal operator"; "The solution of L_G regular at t=0 is algebraic" (exponents 0, 3, 3: say "with exponent 0"; verify).

### L1 return, round 4: 1 OWNER-LARGE (borderline, pre-existing). Return counts 3, 2, 2, 1.
- Conjecture defined the fibre as "the integral with all centers coincident", dropping "at fixed Feynman parameter" (owner l.282); read literally that is the one-center limit (rational for the chain, dilogarithms for the ring), against parts (i) and (iii). Now "coincident and at fixed Feynman parameters"; period ladder's definition aligned (applied late: the first script's match failed on a line break and was caught at the round-4 gate log). C16 p63-conjecture-fibre-no-feynman.
- SMALL fixed in the opened paragraphs: pattern paragraph's two-electron scope split from the three-electron triangle; curve at the fibre vs operator in the bond length at a generic exponent; Slater falsifier restricted (further confined in round 5).
**SMALL (round 4, new):** abstract "every instance" drops "tested"; "density graph" defined two ways; l.664 period depends on weights too; l.731 restriction needs non-degenerate moduli; "climbs only" means the rung; preamble "the pattern is conjectured" vs parts (i)-(iv).

### L1 return, round 5: 1 OWNER-LARGE (round-4 widening; pre-existing generalization). Return counts 3, 2, 2, 1, 1.
- Slater falsifier generalized the equal-mass order drop to every Slater-geminal integral; Paper 59's same-pair master keeps order four at the equal-mass values (its own guard). Now confined to the correlated triangle and its kite at gamma = 1; Paper 59 master guard removed from the list; walls falsifier aligned. C16 p63-slater-falsifier-general.
**SMALL (round 5, new):** "rational kernels" undefined at eq:tree; l.687 "real three-dimensional integral reduces" (fibre only); l.1371 singular points of F_n need a named guard; m reused in star_attain (i); "fibre" used in two senses (l.2106 "physical fibre with two offsets", Paper 59's fibre at D; "true fibre at zero separation" now redundant); one-centre values sit below the fibre (cap one / part (iv) understate: upgrade candidate); part (iv) and l.448 "integrated over separations" wording; "lose order" vs Paper 59's rho = 1 collapse.

### L1 return, round 6: 0 OWNER-LARGE (both halves). Return counts 3, 2, 2, 1, 1, 0.
- Pointer fix: Slater falsifier's guard list now test_paper63_density_ring.py (Y order 4 at gamma = 1) + mg_mechanism (kite); the Gaussian guards it no longer names removed.
**SMALL (round 6, new):** falsifier "kept its order" names no comparator (minimality only at gamma = 1/2); part (iii) "a geminal loop does not" outside "for a Coulomb ring"; l.1885 gamma = 1 nine-to-three masters unguarded; star_attain and tree_attain_hom state n >= 9 inside a 3 <= n <= 8 hypothesis; cor:slater_order needs multilinearity for the physical sum of terms; tree_rung_l proof "O(r^-2 log r)" should be log^k; c reused (three-electron); odd_banana constant -m!/2^(m-1) measured at m = 2-4 only.

### L1 return, round 7: 1 OWNER-LARGE (pre-existing; abstract scope). Return counts 3, 2, 2, 1, 1, 0, 1.
- Abstract "The real three-dimensional star and path of four densities reduce onto that operator with no K3 piece" followed a sentence on 1s densities; computed at the fingerprint weights on one-scale slices only. Now "At the fingerprint weights, on a slice with one free scale, ..."; group3 synthesis, atlas door 20, period ladder and Paper 57 J10 aligned. C16 p63-star-path-weight-unscoped.
**SMALL (round 7, new):** six-line double cover is singular (its resolution is K3); H reused in two normalisations (star_attain vs tree_reduction); l.635 "elementary plus K3 integrated once" flat (no-split by bounded mod-p search); l.1074 V3 irreducibility justified by ellipticity; l.1645 "factors ... not those of the chain" vs R3-tilde equivalent to R3; l.1650 order-one leg of gamma = 1 minimality unstated (guarded); l.1505 "neither side" undefined, rests on factor orders; l.1470 vs l.1545 two ladders unnamed (weight-one seed set vs period ladder); l.1799 unhedged novelty (check against existing entry).
- Gate slip: p63-star-path-weight-unscoped was first two-way tested case-sensitively; C16 compiles re.I, so it hit the corrected synthesis ("onto which the real ..."). Re-anchored on the exact old wordings; re-tested with re.I (4/4 fire, 0 live).

### L1 return, round 8: 0 OWNER-LARGE (both halves). Return counts 3, 2, 2, 1, 1, 0, 1, 0 -> CLEAN (two zeros, a 1 between).
**SMALL (round 8, new):** l.2016 "cannot run below 60 digits" (only 20/25/30/40/60 run; cause not diagnosed); l.1953 M13 minimality needs the Ore step from the order-15 right factor; Conclusion "four of the five" add "(at gamma = 3, minimality not searched)"; abstract l.68 imaginary-momentum clause hangs on gamma = 3 (NIT); status n = 4 factors understated (upgrade NIT); l.908 "none comes from an odd moment" (unbacked; odd-lambda order-one factors arise: say "no factor of order above one"); l.987 attainment for l>0 drops 3 <= n <= 8; intro l.157 and l.457 Gaussian clause drops "(irreducibility by bounded searches)".

### L5 #2 claim-search DELTA: 0 OWNER-LARGE; 3 SURFACE families (5 loci), fixed.
- "climbs only" unscoped in period ladder (l.481, l.45) -> "over s-type orbitals"; C16 p63-climbs-only-unscoped missed it (")}." from the \gvc span), pattern widened, re-tested re.I.
- Count-only rung rule (field guide x2, atlas l.19 and row 19) -> Coulomb kernels, nonzero fibre, density masses; atlas l.75 star/path -> fingerprint weights, one-scale slice. C16 p63-count-rule-no-masses (re.I two-way).
- Also: claim matrix l.179 Hamiltonian consequence -> order at most two; README Paper 63 row degree at most two; field guide "so" non-sequitur -> semicolon.
**SMALL (DELTA #2):** owner l.500 count-only form (hedged); Paper 59 l.810 pattern without nonzero fibre / kernel scope (names owner).

### FULL #6 (final pass), synthesis dimension: 2 SURFACE-LARGE + 1 borderline, fixed.
- INDEX row 63 dictionary: kernel scope and "momentum integrand" added (C25 registry statement first: deleted "(the trees and the triangle computed)").
- Walls l.372: the gamma = 1 degeneration confined to the three-electron correlated triangle; same-pair master "at a generic exponent".
- Period ladder tree clause: Coulomb kernels + density masses. Group3 synthesis "so" -> via the corollary at Slater weights. All under C16 p63-count-rule-no-masses (re.I two-way, 0 live).
**SMALL (FULL synthesis):** "depends only on how many densities" (group3 synth l.1519, period ladder l.317); tree reduction without "s-type" (group3 synth l.1525, atlas l.68); README l.7 headline unscoped to trees/1s; period ladder Gaussian clause without its cap (l.462); period ladder abstract climb sentence lacks [OBSERVATION]/"at the fibre".

### FULL #6, claims (both halves) and citations: 0 OWNER-LARGE, 0 citation LARGE.
- Criteria record corrected: done-file headline 7 "seven algebraic pieces" -> five for the order-13 operator (seven is the order-15 count); flagged to PI.
**SMALL (FULL claims):** intro l.157 "four of the five" drops "(minimality by bounded searches)"; l.649 "accounts for the null" -> "is consistent with"; l.665 "depends only on how many densities" (body locus); l.1350 "symplectic for n even" vs l.730 "Sp4 or SL4"; section title "A ring of three densities" drops the computed slice (1,1,t); broadhurst2009walks preprint has no identifier.
**SMALL (FULL citations):** Hobson's theorem has no bibitem (add Hobson 1892 or cite weniger2005 at l.211); Molpro manual has no bibitem; AESZ #58/#39 credited to Almkvist-Zudilin alone at l.1343/l.2271 (cite aesz2005); PKP 2009: the ODE is in one exponent, solved by quadrature and recursions, previously derived in their Ref. 16; Brown 2009 minor-monotonicity paraphrase direction and its scope (any graph, not only primitive phi^4); l.1328 "what is new here" unhedged; weniger2005 journal, nickel1978 title, vanhove2014 and brown2015coaction published versions.

### FULL #6 verdict: FAIL on one owner code LARGE -> OFF-RAMP (second L5 failure), no verdict; PI decision.
- Panel: claims front 0, claims back 0, citations 0 LARGE, synthesis 2+1 SURFACE (fixed), code 1 LARGE.
- Code LARGE: the Slater falsifier ("if the correlated triangle's or its kite's operator kept its order at gamma = 1") is a cross-gamma comparison whose guards cannot fail on its named wrong answer: mg_mechanism reads the kite order as the stored polynomial degree (data vs itself) and never applies the operator; kite order 6 at gamma != 1 and Y's higher order at gamma != 1 are unguarded (record MG: kite order six at gamma = 3/2 and 3, no order five; Y order nine at gamma = 1/2, no order 6-8). Y order 4 at gamma = 1 is exactly guarded but slow-only. The claim holds (reviewer: stored kite_Q annihilates the kite at gamma = 1 to 5e-32 / 4e-31).
- Tests: 544 passed, 71 skipped (slow), 0 failed (261 s); slow tier 38 passed.
**SMALL (FULL code):** prose precision tighter than guards (Y 2.3e-26 at four t vs 1e-10 at three; massive loop five triples 3e-14 vs two at 1e-8); nine larger trees: 3 live by default; slater_order text-presence test tautological; mpmath dps leaks (dictionary_weights:29, density_ring massive loop); odd-polynomial check at one rational point; gamma = 1 kite apparent points 20, -12 and its Legendre map unasserted.

### PI decision (2026-11-25): build the tests. Done.
- New guard tests/test_paper63_kite_order_drop.py (7 fast): stored kite operators annihilate the independently evaluated kite at all five gamma (theta-derivatives exact via Taylor jets on the nodes; < 1e-9; 1/200 perturbation > 1e-6); the gamma = 1 order-two operator annihilates the kite, so order <= 2 there. Fire-tested 5/5. A float64 bounded order-two search at gamma != 1 was tried and dropped (near-null vector 5e-17 at gamma = 1/2: the record-AO fake-fit failure); minimality at gamma != 1 stays on record MG3 (exact, mod p), and the paper now says so ("no operator of order five, by a search modulo a prime at gamma = 1/2 and 3") and lists the kite's minimality as record-only.
- test_correlated_triangle_sits_on_the_k3_rung moved to the default tier (1.5 s). Falsifier guard list: density_ring + kite_order_drop.
