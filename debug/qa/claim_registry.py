"""The GeoVac claim registry -- load-bearing CLAIMS as linked objects.

WHY THIS EXISTS (2026-09-30, PI-directed after /qa trunk FULL #11)
------------------------------------------------------------------
The numeric registry (``numeric_registry.py`` + C21) made number drift nearly
extinct by turning numbers into linked objects with one owner.  Claims never
got the same treatment, and the measured cost is large: across DELTAs #13-#23
and FULLs #9-#11 the dominant LARGE class was a single shape --

    a claim is corrected (re-tiered, scoped, withdrawn) in its OWNER, and a
    restatement elsewhere keeps the old strength or drops the new qualifier.

C16 (``check_retracted_terms.py``) is a BLOCKLIST: it names known-bad
phrasings and refuses to let them re-surface.  It cannot see the MIRROR
direction -- a restatement that is merely missing the owner's scope
qualifier ("Paper 38 ... (unconditional)" with no "commutative factor";
"case-exhaustion ... INTERNAL THEOREM" when the owner says CONDITIONAL).
That is what this registry adds: each claim declares its owner, its
current tier, the QUALIFIER every restatement must carry, and the
OVERCLAIM wording no restatement may use.

WHAT THE GATE (C25, ``check_claim_registry.py``) DOES
-----------------------------------------------------
  1. Owner check -- the owner still carries the anchor and its tier tag
     (a registry that drifted from its owner is itself a defect).
  2. Front-door surfaces (``FRONT_DOOR``: the INDEX and the claims register,
     which newcomers are told to read first) -- every line that mentions a
     claim must carry its qualifier and must not carry its overclaim.  FAIL.
  3. Annotated loci -- ``\\gvc{<id>}{<text>}`` in LaTeX (renders <text>, like
     ``\\gvq``) and ``<!-- gvc:<id> -->`` in Markdown are explicit citations
     of a claim; the annotated text is held to the same rule.  FAIL.
  4. ``--mentions <id>`` -- every locus, corpus-wide (papers, syntheses,
     front-door docs, tests, geovac docstrings), that mentions the claim,
     with whether its qualifier is nearby.  This is the READING LIST a
     claim-search DELTA reviewer works from (qa.md, DELTA shape).
  5. ``--changed-since YYYY-MM-DD`` -- the claims whose status moved; the
     DELTA's claim-impact set is nominated from here.

MAINTENANCE RULE
----------------
When a claim's tier, scope or status changes: edit its entry HERE FIRST
(``tier``, ``qualifier``, ``overclaim``, ``changed``), run C25, fix every
front-door / annotated locus it names, then hand ``--mentions <id>`` to the
DELTA.  Never register a claim whose owner text you have not read; the
``owner_anchor`` + ``owner_tier`` pair is checked every run so the registry
cannot silently disagree with the paper it points at.

``load_bearing=True`` (2026-11-02, surface grading) marks a claim whose
QUALIFIER carries its tier, status or a hard prohibition: dropping it on a
front-door surface is still a SURFACE-LARGE.  Everywhere else, and for every
other claim, a missing qualifier (UNSCOPED) grades SMALL or NIT; only STRONGER
and STALE restatements are LARGE (docs/qa/criteria.md, "Surface grading").

Patterns are Python regexes, matched case-insensitively against a LINE
(Markdown front-door rows are single lines) or against the annotated span.
"""
from __future__ import annotations

FRONT_DOOR = [
    "papers/INDEX.md",
    "docs/claims_register.md",
    # added 2026-10-02 (/qa trunk DELTA #25): README:201 carried a section-13.5 K-tier
    # violation and forced_free_seam.md (cited by Paper 57 as "the full table") carried
    # retired rows, and neither was on the front door, so C25 never read them.
    "README.md",
    "docs/forced_free_seam.md",
    # added 2026-11-02 (Pass B, front-door slice; MINOR bump v6.1.0): the atlas restates every
    # door's verdict and is a derived document under the target split; the positioning page and
    # the one-pager are the other reader-facing summaries.  On the first dry run the positioning
    # page still carried the retired "18 symbolic proofs".
    "docs/atlas.md",
    "docs/geovac_positioning.md",
    # 2026-11-20 (MINOR bump v6.8.0, PI-approved): the one-pager is retired to docs/archive/ (it duplicated
    # the positioning page); the plain-language story, linked first from README, takes its place.
    "docs/geovac_story.md",
]

P32 = "papers/group1_operator_algebras/paper_32_spectral_triple.tex"
P38 = "papers/group1_operator_algebras/paper_38_su2_propinquity_convergence.tex"
P7 = "papers/group3_foundations/Paper_7_Dimensionless_Vacuum.tex"
P0 = "papers/group3_foundations/Paper_0_Geometric_Packing.tex"
P2 = "papers/group5_qed_gauge/paper_2_alpha.tex"
P55 = "papers/group3_foundations/paper_55_periods_of_geovac.tex"
P60 = "papers/group2_quantum_chemistry/paper_60_sturmian_secular_quantum.tex"
P58 = "papers/group2_quantum_chemistry/paper_58_abelian_residue.tex"

CLAIMS = {
    "pi-source-case-exhaustion": dict(
        statement="Every pi in a chain of the first fifteen Paper 34 projections engages M1/M2/M3: "
                  "(i)<=>(ii) empirical (Paper 35) + (ii)=>(iii) case by case; the converse "
                  "(iii)=>(i) is withdrawn as NOT ESTABLISHED.",
        owner=P32, owner_anchor=r"label\{thm:pi_source_case_exhaustion\}",
        owner_tier=r"\[CONDITIONAL\]", tier="CONDITIONAL",
        mention=r"case[- ]exhaustion|pi-source|π-source",
        qualifier=r"\bconditional\b|first fifteen|first 15|III\.1",
        overclaim=r"INTERNAL THEOREM|following are equivalent|classification is complete|"
                  r"stated and proven|does not force|every appearance of .{0,10}pi.{0,10} in any|"
                  r"complete (period-theoretic |period-ring )?stratification|classif(ies|y) the transcendentals|"
                  r"which transcendentals can appear|identifies as the \$?M_?\{?1",
        load_bearing=True, changed="2026-09-30"),
    "wh1-p38-gh-convergence": dict(
        statement="Truncations of the TRUE Camporesi-Higuchi window converge to the round-S^3 triple "
                  "in state-space GH (translation seminorm): COMMUTATIVE FACTOR, plus the algebra C(S^3) (x) M_k "
                  "at the same rate when SU(2)_R also rotates the matrices (Prop. matrix_extension, "
                  "2026-11-12); a band-limited gauge field's truncated spectrum converges (Prop. gauge_window), "
                  "but its metric convergence and Dirac-seminorm convergence are OPEN.",
        owner=P38, owner_anchor=r"label\{thm:main_unconditional\}",
        owner_tier=r"\[INTERNAL THEOREM", tier="INTERNAL THEOREM", owner_window=3,
        mention=r"Paper[~ ]?38\b.{0,60}convergence|discrete.?→.?continuum convergence|"
                r"state-space G(romov|H).{0,40}convergence",
        qualifier=r"(?<!almost-)(?<!almost )(?<!non-)(?<!non )\bcommutative\b",
        overclaim=r"almost[- ]commutative[^.;]{0,40}\b(is|are|been)\s+(also\s+)?(proved|proven)|"
                  r"almost[- ]commutative[^.;]{0,60}\b(proved|proven)\s+(likewise|too|as well)|"
                  r"\b(proves|proved)\s+(the\s+)?(convergence\s+(of|for)\s+the\s+)?(almost[- ]commutative|non-?commutative gauge)|"
                  r"graph.{0,30}converges? to|\\le\s*C_\{?3\}?\s*(\\cdot\s*)?\\gamma",
        load_bearing=True, changed="2026-11-12"),
    "p38-rate-constant": dict(
        statement="4/pi is the asymptotic constant of the FEJER amplitude's moment, gamma_n = (4/pi) "
                  "log n/n [INTERNAL THEOREM + MEASURED] (dual-Coxeter; 2/pi unit S^3; 2 sqrt2/pi Kac). It is "
                  "NOT the convergence rate: the lifted-state bound holds for any real central amplitude, "
                  "a sine (Korovkin) taper gives d_GH <= pi^2/(n+1) [INTERNAL THEOREM] (2026-11-12); the bound's "
                  "best constant 2 lambda_2 (Cauchy-process interval eigenvalue) is MEASURED; a lower bound "
                  "d_GH >= c/n is OPEN (re-priced 2026-10-03, FULL #12; rate proved 2026-11-12).",
        owner=P38, owner_anchor=r"4/\\pi",
        owner_tier=r"INTERNAL THEOREM \+ MEASURED", tier="INTERNAL THEOREM + MEASURED",
        mention=r"4/π.{0,40}log|\(4/\\pi\)|4/π\)·log|rate .{0,15}4/π|c = 4/π|4/\\pi\$?\s*(rate|asymptotic constant)",
        qualifier=r"Fej",
        overclaim=r"4/(π|\\pi)\$? (is )?canonical|rigorous\s+(?:at\s+)?rank|rigorous\s+rank-1|rigorous\s+\$?4/|"
                  r"(convergence|GH) rate\s+(is|of|=|reads)\s+[^.;]{0,15}4/(π|\\pi)|"
                  r"converges? at (the )?rate[^.;]{0,10}4/(π|\\pi)|"
                  r"rate at which[^.;]{0,60}converge[^.;]{0,40}carries|"
                  r"4/(π|\\pi)\$?[^.;]{0,25}\b(sharp|optimal|forced)\b",
        load_bearing=True, changed="2026-11-12"),
    "graph-s3-wall": dict(
        statement="The lattice edge Laplacian D-A does NOT converge to Delta_{S^3} (n_max disconnected "
                  "l-blocks; WALL); what is exact is the (n,l,m) label set + diagonal SO(4) Casimir.",
        owner=P7, owner_anchor=r"\[WALL\]",
        owner_tier=r"\[WALL\]", tier="WALL",
        mention=r"graph Laplacian|edge Laplacian|D\s*[−-]\s*A\b",
        qualifier=r"not|WALL|disconnected|refuted|wall|band edge|block",
        overclaim=r"converges to (the )?(S|Δ|\\Delta)|reproduces the (hydrogen|Rydberg)",
        load_bearing=True, changed="2026-09-25"),
    "k-combination-rule": dict(
        statement="K = pi(B + F - Delta) ~ alpha^-1 is an OBSERVATION (numerical coincidence); never "
                  "conjecture, derivation, prediction or theorem (CLAUDE.md 13.5).",
        owner=P2, owner_anchor=r"label\{obs:cross_sector\}",
        owner_tier=r"numerical observation", tier="OBSERVATION", owner_window=12,
        mention=r"π\(B ?\+ ?F|\\pi\(B ?\+ ?F|combination rule",
        qualifier=r"Observation|OBSERVATION|coincidence",
        overclaim=r"\b(conjecture|prediction)\b|(?-i:\b(?:rule|K)\b)[^.;]{0,40}\b(is|as)\s+(a\s+)?theorem(?![-\w])|is derived|derives K|"
                  r"is now a theorem|(?-i:\b(?:rule|K)\b)[^.;]{0,60}\b(is\s+)?proved\s+from",
        load_bearing=True, changed="2026-06-14"),
    "sm-gauge-group-upgrade-b": dict(
        statement="U(1) x SU(2) x SU(3) (and the inner algebra C+H+M3(C)) is FORCED ONLY RELATIVE TO "
                  "the adopted Upgrade B axiom, via an organizing reading -- not a derivation.",
        owner=P32, owner_anchor=r"admitted but not forced",
        owner_tier=r"adopted axiom", tier="ORGANIZING READING + ADOPTED AXIOM",
        mention=r"U\(1\)\s*(?:[×x]|\\times)\s*\\?(?:mathrm\{)?SU\(2\)|inner algebra|"
                r"\\mathbb\{C\}\s*\\oplus\s*\\mathbb\{H\}|Upgrade~?B",
        qualifier=r"Upgrade|organizing reading|adopted|not a derivation|admitted",
        overclaim=r"mostly forced|derived from the packing|construction does reach|autonomously generat|"
                  r"relative theorem of necessity|disjointness forbids",
        load_bearing=True, changed="2026-09-30"),
    "central-smoothing-cb-norm": dict(
        statement="The central smoothing maps are UCP, so their cb-norm is 1; 2/(n_max+1) (and "
                  "4/((n_a+1)(n_b+1))) are Plancherel MASS maxima, not cb-norms.",
        owner=P38, owner_anchor=r"UCP map has cb-norm",
        owner_tier=r"exactly \$1\$", tier="INTERNAL THEOREM", owner_window=2,
        mention=r"cb-norm",
        qualifier=r"cb-norm[^.;]{0,30}(=|is|of)\s*\$?1\b(?!\))|UCP|unital completely positive|mass max|legacy",
        overclaim=r"cb-norm\s*(=|is)?\s*2\s*/|cb-norm .{0,25}(decay|O\(1/n)|cb-norm[^.;]{0,40}2\s*/\s*\(n",
        changed="2026-09-30"),
    "m2-ring-integer-s": dict(
        statement="M2's pure-Tate ring (+)_k pi^{2k} Q holds for Seeley-DeWitt coefficients and "
                  "spectral-zeta values at INTEGER s; half-integer s >= 5/2 carries odd zeta.",
        owner=P55, owner_anchor=r"label\{thm:m2_mixed_tate\}",
        owner_tier=r"(?<!half-)(?<!half )\binteger\b", tier="THEOREM (integer s)",
        mention=r"pure-Tate even-weight|⊕.?π\^\{?2k|\\bigoplus_k \\pi\^\{2k\}",
        qualifier=r"(?<!half-)(?<!half )\binteger\b|Seeley|SD coeff",
        overclaim=r"at (any|every) s\b|half-integer s.{0,20}pure-Tate|pure-Tate[^.;]{0,40}(at|for) (every|all|any) half-integer|non-integer s",
        load_bearing=True, changed="2026-09-30"),
    "paper7-symbolic-checks": dict(
        statement="Paper 7's sympy suite is 18 CHECKS of Fock's continuum chain (ten limiting-case, "
                  "definitional or non-discriminating), not 18 independent proofs.",
        owner=P7, owner_anchor=r"18 symbolic checks",
        owner_tier=r"ten of", tier="SYMBOLIC (checks)",
        mention=r"\b18\b.{0,20}symbolic|symbolic.{0,20}\b18\b",
        qualifier=r"check|limiting|definitional",
        overclaim=r"18 (independent )?(symbolic )?proofs|18/18 symbolic proofs|independent proofs",
        load_bearing=True, changed="2026-09-30"),
    "p7-continuum-release-credit": dict(
        statement="The hydrogen continuum as a released label: the continuation n -> i eta onto the hyperboloid "
                  "(eigenvalues, eigenfunctions, every l), the normalization factor 1/(1-e^{-2 pi eta}) and the "
                  "E = 0 contraction to E(3) on a paraboloid are Bander-Itzykson II [PRIOR ART] (factor and threshold "
                  "limit also quantum defect theory); Paper 7 adds the check that every density tested is the "
                  "continued bound one times that factor, and the released-label reading (2026-12-02, /qa paper_7 L0a).",
        owner=P7, owner_anchor=r"label\{sec:continuum\}",
        owner_tier=r"\[PRIOR ART", tier="PRIOR ART + SYMBOLIC PROOF + MEASURED (check)",
        mention=r"hydrogen continuum|n \\to i\\eta|n -> i ?eta|n \\to iZ/k|1/\(1-e\^\{?-2\\pi|1/\(1 - e\^\(-2|"
                r"Paper~7's continuum factor|J13's factor|ratio of the two normalizations|third shape",
        qualifier=r"Bander|Itzykson|PRIOR ART|prior art|tested|Seaton",
        overclaim=r"(?:new|novel|first)[^.;]{0,40}(?:continuation|hyperboloid)|flat space at",
        load_bearing=False, changed="2026-12-02"),
    "p7-parseval-f0": dict(
        statement="The single-integral F^0 density-overlap formula is the standard Fourier-Parseval form "
                  "of the Coulomb integral written in the stereographic variable t = q/(2Z) [PRIOR ART]; "
                  "the single-integral structure is Parseval's, not a consequence of S^3 geometry.",
        owner=P7, owner_anchor=r"Fourier--Parseval",
        owner_tier=r"\[PRIOR ART", tier="PRIOR ART",
        mention=r"density[- ]overlap|single integral over one|F\^0.{0,40}S\^3|Slater integrals on \$S\^3",
        qualifier=r"Parseval|PRIOR ART|prior art|stereographic variable",
        overclaim=r"key structural finding|Fock projection converts|consequence of the \$?S\^3",
        load_bearing=True, changed="2026-09-30"),
    "he-bracket": dict(
        statement="He: the properly variational 2D figure is 0.022% raw (l_max=7); adding the Schwartz "
                  "partial-wave tail at l_max=4 gives 0.020%, still ABOVE exact (the former 0.004% "
                  "'marginally below exact' came from a cusp coefficient ~4.6x too large); the fixed-k CI "
                  "is 1.88% above exact.",
        owner="papers/group2_quantum_chemistry/paper_13_hyperspherical.tex",
        owner_anchor=r"0\.020\\%", owner_tier=r"above", tier="MEASURED", owner_all=True, owner_window=1,
        mention=r"0\.004\s*\\?%|0\.020\s*\\?%",
        qualifier=r"above (the )?exact|still above",
        overclaim=r"0\.004|marginally below|below (the )?exact|bracket",
        load_bearing=True, changed="2026-11-04"),
    "p1-degree-not-monotone-l": dict(
        statement="On the binary label lattice node degree depends on m and on which shell neighbours "
                  "exist, not monotonically on l (2p m=0 -> 3 > 2s = 2 = 2p m=+-1) [MEASURED].",
        owner="papers/group3_foundations/paper_1_spectrum.tex",
        owner_anchor=r"emph\{not\} monotone in \$l\$", owner_tier=r"\[MEASURED\]", tier="MEASURED",
        mention=r"(higher|high)[- ](angular momentum|\$?l\$?)[^.;]{0,40}(degree|connect)|more connections",
        qualifier=r"not monotone|m = 0|m=0|not\} monotone",
        overclaim=r"more connections|occupy higher-degree",
        changed="2026-09-30"),
    "p38-uniform-bound": dict(
        statement="gamma_n <= 6 log n / n is a finite-range monotonicity check [MEASURED], not proved for "
                  "all n_max.",
        owner=P38, owner_anchor=r"6\s*(\\,)?\s*\\log", owner_tier=r"\[MEASURED\]", tier="MEASURED",
        mention=r"6\s*(\\,)?\s*\\log\s*\\?n|6 log n",
        qualifier=r"MEASURED|finite[- ]range|not proved",
        overclaim=r"PANEL-VERIFIED|holds for all|valid for every|proved for (every|all) n",
        load_bearing=True, changed="2026-09-30"),
    "k-match-precision": dict(
        statement="K = pi(B + F - Delta) itself matches 1/alpha to 4.77e-7 (raw, CODATA 2018); the "
                  "8.8e-8 figure is the root of Paper 2's cubic 1/alpha = K - alpha^2, not K.",
        owner=P2, owner_anchor=r"label\{obs:cross_sector\}", owner_tier=r"cubic's root", tier="OBSERVATION",
        mention=r"8\.8\s*(×|\\times)\s*10|8\.8e-8",
        qualifier=r"cubic|root|\\alpha\^2|α²|K\s*[−-]\s*\\?alpha",
        overclaim=r"\bK\s*(=\s*(π|\\pi)\s*\(B[^)]*\)\s*)?(match(es)?|agrees? with)\s*(1/α|1/\\alpha|\$1/\\alpha\$)?\s*to\s*\$?8\.8|cubic is irrelevant",
        load_bearing=True, changed="2026-09-30"),
    "p40-general-g-conditional": dict(
        statement="Paper 40 generalises Paper 38 to compact connected semisimple Lie groups "
                  "unconditionally at rank 1 and, for general G, conditionally on the per-group "
                  "spin-window decomposition; scalar compact-group convergence is Gaudillot-Estrada--"
                  "van Suijlekom's. The leading Fejer-moment constant is Paper 38's at rank 1 "
                  "((2/pi) log Lambda/Lambda in Paper 40's Casimir variable = (4/pi) log n/n in Paper 38's); "
                  "whether it is the same for every simple G is OPEN: the rank-2 extractions used a "
                  "normalisation that does not reproduce the SU(2) anchor (re-tiered 2026-11-03, PI-approved). "
                  "For several simple factors the constant is open (semisimple corollary withdrawn 2026-10-02).",
        owner="papers/group1_operator_algebras/paper_40_unified_propinquity_convergence.tex",
        owner_anchor=r"(?<!un)conditionally on the per-group", owner_tier=r"for general \$G\$", tier="CONDITIONAL",
        mention=r"Paper~?\s?40\b[^.;]{0,120}(generali[sz]|compact|semisimple|universal)|all\s+(simple\s+)?compact\s+(connected\s+)?(semisimple\s+)?Lie\s+groups",
        qualifier=r"condition|rank[~ ]?1|rank 1|spin-window|named gap",
        overclaim=r"resolved by\s+Paper[~\s]?40|closed it on the universal|settled by the present author|"
                  r"machinery to all simple compact|closes it positively|was closed in\s+Paper[~\s]?40|"
                  r"universal\s+(?:across|over)\s+(?:the\s+)?compact\s+(?:connected\s+)?(?:\*\*)?semisimple|"
                  r"rigorous\s+(?:at\s+)?rank|"
                  r"4/\\pi\$?[^.;]{0,40}universal|universal[^.;]{0,30}\$?4/\\pi|"
                  r"numerically\s+supported[^.;]{0,30}rank\s*\$?\\ge\s*2|"
                  r"reports\s+it\s+universal|universal\s+(?:across|over)\s+compact\s+simple|"
                  r"reported\s+rank-invariant",
        load_bearing=True, changed="2026-11-03"),
    "p1-ladder-exact": dict(
        statement="Paper 1's ladder operators reproduce n on INTERIOR shells and l(l+1) on every shell "
                  "exactly [SYMBOLIC PROOF] (a two-line commutator identity, w_{n-1}^2 - w_n^2 = -n/2); not "
                  "on the truncated top shell; not [PANEL-VERIFIED]. Upgraded from [MEASURED] 2026-10-02.",
        owner="papers/group3_foundations/paper_1_spectrum.tex",
        owner_anchor=r"They do, exactly, on interior shells", owner_tier=r"\[SYMBOLIC PROOF\]",
        tier="SYMBOLIC PROOF", owner_window=1,
        mention=r"(reproduce|return)[^.;]{0,40}quantum numbers|ladder operators[^.;]{0,60}(exact|reproduce)",
        qualifier=r"interior|SYMBOLIC|commutator|n\s*<\s*n_",
        overclaim=r"PANEL-VERIFIED|on every shell[^.;]{0,20}\bn\b|including the top shell[^.;]{0,30}\bn\b",
        changed="2026-10-02"),
    "three-homes-negative": dict(
        statement="That no single spectral construction on S^3 generates B, F and Delta is an empirical "
                  "record (twelve mechanisms eliminated, none exhibited) -- an OBSERVATION, not part of "
                  "Paper 2's Three-homes theorem and not an exhaustion.",
        owner=P2, owner_anchor=r"No single spectral construction on", owner_tier=r"\[OBSERVATION\]",
        tier="OBSERVATION", owner_window=1,
        mention=r"(generat\w*|share)[^.;]{0,40}all three|single[- ](spectral )?(construction|mechanism|generator)",
        qualifier=r"OBSERVATION|empirical|eliminated|exhibited|record",
        overclaim=r"no spectral construction on \$?S\^3\$? (simultaneously )?generates|complete enumeration|"
                  r"three-homes'?\s+theorem\s+(establishes|proves)[^.;]{0,80}no\s+(single|spectral)",
        load_bearing=True, changed="2026-10-02"),
    "m1-gh-rate-reading": dict(
        statement="The Fejer-moment constant (2/pi unit S^3; 4/pi dual-Coxeter) shares its value with the M1 "
                  "(k = 0) volume slot of the master Mellin engine -- a READING, not a derivation (Paper 38). "
                  "It is a kernel constant, not the GH convergence rate (a tapered amplitude gives O(1/n), "
                  "2026-10-03); M1 does not produce, govern or own the GH rate.",
        owner=P38, owner_anchor=r"volume slot of the master Mellin engine", owner_tier=r"\[OBSERVATION\]",
        tier="OBSERVATION", owner_window=5,
        mention=r"(M_?1|M\$_\{1\}\$|k\s*=\s*0)[^.;]{0,80}(\bGH\b|Gromov|rate constant|propinquity rate)|"
                r"(\bGH\b|Gromov|rate constant)[^.;]{0,80}(\bM_?1\b|M\$_\{1\}|k\s*=\s*0\s*(volume|sub))",
        qualifier=r"reading|OBSERVATION|shares (its|the) value|membership|not a derivation",
        overclaim=r"mechanism produces the|natural domain of (state-space )?G|M1 owns|pure M1 expression|"
                  r"in \$?M_?1\$? alone|identifies (the state-space GH rate )?with the|"
                  r"exactly what the M1 mechanism predicts|closes it positively|"
                  r"rate at which[^.;]{0,60}converge[^.;]{0,40}carries|"
                  r"(GH|convergence) rate[^.;]{0,30}(sits|lies|is read) in",
        load_bearing=True, changed="2026-10-03"),
    "p55-census-scope": dict(
        statement="Paper 55 is a CENSUS of S^3 spectral-zeta and heat-trace data: its ring memberships are "
                  "theorems, its slot indexing a reading; chemistry seeds, spectral determinants and Paper 61's "
                  "elliptic period lie outside it. Not a classification of all GeoVac transcendentals.",
        owner=P55, owner_anchor=r"Over the census, the answer is affirmative", owner_tier=r"census",
        tier="INTERNAL THEOREM (ring memberships) + OBSERVATION (scope)", owner_window=2,
        mention=r"(all|every)[^.;]{0,30}transcendental[^.;]{0,80}(mixed-Tate|period)|"
                r"Periods of GeoVac|period-theoretic class",
        qualifier=r"census|over the cases treated|spectral(-zeta)? data|reading|identified",
        overclaim=r"We show that the answer is affirmative|across the entire GeoVac corpus|full classification|"
                  r"engine classification|classification of the transcendentals|"
                  r"all of GeoVac'?s\s+transcendentals sit",
        load_bearing=True, changed="2026-10-02"),
    "lipschitz-c3-compression": dict(
        statement="The Lipschitz comparison constant is C_3 = 1 at every cutoff, by compression: single factor "
                  "(Paper 38), every rank (Paper 40), and jointly on the Clifford-doubled S^3 x S^3 module "
                  "(Paper 39, C_3^(2) = 1; k-fold sketch C_3^(k) = 1). It is a constant of the abandoned "
                  "(B,P) route, not a rate constant of the lifted-state theorems; the per-summand "
                  "Dirac-triangle / PRV analysis is not a check of it; per-irrep C_3 values are withdrawn.",
        owner="papers/group1_operator_algebras/paper_39_tensor_propinquity_convergence.tex",
        owner_anchor=r"The sharp statement is by compression on the", owner_tier=r"\[INTERNAL THEOREM\]",
        tier="INTERNAL THEOREM", owner_window=1,
        mention=r"C_\{?3\}?\^\{\(2\)\}|C_\{?3\}?\^\{\(k\)\}|C_3\(G\)|Lipschitz comparison constant",
        qualifier=r"compression|=\s*1|abandoned|withdrawn|not a rate constant|record",
        overclaim=r"C_3\^\{\(2\)\}\s*\\le\s*\\sqrt\s*\{?2\}?\s*(\$|\(Lemma|\\eqref\{eq:C3_2_full\}\) belongs)|"
                  r"asymptotic-tight \$?C_3|C_3\s*\\to\s*1\^-|\\nearrow\s*\\sqrt|independent per-summand check|"
                  r"genuine \$?\\sqrt\{?k",
        changed="2026-10-02"),
    "p39-state-space-not-propinquity": dict(
        statement="Paper 39 proves van Suijlekom state-space GH convergence of the truncated S^3 x S^3 "
                  "Camporesi-Higuchi tensor triple by the lifted-state route, d_GH <= gamma^(ab) <= "
                  "gamma_a + gamma_b with constant 1; Latremoliere propinquity is not claimed and the "
                  "propinquity question stays open.",
        owner="papers/group1_operator_algebras/paper_39_tensor_propinquity_convergence.tex",
        owner_anchor=r"the object established is van~Suijlekom", owner_tier=r"state-space",
        tier="INTERNAL THEOREM", owner_window=1,
        mention=r"Paper~?\s?39[^.;]{0,120}(converg|tensor|closes|closed|propinquity)|"
                r"tensor-product (state-space|propinquity)",
        qualifier=r"state-space|Gromov|\bGH\b|not claimed|abandoned|stays open|lifted-state",
        overclaim=r"closes that gap|propinquity of Paper~?39|Open prior to this work|"
                  r"Tensor-product propinquity convergence for|Paper 39 closes the same-manifold",
        load_bearing=True, changed="2026-10-02"),
    "p45-rates-spatial": dict(
        statement="Paper 45 proves a degeneracy theorem (the K^+-compressed Lorentzian seminorm vanishes), "
                  "not a propinquity convergence; its surviving spatial statement is d_GH <= gamma_SU "
                  "(constant 1); the product carrier converges at the additive rate gamma_SU + gamma_U; "
                  "the circle Fejer rate is O(T log N_t / N_t); its panel column is the spatial rate.",
        owner="papers/group1_operator_algebras/paper_45_lorentzian_propinquity.tex",
        owner_anchor=r"Our main theorem", owner_tier=r"fails structurally",
        tier="INTERNAL THEOREM (degeneracy) + spatial statement", owner_window=1,
        mention=r"Paper~?\s?45[^.;]{0,120}(rate|converg|propinquity|panel|proof)",
        qualifier=r"degenera|spatial|additive|state-space|descoped|withdrawn|retracted|not a",
        overclaim=r"Paper~?\s?45 propinquity proof|O\(T/\\Nt\)|SU\(2\) factor dominates the joint rate|"
                  r"standard Latr\S*\s+propinquity",
        load_bearing=True, changed="2026-10-02"),
    "p59-integrated-class": dict(
        statement="As a function of the bond angle the integrated (XY|XZ) leaves the two-centre class: six of 31 "
                  "constant components stop at an order-6 piece with no first-order right factor, two geometries, two "
                  "primes [MEASURED], UNDER THE ASSUMPTION that the 31 constants are linearly independent over Qbar; "
                  "minimal operators not certified; the class of the value at one geometry is not decided. "
                  "Registered 2026-11-22 (rule 22, after /qa paper_59 FULL #5).",
        owner="papers/group2_quantum_chemistry/paper_59_elliptic_bessel_moment.tex",
        owner_anchor=r"Under the assumption that the 31 constants are", owner_tier=r"\[MEASURED\]",
        tier="MEASURED, conditional on the linear independence of the constants", owner_window=8,
        mention=r"integrated (three-cent(er|re) )?value[^.;|]{0,80}leaves? the two-cent(er|re) class|"
                r"bond angle[^.;|]{0,40}\bintegral leaves? the two-cent(er|re) class|"
                r"leaves? the two-cent(er|re) class[^.;|]{0,40}(bond angle|function of the angle)",
        qualifier=r"assum|independen",
        overclaim=r"(proved|proven|theorem)[^.;]{0,40}leaves? the two-cent",
        load_bearing=True, changed="2026-11-22"),
    "p59-radial-core-genus-one": dict(
        statement="Two linked two-centre densities give a radial core that is a two-scale Bessel moment on a "
                  "genus-one curve [MEASURED / classical], as in the three-centre integral (XY|XZ); the two-centre "
                  "exchange class builds the same curve and still closes in the two-centre class; on every instance tested [OBSERVATION], a radial core "
                  "linking at most one two-centre density (as in (AA|BC)) is genus zero; what the third centre adds is the integrated (XY|XZ) leaving the two-centre "
                  "class as a function of the bond angle (assuming its constants linearly independent); the class at "
                  "one geometry is not decided. Registered 2026-11-22; reframed the same day (PI-approved) by the "
                  "/qa paper_59 claim-search DELTA.",
        owner="papers/group2_quantum_chemistry/paper_59_elliptic_bessel_moment.tex",
        owner_anchor=r"What remains---the radial content---is a", owner_tier=r"\[MEASURED / classical\]",
        tier="MEASURED / classical (radial core of (XY|XZ))", owner_window=1,
        mention=r"three-cent(er|re)[^.;|]{0,60}(genus[- ]one|elliptic Bessel moment|elliptic period)|"
                r"third cent(er|re)[^.;|]{0,40}(genus|elliptic)|genus[- ]one[^.;|]{0,30}(at|for) three cent|"
                r"\b(a|the)\s+third\b[^.;|]{0,40}\belliptic|three cent(er|re)s?[,:]\s+(an )?elliptic",
        qualifier=r"\(XY\\?\|XZ\)|XY\\?\|XZ|two (linked )?two-cent(er|re) densities|linked (two-cent(er|re) )?densities|exchange",
        overclaim=r"three-cent(er|re) (electron-repulsion )?integral (itself )?is (an elliptic|genus)|"
                  r"every three-cent(er|re) integral[^.;]{0,40}genus[- ]one",
        load_bearing=True, changed="2026-11-22"),
    "p59-four-centre-genus-one": dict(
        statement="The general four-centre Slater ERI (XY|ZW) lives on a genus-one curve: a fourth "
                  "distinct centre adds no genus (no genus two) [MEASURED; agrees with an independent "
                  "McMurchie-Davidson evaluation]. Pre-registered 2026-10-13.",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"A fourth distinct center adds no genus", owner_tier=r"\[SYMBOLIC \+ MEASURED\]",
        tier="SYMBOLIC + MEASURED", owner_window=4,
        mention=r"four[- ]cent(er|re)[^.;]{0,80}(genus|elliptic|period|ERI)|fourth (distinct )?cent(er|re)",
        qualifier=r"MEASURED|measured|genus[- ]one|no genus two|adds no genus|elliptic",
        overclaim=r"four[- ]cent(er|re)[^.;]{0,60}\b(theorem|proved|proven)\b|"
                  r"genus[- ]two (curve|surface|period)s? (at|for) four",
        load_bearing=True, changed="2026-10-15"),
    "p59-three-electron-k3": dict(
        statement="The three-electron chain integral lives on a K3 surface whose holomorphic period is "
                  "a sum of two products of complete elliptic integrals ('elliptic squared'; BBBG 2008 eq. 33, from an identity of Bailey) [MEASURED + PRIOR ART]; the TRUE fibre collapses to K3 "
                  "periods at equal scales (evidence); at four generic scale triples integer-relation searches in five "
                  "bases built from K3 and elliptic periods, polylogarithms and Tate numbers find no relation "
                  "(evidence, not proof); longer trees: for n = 2..5 the n-density rung is that of the "
                  "equal-mass banana (Calabi-Yau (n-1)-fold), n = 4 AESZ #58 (Paper 63 sec:four_density).",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"A three-electron chain lives on a K3", owner_tier=r"\[MEASURED \+ PRIOR ART\]",
        tier="MEASURED + PRIOR ART", owner_window=20,
        mention=r"Calabi.{0,3}Yau[^.;|]{0,15}folds?|generic (chain )?(fibre|fiber)|longer (trees|chains)",
        qualifier=r"OPEN|\bopen\b|conjectur|hunch|untested|not tested|no relation|evidence",
        overclaim=r"generic (fibre|fiber)[^.;]{0,40}\b(is|are|reduces to|lies in)\b[^.;]{0,20}\bK3\b|"
                  r"(proves?|proved|shows?|established?)[^.;]{0,30}Calabi.?Yau|"
                  r"Calabi.?Yau[^.;]{0,40}\b(proved|proven|established)\b",
        load_bearing=True, changed="2026-10-15"),
    "p35-window-circle-adopted": dict(
        statement="Paper 35 reads the observer's finite real-time window as a periodic Euclidean circle; "
                  "this identification is ADOPTED, not derived: a compact interval without periodic "
                  "identification keeps a continuous spectrum, and the KMS circle is Euclidean while the "
                  "window is real-time (Kempf 2010 is the published cap).",
        owner="papers/group6_precision_observations/paper_35_time_as_projection.tex",
        owner_anchor=r"identification the paper adopts", owner_tier=r"not one it derives",
        tier="ADOPTED IDENTIFICATION", owner_window=1,
        mention=r"periodic Euclidean (circle|time)|(observer|real-time|temporal|lifetime|finite)[^.;]{0,40}window[^.;]{0,60}\bcircle\b|"
                r"compactified time[^.;]{0,30}discrete",
        qualifier=r"adopt|not (one it )?deriv|rather than deriv|identif|interval|caveat|Kempf",
        overclaim=r"compactified time is (automatically )?discrete|"
                  r"window[^.;]{0,40}\b(forces|derives|implies)\b[^.;]{0,20}(periodic|circle|discrete)"
                  r"(?![^.;]{0,40}\b(open|unsettled|untested)\b)",
        load_bearing=True, changed="2026-10-16"),
    "seam-j4-j7-forced": dict(
        statement="Seam rows J4 (fourth centre: genus one) and J7 (three-electron chain: K3, elliptic "
                  "squared) are F (forced) as of 2026-10-15, on Paper 63 sec:beyond; J2 (front) and J8 "
                  "(r12 bridge, a validated reduction) and J9 (the rung rule, re-tiered F -> Obs 2026-10-16) are "
                  "Obs; J3/J6 (closed forms of the three-centre radial core) are W. J10 (four linked densities) is F as of 2026-10-16; J11 (a ring of three densities) is F as of "
                  "2026-10-17. Totals 41 F / 4 Obs / 1 A / 25 C / 3 W = 74.",
        owner="docs/forced_free_seam.md",
        owner_anchor=r"^\| J4 \|", owner_tier=r"\*\*F\*\*",
        tier="F (seam verdict)", owner_window=0,
        mention=r"\bJ[47]\b",
        qualifier=r"\bF\b|forced|FORCED|promot|Paper~?\s?59|genus|K3",
        overclaim=r"\bJ[47]\b[^.;]{0,15}\b(is|are|stays?|remains?)\s+(an?\s+)?\**Obs\b|"
                  r"\bJ[47]\b[^.;]{0,15}\**Obs\**\s*\|",
        load_bearing=True, changed="2026-10-15"),
    "p59-coulomb-ring-elliptic": dict(
        statement="A Coulomb ring of three linked densities does not climb: at the 3-D fingerprint fibre "
                  "the triangle's operator, on the slice (1,1,t), factors exactly as M o (theta - r) with an algebraic piece and M "
                  "equivalent to Legendre's equation, so it sits on the elliptic rung, below the chain's K3; "
                  "at one centre it carries dilogarithms where the chain is rational [SYMBOLIC + MEASURED]. "
                  "Scope: Coulomb kernels, one slice (1,1,t) (unequal scales not computed); the drop is the exact (unique) integration of the loop, and the "
                  "correlated (geminal) triangle does not drop.",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"Coulomb ring of three densities does not climb", owner_tier=r"\[SYMBOLIC \+ MEASURED\]",
        tier="SYMBOLIC + MEASURED", owner_window=1,
        mention=r"ring of three|rings? (does|do) not climb|Coulomb (ring|triangle)|"
                r"triangle of three\s+densit|loop (lowers|integrates out)|ring behaves|"
                r"closing [^.;]{0,30}into a ring|loop trades geometry|"
                r"(rung|class) is set by how many densities|kernel sharing a vertex lifts",
        qualifier=r"Coulomb|uniqueness|unique|integrates out|fibre|fiber|correlated|geminal",
        overclaim=r"\b(rings|loops) (never|cannot|can ?not) climb|"
                  r"\b(any|every) (ring|loop)[^.;]{0,40}(lowers|elliptic rung|drops)|"
                  r"(?<!Coulomb )\bring of three densities\b[^.;]{0,30}\bsits\b|"
                  r"(?<!Coulomb )\btriangle of three densities sits|"
                  r"\ba ring does not climb\b|"
                  r"loop lowers the rung when it integrates out exactly|"
                  r"whose (massive )?loop does not( integrate out( exactly)?)?\b|"
                  r"(rung|class) is set by how many densities one integral links",
        changed="2026-10-17"),
    "p59-correlated-triangle-k3": dict(
        statement="The correlated triangle (exponential geminals e^(-gamma r) on the two edges at one "
                  "density) sits with the three-density chain on the K3 rung exactly at gamma = 1 "
                  "(annihilator R3~ o R1~, R3~ equivalent to F_3's operator) [SYMBOLIC + MEASURED]; at "
                  "gamma = 3/2 it reaches the K3 rung by local data mod p plus Levelt rigidity, and no piece above K3 occurs; "
                  "at gamma = 2 and 1/2 the order-nine annihilator is minimal (bounded searches) and carries the K3 "
                  "piece, so it sits on the K3 rung at gamma = 1/2, 1, 3/2, 2; at gamma = 3 the order-nine "
                  "annihilator carries the K3 piece but its minimality was not searched (record MG2). "
                  "The cusp-correct shape r e^(-gamma r) brings no new type at gamma = 3/2 and 2 (Paper 63). "
                  "The registered elliptic prediction (QG2) was falsified.",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"the correlated triangle does not drop", owner_tier=r"\[SYMBOLIC \+ MEASURED\]",
        tier="SYMBOLIC + MEASURED", owner_window=1,
        mention=r"correlated (\(geminal\) )?triangle|geminal triangle|geminals on (the )?two edges|"
                r"exponential[- ]geminal triangle|geminal kite|stays K3",
        qualifier=r"gamma|\\gamma|exponential|one geminal|K3|chain|rigidity",
        overclaim=r"correlated (\(geminal\) )?triangle[^.;]{0,40}\b(sits|lies|stays) on the elliptic|"
                  r"\b(all|every) geminals?\b[^.;]{0,40}\bK3\b|"
                  r"\bK3\b[^.;]{0,40}\b(for|at) (all|every) (\$?\\?gamma|geminal)|"
                  r"local data (mod \$?p\$? )?at \$?\\?gamma ?= ?3/2\$?(?![^.]{0,120}(not excluded|open))",
        changed="2026-10-17"),
    "p59-ising-thresholds": dict(
        statement="At t = 1 the tree ladder is the Ising class c_{n,0} = int K0^n: for n <= 8 the finite "
                  "singular points are t^2 = (n-1-2j)^2 and no others, so t = 1 is singular exactly for "
                  "even n [SYMBOLIC + MEASURED]. The values (c_{3,0} CM elliptic, c_{4,0} = 4 pi^2 L(f,2), "
                  "c_{6,0} = 108 pi^2 L(g,4)) are PRIOR ART (BBBG; Lim-Tu-Yu); c_{8,0} fits no single "
                  "L-value tried, so the searches give parity no support as a rule for values; c_{5,0}, c_{7,0} fit no tested "
                  "lower basis at a stated bound. What the ladder adds is the threshold reading.",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"At \$t=1\$ the ladder is the Ising class", owner_tier=r"\[SYMBOLIC \+ MEASURED\]",
        tier="SYMBOLIC + MEASURED (thresholds); PRIOR ART (values)", owner_window=1,
        mention=r"Ising[- ]class|c_\{?[3-8],0\}?|even moments|parity (rule|heuristic)",
        qualifier=r"\\le ?8|<= ?8|up to \$?8|\$?n ?\\le|prior art|PRIOR ART|heuristic|not the rule",
        overclaim=r"(?<!heuristic that )\beven moments (always )?drop(?![^.;]{0,40}\b(is not|not the rule|heuristic)\b)|"
                  r"parity (is|gives) the rule for values|"
                  r"(we|this paper) (prove|establish|identify|find)s?[^.;]{0,40}\bL\(|"
                  r"for (every|all) \$?n\$?(?![^.;]{0,15}(up to|\\le|<=))[^.;]{0,40}(singular|threshold)|"
                  r"c_\{?8,0\}?[^.;]{0,40}\b(equals|is)\b[^.;]{0,20}\bL\(",
        load_bearing=True, changed="2026-10-17"),
    "p63-dictionary-module": dict(
        statement="Every exponential-type orbital is a polynomial differential operator in its exponent and "
                  "centre applied to the 1s Yukawa function, so every multi-density integral with Coulomb or "
                  "Slater-geminal kernels whose momentum integrand converges absolutely is that operator applied to the 1s integral of its density graph, with a "
                  "centre per orbital line, and lies in that integral's D-module M, as a distribution in the "
                  "centres; for s-type orbitals as a function (exponent derivatives only) [SYMBOLIC PROOF + "
                  "PRIOR ART; lem:integral repaired 2026-11-25]. An s-type fibre weight is an odd polynomial in "
                  "1/Delta (derived from the Feynman form; tests/test_paper63_dictionary_weights.py). For a tree of s-type densities on the one-scale slice "
                  "the holomorphic period is E F_n, at or below rung n (prop:tree_bound, SYMBOLIC PROOF + MEASURED, "
                  "record RB 2026-11-06), and ON rung n for n <= 8 when the period is not identically zero (F_n's "
                  "operator irreducible for n = 2..8). For the fibre on the slice (t;1,...,1) with Coulomb kernels the "
                  "order bound is proved (prop:tree_rung; l > 0 to degree 2, prop:tree_rung_l) and attainment for "
                  "3 <= n <= 8 at the fingerprint weights (prop:star_attain) and for centre "
                  "derivatives of degree at most two with Pi != 0 (prop:tree_attain_hom); rings and other slices are "
                  "not shown, and that every computed general-orbital fibre sits on the 1s rung is observed. "
                  "The fibre Euler-operator weight identities hold for s-type densities only.",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"What the dictionary does and does not say", owner_tier=r"places every",
        tier="SYMBOLIC PROOF + PRIOR ART (module membership; fibre bound and attainment as stated)", owner_window=1,
        mention=r"orbital-independent|independent of the orbitals|depend on the orbitals|"
                r"(rung|class|ladder)[^.;|]{0,40}\b(set by|property of|bounded by)\b[^.;|]{0,10}(its|the) (density )?graph|"
                r"graph-set|derivative of the \$?1s\$? (Yukawa|integral)|"
                r"keeps\s+climbing,\s+one\s+step\s+for\s+each\s+electron\s+cloud",
        qualifier=r"D-module|module|not proved|observed|every (computed )?case computed|computed case|"
                  r"converges? absolutely|convergent|as a distribution|"
                  r"round,? \$?s\$?-type clouds",
        overclaim=r"holds for all of them|does not change the genus|"
                  r"(?<!cannot )\bdepend on the orbitals|rung is graph-set|"
                  r"proves the ladder orbital-independent|(rung|ladder)( below)? is (therefore )?a property of the graph|"
                  r"rung (is )?at most (the|that of)|cannot climb above|no (other )?(exponential-type )?orbital climbs|"
                  r"bounds every (exponential-type )?orbital",
        load_bearing=True, changed="2026-11-25"),
    "p63-cancelling-root": dict(
        statement="One tree with Pi = 0 reaches the rung: the chain of three with a p_z leaf, a p_z middle density "
                  "and the cancelling root (nabla^2 - 5/2 h_2) t^3 K0/(2 pi^2), on the slice (t;1,1) with Coulomb "
                  "kernels, has F_3 in the D-module of its fibre (cor:cancelling_root) [SYMBOLIC PROOF]; its branch "
                  "is reached one order lower (eps^{-1/2}). No other tree with Pi = 0 is computed; Pi = 0 beyond "
                  "this tree, and scale derivatives, are open (the tree lies outside the conjecture).",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"the cancelling root reaches the rung\]", owner_tier=r"\[SYMBOLIC PROOF\]",
        tier="SYMBOLIC PROOF (one Pi = 0 tree)", owner_window=8,
        mention=r"cancelling root|(?-i:\\Pi) ?= ?0(?![.\d])",
        qualifier=r"one tree|single|this tree|no other|beyond|cor:cancelling_root|Corollary|conjecture|named",
        overclaim=r"same argument covers (a|any|every) tree with \$?\\?Pi ?= ?0|"
                  r"(every|all|any) trees? with \$?\\?Pi ?= ?0\$?[^.;|]{0,60}\b(reach|attain)\w*|"
                  r"\$?\\?Pi ?= ?0\$?[^.;|]{0,40}\b(is|are) (now )?(proved|attained) (in general|for (every|all))",
        load_bearing=True, changed="2026-11-21"),
    "p63-hamiltonian-elliptic-stype": dict(
        statement="Every electron-repulsion integral couples two densities, so over s-type orbitals the integrals "
                  "of a molecular Hamiltonian have composition factors of ORDER AT MOST TWO at the fibre however large "
                  "the molecule [OBSERVATION; any two scales rescale to the slice (t;1), where cor:slater_order applies; "
                  "that the factors are at or below the elliptic rung is not shown at Slater weights]; over s-type "
                  "orbitals the class climbs only with more linked densities; for l > 0 it is not shown.",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"Every electron-repulsion integral couples exactly", owner_tier=r"\[OBSERVATION\]",
        tier="OBSERVATION (s-type)", owner_window=1,
        mention=r"molecular Hamiltonian[^.;|]{0,80}(stay|elliptic)|Hamiltonian ERIs stay|"
                r"stay (on the )?elliptic[^.;|]{0,40}(any|every) molecule",
        qualifier=r"\$?s\$?-type|1s|\\ell>0|l > 0",
        overclaim=r"Hamiltonian ERIs stay elliptic for (any|every) (orbital|basis)|"
                  r"for (every|all) (orbitals|exponential-type orbitals)[^.;]{0,40}stay elliptic",
        changed="2026-11-25"),
    "p59-tree-banana-hadamard": dict(
        statement="The tree ladder's operators are the Hadamard products of the Legendre operator with "
                  "the equal-mass banana operators with n-1 propagators, in y = 1/(16 t^2), checked in "
                  "exact arithmetic for n = 2 to 5 [SYMBOLIC]; n = 4 is AESZ #58 and n = 5 the operator "
                  "printed with #39 (prior art: Almkvist-Zudilin; the tables). F_n is irreducible for "
                  "n = 2..5 by local exponents and Fuchs' relation.",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"So the tree ladder is tied to the banana ladder", owner_tier=r"\[SYMBOLIC\]",
        tier="SYMBOLIC (n = 2..5) + PRIOR ART", owner_window=0,
        mention=r"banana ladder|Hadamard product",
        qualifier=r"\$?n ?= ?2\$? to \$?5|n ?= ?2\.\.5|2 to 5|checked|Almkvist|prior art|PRIOR ART|AESZ",
        overclaim=r"(proved|proven|theorem)[^.;]{0,40}(banana|Hadamard)|"
                  r"(banana|Hadamard)[^.;]{0,40}\bfor (all|every) \$?n\b|"
                  r"\bwhole (tree )?ladder\b|"
                  r"five densities[^.;|]{0,60}\b(open|evidence|not settled)\b|relation to four is open",
        load_bearing=True, changed="2026-10-17"),
    "p59-slater-slice-membership": dict(
        statement="On the Slater slice G(t) of the three-electron chain (eq:chain_slater_slice; scales "
                  "(t;1,1), zero separation) the artanh solution of R1(theta+2) is absent: a unique rational "
                  "partial section S gives R3 R1 (theta+2) = Q1 P with P of order four, and P G = 0. "
                  "W G = 0 (W = R3 R1 (theta+2)) is DERIVED (2026-10-21, WG1-WG2): the Mellin operator "
                  "N2 W kills G with no source (the crossed residues at s = 4, 6, 8 cancel exactly), and N2 "
                  "oscillates at infinity (Liouville q -> 6), so a nonzero W G could not carry G's power-log "
                  "expansion. Parity (R1 P = -N W; G even in t at infinity) then gives P G = 0. Likewise for "
                  "the chain at the fingerprint fibre (WG3). One cap: the standard Mellin contour shift "
                  "(cited, not tested). Analyticity alone does not force it. Scope: one slice; the generic "
                  "fibre stays evidence.",
        owner="papers/group3_foundations/paper_63_density_graph_ladder.tex",
        owner_anchor=r"Both annihilations are derived", owner_tier=r"\[SYMBOLIC \+ MEASURED\]",
        tier="SYMBOLIC + MEASURED (derived, with the Mellin contour shift cited)", owner_window=36,
        mention=r"artanh|order[- ](four|4)\s+(\$?P\b|factor|membership)|Slater slice|chain_slater_slice|"
                r"satisf\w*\s+(the\s+)?(order[- ](four|4)\s+)?\$?P\$?\b(?!\s*\()|"
                r"lies?\s+on\s+(the\s+)?(order[- ](four|4)\s+factor|\$?P\b)|"
                r"slice[^.;|]{0,60}(integrated once|order four|membership)",
        qualifier=r"derived|annihilat|slice|\(t;\s?1,\s?1\)|one-parameter|Mellin|contour|parity",
        # Overclaims, and the superseded weaker tier (the mirror direction): a restatement that still
        # rests P G = 0 on a MEASURED W G = 0 is stale after 2026-10-21.
        overclaim=r"whether\s+(that|the|this)\s+(artanh\s+)?term\s+drops[^.;]{0,80}not\s+tested|"
                  r"membership\s+is\s+(also\s+)?measured,\s+not\s+proved|"
                  r"satisf\w*\s+(the\s+)?order[- ](four|4)\s+\$?P\$?\s+is\s+measured,?\s+not\s+proved|"
                  r"(follows?|derived?s?)\s+(this\s+)?from\s+the\s+measured\s+(annihilation|\$?W\s*G)|"
                  r"rests?\s+on\s+the\s+measured\s+annihilation|"
                  r"(membership|P ?G ?= ?0|lies? on \$?P)[^.;|]{0,80}\bproved\b(?![^.;]{0,120}(contour|Mellin))|"
                  r"(generic|every|all)[^.;]{0,20}(fibres?|fibers?|slices?)[^.;]{0,60}(order[- ]four|artanh[^.;]{0,20}absent)",
        changed="2026-10-21"),
    "p59-operator-clause-scope": dict(
        statement="A rational kernel keeps the curve the densities build [SYMBOLIC]; for the physical integrals "
                  "tested the curve is built by the densities, not the operator [OBSERVATION]; for the Coulomb kernel "
                  "the density topology sets the class on the instances tested [OBSERVATION] (re-scoped 2026-11-22, "
                  "/qa paper_59 FULL #5: the untagged 'governed not by the operator' lead was deleted). The integrated class "
                  "can move with the kernel's mass and shape: a Slater geminal makes the two-centre master "
                  "integral's operator genus one (the Lesiuk-Moszynski operator is eq:pf rescaled), the correlated "
                  "triangle's operator order drops at the equal-mass value gamma = 1 (it stays on the K3 rung), and a Gaussian geminal leaves the "
                  "Picard-Fuchs ladder. Scope set 2026-10-27 by /walls PERIODS-TRANSCENDENCE.",
        owner="papers/group2_quantum_chemistry/paper_59_elliptic_bessel_moment.tex",
        owner_anchor=r"For the physical integrals tested, the curve of a two-electron", owner_tier=r"\[OBSERVATION\]",
        tier="SYMBOLIC (a rational kernel keeps the curve); OBSERVATION (physical integrals tested); the class "
             "of the integrated object can move with the kernel", owner_window=1,
        mention=r"(not|never)\s+(by|in)\s+the\s+operator|operator[- ]independence at work|"
                r"lives?\s+(entirely\s+)?in\s+the\s+densities",
        qualifier=r"curve|Coulomb|physical integrals tested|exception|\bmass|shape|machinery|reduc",
        overclaim=r"(entirely|only)\s+in\s+the\s+densities,?\s+never\s+in\s+the\s+operator|"
                  r"never\s+by\s+the\s+operator",
        changed="2026-10-27"),
    "p62-matched-accuracy-ceiling": dict(
        statement="Water, fc-CCSD(T): the matched-accuracy Pauli cost of reaching the Slater DZP depends on the "
                  "Gaussian family. cc-pV: aug-cc-pVDZ (41 fns) is still 8.0 mHa short at 9.2x the terms. ANO: the "
                  "35-function ANO-R2 truncation is 6.2 mHa below the DZP at 4.7x the terms and 2.3x the 1-norm "
                  "(68 vs 46 qubits); for contracted Gaussian bases the measured cost is AT MOST 4.7x (no measured lower side: four "
                  "24-function bases fall short (the ANO crossing between 24 and 35 functions is not located). Registered "
                  "AM1 (falls short) MISSED. HF repeats the cc-pV finding only. Frozen natural orbitals (record FN, "
                  "pre-registered d5cd11a0, GO; 2026-11-28): 14 MP2 natural virtuals cut from cc-pVTZ, semicanonical, "
                  "reach the DZP on 18 active orbitals vs 23 (36 vs 46 qubits) at 0.37x the terms and 0.59x the "
                  "1-norm. Caps: only "
                  "the Gaussian side compressed (no FNO from a larger Slater parent); water's own MP2 amplitudes; "
                  "counts in semicanonical orbitals (rotation-dependent). Not a claim that Gaussians beat Slater "
                  "functions in general.",
        owner="papers/group2_quantum_chemistry/paper_62_water_equal_size_slater.tex",
        owner_anchor=r"matched-accuracy cost is therefore at most", owner_tier=r"\[MEASURED, pre-registered\]",
        tier="MEASURED, pre-registered (AM1 missed)", owner_window=10,
        mention=r"matched[- ]accuracy(?:[^.;|]|\.\d){0,120}(Slater|Paper[~ ]?62|DZP|ANO|aug-cc-pVDZ)|"
                r"(Slater|Paper[~ ]?62|DZP)(?:[^.;|]|\.\d){0,120}matched[- ]accuracy",
        qualifier=r"at most|4\.7|ANO|family|cc-pV|aug-cc-pVDZ|natural|FNO|contracted",
        overclaim=r"at least\s+(nine|9(\.\d)?)\b|at least\s+\$?\\gvq\{p62_aug_pauli_ratio\}|"
                  r"(nine|9(\.\d)?)\s*(times|\\times|×|x)\s+(fewer|cheaper|more)[^.;|]{0,40}matched|"
                  r"matched[- ]accuracy (cost|advantage|margin)[^.;|]{0,30}\b(nine|9(\.\d)?)\s*(times|\\times|×|x)|"
                  # retired 2026-11-28 by record FN: the unscoped lower side of the bracket
                  r"the\s+matched[- ]accuracy\s+cost\s+is\s+(therefore\s+)?more\s+than\s+the\s+equal[- ]size|"
                  r"at\s+most\s+\$?4\.7\$?\s*(times|\\times|×|x)\s+the\s+terms,?\s+and\s+more\s+than\s+the\s+equal[- ]size",
        load_bearing=True, changed="2026-11-28"),
    "p62-samesize-margin": dict(
        statement="Water at 24 functions, fc-CCSD(T): the Slater DZP is 40.7 mHa below cc-pVDZ, but against "
                  "ANO-R1, the best of three other published same-size Gaussian bases tested (pre-registered SZ), "
                  "the margin is 17.1 mHa; the DZP's polarization exponents were set on water and ANO-R1's were "
                  "not; the atom-set rung R5H-3d is 4.7 mHa above ANO-R1.",
        owner="papers/group2_quantum_chemistry/paper_62_water_equal_size_slater.tex",
        owner_anchor=r"strongest same-size Gaussian basis tested the equal-size margin",
        owner_tier=r"\[MEASURED, pre-registered\]", tier="MEASURED, pre-registered", owner_window=6,
        mention=r"40\.7\s*(~|\s)?mHa|41 mHa below cc-pVDZ|equal[- ]size margin",
        qualifier=r"ANO|17\.1|same-size Gaussian",
        overclaim=r"(below|beats|ahead of|better than)\s+(every|all|any|the best)\s+(published\s+)?(same-size\s+)?Gaussian|"
                  r"best\s+(same-size\s+)?Gaussian[^.;|]{0,30}40\.7",
        load_bearing=False, changed="2026-11-11"),
    "p62-hring-contrast": dict(
        statement="The H6-ring contrast (one extra Gaussian polarization shell overtakes the Slater DZP on the "
                  "ring, while on water and HF it does not) holds for the cc-pV family only: on water the "
                  "35-function ANO-R2 truncation, one more polarization level, already passes the DZP.",
        owner="papers/group2_quantum_chemistry/paper_62_water_equal_size_slater.tex",
        owner_anchor=r"margins at matched accuracy are not a property",
        owner_tier=r"\[MEASURED, pre-registered; STOP\]", tier="MEASURED, pre-registered (HR STOP)", owner_window=10,
        mention=r"margins?(?:[^.;|]|\.\d){0,60}(property of|general to)\s+(these two molecules|exponential functions)|"
                r"margins?\s+at\s+matched\s+accuracy(?:[^.;|]|\.\d){0,40}(not|property)",
        qualifier=r"cc-pV(?![A-Za-z])",
        overclaim=r"(water|hydrogen fluoride|HF)(?:[^.;|]|\.\d){0,60}margins?(?:[^.;|]|\.\d){0,40}"
                  r"(survives?|persists?|holds?)\s+(against\s+)?(every|all|any)\s+Gaussian",
        load_bearing=False, changed="2026-11-11"),
    # ---- Paper 60, registered 2026-11-24 for the /qa paper_60 loop run 2 claim-search DELTA (gate-first) ----
    "p60-sublinear-growth-rule": dict(
        statement="The isoenergetic (Goscinskian) secular matrix's LCU 1-norm is sublinear in the configuration "
                  "count (K^0.82 for helium at fixed l_max over the fit window); the posing makes it sublinear, "
                  "and the STRENGTH of the sublinearity depends on the basis-growth rule (full shells: T' alone "
                  "superlinear, total local slopes still below 1). A configuration-count, not qubit-count, claim.",
        owner=P60, owner_anchor=r"strength of the sublinearity depends on how the basis is grown",
        owner_tier=r"\[MEASURED\]", tier="MEASURED", owner_window=2,
        mention=r"(Sturmian|isoenergetic|secular)[^.;|]{0,80}sublinear|sublinear[^.;|]{0,80}(Sturmian|isoenergetic|secular)|"
                r"K\^\{?0\.82",
        qualifier=r"growth|l_?\{?\\?max|l_max|fixed[- ]|helium|window|configuration",
        overclaim=r"keeps\s+\$?\\?lambda\$?\s+bounded|sublinear[^.;|]{0,40}(regardless of|whatever|for any)[^.;|]{0,30}(basis|growth)|"
                  r"belongs\s+to\s+the\s+(basis-)?growth\s+rule",
        load_bearing=True, changed="2026-11-24"),
    "p60-sigma-law-reading": dict(
        statement="The SW metric's s-sector conditioning law 1 - sigma_max ~ (kR)^2 pi^2/(24 n^2) has the form "
                  "of the Kac-Murdock-Szego asymptotic (prior art); the paper claims only the identification of "
                  "the metric as such a finite section, and since the matrix is Toeplitz minus Hankel the law is "
                  "a leading-order reading confirmed by measurement. Upgrade 2026-11-24 (PI-approved): the "
                  "EXPONENT holds at every n by a two-sided compression bound [SYMBOLIC]; the CONSTANT stays a "
                  "reading.",
        owner=P60, owner_anchor=r"we claim only the identification",
        owner_tier=r"\[PRIOR ART\]", tier="PRIOR ART (identification ours; leading-order reading)", owner_window=3,
        mention=r"(Shibuya|SW metric|Sturmian)[^|]{0,120}(N\^\{?2\b|N\^\{?1\.8|Kac|KMS|sigma_law|σ)",
        qualifier=r"leading-order|reading|identification|Kac|KMS|prior art|PRIOR ART|pre-asymptotic|measured",
        overclaim=r"(derived|derivation|proved|proven)[^.;|]{0,40}(N\^\{?2\b|exponent\s+(is\s+)?(exactly\s+)?2)|"
                  r"exponent\s+exactly\s+2",
        load_bearing=True, changed="2026-11-24"),
    "p60-gerade-bounded": dict(
        statement="On the s-only basis the H2+ gerade sector's SW-metric conditioning stays bounded as the basis "
                  "grows, tending to the sinc-symbol constant 2/(1+min j0) = 2.555041 (a limit; finite sections "
                  "2.38 -> 2.55), so the ground-state metric penalty stays bounded; equivalent centres only.",
        owner=P60, owner_anchor=r"stays bounded as the basis grows",
        owner_tier=r"\[RESOURCE MODEL", tier="RESOURCE MODEL on the measured kappa", owner_window=10,
        mention=r"gerade[^.;|]{0,80}(conditioning|metric|2\.55|kappa|κ|cond|penalty)|2\.5550",
        qualifier=r"bounded|tend|limit|s-sector|\$s\$-sector|s-only",
        overclaim=r"gerade[^.;|]{0,80}(flat at|does not grow|independent of basis size)",
        load_bearing=False, changed="2026-11-24"),
    "p60-lever-scope": dict(
        statement="The band-Toeplitz (tri(1,2,1)) preconditioner removes the conditioning growth on s-sector "
                  "shared-scale bases at M = 2 and on water's bent A_1 block; the collinear case is open, and a "
                  "generic non-collinear M = 3 is predicted by the rank count but not built.",
        owner=P60, owner_anchor=r"The lever reaches water's bent",
        owner_tier=r"\[MEASURED\]", tier="MEASURED (M = 2, water A_1)", owner_window=1,
        mention=r"(band-Toeplitz|tri\(1,2,1\)|preconditioner)[^|]{0,120}(polyatomic|M\s*=\s*3|water|three-cent|triatomic)",
        qualifier=r"water|A_?1|\$A_1\$|M\s*=\s*2|M=2",
        overclaim=r"(non-collinear|generic|any|every)\s+(\$?M\s*=\s*3|polyatomic|triatomic)|"
                  r"established\s+for\s+(polyatomics|\$?M\s*=\s*3)|reaches\s+the\s+polyatomic\s+case",
        load_bearing=False, changed="2026-11-24"),
    "p60-molecular-sturmian-sublinear": dict(
        statement="On H2 (R = 1.4 and 2.0 bohr; sigma-only bases of six and ten functions per centre), the entrywise "
                  "1-norm of Avery and Avery's molecular generalized-Sturmian secular matrix T grows more slowly "
                  "than the configuration count over K up to 30-31 (fits 0.845-0.855; top local slopes 0.77-0.92), "
                  "and so does that of the faithful matrix N^-1 T (fits 0.841-0.847), whose V0-weighted metric N "
                  "has cond(N) <= 1.26, shrinking with the basis (1.07 at ten per centre). A fit over that range, "
                  "not a growth law; counted in configurations (polynomial in orbitals). Pre-registered (opposite "
                  "outcome predicted; faithful form added at review); no qubit encoding or loading cost computed.",
        owner=P60, owner_anchor=r"Avery and Avery's molecular-Sturmian form, measured",
        owner_tier=r"\[MEASURED\]", tier="MEASURED", owner_window=1,
        mention=r"molecular[- ]Sturmian[^.;|]{0,80}(sublinear|more slowly|K\^)|"
                r"(sublinear|more slowly)[^.;|]{0,80}molecular[- ]Sturmian|K\^\{?0\.8(4[1-7]|55?)(?!\d)",
        qualifier=r"H\$?_?2|H_2|K\s*\\?le\s*31|K\s*=\s*2|K\s*<=\s*31|over\s+(this|that)\s+range|not\s+a\s+(growth\s+)?law",
        overclaim=r"molecular[^.;|]{0,60}(always|in general|for every molecule)[^.;|]{0,40}sublinear|"
                  r"sublinear\s+for\s+(all\s+)?molecules|growth\s+law\s+for\s+molecules|"
                  # 2026-11-27 (LiH record L3): K-sublinearity read as a quantum-cost advantage
                  r"(sublinear|more\s+slowly)[^.;|]{0,80}(is|gives|means|offers|yields|implies)\s+(a\s+)?"
                  r"(quantum[- ])?(cost|resource)\s+(advantage|saving)",
        load_bearing=True, changed="2026-11-27"),
    "p60-avery-lih-standard-cheaper": dict(
        statement="On LiH (R = 3.015 bohr; sigma orbitals; one N_b = 4 two-centre Sturmian basis) the entrywise "
                  "1-norm of Avery and Avery's four-electron molecular-Sturmian secular matrix grows as K^0.970 "
                  "over K = 6..105 (four points; the diagonal carries 84% at K = 105 and falls per configuration, "
                  "the off-diagonal grows ~K^1.25 at the top). The energy plateau is the orbital space (standard "
                  "CI on the same six orbitals within 5-10 mHa). Costed with the identity-excluded Pauli 1-norm on "
                  "BOTH sides (record 2026-11-30_avery_symmetric_cost; the 2026-11-27 entrywise-|T| figure 50-64x "
                  "is retired), at matched accuracy (n_orb = 5-6) Avery's cost figure lambda_T p is 2.19-2.28x "
                  "the JW 1-norm lambda_H of the standard Hamiltonian on the same orbitals, flat in n_orb "
                  "(lambda_T p ~ n_orb^1.79, lambda_H ~ n_orb^1.75); NOT encoding-independent (half T's spectral "
                  "spread gives 0.23-0.51; mean-diagonal padding 0.89-1.88). Avery's form uses fewer qubits "
                  "(7 vs 12) and lies far lower in energy at n_orb = 3-4, where accuracy is not matched. Stated "
                  "LCU cost model; one geometry, one basis, sigma only; pre-registered decision rule "
                  "(STANDARD-CHEAPER). On H2 the same model gives AVERY-CHEAPER at every n_orb = 2..10 (claim "
                  "p60-avery-h2-cheaper-per-estimate). The model prices one estimate at the self-consistent "
                  "energy; the outer energy search (T depends on E) is not priced and would only raise r on LiH.",
        owner=P60, owner_anchor=r"LiH in Avery and Avery's molecular-Sturmian form",
        owner_tier=r"\[MEASURED", tier="MEASURED (pre-registered decision rule)", owner_window=2,
        mention=r"(Avery|molecular-Sturmian|secular\s+matrix)[^.;|]{0,120}(\\lambda_H|lambda_H|standard\s+"
                r"(Jordan|JW|Hamiltonian|posing|second))|"
                r"standard\s+(Jordan|JW|Hamiltonian|posing)[^.;|]{0,120}(Avery|molecular-Sturmian)|"
                r"LiH[^.;|_/]{0,80}(Avery|molecular-Sturmian)|(Avery|molecular-Sturmian)[^.;|_/]{0,80}LiH|"
                r"LiH[^;|]{0,40}standard\s+posing[^;|]{0,60}cheaper",
        # Tightened 2026-11-30 (/qa paper_60 run 4 L5): the INDEX row kept "matched accuracy" but dropped the
        # encoding caveat criterion 30 makes MATERIAL; a restatement must now carry the caveat itself.
        qualifier=r"encoding-independent|encoding\s+(caveat|dependent|specific)|spectral\s+spread",
        overclaim=r"(Avery|molecular-Sturmian|isoenergetic|secular\s+matrix)[^.;|]{0,80}(is\s+cheaper|costs?\s+less|"
                  r"less\s+costly|lower\s+(quantum\s+)?cost|cost\s+advantage)[^.;|]{0,40}(than|over)\s+(the\s+)?"
                  r"standard|"
                  r"standard[^.;|]{0,60}(always|for\s+(all|every)\s+molecules?|in\s+general)[^.;|]{0,40}"
                  r"(cheaper|costs?\s+less)",
        load_bearing=True, changed="2026-11-30"),
    # Registered 2026-12-02 (/qa paper_60 loop run 5 L5, gate-first): the guardrail theorem carried from the archived
    # Paper 8 into Paper 60 sec:dmatrix_model. CLAUDE.md section 3.5 points agents here.
    "p60-dmatrix-guardrail": dict(
        statement="In a shared-p0 Sturmian basis under the IMPOSED single-n D-matrix model (between-centre overlap and "
                  "potential blocks proportional, with R-independent constants, to the SO(4) Wigner matrix "
                  "D^(n)(gamma); same-centre blocks held at constant multiples of the identity on each shell), the one-electron (H,S) at any distance are congruent by one "
                  "orthogonal map to an R-independent pair, so the generalized eigenvalues do not depend on R and "
                  "the total energy is a constant plus Z_A Z_B / R. The genuine cross-n Coulomb-Sturmian basis is "
                  "not of this form (cross-n overlaps -0.47 / -0.52 at R = 3.015, p0 = 1) and a two-centre Sturmian "
                  "H2 CI binds. What is ruled out is the D-matrix approximation, not Sturmian molecular binding.",
        owner=P60, owner_anchor=r"D\$-matrix model cannot do",
        owner_tier=r"\[THEOREM, model-scoped", tier="THEOREM (model-scoped; guardrail)", owner_window=2,
        mention=r"(structural\s+theorem|D-matrix\s+guardrail|\$D\$-matrix\s+guardrail|Sturmian\s+structural)",
        qualifier=r"single-\$?n\$?|D-matrix|\$D\$-matrix|model|approximation|imposed",
        overclaim=r"Sturmian\s+(bases?|approach|basis)\s+(cannot|fails?\s+to|never)\s+bind|"
                  r"no\s+shared\s+\$?p_?0\$?\s+(exists|can)",
        load_bearing=True, changed="2026-12-02"),
    # Registered 2026-12-02 (/qa paper_60 loop run 5 L5, gate-first): He Sturmian CI qubit cost, carried from Paper 8.
    "p60-he-sturmian-inflation": dict(
        statement="He ground state, Loewdin-orthogonalized Coulomb-Sturmian CI (common k = 1.812) in the JW "
                  "encoding: Pauli counts equal to the hydrogenic encoding at fixed Z = 2 (280 / 14,047, identity "
                  "included) and 1-norm 2.3x / 3.2x it (25.3 vs 10.8, 235 vs 72.6 Ha, identity excluded); 3.7x at "
                  "the energy-optimal k = 1.999 (n_max = 3). At EQUAL QUBIT COUNT; full shells, not the anchored "
                  "s-sector ladder of Eq. blowup; one atom, two sizes.",
        owner=P60, owner_anchor=r"Helium CI in the two Sturmian families",
        owner_tier=r"\[MEASURED", tier="MEASURED", owner_window=2,
        mention=r"Sturmian[^.;|]{0,80}1-norm[^.;|]{0,60}(2\.3|3\.2|inflat)|"
                r"(2\.3|2\.75)\s*(x|\\times|--)[^.;|]{0,20}(3\.2|4\.35)",
        qualifier=r"equal\s+qubit|same\s+qubit|matched\s+qubit|Q\s*=\s*(10|28)|at\s+equal|identity",
        overclaim=r"non-?orthogonal\s+bases\s+(are\s+)?structurally\s+disadvantaged",
        load_bearing=False, changed="2026-12-02"),
    "p60-avery-h2-cheaper-per-estimate": dict(
        statement="On H2 (sigma orbitals; R = 1.4 and 2.0 bohr; six, ten, fifteen functions per centre), with the "
                  "identity-excluded Pauli 1-norm on both sides, Avery's molecular-Sturmian form is the cheaper "
                  "posing at every n_orb = 2..10 (r = 0.036 / 0.043 / 0.047 at ten orbitals, rising slightly with the "
                  "basis), PER ESTIMATE AT THE SELF-CONSISTENT ENERGY: its matrix T depends on E, and the outer "
                  "energy search that fixes E is not priced; each step is another estimate (cost k r after k steps), "
                  "so three steps undo the advantage at n_orb = 2-4 (r = 0.35-0.49), while at ten orbitals "
                  "it takes 22 to 28. The "
                  "standard CI is up to 8 mHa lower from seven orbitals (at R = 2.0 bohr from three). Complete-basis "
                  "survival open; stated LCU model, not compiled. Record 2026-11-30_avery_symmetric_cost; /qa "
                  "paper_60 run 4 L3 added the outer-search scope.",
        owner=P60, owner_anchor=r"The same comparison on H",
        owner_tier=r"\[MEASURED", tier="MEASURED (pre-registered decision rule)", owner_window=2,
        mention=r"H\$?_?\{?2\}?\$?[^.;|]{0,120}(Avery|molecular-Sturmian)[^.;|]{0,80}cheaper|"
                r"(Avery|molecular-Sturmian)[^.;|]{0,80}cheaper[^.;|]{0,80}H\$?_?\{?2",
        qualifier=r"outer\s+(energy\s+)?search|self-consistent\s+energy|per\s+estimate",
        overclaim=r"(Avery|molecular-Sturmian)[^.;|]{0,80}cheaper[^.;|]{0,60}(complete\s+basis|in\s+general|"
                  r"for\s+(all|every)\s+molecules?)",
        load_bearing=True, changed="2026-11-30"),
    "p60-molecular-posing": dict(
        statement="For molecules the Shibuya-Wulfman metric returns, and the one-electron isoenergetic problem "
                  "is again generalized, in the fixed-R atom-centred posing; a fixed-S (S = kR) posing is a "
                  "standard, metric-free eigenproblem but converges orders of magnitude worse (H2+, one sigma "
                  "basis), and Avery's molecular-Sturmian identity form is also metric-free. GeoVac inverts "
                  "because the block-encoding wants a standard problem AND the fixed-R posing is chosen for accuracy.",
        owner=P60, owner_anchor=r"For molecules, in the fixed-\$R\$ atom-centred posing",
        owner_tier=r"\[MEASURED\]", tier="MEASURED", owner_window=1,
        mention=r"(Shibuya|SW)[^|]{0,60}metric\s+returns|metric\s+returns[^|]{0,40}molecul|"
                r"molecul[^.;|]{0,60}again\s+generali[sz]ed|fixed-\$?S\$?\s+posing",
        qualifier=r"fixed-\$?R|fixed-R|atom-cent",
        overclaim=r"molecul[^.;|]{0,40}(always|necessarily|must|unavoidabl)[^.;|]{0,30}(metric|generali)|"
                  r"no\s+metric-free\s+(molecular\s+)?posing|encoding\s+requirement\s+alone",
        load_bearing=True, changed="2026-11-24"),
    # 2026-11-29 (/qa paper_58 loop run 4, L5 claim-search DELTA, gate-first): the two Paper 58 families
    # whose wording moved in loop runs 3-4.  Registered so the DELTA's claim search has a locus list.
    "p58-abelian-residue": dict(
        statement="Of the per-center angular labels, only the common axial U(1)'s (additive m-conservation) is "
                  "FORCED cross-center by the molecular symmetry group; the group forces no l-rule between "
                  "centers (Thm 1, [INTERNAL THEOREM]; ingredients classical: Curie, Bethe, Pontryagin). Not "
                  "everything that survives: same-center Gaunt and C_inf_v's sigma_v label structure persist.",
        owner=P58, owner_anchor=r"We give the mechanism",
        owner_tier=r"\[INTERNAL THEOREM\]", tier="INTERNAL THEOREM", owner_window=2,
        mention=r"abelian residue|only the axial|common axial subgroup|axial \$?U\(1\)",
        qualifier=r"forced|per-cent|cross-cent|continuous|common axial|m-rule|\$m\$",
        overclaim=r"surviving\s+cross-center\s+sparsity\s+is\s+the\s+abelian|"
                  r"abelian\s+selection\s+rules\s+(are|stay|survive)|"
                  r"selection\s+survives\s+subgroup\s+restriction|"
                  r"survives\s+only\s+in\s+the\s+abelian|only\s+the\s+axial\s+one\s+survives|"
                  # run 7 L5: claims_register row 22 carried the residue (INTERNAL THEOREM, proof sketch) under
                  # a bare MEASURED + SYMBOLIC tier.
                  r"Paper\s?58\s*\|\s*MEASURED\s*\+\s*SYMBOLIC\s*\|",
        load_bearing=False, changed="2026-11-29"),
    "p58-nah-corroboration": dict(
        statement="All-electron NaH binds [MEASURED] in a seven-orbital basis with three fragment-native "
                  "determinants (fewer correlation degrees of freedom than the failing FCI/DMRG runs); the "
                  "integrals AND the basis changed. This corroborates, on this system, Paper 20's "
                  "localization of W1e to the Hamiltonian specification (Paper 19 records the failed closure "
                  "attempts); the demonstration forfeits the sparsity.",
        owner=P58, owner_anchor=r"This corroborates, on this system",
        owner_tier=r"\[MEASURED\]", tier="MEASURED", owner_window=8,
        mention=r"NaH[^.;]{0,80}\bbinds?\b|W1e[^.;]{0,60}(locali[sz]|corroborat)",
        qualifier=r"seven-orbital|corroborat|on this system|forfeit|cost of the sparsity|in-basis|"
                  r"Papers?~?\s?(19|20)",
        overclaim=r"Paper~?\s?58\s+locali[sz]es|This\s+locali[sz]es\s+W1e|once\s+the\s+integrals\s+are\s+genuine|"
                  r"supplying\s+genuine\s+end-to-end\s+integrals\s+should\s+bind|relocated,\s+on\s+NaH|"
                  r"hardest\s+documented|"
                  # run 7 L5 (2026-11-30): one NaH point read as crossing the second-row wall as a class
                  r"Paper~?\s?58\s+cross(es)?\s+it|construction[^.;]{0,40}\bcross(es)?\s+(it|the\s+(second-row\s+)?wall)",
        load_bearing=False, changed="2026-11-29"),
    # 2026-11-30 (/qa paper_58 loop run 6, L5 claim-search DELTA, gate-first): the polyatomic-scope family
    # whose wording moved at the end of run 5 (the "matched correlation (FCI on both sides)" fix).
    "p58-polyatomic-scope": dict(
        statement="Polyatomic extension (BeH2, H2O) is SCOPE, not a result of Paper 58: minimal-basis FCI anchors "
                  "+10.0% / +14.9% in R_eq; generation 1's Paper 17 composed-solver figures (~18%, 19.4%) are in a "
                  "different basis AND a different treatment; the RHF ladder (+7.4%->+1.4%, +8.8%->+2.5%) uses "
                  "Gaussian-fitted Slater shapes, is not at its accuracy limit; the engine closes two-center classes only.",
        owner=P58, owner_anchor=r"A polyatomic extension has since been measured",
        owner_tier=r"as scope, not as a result", tier="MEASURED", owner_window=12,
        mention=r"10\.0\s?\\?%[^|]{0,120}14\.9|14\.9\s?\\?%[^|]{0,120}10\.0|7\.4\s?\\?%[^|]{0,60}1\.4\s?\\?%|"
                r"8\.8\s?\\?%[^|]{0,60}2\.5\s?\\?%|106\.3",
        qualifier=r"scope|different (basis|treatment)|RHF|not (as )?a result",
        overclaim=r"matched[- ]correlation|FCI on both sides|cannot represent at all|"
                  r"Paper~?\s?58[^.;|]{0,40}(reaches|extends to|treats)[^.;|]{0,20}(three|polyatomic)",
        load_bearing=False, changed="2026-11-30"),
}

TIER_TAGS = ["SYMBOLIC PROOF", "MEASURED", "PANEL-VERIFIED", "INTERNAL THEOREM", "CONDITIONAL",
             "OBSERVATION", "CONJECTURE", "RETRACTED", "PROOF-BY-ARGUMENT", "PRIOR ART", "WALL", "OPEN"]
