# Literature scan: molecular (Slater/ETO) integrals as periods (2026-11-28)

Scope: 2024 to 2026-11-28, with the weight on 2025-2026. Topics searched: three- and multi-centre Slater integrals and their single-centre expansions; Bessel-moment and banana/sunrise structure in molecular integrals; Picard-Fuchs and holonomic ODEs for ERIs; elliptic and Calabi-Yau periods in quantum chemistry; bond-angle singularities. Queries used topic terms only. Sources: web search, the arXiv API (abstracts mentioning Slater/ETO, newest first) and the Zenodo API ("Hylleraas", "Slater" + integrals).

Excluded as already known: the bibitems of Papers 59 and 63 and period_ladder.tex. That covers both Matuzas Zenodo preprints (23448184, 23218203), Matuzas arXiv:2610.00036, Chen-Silberman-Segal-Greif arXiv:2610.12608, Novosadov 2025, Lim-Tu-Yu arXiv:2609.13576, Gegelia-van Straten, Broadhurst-Dorigoni, BBBG, Broadhurst, Bloch-Kerr-Vanhove, Bouferguene, Brown, AESZ, Chen-Jaroschek-Kauers-Singer and Lairez-Vanhove.

Every hit below was opened at its primary page (arXiv abstract page or Zenodo record). The fetch tool caps verbatim quotation, so the quotes are short abstract fragments copied exactly.

## Verdict

- **SCOOP: none found.** No 2024-2026 source places a three-centre Slater ERI on a genus-one curve (Paper 59 sec:genus, sec:reduction). None reduces trees or chains of linked two-centre densities to Bessel moments or banana operators (Paper 63 prop:tree_reduction, prop:tree_rung, sec:three_electron, sec:four_density). None derives a Picard-Fuchs operator for a molecular ERI or a bond-angle ODE. The nearest prior molecular work is already cited: Matuzas's single-centre expansion preprint and Lesiuk-Moszynski 2012.
- **CONTRADICT: none found.**
- The live neighbouring activity sits in two places. (i) One author is building out three-electron atomic Hylleraas masters and finding elliptic and modular structure there; this is one-centre and atomic, not molecular. (ii) The Feynman-integral community is pinning down the three- to five-propagator banana geometries (K3 splitting, local Calabi-Yau, L-values). Both are ADJACENT.

## Hits

### A1. Elliptic structure of the singular three-electron Hylleraas integrals (Zenodo, v1 2026-11-01; v2 2026-11-03) — ADJACENT, closest new hit
- URL: https://zenodo.org/records/23858519 (v2: https://zenodo.org/records/23917908)
- Verbatim (abstract): "At equal exponents the value is a finite Chen combination on X₀(24)." Also: "We give an elliptic-polylogarithmic form of the singular three-electron Hylleraas master h(a,b,c) for positive exponents."
- Touches Paper 63 sec:three_electron and the period_ladder three-electron row. This is an independent case where a correlated three-electron Slater-type integral lands on an elliptic, modular object. It is a different integral: one centre, inverse-square interelectronic powers, starting from the Pachucki-Puchalski 1-D elliptic quadrature. So it neither scoops nor contradicts our three-density chain (K3 period equal to elliptic squared). The modular level is worth noting beside Paper 59's newforms 12.3.c.a and 48.3.e.a (levels 12 and 48; this one is X₀(24)). Recommend citing in Paper 63 sec:three_electron as a parallel atomic result. The record also reports corrections to five Table I entries of Pachucki-Puchalski 2008. That matters only if we ever use that table. Check: grep finds no use.

### A2. Same author's lithium mα⁶ integral series (Zenodo, 2026-11-05/22/23) — ADJACENT, low priority
- https://zenodo.org/records/24449580 , verbatim: "Generic non-isogeny and product monodromy make these coordinates unique; exactly 5 minimal rows are elliptic."
- https://zenodo.org/records/23977551 , verbatim: "Exact rational reductions through index sum 32 use twelve sufficient masters at the tested exponent sets."
- https://zenodo.org/records/24463259 (roadmap; "No energy is computed.")
- Touches the period_ladder atomic rows only, and only as context: a sustained programme that sorts atomic Hylleraas masters into rational, polylogarithmic and elliptic classes. None of the three records mentions Bessel moments, banana, K3 or Slater molecular integrals. Cite at most as one "see also" line next to A1.

### A3. Duhr-Maggio, Three-loop banana integrals with three equal masses (arXiv:2511.19245, 2025-11-24) — ADJACENT (a consistent mechanism in a Feynman family)
- URL: https://arxiv.org/abs/2511.19245
- Verbatim: "We obtain and solve the canonical differential equations for the three-loop banana integrals"
- The abstract says the K3 surface of the maximal cuts splits into two elliptic curves, and that the masters are iterated integrals of meromorphic modular forms in two ratios.
- Touches Paper 63 sec:three_electron. Our three-scale chain period is a K3 whose period is "elliptic squared" (via the BBBG/Bailey closed form for the three-scale K0 moment), and the generic true fibre showed no relation at 340-400 digits. Duhr-Maggio give a published Feynman-side instance of the same K3-to-elliptic-squared splitting, with two ratios. It is a different integral (four propagators, three equal masses), so it is adjacent, not SUPPORT. It is also the natural place to look for the "dilogs / elliptic products" basis that the P3e-2 open-leaning row asks for.

### A4. Duhr-Maggio, Feynman integrals, elliptic integrals and two-parameter K3 surfaces (arXiv:2502.15326, 2025-02-21) — ADJACENT
- URL: https://arxiv.org/abs/2502.15326
- Verbatim: "the maximal cuts of the three-loop banana integral with three equal masses can be written as a product of two copies"
- Touches Paper 63 sec:three_electron, the generic-slice records and the price-formula PF3 slot. The predictions records (docs/predictions/2026-10-21_generic_slice.md, 2026-10-23_price_formula_slots.md) already name it, but **no paper cites it**. Recommend promoting it to a Paper 63 bibitem together with A3.

### A5. Maennel-Vanhove, two companion papers (arXiv:2610.10821 and 2610.10828, 2026-10-07, v2 2026-10-14) — ADJACENT
- https://arxiv.org/abs/2610.10821 , verbatim: "We determine the equal-mass two-dimensional three- and four-loop sunset Feynman integrals"; and "At two loops the sunset integral is governed by the prepotential of a local Calabi--Yau threefold."
- https://arxiv.org/abs/2610.10828 , verbatim: "We prove an exact identity, as convergent logarithmic germs at large Euclidean momentum"
- Touches Paper 63 prop:tree_rung and sec:four_density, and the period_ladder Calabi-Yau rungs. These give the current geometric description (local Calabi-Yau n-folds, genus-zero Gromov-Witten) of the equal-mass banana operators that our one-scale tree families factor through (Hadamard product with Legendre). They do not treat Hadamard products or molecular integrals. One sentence in Paper 63 sec:placement would keep the placement current.

### A6. A quadratic critical-value conjecture for the fifth Bessel moment (arXiv:2609.22318, 2026-09-15, v2 2026-09-22) — ADJACENT
- URL: https://arxiv.org/abs/2609.22318
- Verbatim: "the pure fifth Bessel moment $\int_0^\infty K_0(t)^5\,dt$ as a quadratic expression in the critical value $L(f,2)$" (level-60 weight-3 newform; the abstract says the Bessel-to-modular equalities stay conjectural).
- Touches Paper 63 (the n = 5 rung, "brings no new type") and the Paper 59/61 L-value placement. This is arithmetic context for the pure five-K0 moment and companion to the already-cited Lim-Tu-Yu. It is by the same author as A1, A2 and the cited preprints.

### A7. Safouhi, S and double-exponential transformations with a moment expansion for three-centre Coulomb and hybrid integrals (arXiv:2611.23965, 2026-11-18) — ADJACENT
- URL: https://arxiv.org/abs/2611.23965
- Verbatim: "The $S$ transformation transfers derivatives from the spherical-Bessel factor to the radial amplitude,"
- Touches Paper 59 sec:literature (the numerical three-centre baseline) and, weakly, the bond-angle records. The abstract names a "geometry-dependent oscillation-to-damping ratio" and a convergent moment expansion, but no period class, no singular geometry and no rate. It is a current-state numerical citation for the claim that three-centre Slater ERIs "are evaluated by infinite series or low-dimensional numerical quadrature" (Paper 59 abstract). It does not threaten that claim.

### A8. Straton, one-range addition theorems for Slater orbitals without an infinite second series (arXiv:2601.17034, 2026-01-19; Axioms 2026) — ADJACENT
- URL: https://arxiv.org/abs/2601.17034
- Verbatim: "retain the one-range variable dependence but have, at worst, a finite second series rather than an infinite one."
- Touches the single-centre-expansion background (Paper 59 sec:literature, near Bouferguene 1998 and Matuzas). It gives no rates and does not treat the r = R singular point, so it does not touch the bond-angle or partial-wave decay results.

### A9 (marginal, optional). Bao, Period relations for theta products and elliptic integral moments (arXiv:2608.26514, 2026-08-27)
- https://arxiv.org/abs/2608.26514 , verbatim: "The method gives a unified modular-symbol explanation of several previously known elliptic integral moment relations."
- Relevant only if Paper 61's moment relations are rewritten. It does not mention Bessel moments.

## Negative searches (nothing found, 2024-2026)

- Picard-Fuchs, holonomic, D-finite or creative-telescoping treatment of a molecular ERI in a Slater or Gaussian basis. The only hits were the classical Pachucki 2009 and Lesiuk-Moszynski 2012 IBP/ODE lineage, both cited.
- Bond-angle or collinear singularities of multi-centre integrals, or algebraic decay of their Legendre coefficients, beyond the cited Matuzas single-centre preprint.
- Landau or pinch analysis applied to quantum-chemistry ERIs: none; only generic HEP Landau work turned up.
- Coulomb-Sturmian or hyperspherical molecular integrals with any period content in 2025-2026. The Bağcı d-dimensional Sturmian papers (arXiv:2611.18823, 2602.01704) are basis-function papers with no period content, so they are not relevant here.
- Elliptic or Calabi-Yau periods inside molecular (multi-centre) quantum chemistry: none outside our own corpus and the cited Matuzas items.

## Recommended actions (PM/PI)

1. Add A1 (and optionally A2 as "see also") to Paper 63 sec:three_electron as a parallel atomic elliptic/modular result. Also re-check the novelty sentence in Paper 59 sec:literature ("the identification appears to be unmade") against A1. It survives, since A1 is atomic and one-centre, but the "targeted search" date in the sentence could be refreshed.
2. Promote arXiv:2502.15326 and add arXiv:2511.19245 to Paper 63's bibliography (K3 splitting into two elliptic curves).
3. Optional: one placement sentence in Paper 63 sec:placement citing Maennel-Vanhove (A5) and arXiv:2609.22318 (A6).
4. No claim change is indicated.
