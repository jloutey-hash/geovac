# Lit scan: periods and motives of Feynman integrals vs. our ERI ladder (2026-11-28)

Scope: 2024 to 2026-11. Queries named topics and public researchers only. Each hit was checked on its primary page (arXiv abs/API, Zenodo record, or PDF text). Quotes are verbatim and short, because the fetch tool caps quote length.

Our claims tested:
- **(A)** Paper 63 abstract: "the route from molecular integrals to the ladder, which a targeted search did not find in prior work."
- **(B)** Paper 63: trees of n densities give F_n, a Hadamard product of Legendre with the (n-1)-propagator banana; n=4 is AESZ #58, "the first period not built from elliptic ones"; the correlated triangle is K3.
- **(C)** Paper 61: the three-centre Bessel-moment period algebra with home Gamma(2) / X_0(2), Sp_4 forcing, and Broadhurst-Roberts quadratic relations.
- **(D)** Paper 63: a Gaussian geminal leaves the ladder for exponential periods.

## Verdict on the bridge

**No scoop found for (A).** No source maps molecular multi-centre ERIs over exponential orbitals onto the banana / Bessel-moment / Calabi-Yau families. The belief survives a hard test, but two qualifications must be stated.

1. **The method bridge is old.** Atomic-physics papers have used Feynman-diagram IBP on exponential integrals since 2004 (Pachucki-Puchalski-Remiddi; Pachucki 2009). Paper 63 already cites PPR. What is new on our side is the identification of the *family* and the *period class*, not the use of Feynman techniques.
2. **There is a 2026 atomic period-class result.** Matuzas (below) gives an elliptic structure for an electron-correlation integral. It is atomic, unrefereed, and never mentions Feynman families, but it is the nearest thing to a scoop.

## Hits

### Closest to a bridge (atomic, not molecular)

**H1. Matuzas, "Elliptic structure of the singular three-electron Hylleraas integrals."** Zenodo preprint, v2, 2026-11-03, Vilnius University. https://zenodo.org/records/23917908
- "The master is not a finite sum of products of multiple polylogarithms with algebraic arguments and coefficients."
- "At equal exponents the value is a finite Chen combination on X₀(24)."
- The record also claims to "correct five entries of Table I of Pachucki and Puchalski (2008)."
- Companion: https://zenodo.org/records/23977551 (2026-11-05), where "C₃ is expressed in classical polylogarithms of weight at most three."
- **ADJACENT, nearest to a scoop.** It touches (B), the correlated triangle and three-electron classes: an independent claim that electron-correlation integrals leave the polylogarithms for elliptic periods. It is single-centre with inverse-square kernels and draws no link to sunrise or banana integrals, so (A) stands.
- *Action:* cite it as an independent atomic elliptic result, and check whether its curve relates to ours.

**H2. Pachucki, "Two-center two-electron integrals with exponential functions."** PRA 80, 032520 (2009). https://arxiv.org/abs/0905.1635
- From the PDF: "We use the method of integration by parts identities [2], which is by now standard in the analytical calculation of Feynman diagrams."
- The solution is in dilogarithms.
- **ADJACENT (method bridge, molecular, two-centre).** It touches (A). Already known internally through Paper 59's two-centre work; confirm Paper 63 cites it beside PPR.

**H3. Pachucki and Puchalski, "Singular Hylleraas three-electron integrals."** PRA 77, 032511 (2008). https://arxiv.org/abs/0803.0801
- From the PDF: "This integral can be further transformed to a form involving Jacobi elliptic functions, but we have not been able to perform it analytically."
- **ADJACENT.** It is the precursor H1 builds on, and touches (B).

**H4. Lesiuk and Moszyński, "Analytical two-center integrals over Slater geminal functions."** PRA 86, 052513 (2012). https://arxiv.org/abs/1209.0839
- Search snippet, consistent with the abstract: "it was necessary to introduce a new family of special functions which are defined through their series expansions around regular singular points."
- **ADJACENT, already credited.** Our record (v5.21.18) places their operator on Paper 59's curve.

### Feynman-side support

**H5. Duhr and Maggio, "Three-loop banana integrals with three equal masses."** arXiv:2511.19245 (2025-11-24). https://arxiv.org/abs/2511.19245
- "The K3 surface associated with the maximal cuts factorises into a product of two elliptic curves."
- **SUPPORT (to be checked).** F_4's integrand is the 4-propagator banana with masses (t,1,1,1), which is exactly this family. That matches our reading that the integrand is K3-built while integrating over momentum climbs to #58. Their integrals are dim-reg; whether d=2 is what we use must be checked.

**H6. Jockers, Kotlewski, Kuusela, McLeod, Pögel, Sarve, Wang, Weinzierl, "A Calabi-Yau-to-Curve Correspondence for Feynman Integrals."** JHEP 01 (2025) 030. https://arxiv.org/abs/2404.05785
- On the four-loop equal-mass banana: "We show that it can also be interpreted as a period of a family of genus-two curves."
- **ADJACENT, high value.** It touches (B), "first period not built from elliptic ones", and (C), Sp_4 and paramodular forms. A genus-two reading is consistent with "not elliptic" and with Sp_4. Open test: does AESZ #58, or our F_4, admit the same CY-to-curve correspondence? If it does, our Gegelia-van Straten paramodular remark gains a concrete curve.

**H7. Vanhove, "The multiloop sunset to all orders."** arXiv:2603.03183, IPhT Paris-Saclay. https://arxiv.org/abs/2603.03183
- "We derive exact, convergent representations of multiloop sunset Feynman integrals in two dimensions".
- It also gives an equal-mass dimension-shift relation through an operator of order L-1.
- Related: Maennel and Vanhove, arXiv:2610.10828 and arXiv:2610.10821, which tie the equal-mass 2D sunset to local CY n-fold Gromov-Witten invariants.
- **SUPPORT/ADJACENT.** These work in our exact setting: Paper 63 writes F_n = ∫dp of the 2D banana and cites Vanhove 2014 for its operators. The newer papers supply series representations at large momentum, which could serve as an independent second route for F_n.

**H8. Pögel, Teschke, Wang, Weinzierl, "The unequal-mass three-loop banana integral."** arXiv:2507.23594. https://export.arxiv.org/api/query?search_query=au:Weinzierl_Stefan (entry 10)
- This is the K3 surface with four unequal masses.
- **ADJACENT.** It is relevant to the generic-scale fibres in (B).

### Modular / coaction side

**H9. Claasen, Doroudiani, Duhr, Kleinschmidt, Lippert, Schlotterer, Sohnle, "Equivariant iterated Eisenstein integrals for congruence subgroups of level 2."** arXiv:2611.26597 (2026-11-19). https://arxiv.org/abs/2611.26597
- The abstract builds non-holomorphic modular forms "for Γ(2) and Γ₀(2)" following Brown's SL₂(ℤ) construction.
- **SUPPORT/ADJACENT, strongest hook.** It touches (C), where Paper 61's home is Gamma(2) / X_0(2) and it uses Brown's Gamma(2) multiple modular values. This is the machinery our level-2 periods would plug into.

**H10. The same authors, "Feynman integrals, coactions and Lie-algebra representations."** arXiv:2611.26679 (2026-11-19). https://arxiv.org/abs/2611.26679
- The abstract (paraphrased; the tool would not quote it) links canonical differential equations for Feynman integrals to flat-connection representations, giving single-valued solutions and coactions.
- **ADJACENT.**

**H11. Kleinschmidt, Porkert, Schlotterer, "Towards Motivic Coactions at Genus One from Zeta Generators."** arXiv:2508.02800. https://arxiv.org/abs/2508.02800
- "We show that our proposal exhibits the expected properties of a coaction."
- The abs page says only "to be published in JHEP". **The memory note's "JHEP 05 (2026) 105" is unconfirmed.**
- **ADJACENT.**

**H12. Broadhurst and Dorigoni, "Resurgent Lambert series from Feynman and beyond."** arXiv:2607.14020; also "with characters," arXiv:2507.21352.
- These give Lambert series from 2- and 3-loop diagrams.
- **SUPPORT, already cited** in Paper 61 as broadhurst_dorigoni2026.

**H13. Brown's output, 2024-26** (arXiv API, au:Brown_Francis).
- Papers: Brown-Fonseca 2508.04844 on single-valued periods of meromorphic modular forms; Brown 2604.20741, "Mellin transforms, transfinite diameter and rational approximations of integrals"; Brown-Panzer-Portner 2607.29671; work on GL_n(Z) cohomology.
- There is no new sunrise or Feynman-period paper.
- **ADJACENT.** 2604.20741 touches the master-Mellin-engine framing, but only as context.

**H14. Massidda, "Exponential Periods for Integrals in Physics."** arXiv:2603.29787.
- It offers "a unifying framework" for Feynman integrals and QM expectation values.
- **ADJACENT** to (D), our Gaussian-geminal claim. A possible citation for what "exponential periods" means.

**H15. Bao, "Period Relations for Theta Products and Elliptic Integral Moments."** arXiv:2608.26514.
- "The method gives a unified modular-symbol explanation of several previously known elliptic integral moment relations."
- **ADJACENT** to Paper 61's quadratic relations.

**CONTRADICT:** none found.

## Memory-note re-verification (brown_kleinschmidt_erc_synergy.md)

- **Tapušković.** The Oxford page now reads "Affiliate Researcher, and Career Development Fellow at Corpus Christi College", Mathematical Institute. That replaces the note's "EPSRC Fellow". arXiv lists nothing under the name since 2303.17534 (2023). The DPhil-under-Brown claim was not re-verified.
- **Kleinschmidt.** AEI, group leader, Quantum Gravity and Unified Theories (AEI staff page). Two new level-2 / coaction papers with Duhr's group (H9, H10).
- **Not re-checked:** the Brown-Kleinschmidt ERC Synergy grant and Brown's FRS.

## People (verified affiliation, one hook each)

| Person | Affiliation (source) | Hook |
|---|---|---|
| Matija Tapušković | Oxford Math. Inst., Affiliate Researcher; CDF Corpus Christi (maths.ox.ac.uk) | His sunrise-via-relative-completion and Mellin-motive interests against Paper 61's Gamma(2) Bessel-moment periods |
| Axel Kleinschmidt | AEI, group leader (aei.mpg.de staff) | H9: level-2 equivariant iterated Eisenstein integrals as the coaction home for Paper 61's X_0(2) periods |
| Claude Duhr | Univ. Bonn, Director, Bethe Center (bctp.uni-bonn.de) | H5: does F_4's integrand, the (t,1,1,1) banana with K3 = E×E, explain #58 after momentum integration? |
| Pierre Vanhove | IPhT, Université Paris-Saclay (arXiv:2603.03183 affiliation) | F_n = ∫dp of the 2D banana: Paper 63's ladder is a momentum-integrated version of his 2D sunset family |
| Stefan Weinzierl | Mainz (H6 coauthor list; affiliation not re-checked, so drop it if strict) | H6: test the CY-to-curve correspondence on AESZ #58 |
| David Broadhurst | Open University (not re-checked) | The Ising/Bessel moments at t=1 are his; Paper 63's F_n(1) = c_{n,0} |
| Jonas Matuzas | Vilnius University (Zenodo record) | H1: compare his X_0(24) elliptic curve for three-electron Hylleraas with our three-electron chain/triangle K3 and elliptic pieces |
