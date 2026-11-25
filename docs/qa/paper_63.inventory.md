# Paper 63 claim inventory

Owner: `papers/group3_foundations/paper_63_density_graph_ladder.tex`. Written by `/qa paper_63` loop run 1 (2026-11-25).

## L0a source notes (2026-11-25)

Two fresh Opus citation reviewers read the primary sources (49 external bibitems plus the uncited Roothaan/Ruedenberg credit). The PM verified every non-CORRECT row against the source; verdicts below are the PM's.

**Avery (checked by the PM against the monograph's pre-publication LaTeX source, the 2017 draft on local disk; the published version's chapter numbering may differ):**
- Chapter "Molecular integrals from hyperspherical harmonics" (draft Ch. 9):
  - The momentum form J = 4π∫dp p⁻² ρ̃ρ̃′ for repulsion between densities.
  - One-centre densities expanded exactly in 2k Sturmians, with coefficient matrices "large but very sparse".
  - Two-centre densities expanded in 2k Sturmians on both centres via a linear system in the 2k overlap matrix, solved as the series 1−W+W²−…
  - That expansion is "an approximation rather than an exact equality" with coefficient matrices that "are not sparse".
  - At S<4, 1+W is ill-conditioned by overcompleteness, cured by phasing out the smallest eigenvalues, a procedure the book credits to avery2013.
  - All of the paper's route description is CORRECT.
- Two statements were OVERSTATED:
  - "treat exactly these integrals" was fixed to "the multicenter repulsion integrals, two linked densities". The program treats two-density repulsion integrals, not three- and four-density trees or rings.
  - The abstract tagged the "reaches the genus-zero class" reading [PRIOR ART]. It now reads "in our reading".
- The "App. B" pointer of avery_avery_4center could not be confirmed (the chapter body was unreachable, HTTP 403). It was repointed to the monograph's molecular-integrals chapter.
- The AQC papers themselves (avery2013, avery_avery2015, avery_avery_4center) are UNREADABLE in body. Their metadata is confirmed, and the avery2013 abstract confirms 2k-Sturmian density expansion.
- The absence claim was narrowed to "a reading of the monograph's chapter on molecular integrals".

**Rejected reviewer findings (verified false):**
- lim_tu_yu2026 "WRONG": the PM read the PDF, and its App. A.3 eqs. (43)–(44) carry the following, so the paper's sentence is CORRECT:
  - c₃,₀ and c₄,₀ as L-values, with BBBG credited (footnote 3);
  - c₆,₀ = 108π²L(f₂₄.₆.ₐ.ₐ,4), checked numerically only;
  - the determinants D_k for k = 5, 7, 8 as 2×2.
- "not sparse" UNREADABLE/overstated: book Ch. 9 says it verbatim. It is CORRECT and was restored.

**Fixed (OVERSTATED / WRONG, verified):**
- Broadhurst 2009 random-walk credit, placement section: the holomorphic periods are random-walk generating series (checked here); Broadhurst's credit is the links to Bessel moments and CY equations.
- Padhy 2017: five specific four-electron integrals with unlinked r_ij, not all four-electron correlated integrals.
- Bloch–Vanhove: cited only as treating the equal-mass sunrise; the claim that it is "special in the literature" was not confirmed in the source.
- PPR 2004: priority for momentum-space IBP on the tetrahedron, extended by PKP 2009 (two loci).
- chen2026fourier: a method paper, so "production code" became "dedicated code" (two loci).
- Roothaan 1951, Ruedenberg 1951, Ruedenberg–Roothaan–Jaunzemis 1956: now cited (Crossref-verified); the genus-zero gloss is marked as this paper's reading.
- Bibliography titles corrected: Monkhorst–Jeziorski, Bourjaily et al., Bönisch et al.

**UNREADABLE, logged (not assumed correct):**
- Beukers–Heckman (Levelt rigidity content).
- Braess 1995 ("upper bound in a weighted norm").
- Kutzelnigg 1994 (that "the cusp sets" the e^{−b√n} law; the law itself is confirmed).
- Bailey 1936 (confirmed through BBBG only).
- cydb (confirmed through Gegelia–van Straten).

**CORRECT (read at source):** broadhurst2022kites, bbbg2008 (Eqs. 30, 33), brown2015coaction, brown2009periods, blochvanhove2015 (l.1023, 2111), fresansabbahyu2023, aesz2005 (#58, #39), gegelia_vanstraten2024 (Tables 3, 6), almkvist_zudilin2007, matuzas2026, matuzas2026cyclic, zhou2022, vanhove2014, monkhorst_jeziorski1979 (content), fromm_hill1987, remiddi1991, chetyrkin_tkachov1981, laporta2000, pkp2009, moriello2020, hidding2021, liu_ma2023, hehre1969, weniger2005, psi4_2020, ppr2004, davydychev_delbourgo1998, nickel1978, rajantie1996, preti2018.

**SMALL bibliography nits (to the debt file):**
- weniger2005: journal reference missing.
- nickel1978: title missing.
- vanhove2014: published version.
- brown2015coaction: published version.

## L0b sentence inventory

(filled by the L0b pass)
