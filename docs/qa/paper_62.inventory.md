# Paper 62 claim inventory and source notes

Started 2026-11-30 (/qa paper_62 loop run 1). The L0a source notes below grade every prior-art sentence; the L0b
rows follow once written.

## L0a source notes (2026-11-30; one Opus citation reviewer, web; 42 bibitems: 32 external, 10 internal)

Counts: 36 CORRECT, 5 OVERSTATED (all fixed at L0a, below), 0 WRONG, 1 UNREADABLE (avery2006 "several scales";
attribution deleted).

**Fixed at L0a (PM verified each against the reviewer's quoted source text):**
- stark2025 (l.188-196): integrals are on a grid **under the resolution-of-the-identity approximation**, not "directly"
  -> added. The -0.2558 Ha (Table 3, HBCI, TZ, HF), frozen core, and "no mean-field energies" are confirmed.
- avery2006 (l.432): "the remedy the Sturmian literature names is several scales" not found at source (book unread)
  -> attribution deleted. The one-shared-k description (l.367) is standard and stays.
- reinhardt2011 (l.958): compares symmetry-adapted vs symmetry-broken HF on H_{4n+2} rings (minimal Slater 1s), carried
  to VMC/DMC; not site vs ring labels -> re-described.
- forster2021 (l.1013): TZ3P/QZ6P add polarization to ADF TZ2P/QZ4P with exponents not optimized; "correlation
  consistent" only "for simplicity" -> removed from the atom-optimized-recipe precedent, stated separately.
- lesiuk2015 (l.1020): the quote is a concluding remark, truncated; no same-size STO-vs-GTO FCI/CCSD(T) table ->
  "who conclude", full quote incl. "at least among those available to us".
- koridon2021 (l.1035): measures the 1-norm under localization/optimization, not the Pauli count -> "orbital
  rotations change the 1-norm"; the count's rotation dependence rests on the paper's own H6-ring measurement.
  Criteria row 2's premise corrected the same way.

**CORRECT (one line each):** avery2017 background; dunning1989 JCP 90, 1007 (both quote fragments match; cc-pVDZ water
24 functions); mcmurchie1978; stewart1970; purvis1982; raghavachari1989; crawford_projects (Projects #5/#6, STO-3G water
case); slater1960; jordan1928; trenev2025 (Quantum 9, 1630; Table 5 row "46 | H2O | cc-pvdz | 107382"; frozen core
inferred from 46 qubits); ema2003 (JCC 24, 859; VB1-3; "a single d for B to Ne" holds for VB1 only); rico2004 (forces,
not correlated energies); helgaker1997 (orientation only); nemec2010 (Fig. 4: STO TZP ~45% more functions than 6-311G
at HF; "tuned for density-functional work" is a gloss of ADF "general-purpose"); magoulas2022 (H6 cc-pVTZ, FCI
-3.410069, CCSD error 4.424 mEh -> CCSD derived); bravyi2017tapering; stair2020 (published JCP 153, 104108); renner1934;
encinosa2022 (Physica E 146, 115558; "curvature" a gloss; slopes are ours); ollitrault2025 (MP2 FNO for QPE; frozen
core and semicanonicalization not in the source, so "following Ollitrault" covers the FNO strategy only); jensen2014;
weigend2005; zobel2020 (+ correction JCTC 17, 3233); pritchard2019; manrique2020; picozzi2026. Internal: paper22,
sl_record, ma_record, hs_record, hr_record, tr_record, sq_record, sz_record, am_record, fn_record all exist
(scale_ladder_3d record named at l.622 also exists).

**Search notes:** "no qubit-resource comparison between the two families" is worded as a search result; arXiv:2608.02119
(Deb & Prasannaa 2026, re-optimized Gaussian MSTO-kG vs 6-31G/cc-pVQZ qubit and gate counts) is not STO-vs-GTO and
reports no Pauli counts, so it does not break it. Persson-Taylor sentence already hedged as unread and uncited.

**Open SMALL notes (to debt):** ema2003 "a single d for B to Ne" is VB1 only; nemec2010 "tuned for density-functional
work" is a gloss; ollitrault2025 covers the FNO strategy, not frozen core/semicanonical; stair2020 bib gives arXiv only.
