# Paper 0 -- SMALL debt (`/qa paper_0`)

Logged by loop run 1 (2026-12-04). Not fixed under the edit bar (no LARGE opened the unit). Pre-fix line numbers.

## From L0a (sources)
- l.46, l.772: the bound lambda_max <= 2 d_max is textbook (Anderson-Morley 1985; Brouwer-Haemers Cor. 3.9.2); add the cite.
- l.933-937: Barut and Kleinert also introduced SO(4,2) (not only transition probabilities); copy fix.
- `\bibitem{paper18}` is never cited.
- Optional: B-H section pins (1.4.4, 1.4.6); Kac "(no. 4, part 2), 1-23".

## From L0b (inventory)
- S2 l.207-209, l.236: "necessitates isotropy ... circles", "Isotropy requires a circular shell" vs the notes' "motivates ... one of several ways" (W2).
- S3 l.418-419: "traces back to two sources" vs l.435-436 "orientability supplies no additional factor".
- S4 l.981-984: "regardless of whether one arrives at it through operator theory or geometric packing" presupposes the packing reaches the algebra (contradicts l.364-368).
- S5 abstract l.43-45, l.539-542, l.825-830, l.968-970: label set / diagonal Casimir carries no [PRIOR ART] credit (Paper 7 item 1: Pauli 1926, Bargmann).
- l.104 heading "Strong claim: angular quantum numbers" -> "angular count".
- l.376-380 "as do all rotationally symmetric quantum systems" -> SO(3)-symmetric.
- l.777 grid identification: add "(on the binary default)" (W9; Paper 7 wording).
- l.796 "argmax l = 27 at n_max = 70" has no pinning test (hand-check agrees).
- l.800 "The approach is not monotone": name the subject (C_sat,n; lambda_max itself rises).
- l.954 "This separation is a feature of the construction, not a limitation": delete.
- l.590 Paper 15 96.0%: owner's "R_e,min = 0.3 bohr grid, not converged" dropped.
- l.841: kernel test scope "(n <= 4, general n Fock's)" dropped (carried at l.547).
- l.1036: Paper 17 5.3% is the l-dependent PK variant.
- l.1040: Paper 15 HeH+ 93% is "a non-variational over-binding".
- Missing tier tags: abstract wall sentence [WALL]; Conclusions [SYMBOLIC PROOF] / [OBSERVATION].
- Step 1: two points on a circle of radius d0 at chord d0 are 60 degrees apart (not antipodal).
- Conclusions l.1015-1023: "as Gaunt-coupled channel labels in the hyperspherical ..." -- at Level 3 only l is a channel label.
## From L1 round 1 (post-fix line numbers)
- l.544 "The graph's node set is exactly the label set" (Level 1 para): add "spinless" (vertex set is spin-doubled).
- l.686 isospectral para: "richer than a list of eigenvalues" unbacked; Level 2 carries only m selection rules.
- l.806: the n_max = 4000 value is pinned by `test_paper1_block_spectrum.py`, but the sentence names only `test_lattice_spectrum.py` for the samples; fix the pointer.
- l.914 linear-spacing [OBSERVATION]: body-backed [SYMBOLIC PROOF] (upgrade candidate).
- l.210 Axiom 2 lists hexagons as anisotropic; its own Note calls hexagonal close-packing a way to implement isotropy.
## From L1 round 2
- Intro "What is new here ... and the observation that this angular sector recurs": labelling hyperspherical channels by partial waves, molecular channels by per-electron (l, m), prolate states by m is standard practice; only the recurrence inside this series is the paper's.
- Sec. V lead "the full geometry of each system separates into ... an angular cross-section labeled from the set counted here": at Level 2 the eta part carries a separation index; at Levels 3-4 the Hamiltonian is a coupled-channel expansion, not separated.
- Abstract K_vac clause sits under the sentence's [INTERNAL THEOREM] tag with "matched, not derived" in words but no [OBSERVATION] tag (W5).
## From L3 code review (183 tests pass, 0 LARGE)
- l.783 lambda_max -> 8 cites test_trunk_qa_kappa / test_paper7 (finite-n windows; a limit near 7.96 would pass); add `tests/test_lattice_spectrum.py` (n = 20000 to 1e-6).
- x* = 0.386488: the closed form 1 - 2/(2+2^{1/3}) is asserted only as a literal in test_paper1_block_spectrum.
- Decorative side checks: test_area_count_matches_independent_so3_count reads back `range(-l, l+1)`; test_trunk_qa_kappa hard-codes the Chebyshev amplitude 1/2; test_trunk_qa_c2_delta's 1/16 is a literal (Paper 2's).
- W5 scope: Omega(0)^-4 = 1/16 on the unit S^3 is Z-independent while the matched scale goes as Z^2; the coincidence is at Z = 1 (one clause).
## From L5 (owner read + family search)
- Paper 0 l.394 "not uniquely forced by the two axioms" (Sec. IV): -> "not forced" (l.117 fixed).
- Paper 0 l.633 "the composed fiber bundle is a product of manifolds": Paper 17 says semidirect (ltimes).
- Paper 0 Sec. VI c^2 definition drops "of cos chi" (NIT).
- Surface, SMALL (paper bodies; not front door): Paper 18 l.132-142 "Axiom 2 forces states onto isotropic shells"; Paper 18 l.3023 cites Paper 0 Sec. II for -(n^2-1) (it is not there); Paper 18 l.3045 "Wigner 3j symbols---rational numbers ... \cite{loutey_paper0}" (Paper 0 has no 3j; they are square roots of rationals); Paper 18 l.3406 "Z-universality noted in Paper 0" (stale); Paper 13 l.1377-1381 recurrence "to the extent each geometry retains that symmetry---the pattern identified in Paper 0"; Paper 15 l.1437 "discrete lattice principle of Paper 0"; Paper 23 l.169 "packing counting rule ... HO shell degeneracies"; Paper 16 l.822 "packing of nodes on the discrete S^3 lattice"; Paper 24 l.78-82 "edges from angular-momentum selection rules"; atlas door 1 owner column "Paper 0 `sec:angular`" (owns only the 2l+1 count).
- NITs: Paper 27 l.405/1206 n^2, 2n^2 without caveats; Paper 31 l.83 "packed lattice of quantum-number labels"; Paper 32 l.4392 "Z_2 already consumed by spin"; Paper 57 l.331 "Peter--Weyl regime of the Paper 0 packing axiom"; Paper 57 l.713 stale Paper 0 bibitem title; Paper 16 l.1023 year 2025; group1 synthesis l.1966 "Wigner-symbol couplings are exact rationals"; "packing exponent" naming (group3 synthesis l.1638, Papers 29, 32, 57, 18).
- Paper 0 Sec. II l.220 ("Concentric shells with area-proportional counting is the simplest realization") and l.226 ("constitute the full set of assumptions") omit linearly spaced radii, which the body (l.466, l.916) says is required; Scope "provides" item l.873 attributes 2l+1 to "uniform-density isotropic packing" alone.
- group3 synthesis: "the packing axiom" (singular) at l.180, l.1597, l.1756 (Paper 0 has two axioms plus choices); taproot framing l.52-53, l.1345 ("made physical by the Fock projection"); abstract l.39 "the lattice's nodes are exactly the labels" (Paper 0 now says the spinless node set).
## From the return to L1 (rounds 3-5)
- Abstract l.40: the l-block / non-convergence sentence sits under the [OBSERVATION] tag (body: [INTERNAL THEOREM] / [WALL]); "the exact S^3 label set" drops "truncated at n_max".
- Sec. V lead + Intro: "the full geometry of each system separates into ... radial and an angular cross-section": exact separation holds at Levels 1-2; Levels 3-4 are coupled-channel expansions.
- Sec. V Level 2: "separation parameter ... reduces to l" vs "separation index whose node count correlates with l only in the united-atom limit" (two descriptions; the eta node count = l - |m| of the united-atom state at every R in the standard correlation diagram). Check against Papers 11/12 before rewording.
- Sec. V recurrence: "(the full SO(3) survives)" does not separate Level 1 from Level 3 (total L conserved at L = 0).
- Level 5 "is a fiber bundle" unhedged vs Level 3 "has the form of a fiber bundle".
- Conclusions: tier tags (the "does not rest on the graph Laplacian" sentence sits under the recurrence [OBSERVATION]; the n / factor-2 paragraph carries no tag).
## From the second L5 owner read (0 OWNER-LARGE)
- Conclusions LiH 5.3% / 6.9%: Paper 17 discloses the PK barrier-width formula was chosen among four candidates against LiH R_eq (not a blind benchmark), while Paper 0 says "benchmarked against exact and experimental values".
- Sec. V.A "with its degeneracy 2l+1 and selection rules---appears, in full or in part": Paper 0 counts neither selection rules; 2l+1 occurs only at Level 1.
- Intro lead-in "the others rest on further identifications": the Series-significance item rests on the cited owner papers.
- Table II row 4 / abstract omit Paper 15's gerade constraint (l1 + l2 even). NIT.
## From the second L5 family search (0 OWNER; surface items outside Paper 0's ownership or SMALL)
- **Out of scope, flagged to the PI:** group6 synthesis l.101-106 "Layer 1 is the bare combinatorial graph ... its spectral data are integers" (the hedge sits in a parenthetical); its owner wording is Paper 34 Def. layer1 l.128-134 ("Its spectral data are integers or half-integers"). Graph spectra are algebraic (Paper 0 Sec. VI). Belongs to a Paper 34 / group6 run. **Fixed 2026-12-04 (v6.27.21, PI-approved)** + C16 `layer1-spectral-data-integers`; CLAUDE.md Sec. 4 item fixed the same commit.
- Paper 57 abstract l.69 "The GeoVac framework produces ... the (n,l,m) label set and its SO(4) Casimir spectrum"; P5 "forced = derivable from {Paper 0 + ...}" (Paper 57 body l.112 is correct). Paper 57's run.
- W6 wording (energies "follow from n^2 - 1 through the energy shell" without Fock's kernel fixing p0 = Z/n): Paper 11 l.119-120; Paper 18 l.193-195, l.3036; Paper 31 l.91-94; Paper 24 l.85-87 (NIT). Paper 17 l.77 has the right form.
- Paper 18 l.3037-3039 lists kappa among the quantities "in this derivation" of the Rydberg ladder; heading "Two routes to the value of kappa" and label eq:kappa_derived (framing).
- Paper 18 l.2785-2789 "s = 2 N_init from Paper 0's binary initialization": Paper 2 says "s = 4 is chosen"; Paper 0 links N_init to no exponent.
- Edges as selection rules: Paper 34 l.111-113 ("edges from selection rules, eigenvalues that predict atomic and molecular spectra"); Paper 57 l.471; group3 synthesis l.951.
- Field guide l.157-161: "This graph's nodes are exactly the labels" after a spin-doubled (n,l,m,s) graph (spinless).
- "Paper 0 packing axiom" as a forcing premise: forced_free_seam.md l.19 (F definition); Paper 32 l.4585, l.4823-4827 (the latter contradicts thm:ko_dim_non_selection); Paper 57 l.346.
- period_ladder.tex l.81-83 "entries, degeneracies and coupling coefficients ... integers or rationals" (couplings are square roots of rationals; owner Paper 18 obs:pi-free).
- Outside the families: Paper 35 l.177-180 calls the Fock-projected Coulomb operator distinct from one with the same spectrum (n(n+2), shifted); group3 synthesis l.1104-1105 "a source of calibration pi in the Coulomb sector" (calibration-pi layer withdrawn 2026-10-19).
- Test name `tests/test_trunk_qa_kappa.py::test_bridge_matching_eight_is_two_times_coordination_not_fock_jacobian` still uses "Fock Jacobian" (body already says Omega^4); `test_paper7_gegenbauer_coupling.py` rename test asserts only n = 3 (general n covered by test_s_wave_amplitude_is_one_half).
- **PI-only:** CLAUDE.md Sec. 4 prime directive: "The quantum number labeling (n, l, m), the per-shell degeneracy 2l+1, the selection rules from Gaunt integrals, and the channel structure are combinatorial invariants derived from the packing construction (Paper 0)" -- Paper 0 derives only the 2l+1 count; n is an Observation; Gaunt rules and channel structure are not in Paper 0. **Fixed 2026-12-04 (v6.27.21, PI-approved).**
- Carried from `trunk.debt.md`: `tests/test_lattice_spectrum.py:166` 591-cutoff guard accepts a too-high C_sat (+0.5); matrix rows missing for block spectrum, C_sat, 591 scan, argmax, dim ker = n_max.
