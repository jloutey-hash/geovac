# Papers index — status map

One row per paper. This is the newcomer's map of the corpus; the agent-facing loading
guide lives in CLAUDE.md §6, and per-claim verification tiers live in
[`docs/claims_register.md`](../docs/claims_register.md).

**If you read only five things:**
1. `synthesis/geovac_field_guide.tex` — what GeoVac is, as a story (10 pp)
2. [`docs/claims_register.md`](../docs/claims_register.md) — every headline claim + its verification tier + falsifier
3. `group3_foundations/Paper_7_Dimensionless_Vacuum.tex` — the S³ equivalence (the theoretical foundation)
4. `group1_operator_algebras/paper_38_su2_propinquity_convergence.tex` — convergence of the true-window Camporesi–Higuchi truncations to the round-S³ triple (state-space GH; unconditional for the commutative factor, and for a fixed matrix factor C(S³)⊗M_k at the same rate — a band-limited gauge field's truncated spectrum converges, its metric convergence is open) <!-- gvc:wh1-p38-gh-convergence -->
5. `group4_quantum_computing/paper_14_qubit_encoding.tex` — the headline computational result

## Status legend

| Status | Meaning |
|:-------|:--------|
| **KEYSTONE** | Load-bearing identity paper — the framework stands on it |
| **ACTIVE** | Current and accurate; on-topic reference |
| **OBSERVATION** | Honest empirical/structural observation; interpretive derivation explicitly NOT claimed |
| **GUARDRAIL** | Proven negative result that constrains future approaches (read before working in its domain) |
| **PARTIAL** | Carries an in-place Status note descoping part of its claims; surviving content stated in the paper |
| **DESCOPED** | Main theorem withdrawn/corrected in place (2026-06-09 hardening pass); paper documents the corrected state |
| **DRAFT** | First draft, not yet hardened |
| **HISTORICAL** | Archived — superseded or orphaned; content remains a valid record |

## QA status by target

This is internal quality status: what the `/qa` gate last established. It is separate from the paper
status above. **PASS** is the publish bar. **RESEARCH-GRADE** means the last full or claim-impact QA
run found no open LARGE defects: safe to keep building on, not yet publication-clean. SMALL defects
are fixed on sight; any that cannot be are listed in `docs/qa/<target>.debt.md`. Definitions are in
[`docs/qa/criteria.md`](../docs/qa/criteria.md). Compute the current state with
`python debug/qa/check_cert_staleness.py`; do not trust this table over the tool.

| Target | Papers | QA status |
|:-------|:-------|:----------|
| trunk | 0, 1, 7, 32, 38 + group3 synthesis | NOT RESEARCH-GRADE — FULL #11 (v5.17.17) found 5 LARGE, remediation in progress; graph→S³ re-pricing carried through FULL #10–#11 |
| group1 | 29, 39, 40, 42–50, 52, 53 + group1 synthesis | OWED |
| group2 | 8, 11, 12, 13, 15, 17, 19, FCI-A, FCI-M, 58, 59, 60, 62 | OWED — He retirement, Paper 11 label, LiH −8.0585 (v5.20.6) |
| group3 | 18, 22, 24, 31, 54, 55, 56, 57, 61 + group3 synthesis | OWED |
| group4 | 14, 16, 20, 23 + group4 synthesis | OWED |
| paper_63 | 63 + group3 synthesis (ladder subsection) | FULL #6 (loop run 3, v6.19.0, 2026-11-25): every dimension 0 OWNER-LARGE after one code guard gap was fixed and re-reviewed; RESEARCH-GRADE earned; coverage 15/15; not PASS, SMALL debt `docs/qa/paper_63.debt.md` |
| paper_58 | 58 + group2 synthesis, period ladder, field guide | /qa loop run 7 claim-search DELTA (v6.27.1, 2026-11-30, unseeded) = DEFECTS (surface only), **RESEARCH-GRADE earned** (0 OWNER-LARGE; 4 SURFACE-LARGE fixed and converted to C16/C25); FULL certifying run not yet fired; coverage 0/12; SMALL debt `docs/qa/paper_58.debt.md`. Runs 1-6 ended at off-ramps |
| paper_59 | 59 + group2/group3 syntheses, period ladder, field guide, Avery reading map (Paper 59 blocks) | FULL run 5 (v6.14.2, 2026-11-24, unseeded, loop run 5) = FAIL (surface only), remediated; **RESEARCH-GRADE earned** (0 OWNER-LARGE in every dimension; SURFACE-LARGE restatements in other documents fixed and converted to C16 p59-run5-l5-surfaces / -full-c9 / -full-critic / -full-c7); PASS not earned; coverage 19/22; SMALL debt `docs/qa/paper_59.debt.md` |
| paper_60 | 60 + group2 synthesis (Paper 60 block) + Avery reading map | /qa loop run 4 (v6.27.4-v6.27.6, 2026-11-30) = claim-search DELTA #2 DEFECTS (SMALL only), **RESEARCH-GRADE earned** (0 OWNER-LARGE, 0 SURFACE-LARGE at the second L5; the first L5's 1 OWNER-LARGE + 3 SURFACE-LARGE fixed and converted to C16/C25); L3 scoped the H2 advantage to one estimate at the self-consistent energy (outer energy search unpriced); FULL not fired; coverage 2/12; SMALL debt `docs/qa/paper_60.debt.md`. Run 3 (v6.27.2) = OFF-RAMP 1, settled in v6.27.3: with the Pauli 1-norm on both sides LiH's standard posing is about 2.2x cheaper at matched accuracy (one geometry, one basis, sigma only; a stated cost model; not encoding-independent) and H2's Avery form is cheaper per estimate at the self-consistent energy at every orbital count measured, the outer energy search unpriced and the standard CI up to 8 mHa lower (record 2026-11-30_avery_symmetric_cost). Previous: /qa loop run 2 claim-search DELTA #2 (v6.17.0, 2026-11-24, unseeded) = DEFECTS (surface only), **RESEARCH-GRADE earned** (0 OWNER-LARGE; 1 SURFACE-LARGE, the Avery map, fixed and converted to C16; DELTA #1 before it fixed 1 OWNER-LARGE + ~25 SURFACE-LARGE); FULL certifying run not yet fired; coverage 2/12; SMALL debt `docs/qa/paper_60.debt.md`. Previous: FULL #3 (v6.8.9) = FAIL |
| paper_62 | 62 + group2 synthesis (water block), period ladder, group4 synthesis (bibitem) | /qa loop run 1 (v6.27.7-v6.27.9, 2026-11-30/12-01, unseeded) = claim-search DELTA #1 DEFECTS (surface only), **RESEARCH-GRADE earned** (0 OWNER-LARGE; 4 SURFACE-LARGE fixed and converted to C16: Paper 14's count restatement, the stale website page, two 'design rule' labels, the C25 ceiling statement). Along the way: L0b fixed 8 owner families and retitled the paper; L1 ran 4, 1, 0, 0; the L3 off-ramp (hydrogen fluoride's canonical Pauli counts depend on a rotation inside degenerate orbital pairs) was resolved under the PI's delegation by record SA, HF restated in C2v-symmetry-adapted orbitals. FULL not fired. Before that, L0b fixed 8 owner families (retitled "Slater-Type Bases Against cc-pVDZ"; the Slater DZP is on cc-pVDZ's contraction pattern with water-tuned polarization) and L1 ran 4, 1, 0, 0. Coverage 0/20; SMALL debt `docs/qa/paper_62.debt.md` |
| paper_8 | 8 + group2 synthesis (Paper 8 footprint) | /qa loop run 1 (v6.27.11, 2026-12-01) = OFF-RAMP 1 after L1 round 1, no verdict: Eq. sw_exact's prefactor is dimensionally inconsistent and thm:failure's LiH number rests on it (PI decision); L0a/L0b/round-1 owner fixes applied; coverage 0/46; debt `docs/qa/paper_8.debt.md` |
| group5 | 2, 28, 30, 33, 51 | NOT RESEARCH-GRADE — FULL #1 (v6.5.0, 2026-11-07) = FAIL, remediated (owner LARGE in P28/P30/P33/P36/P41/P51/P2; self-check 2 rounds); coverage 300/300; a FULL #2 or claim-search DELTA owed; debt `docs/qa/group5.debt.md` |
| group6 | 26, 27, 34, 35, 36 | OWED |
| synthesis | field guide + group syntheses | OWED |

## Synthesis (`synthesis/`)

| File | Status | One-liner |
|:-----|:------:|:----------|
| `geovac_field_guide.tex` | **KEYSTONE** | The "what is GeoVac" document — packing puzzle → spectral triple → periods → forced/free seam |
| `group1_operator_algebras_synthesis.tex` | ACTIVE | Narrative of the math.OA arc (Papers 29–49) |
| `group3_foundations_synthesis.tex` | ACTIVE | Narrative of the foundations arc (Papers 0–31) |
| `group2_quantum_chemistry_synthesis.tex` | ACTIVE | Narrative of the chemistry arc (natural geometries; Papers 58–60, 62) |
| `group4_quantum_computing_synthesis.tex` | ACTIVE | Digest of the qubit-Hamiltonian resource results |
| `group5_qed_gauge_synthesis.tex` | ACTIVE | Digest of the gauge / QED papers |
| `group6_precision_observations_synthesis.tex` | ACTIVE | Digest of the projection taxonomy and precision papers |
| `period_ladder.tex` | ACTIVE | The door for periods and Feynman-integral readers: molecular integrals sorted by the class of number they produce, from the hydrogen sphere to the banana integrals; restates Papers 7, 18, 58, 59, 61, 62, 63 and the atlas, no claims of its own |

## Group 3 — Foundations (`group3_foundations/`)

| Paper | Status | One-liner |
|:------|:------:|:----------|
| 0 `Paper_0_Geometric_Packing.tex` | **KEYSTONE** | The packing axiom; matched scale κ = −1/16 (an Observation, not derived); nodes are quantum numbers |
| 1 `paper_1_spectrum.tex` | **KEYSTONE** | Spectral graph theory; O(N) eigenvalue methods |
| 7 `Paper_7_Dimensionless_Vacuum.tex` | **KEYSTONE** | S³ conformal equivalence, 18 symbolic checks (ten limiting-case/definitional/non-discriminating); graph→S³ convergence a WALL — most-cited paper in the corpus |
| 18 `paper_18_exchange_constants.tex` | ACTIVE | Transcendental taxonomy; master Mellin engine M1/M2/M3 |
| 22 `paper_22_angular_sparsity.tex` | **KEYSTONE** | Potential-independent angular sparsity theorem (underwrites the Pauli scaling) |
| 24 `paper_24_bargmann_segal.tex` | **KEYSTONE** | π-free HO lattice on S⁵; HO rigidity; Coulomb/HO asymmetry (7 catalogued, 5 standing); Kustaanheimo–Stiefel lift |
| 31 `paper_31_universal_coulomb_partition.tex` | **KEYSTONE** | Universal vs Coulomb-specific (A/D) split of the spectral triple |
| 54 `paper_54_tensor_product_two_body.tex` | ACTIVE | Two-body selection rules from the tensor-product triple; radial coupling NOT forced |
| 55 `paper_55_periods_of_geovac.tex` | ACTIVE | Periods of the Mellin sectors: pure-Tate / level-4 cyclotomic mixed-Tate |
| 56 `paper_56_tannakian_substrate.tex` | ACTIVE | Tannakian/cosmic-Galois reconstruction at finite cutoff (5,864 bit-exact residuals) |
| 57 `paper_57_forced_free_seam.tex` | ACTIVE | forced/free catalogue (entries and counts: `docs/forced_free_seam.md`; doors: `docs/atlas.md`); P5 packing-reachability = the consolidated F/C label (98.3% is an internal-consistency check, not an independent discriminator) |
| 61 `paper_61_bessel_moment_periods.tex` | ACTIVE | Number-theory tower of the three-center ERI (companion to Paper 59): Legendre/Γ(2) modular family + in-domain CM Γ-value fibres (Chowla–Selberg), X₀(2) home + conductor-4 (ℤ[i], G=β(2)) arithmetic, resurgent-Lambert reading; Bessel-moment period algebra — Wronskian W₀D⁻², quadratic relations B=πΩ forcing the *monodromy* into Sp₄(ℤ) (Galois in Sp₄(ℂ)); cosmic-Galois bridge ↔ Paper 56; closed form open. Cert OWED (post-dates last /qa) |
| 63 `paper_63_density_graph_ladder.tex` | ACTIVE | The density-graph ladder: every exponential-orbital integral with Coulomb or Slater-geminal kernels is a derivative of the 1s Yukawa integral of its graph (<!-- gvc:p63-dictionary-module -->when its momentum integrand converges absolutely, with a centre per orbital, it lies in the 1s D-module as a distribution in the centres, for s-type orbitals as a function; for s-type trees on the one-scale slice its holomorphic period is at or below the 1s rung, and on it for n <= 8 when nonzero, proved; the fibre's order bound and its attainment proved in Paper 63's stated scopes (Coulomb kernels, one free scale, 3 <= n <= 8: fingerprint weights, or centre derivatives of degree at most two with Pi != 0, and one tree with Pi = 0; the order bound also at every s-type Slater weight), other computed cases observed); trees of n densities = Legendre ⋆ equal-mass banana, checked for n = 2..5 (n = 2 elliptic, 3 K3, 4 CY3 = AESZ #58, 5 nothing new); Coulomb ring of three drops (one slice), geminal triangle sits with the chain (K3); stated as a bounded conjecture with P3e-2 as its test |

## Group 1 — Operator algebras / NCG (`group1_operator_algebras/`)

| Paper | Status | One-liner |
|:------|:------:|:----------|
| 29 `paper_29_ramanujan_hopf.tex` | ACTIVE | Hopf graphs are Ramanujan; graph-RH is a finite-size statement |
| 32 `paper_32_spectral_triple.tex` | **KEYSTONE** | The GeoVac spectral triple; Connes axiom audit; §VIII case-exhaustion [CONDITIONAL; converse withdrawn] + non-selection results (proof-by-argument) |
| 38 `paper_38_su2_propinquity_convergence.tex` | **KEYSTONE** | **Unconditional** state-space GH convergence of the true-window truncations (commutative factor; 2026-06-10); Fejér-kernel bound (4/π)·log n/n (dual-Coxeter; 2/π on the unit S³) [INTERNAL THEOREM + MEASURED], a kernel constant — a tapered amplitude gives O(1/n) [INTERNAL THEOREM] |
| 39 `paper_39_tensor_propinquity_convergence.tex` | ACTIVE | Tensor-product convergence (two focal lengths) |
| 40 `paper_40_unified_propinquity_convergence.tex` | ACTIVE | State-space GH convergence of the commutative factor for compact connected semisimple Lie groups -- unconditional for SU(2) (constant (2/π) log Λ/Λ in its Casimir variable, Paper 38's 4/π per n), general G conditional on the spin-window decomposition; whether the Fejér-moment constant is group-independent is OPEN (re-tiered 2026-11-03) |
| 42 `paper_42_modular_hamiltonian_four_witness.tex` | ACTIVE | Tomita–Takesaki modular structure on truncated SU(2): finite 2π period closure, automatic for the posited integer-spectrum generator (no finite-cutoff four-witness identification; O0 open). §11 = Krein (3,1) carrier extension, absorbed from the archived Paper 43 |
| 43 `paper_43_lorentzian_extension.tex` | **ARCHIVED 2026-09-28** | Tombstone. Krein (3,1) carrier extension, absorbed into **Paper 42 §11** (`sec:lorentzian_closure`). Both headlines withdrawn (finite period closure automatic; its 1/π² is the posited β = 2π/κ_g squared). See the Archive table below and `docs/retired_papers.md`. |
| 44 `paper_44_lorentzian_operator_system.tex` | ACTIVE | Lorentzian operator-system substrate; prop = 2 |
| 45 `paper_45_lorentzian_propinquity.tex` | **DESCOPED** | Main theorem withdrawn (K⁺ seminorm ≡ 0, annihilation theorem); spatial statement unconditional; product-carrier S³×S¹ convergence rebuilt in the action-seminorm framework (2026-06-10, signature-agnostic) |
| 46--49 | **ARCHIVED 2026-09-14** | The strong-form Lorentzian tail. Moved to `archive/`; see the Archive table below and `docs/retired_papers.md`. Paper 45 stays: it is descoped but load-bearing (five healthy dependents, including Paper 38). |
| 50 `paper_50_cft3_partition_function.tex` | ACTIVE | Closed-form Hurwitz re-derivation of the Klebanov–Pufu–Safdi F-theorem values on S³ and S⁵ from the continuum spectra (the truncation does not enter); orthogonal log 2 / ζ(3)/π² split (M3-ring / M1×M3); wedge-entropy degeneracy count |
| 52 `paper_52_category_iii_correspondence.tex` | **ARCHIVED 2026-09-29** | Tombstone. "Category III" positioning paper; its thesis (GH convergence as the mechanism producing boundary CFT data) failed: the KPS values are a continuum computation the truncation never enters. Surviving not-holographic remark lives in **Paper 50**. See the Archive table below and `docs/retired_papers.md`. |
| 53 `paper_53_disk_propinquity.tex` | ACTIVE (rebuilt 2026-09-29) | State-space convergence of the flat plane's spectral truncations via a positive squared-window reconstruction (rate γ₁Λ^−½; [INTERNAL THEOREM] on the named state classes, canonicity open); disk-with-cone left open (the earlier disk obstruction was a float artifact at ρ = R) |

## Group 2 — Quantum chemistry (`group2_quantum_chemistry/`)

| Paper | Status | One-liner |
|:------|:------:|:----------|
| 8–9 `Paper_8_Bond_Sphere_Sturmian.tex` | **GUARDRAIL** | Sturmian structural theorem: in the single-n D-matrix model a shared-p₀ single-center encoding is R-independent (the genuine cross-n basis is outside it; Paper 60's two-centre Sturmian CI binds) |
| 11 `paper_11_prolate_spheroidal.tex` | ACTIVE | H₂⁺ to machine precision via spectral Laguerre |
| 12 `paper_12_algebraic_vee.tex` | ACTIVE | Algebraic V_ee (Neumann expansion) |
| 13 `paper_13_hyperspherical.tex` | ACTIVE | He at 0.022% raw / 0.020% with the cusp tail (still above exact); fixed-k hydrogenic CI with He's physical Hamiltonian at 1.88% (n_max=7, zero parameters; continuum-incompleteness floor). The earlier "graph-native 0.216%" added a non-physical one-body graph hop and is withdrawn [retracted 2026-09-25: he-graph-native-hop-headline] |
| 15 `paper_15_level4_geometry.tex` | ACTIVE | H₂ at 96.0% D_e (molecule-frame hyperspherical; inner hyperradial wall not converged) |
| 17 `paper_17_composed_geometries.tex` | ACTIVE | Composed geometry: LiH R_eq 5.3%; the production molecular architecture |
| 19 `paper_19_coupled_composition.tex` | ACTIVE | Balanced coupled builder; PK-free cross-center V_ne |
| `paper_fci_atoms.tex` | ACTIVE | He/Li/Be FCI benchmarks |
| `paper_fci_molecules.tex` | **GUARDRAIL** | Concatenated atom-centred bases give LiH no equilibrium (R-independent one-electron blocks; measured negative) — why this arc took natural geometry |
| 58 `paper_58_abelian_residue.tex` | ACTIVE | The l-selection sparsity is an atomic-sector property (abelian residue: of the per-center angular labels only the axial m-rule is forced cross-center); exact-arithmetic census (ERI row counted, (AA|BB) decided) + two-centre integral classes and operator orders + NaH NOCI binding |
| 59 `paper_59_elliptic_bessel_moment.tex` | ACTIVE | The radial core of the three-center ERI (XY|XZ) = an elliptic Bessel moment (momentum space), the curve two linked two-center densities give (the two-center exchange class shares it and still closes term by term in the two-center seed set); the integrated value leaves the two-center class as a function of the bond angle, assuming its constants linearly independent; the $D_2=0$ slice's PF operator **proved irreducible** (Fourier–Laplace of an irreducible connection, exact-integer monodromy); transcendental closed form open. The modular/cosmic-Galois structure + the Bessel-moment period algebra are now in the companion Paper 61; the rungs beyond are Paper 63 |
| 60 `paper_60_sturmian_secular_quantum.tex` | ACTIVE | The isoenergetic generalized-Sturmian secular equation read as a quantum algorithm: **metric-free standard eigenproblem for atoms** (eigenvalues = energies, pure-number matrix, block-encoding 1-norm grows more slowly than the matrix dimension (~K^0.82 fitted on K=74-164, helium; local slope FALLING to 0.766 by K=514 -- not a stable exponent), an advantage strongest under the fixed-l_max growth rule and paid for by an accuracy floor bracketed at 6.47-6.62 mHa — the paper quotes the bracket, not a single value — validated on He single-config −2.847 = textbook variational), novel vs prior QC (both documented cost risks absent); Shibuya–Wulfman metric returns for molecules in the fixed-R posing (a fixed-S posing is metric-free but converges far worse) = the conditioning frontier (better than L² on the s-sector at the basis size measured, intra-center = I; raw growth with basis is BREACHED as of v5.11.0 — a band-Toeplitz preconditioner bounds cond flat, reaching water's A₁ block when aligned to the symbol's null direction (the band alone, unrotated, is worse than no treatment), on s-sector shared-scale bases at M=2 and on water's bent A₁ block, collinear open) |
| 62 `paper_62_water_equal_size_slater.tex` | ACTIVE | Water at 24 functions, own validated CCSD(T): a Slater DZP on cc-pVDZ's contraction pattern (polarization tuned on water) is 41 mHa below cc-pVDZ (29 SCF) at the same Pauli count in canonical orbitals and +5% 1-norm; against ANO-R1, the best of three other published same-size Gaussian bases (pre-registered SZ), the margin is 17.1 mHa; the framework's fixed-exponent kits (hydrogenic Z/n, one-scale Sturmian) lose by 0.2 to >1 Ha, the hydrogenic loss being the fixed node structure; a pre-registered scale ladder with every O exponent set on the free atom lands 3 mHa below cc-pVDZ at five exponents (p split carries 0.90, transfer 0.52, both held); the one non-monotone rung diagnosed (3d passenger + cancelling HF pieces). Matched accuracy depends on the Gaussian family: in the cc-pV family (pre-registered MA, GO) aug-cc-pVDZ (41 fns) is still 8 mHa short of the Slater DZP at 9.2x the Pauli terms; in the ANO family (pre-registered AM, AM1 missed) a 35-function ANO-R2 truncation is 6.2 mHa below it at 4.7x the terms and 2.3x the 1-norm on 68 vs 46 qubits, so the measured contracted-basis matched-accuracy cost is at most 4.7x; crossing between 24 and 35 fns not located; frozen natural orbitals cut from cc-pVTZ (pre-registered FN, GO) reach it on 18 active orbitals vs 23 at 0.37x the terms and 0.59x the 1-norm (Gaussian side only compressed; water's own MP2 amplitudes; semicanonical counts). Second molecule (pre-registered HS, GO): hydrogen fluoride built the same way, Slater DZP 59.5 mHa below its re-optimized cc-pVDZ at 19 functions (0.69 SCF), same Pauli count in C2v-symmetry-adapted orbitals (record SA, a second-route confirmation for the Gaussian bases; canonical counts depend on a rotation inside degenerate pairs), aug-cc-pVDZ still 24 mHa short at 8.8x the terms and 2.7x the 1-norm (ANO not run). Third system (pre-registered HR, STOP): on the H6 ring the Slater DZP is only 3.5 mHa ahead at 30 functions and cc-pVDZ+TZpol (48) beats it, so the matched-accuracy margin is not general; degenerate orbitals make canonical Pauli counts rotation-dependent; ring-momentum labels give 2 more Z2 and 4.4x fewer terms, site labels fewer after truncation. Hydrogen torus (pre-registered TR, GO): the winding around the hole is exact and gives the extra Z2 (2/4/5 even N, 2/3/4 odd), the winding around the tube leaks as (r/R)^|dm| in the thin limit, and the both-windings labelling keeps a fixed fraction of the terms (observation). Squashed ring (pre-registered SQ, GO): the ring momentum dies at an order counted in advance, including wrap-around orders at odd N. Caps: one geometry/method per molecule; ladder and kits water only; water-tuned DZP still 34 mHa lower than the best atom-set rung (21.7 once the 3d is set on the atom's correlated energy, Dunning's rule; pre-registered SL-3d GO, water 19.0 mHa below cc-pVDZ, 4.7 above ANO-R1); not a lattice result. Cert OWED (new 2026-10-31) |

## Group 4 — Quantum computing (`group4_quantum_computing/`)

| Paper | Status | One-liner |
|:------|:------:|:----------|
| 14 `paper_14_qubit_encoding.tex` | **KEYSTONE** | The headline: N_Pauli = 27.90 × Q, exactly linear in qubits across 35 molecules; 51×–317× vs Gaussian baselines at equal qubits (not matched accuracy), 76× vs cc-pVDZ at Q = 30 vs 36 |
| 16 `paper_16_periodicity.tex` | **KEYSTONE** | Periodic table recast in S_N representation theory (irrep plus empirical shell occupancy; maps onto, does not predict) |
| 20 `paper_20_resource_benchmarks.tex` | ACTIVE | Resource benchmarks, FCI PES, pip install |
| 23 `paper_23_nuclear_shell.tex` | **KEYSTONE** | Nuclear qubit Hamiltonians; Fock rigidity theorem stated and applied (classical, prior art; cross-group hub) |

## Group 5 — QED / gauge / SM (`group5_qed_gauge/`)

| Paper | Status | One-liner |
|:------|:------:|:----------|
| 2 `Paper_2_Alpha.tex` | **OBSERVATION** | K = π(B+F−Δ) matches 1/α to 4.8×10⁻⁷ (the cubic's root to 8.8×10⁻⁸); B = 42 is an S³ scalar-sector Casimir trace; combination rule labeled an **Observation**, never derived; expected chance count Np ≈ 10 in a 1.92×10⁹-formula search (12 mechanisms eliminated); Hopf-fibration reading scoped (rotation grouping, one centre) |
| 28 `paper_28_qed_s3.tex` | ACTIVE | Periods of Dirac spectral sums on S³: T9, parity and χ₋₄ theorems; ζ(3) complementarity (Theorem 5); S_min and S^(3) in closed form, realized depth ≤ k−1 through four loops; the multi-loop sums are defined on a vertex model, and the ground-state zero and the 1.084 magnetic-moment ratio are model statements; heat trace / spectral action moved to Paper 51, graph-native QED to Paper 33 (narrowed 2026-11-07) |
| 30 `paper_30_su2_wilson.tex` | ACTIVE | Wilson lattice gauge theory on the label graphs: on the scalar graph the plaquettes (4-cycles) are independent, so SU(2) and compact U(1) are exactly solvable and ⟨W⟩ carries no confinement information; compact U(1) on the Dirac Rule-B graph is compatible with compact U(1) and discriminates no dimension (absorbed Papers 41 and 25's Wilson dictionary) |
| 33 `paper_33_qed_selection_rules.tex` | ACTIVE | Selection rules of the physical vector-photon vertex on S³ (Spin(4) representation theory, two exact routes; the ground state couples, V(a,a) ≠ 0, Ward–Takahashi exact), with the eight rules scored on the scalar and Dirac graphs, in the vertex model and with the physical vertex; the 1+6+1 partition does not survive; pendant-edge value and α_z identity kept (rebuilt 2026-11-07) |
| 51 `paper_51_gravity_arc.tex` | ACTIVE | A convergent discrete replica derivative on the spinor cone (Theorem L6, new); two-term exactness of the Camporesi–Higuchi spectral action on S³ and S³×S¹ (Chamseddine–Connes; alternative proof); G = 3π/(φ(1)Λ²) from the rank-4 trace, agreeing with the entropy route (induced gravity, prior art); J-blindness |

## Group 6 — Precision / observations (`group6_precision_observations/`)

| Paper | Status | One-liner |
|:------|:------:|:----------|
| 26 `paper_26_entanglement.tex` | ACTIVE | Correlation and entanglement carried by V_ee; basis-intrinsic sparsity; hub migration |
| 27 `paper_27_entropy_projection.tex` | **KEYSTONE** | Entropy as projection artifact; EP-2b HO zero-entropy rigidity RETRACTED v5.0.0; block-entropy scaling |
| 34 `paper_34_projection_taxonomy.tex` | ACTIVE | **Living catalogue**: 28 named projections — where physics enters the graph |
| 35 `paper_35_time_as_projection.tex` | ACTIVE | π enters exactly at temporal compactification (Matsubara); falsifiable prediction |
| 36 `paper_36_bound_state_qed.tex` | ACTIVE | Leading one-loop hydrogen Lamb shift assembled from standard expressions (1052.19 MHz, −0.534%; not a GeoVac computation, S³ never enters); Uehling double-count erratum; Coulomb-Sturmian Bethe logarithms (2P, 3D reproduced; 2S not converged); two-loop negative |

## Archive (`archive/`) — HISTORICAL, load on request

| Paper | Note |
|:------|:-----|
| 3 `paper_3_holography.tex` | Holographic machinery partially retracted |
| 4 `Paper_4_Universality.tex` | Proton-radius claims overtaken by measurement; kernel absorbed into Papers 34/35 |
| 5 `Paper_5_Geometric_Vacuum.tex` | Early synthesis |
| 6 `Paper_6_Quantum_Dynamics.tex` | Valid tool paper; citation-orphan in the corpus |
| 10 `paper_10_nuclear_lattice.tex` | Early nuclear draft |
| `paper_18_exchange_constants_v1.tex` | Superseded by current Paper 18 |
| 21 `paper_21_geometric_vacuum_synthesis.tex` | Superseded by the two group syntheses |
| 52 `paper_52_category_iii_correspondence.tex` | **Archived 2026-09-29.** Positioning thesis withdrawn (the boundary CFT data is a continuum computation; GH convergence does not produce it). *Survives* (in Paper 50): the short not-holographic remark (no bulk, no dictionary). |
| 43 `paper_43_lorentzian_extension.tex` | **Archived 2026-09-28.** Both headlines withdrawn. *Survives* (in Paper 42 §11): Krein carrier, (4,6) axiom audit, period closure [SYMBOLIC], six-witness by construction, chirality-parity HS orthogonality. |
| 46 `paper_46_strong_form_lorentzian_propinquity.tex` | **Archived 2026-09-14.** Strong-form construction descoped (degenerate seminorm). *Survives:* Lemma 3.2, the degeneracy diagnosis. |
| 47 `paper_47_two_rate_hybrid_convergence.tex` | **Archived 2026-09-14.** Propinquity arrow descoped. *Survives:* the norm-resolvent arrow and the three-carrier identification. |
| 48 `paper_48_krein_ms_bridge.tex` | **Archived 2026-09-14.** Metric-level theorems open pending a repair the register records as closed. *Survives:* the bridge's categorical design. |
| 49 `paper_49_oslpls_strong_form_bridge.tex` | **Archived 2026-09-14.** Λ inheritance descoped. *Survives:* the cocycle-deficit / TICI algebra. |
| 25 `paper_25_hopf_gauge_structure.tex` | **Archived 2026-11-07** (merged). K as a lattice-gauge invariant, Δ as vacuum polarization and F as a photon partition function withdrawn; S⁵ material not carried. *Survives* in Paper 30 Sec. 4.2–4.3 (Wilson/graph-Hodge dictionary, n_max = 3 spectra) and Paper 2's Hopf-scope section (rotation vs chiral-factor grouping, one-centre fibre). |
| 41 `paper_41_rule_b_wilson_u1.tex` | **Archived 2026-11-07** (merged). The 3D/4D reading, "permanent confinement" and the Polyakov-rate resolution withdrawn. *Survives* in Paper 30 Sec. 2.3 and Sec. 5 (compact U(1) on the Rule-B graph, compatibility only). |
