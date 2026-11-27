# Failed Approaches — full ledger

> The complete, unabridged CLAUDE.md §3 table, moved here **verbatim** on
> 2026-09-01 during the CLAUDE.md compaction. Nothing in this file was
> rewritten, shortened, reordered or dropped.
>
> **Why the move.** §3 is the append-only ledger of negative results
> (§13.5: never deleted or modified). Over time 93 per-sprint rows accreted
> alongside its 29 standing *category* rows, and §3 grew to 58 KB — 26% of a
> file loaded into every session and every sub-agent dispatch. §13.11 rule 3
> already named those rows technical debt. The record is preserved by
> relocation, not by deletion: **this file is the record.**
>
> CLAUDE.md §3 retains the category table and a name+count index of every row
> below, so an agent still sees each dead end by name and follows one pointer
> for the reasoning.
>
> **Adding a dead end:** append the full row HERE, and its name+count to the
> §3 index. Refinement (re-verification, HARD/SOFT, clustering) goes to
> `docs/walls/register.md`, which points back at both.

---

| Category | Count | Key Lesson |
|:---------|:-----:|:-----------|
| LCAO / single-S³ molecular encoding | 3 | Graph Laplacian kinetic energy is R-independent; need natural geometry where separation occurs |
| PK modifications (projector, spectral, self-consistent, R-dependent, l-dependent on 2D) | 6 | PK provides coordinate-space exclusion that angular projectors categorically cannot replicate; PK is the irreducible cost of composed-geometry factorization |
| Cusp treatments (alpha-only, graph absorption, θ₁₂-adapted basis) | 3 | Cusp is 2D in (α, θ₁₂); 1/r₁₂ is an embedding exchange constant; Schwartz extrapolation is the correct approach |
| Inter-group antisymmetry (node exclusion, fiber bundle, spectral) | 3 | Antisymmetry requires shared coordinate system; composed geometry factorizes into incompatible coordinates |
| Full N-electron radial solvers (adiabatic, coupled-channel, 2D variational) | 3 | Adiabatic overcounts D_e; coupled-channel numerically unstable; 2D gives unbound D_e; angular basis is the bottleneck |
| Polyatomic coupling (Z_eff partition, classical repulsion, lone pair at Z_eff>4) | 3 | Orbital-level exchange coupling needed; lone pair Slater integrals unphysical at high Z_eff |
| Geometric elevation (blow-up, Lie algebra, S³×S³) | 1 | min/max boundary is physical; per-ρ diagonalization structurally irreducible |
| Diagnostic arcs (eigenchannel rotation, spheroidal compression, enhanced Z_eff, midpoint origin) | 4 | Various; see CHANGELOG.md |
| l_max convergence via 2D solver (variational_2d in composed pipeline) | 1 | l_max divergence is structural to PK/composed architecture, NOT from adiabatic approximation. 2D solver produces identical R_eq drift (+0.15-0.22 bohr/l_max) as adiabatic. Single-point energy also diverges, violating variational bound. l_max=2 is optimal. |
| Sturmian CI (Coulomb, generalized) | 2 | Coulomb improves atomic FCI but Lowdin 1-norm inflated 2.8-4.5x; generalized loses within-config flexibility at larger basis; neither bypasses PK ceiling |
| TC Jastrow in adiabatic hyperspherical solver | 1 | TC replaces multiplicative V_ee (O(R) in angular eigenvalue) with first-derivative G_ang (O(1)); adiabatic separation requires V_ee as multiplicative operator; ~46% error; TC needs direct variational/FCI framework, not adiabatic. |
| TC in second quantization (composed qubit pipeline) | 1 | TC qubit Hamiltonians plateau at ~3.4% across n_max=2..5; standard FCI converges 5.3%→2.0%. Original benchmark used qubit-space diag (false positive). Cusp is energy-evaluation problem, not wavefunction problem. See CHANGELOG v2.9.0/v2.9.2 and `feedback_tc_correction.md`. |
| TC 2D variational cusp correction (basis doubling) | 3 | Three attempts failed (R sin(α) basis worsens, sin(α) negligible, [H,r₁₂]=0 identically). TC similarity transform succeeds non-monotonically at γ=0.11 — finite-basis correction, not true cusp removal. |
| TC angular gradient for l>0 orbitals | 1 | Adds 2.66× Pauli terms for 0.01 pp accuracy. Cost/benefit >100×. Radial-only is optimal. |
| TC angular-gradient ERI assembly (2026-08-30) | 1 | Sharper than the cost/benefit row above: the angular term contributes **nothing physical**. At He n_max=2 it adds 26 entries beyond radial-only and **all 26 violate L_z conservation**, impossible for a rotationally invariant u(r12) — a bookkeeping error, not a poor trade. Deliberately NOT filtered: the violations are the only detector, and masking them would hide whatever the same mis-assignment does to entries that land in a *valid* M_L sector. Radial pass fixed the same day (107 nonzeros, 0 violations). **Extended to the composed level 2026-08-30:** LiH composed adds **78, all 78 violating**, so Paper 14's angular-gradient resource multipliers (2.66x/2.31x/2.67x, total 4.49x) were withdrawn rather than re-measured. The convention control is load-bearing -- the composed ERI is chemist-ordered (m_a+m_c == m_b+m_d); the block-level physicist rule reports 126 violations on the *clean* tensor. See `tests/test_tc_angular.py` + `debug/qa/{delta4,stage4_ledger}_notes.md`. |
| Coupled composition (cross-block ERIs replacing PK) | 1 | Cross-block ERIs add 2.56× Pauli, 2.30× 1-norm; 29% FCI error. PK is NOT redundant in 2Q for composed basis (single-center framework lacks two-center h1). See CHANGELOG Track CB v2.0.37. |
| Single-center nested molecular LiH | 1 | R_eq 33.7% error; single Z can't represent both core and bond length scales. Track DF Sprint 4. |
| Two-center charge-center nested LiH | 1 | 48.2% energy error; truncated basis cannot represent 1s² core off-center. Track DF Sprint 4B. |
| Heterogeneous nested (per-pair Z_eff) | 1 | Löwdin orthogonalization destroys Gaunt sparsity (1711 vs 120 Pauli, 14× inflation). Track DF Sprint 5. |
| Fock energy-shell self-consistency for He | 1 | k²=−2E over-constrains 2-electron problem; SC 12.8%/5.1% vs variational 1.9%/1.6%. Single parameter insufficient for two electrons. Track DI Sprint 2. |
| SM-running origin for Δ = 1/40 (Paper 2 alpha) | 6 | Six tracks ruled out SM-running origin for Δ=1/40. Positive byproduct: Δ⁻¹ = g_3^Dirac(S³) = 40 exactly. See CHANGELOG Phase 4H. |
| Schwartz-tail hot-node patch on He Z=2 graph-native CI (CUSP-2) | 1 | Schwartz tail correction worsens accuracy; 0.20% floor is small-Z graph-validity-boundary artifact (Z_c≈1.84), not cusp. Z=10 sign flip confirms. See `cusp_rediagnosis.md`. |
| Energy graph for V_ee on S³ (Paper-12 analog search) | 1 | Pair-state graph dense (47%); cross-shell denominators don't close. Wavefunction graph diagonalizes 92-94% on its own; cusp concentrated on (1s,1s). See CHANGELOG v2.9.1. |
| Darwin+MV for He/Li/Be 2p-doublet improvement | 1 | Both 2p states share l=1; Darwin=0 for l≥1; MV cancels in splitting. Residual 66-211% errors trace to multi-electron SS/SOO. Tier 3 Track T8. |
| Balanced + frozen-core PES for second-row molecules | 2 | NaH/MgH₂ overattract monotonically at n_max=2; frozen [Ne] hides core screening from cross-center V_ne. Limited to first-row for PES. Sprint 7a v2.19.4. |
| Single-constant graph-to-continuum QED projection (C×F₂→α/(2π)) | 1 | C×F₂ grows with n_max, doesn't converge to α/(2π). Different diagrams need different projection scaling; topology-dependent. C_VP/C_SE ≈ 3/29 sub-percent stable across n_max=3,4,5. See CHANGELOG Sprint GN-QED v2.26.1. |
| σ-vertex and direction-resolved vector QED on Fock graph (VQ-1..VQ-5) | 5 | Five tracks ruled out σ-vertex approaches to vector photon selection rules. The 4 missing rules require photon to carry (L,M_L) quantum numbers, not just spin matrices at the vertex. See `vector_qed_7of8.md`. |
| Co-exact mode q-labeling for SO(4) channel count / Ward / charge conjugation | 1 | Co-exact eigenvectors have right eigenvalues but wrong support (nearest-neighbor only); triangle inequality fails at high q. 5/8 selection rules maximal without vector photon bundle. See CHANGELOG. |
| Dirac-sector lift of Paper 2 α combination rule ingredients B, F, Δ | 3 | Three obstructions: B doesn't lift (zero mode forces (m−1)), F doesn't lift (Apéry Q-linear independence), Hopf-equivariant decomp doesn't produce B/F. ζ(3) emerges natively in Dirac sector. See CHANGELOG Phase 4I Tier 1. |
| Multi-focal spatial composition (Sprint HF, 2026-05-07) | 3 | HF-3/4/5 (recoil, Zemach, multi-loop a_e) all hit one wall: framework couples discrete labels cleanly but has no native composition theorem for multiple Fock-style projections. See `multi_focal_wall_pattern.md`. |
| Phillips-Kleinman cross-center barrier for second-row chemistry binding (2026-05-08) | 1 | NaH PES still descending after W1c+PK (0.357→0.305 Ha, 14.6% only). Wall structurally deeper than orthogonality. See `chemistry_arc_paused_w1c_residual.md`. |
| Screened-Schrödinger valence basis (h1 diagonal only, Track 3, 2026-05-09) | 1 | SV diagonal correction is R-INDEPENDENT; cannot affect R-dependent descent depth. Wall lives in cross-V_ne integration shape, not eigenvalues. See `feedback_diagnostic_before_engineering.md`. |
| W3 spectral-zeta calibration-data identification (Sprint W3, 2026-05-08) | 3 | CKM Wolfenstein candidate falsified by three follow-up tracks (PMNS, lepton mass, mechanical 21,448-form basis). Selection-bias fully attributable. WH7 NOT promoted. See `w3_spectral_zeta_candidate.md`. |
| Multi-focal Path C5 saturated basis (numerical-luck f closure, 2026-05-09) | 1 | f=0.278 was cancellation artifact at cond(S)=10^10. Production result f=0.286 (+3.4%) at cond(S)=400. Diagnostic-before-engineering inside sprints. See `multifocal_phase_d_production.md`. |
| Heuristic two-zeta screening for [Xe] core (CR67 + BBB93 Kr ratios, 2026-05-09) | 1 | Cs HFS goes from −47% to −90% (wrong direction). CR67 single-zeta fits non-faithful for outer shells. Needs full BBB93/KTT or self-consistent HF. See `z_scaling_cliff_cr67_fits.md`. |
| All-positive-coefficient single-zeta hydrogenic basis lacks radial nodes (Track 2 diagnostic, 2026-05-09) | 1 | Single-zeta hydrogenic R_nl has no radial nodes; real RHF outer-shells need negative-coefficient orthogonalization. Cliff onset K Z=19. BBB93 GO with eyes open. See `z_scaling_cliff_cr67_fits.md`. |
| Multi-zeta physical Na valence basis substitution (Sprint α-Multi-zeta + α-PES, 2026-05-23) | 1 | Step 1 algebraic differential −0.135 Ha sign-consistent; Step 2 FCI shift BIT-ZERO (Na 3s sits at i=5 in eigenspectrum, unoccupied). Layer-3 FCI invisibility. Architecture retained. See `sprint_modular_alpha_arc.md`. |
| Three-bucket M-Z partition (basis-closable cross-shift) FALSIFIED at NaH max_n=3 (2026-05-23) | 1 | 1/3 predictions pass; dominant NO IS bonding combination at max_n=3 but energetically unfavored. Framework can BUILD the right orbital but cannot energetically PREFER it. See `debug/sprint_f1_maxn3_predictions_test_memo.md`. |
| Kernel-shape substitution as W1c-residual closure (Sprint F2, 2026-05-23) | 1 | Multipole expansion bit-faithful (max diff 2×10⁻⁵ Ha, 6-10 OoM below wall). KERNEL-NOT-IT. Substantive finding: cross-block h1 architecturally absent — W1d named. See `debug/sprint_f2_cross_vne_kernel_memo.md`. |
| Single-particle Pauli orthogonality (rank-1 PK on bonding orbital) as W1e closure (Sprint F4, 2026-05-23) | 1 | Rank-1 PK saturates at 43% closure ceiling regardless of barrier magnitude. W1e is multi-determinant FCI correlation, not single-particle Pauli. See `debug/sprint_f4_bonding_pk_memo.md`. |
| Mean-field core-bonding J-K (explicit-core Hartree) as W1e closure (Sprint F5, 2026-05-23) | 1 | J-K = +1.12 Ha = 25.7% of wall (right sign, insufficient magnitude). W1e is deeper than Hartree-level core-bonding interaction. See `debug/sprint_f5_explicit_core_memo.md`. |
| Basis-level Schmidt orthogonalization of H 1s against Na [Ne] core as W1e closure (Day-1 diagnostic, 2026-05-23) | 1 | Projection mass Σ|S_c|² = 1.0×10⁻³ (0.1% of H 1s in [Ne] space); diagonal differential +8.6 mHa = 0.2% of wall. H atom far outside [Ne] amplitude at R=3.5. See `debug/sprint_w1e_schmidt_diagnostic_memo.md`. |
| [Ne] core correlation as W1e closure mechanism (Day-1 literature estimate, 2026-05-23) | 1 | Binding-relevant differential ~0.001-0.003 Ha across 3 literature anchors; 14-1000× below DEFER threshold. Cannot close 3.85 Ha wall. W1e is 6th instance of multi-focal wall pattern. See `multi_focal_wall_pattern.md`. |
| Basis enlargement to max_n=4 alone as W1e closure (Sprint F6, 2026-05-23) | 1 | 10.2% PES closure ceiling at max_n=4 (2-point gate overestimates 2.5×). Diminishing returns expected at max_n=5+. See `debug/sprint_f6_maxn4_nah_memo.md`. Methodological note: PES well depth at R_min is the load-bearing metric, not 2-pt differentials. |
| UV refinement to close α > 1 spinor SC gap (G4-4c week 2, 2026-05-29) | 1 | Recovery bit-identical 67.88% across N_0 = 120, 240, 480; the 32% gap is STRUCTURAL not numerical. **Structurally RESOLVED 2026-05-29 v3.19.0 (Track 5)**: closed-form slope $-(1/12)\cdot\alpha/(2\alpha-1)$ at α > 1 (Fursaev-Solodukhin spinor double-cover correction); 2.3% rel err vs measured. See `debug/alpha_gt_1_analytical_investigation_memo.md`. |
| Cutoff-function cure for IR over-count of $S_{\rm BH}$ at small Λ (G4-5c-IR-fix, 2026-05-29) | 1 | Three cutoff variants (Gaussian, polynomial, sharp) tested across six Λ; none achieves factor-2 gate at all Λ. The IR over-count is NOT a tail-suppression issue — substrate's tip(t) peaks at substrate-fixed UV scale t ≈ 0.05–0.1 (Λ-independent), so $r_h^2 \Lambda^2/3$'s Λ² scaling cannot be inherited at fixed substrate. Real cures: sub-leading bulk subtraction, substrate UV refinement, or $A_{\rm eff}$ rescaling. See `debug/g4_5c_ir_fix_S_BH_across_Lambda_memo.md`. |
| Attributing the G7/G4-2 Newton-constant factor of 2 to a scalar-vs-Dirac cone coefficient (2026-05-30) | 1 | WRONG: 2D Dirac and scalar cones share $(1/12)(1/\alpha-\alpha)$ — c=1 both, Fursaev-Miele 1996, and our own G4-4c discrete extraction (−1/12 bit-exact). The factor of 2 is instead a forced bookkeeping artifact (Wald: two-term-exact ⇒ pure Einstein ⇒ action-G ≡ entropy-G), living in a 4D-bulk vs factorized-2D×2D normalization mismatch; close it by convention audit, NOT by tuning the cone coefficient (the one piece confirmed not to carry the 2). See `debug/wald_forces_entropy_relation_memo.md`. |
| Scalar (periodic BC) conical-defect SC extraction at sprint scale (G4-3c-proper / T1, G4-4e, 2026-05-28/29) | 1 | Scalar gets only 28-66% of SC slope at sprint scale, while spinor extracts 99.4%. Scalar zero-mode breaks α ↔ 1/α symmetry on discrete lattice; spinor (anti-periodic, half-integer m) lacks zero mode and cancels UV-asymmetry. **Anti-periodic + half-integer is structurally essential** for clean discrete-substrate SC extraction. See `debug/g4_4e_bc_sectors_memo.md`. |
| Naive K_var/K_disk → 4(l_max+1)(l_max+2) saturation prediction (G4-4b-c, 2026-05-29) | 1 | Lattice spacing $a$ fixes finite S² mass $(n+1)^2/a^2$ at apex regardless of $r_h$; naive "all-modes-massless" limit unreachable on discrete substrate. CORRECT saturation: $K_{\rm var}(r_h \to 0) = K_{\rm cone}$ (cone-Dirac heat trace) bit-exact to 6+ digits. Discrete-substrate gravity has TWO scales: $a$ (substrate UV) and $r_h$ (warp). See `debug/g4_4b_c_asymptotic_free_memo.md`. |
| Small-t polynomial fit for Seeley-DeWitt $a_0$ extraction (G4-4d, 2026-05-29) | 1 | Naive polynomial fit at $t \in [0.02, 0.5]$ gives $a_0$ = 62 vs predicted 50 (off by 24%) due to UV-overshoot bias from T2 high-m azimuthal truncation. Sweet-spot approach at $t = 0.1$ recovers $a_0 = 1.992$ at 99.6%. Continuum extrapolation or multi-window methodology needed for sub-leading coefficients. See `debug/g4_4d_seeley_dewitt_memo.md`. |
| Naive $\phi(2)$ Mellin-moment prediction for $S_{\BH}$ cutoff dependence (G4-5d, 2026-05-29) | 1 | G8 naive prediction $S_{\BH}(f) \propto \phi(2)$ rejected at 65% deviation across Gaussian/sharp/polynomial cutoffs. Structural reframing: tip term lives at $\phi(0)$ Mellin moment (log-regulated), not $\phi(2)$. Sector-wise moment map: tip$\leftrightarrow\phi(0)$ / EH$\leftrightarrow\phi(1)$ / $\Lambda_{cc}\leftrightarrow\phi(2)$. See `debug/g4_5d_cutoff_dependence_memo.md`. |
| Bulk $\Lambda^4$ cosmological-constant extraction from 2D disk-Dirac alone (G4-5b, 2026-05-29) | 1 | The disk-Dirac $K^{\rm Dirac}_{D^2}(t) \sim 2A/(4\pi t)$ has only $1/t$ leading Mellin moment; the $\Lambda^4$ cosmological term emerges only in the 4D embedding $D^2 \times S^2$. 2D substrate gives $c_4 = 0.74$ vs naive 4D prediction 2.53 (ratio 0.29). Confirmed by G4-5c (4D extraction at 0.85 ratio at UV). See `debug/g4_5b_bulk_weyl_extraction_memo.md`. |
| v3.19.0 "Fursaev-Solodukhin spinor double-cover correction" mechanism attribution for Möbius α/(2α-1) (task #26, 2026-05-29) | 1 | hep-th/9512134 is Preitschopf's "Octonions and Supersymmetry", not Fursaev-Solodukhin (fabricated arXiv ID). Correct spinor-on-cone paper is Fursaev-Miele 1996 which states spin 1/2 "resembles the scalar case" — no Möbius modification in published literature. Empirical Möbius match (task #25 sub-2% across 6 α) preserved; mechanism OPEN. See `debug/fursaev_solodukhin_1995_grounding_memo.md`. |
| Geometric-mean azimuthal as cheap UV cure for FD/Spec bracket (task #27, 2026-05-29) | 1 | GM is genuine bracket interior at every t (FD ≤ GM ≤ Spec, F6 bit-exact at α=1, edge ratio 2/π verified) but at t = a² lands at 355.9%, outside [50%, 200%] gate. Substrate refinement (a → a/2) is the real cure, not interpolation between discretization schemes. See `debug/g4_5a_geomean_azimuthal_memo.md`. |
| Single-axis N_φ-sweep for G4-6a refined A-coefficient extraction (2026-05-29) | 1 | A recovery DEGRADES with N_0 (+172.6% at N_0=60 → -18.9% at N_0=480) — opposite of expected convergence. Apparent "A signal" is finite-N_0 artifact from incomplete bulk α·K_disk subtraction. Single-axis substrate refinement does NOT close A coefficient extraction at production substrate values. See `debug/g4_6a_refined_v3_nphi_sweep_memo.md`. |
| Isotropic multi-axis refinement for A-coefficient extraction (2026-05-31) | 1 | Converges at O(a^{0.2}) at intermediate t — infeasible (10% precision requires a/14M). Per-mode Bessel correction overcorrects at t<1 (A is collective/topological, not per-mode). A = 1/(24π) supplied analytically by Theorem 1. See `debug/g4_6a_structural_closure_memo.md`. |
| soft_IR_frac → 1/(2α) as the Möbius α>1 "mechanism" (Route C, demoted by Sprint GD-2 t-audit 2026-05-29) | 1 | The Route C substrate-level "mechanism identification" (soft_IR_frac=1/(2α), sub-percent at t=1) is t≈1-tuned: (1−X)F drifts 0.31→0.59 over t∈[0.25,4], hits 1/2 only at t≈1. Demoted to a sweet-spot coincidence. The Möbius FORM (slope α/(2α−1)-shaped vs SC) is robust; the coefficient and soft-IR explanation are not. Mechanism OPEN. See `debug/sprint_gd2_moebius_t_robustness_memo.md`. |
| Spurious "sign discrepancy" Track α'' thread 9 (2026-05-29, RESOLVED same day) | 1 | The Track α'' thread 9 driver computed dΔ_K/dα = +0.052 at α=2 while v3.19.0 reported -0.0562 — flagged as a sign discrepancy. RESOLUTION: v3.19.0 convention is Δ_K(α)/(1/α-α) ratio, not derivative. Fresh spectral measurement using v3.19.0 convention reproduces -0.0562 bit-exactly. The two drivers measure different observables; substrate-level Möbius identification is supported. See Paper 51 §subsubsec:g4_5_v3_20_followon substrate-discretization-invariance paragraph. |
| Möbius α/(2α−1) as a continuum α>1 closed form (B4, 2026-05-29, RETIRES the open thread) | 1 | The Möbius FORM is a **finite-a substrate artifact**, NOT continuum physics. All prior robustness (GD-2/3/6: t-shape, azimuthal discretization, R) was at FIXED a≈0.05; the one axis never varied — radial continuum a→0 — is where it breaks. Clean spectral-azimuthal + a→0 extrapolation: at α=2,t=1 recovery climbs 0.675→0.919 (N_ρ=200→3200) AWAY from Möbius 0.667 toward Sommerfeld–Cheeger 1.0, with (1−recovery)~√a exactly (ratio √2, cone-singularity signature). Continuum α>1 = plain SC continuation −1/12. No exotic mechanism exists (FS attribution, Routes A/B/C, harmonic conjugate all found nothing because there's nothing). The α=1 replica (1/6, B1/B2) is unaffected — that's the smooth-apex O(a) case. See `debug/l6_b4_moebius_continuum_diagnostic_memo.md`. |
| Naive de-compactification of the finite-R Dirichlet disk (Paper 53 B3, 2026-05-29) | 1 | Taking R→∞ with the finite-R Dirichlet disk does NOT remove the boundary obstruction: the Markov–Cesàro ratio g=num/den is 0/0 at ρ=R (all modes vanish there), so g(R)≠f(R) regardless of f's decay — a construction artifact, not a function-content effect (collar error stays ~0.26 even where f(R−1)=5e−27). The fix is the boundaryless plane ℝ²_α directly via the 2D Bochner–Riesz/Hankel band-limit (no Dirichlet boundary). See `debug/b3_disk_backbone_memo.md`. |
| Species-II spatial fission-aperture discriminator (which-site entanglement frozen=non-binder / responsive=binder, 2026-05-30) | 1 | "Responsive vs frozen" was a LiH-only confound: MgH2 (4e, non-binder) is strongly RESPONSIVE, killing the binding reading; H2 (2e, binder) is FROZEN. The real variable is ≥2 active electron pairs (inter-pair correlation), not binding or fission topology. Spatial fission-aperture reading retired; superseded by the occupation-confinement coordinate (closed subshell = Fock-closure). See `debug/sprint_species_ii_aperture_memo.md`. |
| BW wedge entanglement entropy as Bekenstein-Hawking area law (BH-Phase0, 2026-05-31) | 1 | S ~ 2·log(n_max), NOT area law (R²=0.83 rejected). Boltzmann suppression concentrates probability on ground shell; BH entropy comes from spectral-action replica (Paper 51), not BW entanglement. See `debug/bh_phase0_entanglement_entropy_memo.md`. |
| Furnstahl IR extrapolation for E1 polarizability (2026-06-01) | 3 | Exponential, power-law, and combined models all extrapolate to 2-16 fm^3 (experiment 0.63). Multi-scale continuum response not amenable to single-scale IR correction. See `debug/sprint_cross_observable_nuclear_memo.md`. |
| Sturmian basis for deuteron polarizability with Minnesota NN (2026-06-01) | 3 | v1 grid-coarseness failure; v2 overbinds 20x (Minnesota is effective interaction for HO); v3 refit gives correct binding but alpha-unstable polarizability. Sum-over-states fragile for continuum response; LIT is the correct method. See `debug/sprint_cross_observable_nuclear_memo.md`. |
| LIT for deuteron E1 polarizability (2026-06-01) | 1 | Validated (bit-exact vs eigendecomp) but unhelpful — the +9.7% alpha_E error is from Minnesota (EWSR=152%>TRK), not the solver method. N_shells=2→3 bit-identical. See `debug/sprint_nuclear_tensor_product_memo.md`. |
| NaH Z_orb scan as chemistry-wall diagnostic (2026-06-01) | 1 | PES monotonically descending at all Z_orb ∈ {0.5–2.0}. NaH overattraction is W1e (multi-determinant FCI), not basis extent. Sturmian nuclear improvement does NOT transfer to the chemistry solver. See `debug/sprint_nuclear_tensor_product_memo.md`. |
| Resolvent (D²)⁻¹ for two-body Coulomb interaction (2026-06-01) | 4 | Four weightings tested (Laplacian, Dirac, uniform, 1/N); best Pearson 0.81 DECREASING with n_max. Mismatch is Fock projection conformal factor (Gegenbauer radial on S³ vs Slater in flat space), a function not a constant. See `debug/sprint_resolvent_two_body_memo.md`. |
| J_GV²=−1 as a forcing handle for the inner ℍ factor (Door 4c, 2026-06-01) | 1 | Over ℂ, ℍ and M₂(ℂ) are the same algebra (ℍ⊗ℂ≅M₂); the real-form distinction is an internal involution invisible to the combined J=J_GV⊗J_F (combined J²/signs/KO-dim bit-identical at n_max∈{1,2,3}). J_GV²=−1 admits but does not force ℍ — ℍ is a CCM literature import, not GeoVac-forced. See `debug/door4c_j_signtable_audit_memo.md`. |
| Gauged tensor-product spectral action (full double-sum gauge field) for two-body Coulomb radial weights (2026-06-03) | 1 | Angular selection rules recovered (Gaunt/m-cons/monopole, Paper 54 Thm 3); radial weights do NOT match Coulomb (Pearson 0.58/0.41, decreasing with n_max) — same Fock conformal-factor wall as the resolvent route. Spectral action gives metric, not Green's functions (Bochniak–Sitarz 2022 confirms). See `debug/paper54_two_body_forward_scoping_memo.md`. |
| Yukawa values in low-coefficient pure-Tate periods M1 ∪ M2 (Sprint Yukawa-PSLQ, 2026-06-03) | 1 | 162-cell PSLQ sweep (9 fermions × 3 transforms × 3 ceilings × 2 scales): zero hits at M ≤ 1000 against M1 ∪ M2 basis (basis sharpened by η-trivialization audit ruling out M3 on inner factor). Charged-lepton precision (8 digits at M_Z) honest at M=10. Empirical confirmation of Sprint H1 Yukawa non-selection theorem and Class 1 calibration-data classification. See `debug/sprint_yukawa_pslq_memo.md`. |
| Hopf-tower-to-representation extension as shortcut for forcing N_gen = 3 (Sprint Read 2 scoping, 2026-06-03) | 1 | Naive identification "same 3 (associativity wall) gives both 3 algebra factors and 3 generations" fails on representation theory: in the standard CCM SM rep every generation contains fields from ALL three algebra factors, so the two 3's are different. Multi-year deep wall stands as named (Direction 2 packing-reach NO-GO); no sprint-scale handle. See `debug/sprint_read2_n_gen_scoping_memo.md`. |
| W1e chemistry corrections as outer-factor M1/M2/M3 periods (Sprint W1e period-class, 2026-06-04) | 1 | 0/11 W1e correction terms (NaH F4/F5/F6 sprints) identify with low-coefficient M1, M2, or M3 at audit ceiling 100 or permissive 10⁶; independent random-rational null gives 0/50 on M2/M3. Wrong by structure, not precision: M3 lives at k=1 vertex-parity, W1e has zero vertex-parity content. W1e is the chemistry-side analog of the H1 Yukawa non-selection theorem — calibration-data tier (Paper 18 §IV.6 chemistry-side analog), categorically disjoint from outer-factor periods. See `debug/sprint_w1e_period_class_memo.md`. |
| Propinquity-derived Trotter bound at production parameters (Sprint Trotter propinquity, 2026-06-04) | 1 | Paper 38 GH-rate γ_{n_max} lifted via Childs-Su Duhamel + N_active-linearity gives a single-particle Lipschitz-distortion heuristic estimate of truncation error, not a rigorous bound; overshoots ε/2 budget by 3-4 OoM at production n_max=2 for LiH/BeH₂/H₂O at ε=10⁻³; LiH first becomes feasible at n_max≈5000 (computationally inaccessible). Uniformly looser than naive Suzuki-Trotter at production parameters. The 4/π M1 master-Mellin signature appears only in the (loose, non-binding) truncation budget. Tightening = multi-step research (sharper L_H from multipole structure; sharper L2 Stein-Weiss on low-harmonic subspace), not sprint-scale. See `debug/sprint_trotter_propinquity_memo.md`. |
| DMRG-on-FCIDUMP closes W1e on NaH (Sprint R3-B falsifier, 2026-06-07) | 1 | DMRG=FCI at finite sector dimension (NaH balanced n_max≤3, FCI dim ≤784): PES bit-identical to P4 baseline at every R, no interior minimum, monotone over-attraction into small R persists both n_max=2 and n_max=3 and under post-bug-fix Path B convention (W1e-Projection-Audit 2026-06-07). W1e is at the projection step from continuous Level 4 adiabatic+PK to second-quantized (h1, eri, ecore) integrals for SECOND-ROW chemistry, NOT at the determinant-expansion level — wall localized at the Hamiltonian-specification level. The bug fix raised the true overattraction depth at R=2.5 by +1.3 Ha; qualitative verdict unchanged. See `debug/sprint_{r3b_dmrg_nah_falsifier,w1e_projection_audit}_memo.md`. |
| LiH composed qubit FCI binds (R3-A diagnostic, 2026-06-07) | 1 | LiH **composed** qubit FCI gives monotone-descending PES across R ∈ [2.5, 5.0] bohr; no interior minimum. The CHANGELOG v3.56.0 2.82% R_eq comes from `ComposedDiatomicSolver.LiH_ab_initio` (CONTINUOUS Level 4 multichannel adiabatic + PK), NOT from qubit FCI on the FCIDUMP-exported integrals. Composed structurally lacks cross-block coupling (no inter-block V_ne or cross-block ERIs); its electronic energy is R-independent and only V_NN(R) varies → monotone descent. **2026-06-07 W1e-Projection-Audit correction: the original claim "LiH composed AND balanced" was wrong about balanced** — R3-A used a Path B convention that triggered a V_NN-double-count bug in the balanced corrector. Under the correct convention (or after the 2026-06-07 fix), balanced LiH binds at R_eq = 3.015 bohr with D_e = 0.158 Ha (2.4× over-binding vs continuous, but bowl-shaped). Composed row stands; balanced LiH retracted from this dead-end row. See `debug/sprint_{r3a_dmrg_lih,w1e_projection_audit}_memo.md`. |
| Existing engineering kwargs close LiH over-binding (LiH kwarg sweep, 2026-06-07) | 1 | 11 kwarg combinations tested on balanced LiH. 8 give bit-identical energy to baseline because `multi_zeta_basis`, `screened_valence_basis`, `screened_cross_center`, `pk_cross_center` are gated on `Z_nuc_center >= 11` and silently no-op for first-row; `cross_block_h1=True` makes LiH 16× over-bound (F3-style "bonding without Pauli repulsion" failure). Cheap engineering arsenal exhausted for first-row chemistry-accuracy. See `debug/lih_kwarg_sweep_log.txt` and `debug/sprint_w1e_audit_and_mvs_chemistry_open_2026_06_07_memo.md`. |
| Explicit-core HF closes NaH binding (Sprint B.1, 2026-06-07) | 1 | 12-electron RHF SCF on explicit [Ne] core NaH (30 qubits, 15 spatial orbitals at max_n=2 on Na + max_n=3 effective on bond block; DIIS + density damping + level shift) gives monotone descent into small R; 5/7 R points converge, 2 SCF-bistable in the bond-formation region. LiH HF cross-check binds at R_eq = 3.015 with D_e = 0.158 Ha — methodology validated; NaH negative is structural, not an SCF artifact. **Frozen-core projection is NOT the chemistry-accuracy wall**; un-freezing the [Ne] core does not close NaH binding. Combined with W1e-Projection-Audit + LiH kwarg sweep + F1–F6 history, the chemistry-engineering arc is empirically exhausted at second-row. See `debug/sprint_b1_nah_hf_verdict_memo.md`. |
| W1e closure via off-diagonal cross-block h1 WITHOUT orthogonalization (SO(4)-breaking diagnostic, 2026-06-07) | 1 | Per-sub-block h1 eigenvalue analysis on LiH+NaH balanced (5–6 R points each) identifies W1e as a non-orthogonality / Gaunt-sparsity tension in the per-sub-block hydrogenic basis. Diagonal cross-V_ne contribution is correct (~−Z_heavy/R on H sub-block, exact for both LiH and NaH across R sweep). Off-diagonal inter-block coupling needed for binding requires Löwdin orthogonalization, which destroys Gaunt sparsity (14× Pauli inflation per Track DF Sprint 5). **The W1e wall is structurally inseparable from the framework's qubit-encoding advantages** (angular sparsity Paper 22, gauge-network identification, Z₂ tapering schemes). Cross_block_h1 architectural extension (Sprint F3) demonstrated this: adding off-diagonal coupling on the non-orthogonal basis gives 16× over-binding on LiH. Closure within the framework's architecture requires accepting either binding-wall OR sparsity-loss; the framework chose sparsity. Cumulative dead-ends: F1–F6, Schmidt, core correlation, LiH kwarg sweep, B.1 explicit-core HF, R3-A/B DMRG. See `debug/sprint_so4_breaking_w1e_diagnostic_memo.md`. |
| Spectral action expansion has chemistry-side structural content at finite cutoff (Sprint spectral action expansion, 2026-06-07) | 1 | $S(D, \Lambda) = \mathrm{Tr}\,\exp(-D^2/\Lambda^2)$ on the M-vS-2-confirmed bit-exact chemistry Dirac (D = h₁) reduces BIT-EXACTLY to the trivial $\sum_k (-1)^k \mathrm{Tr}(D^{2k})/(k!\Lambda^{2k})$ Taylor series at large Λ. Verified across LiH (M=15), H₂ (M=10), NaH (M=10) at Λ ∈ [0.1, 100], rel. residual ≤ $10^{-15}$ for Λ ≥ 10. **No Chamseddine–Connes Seeley–DeWitt hierarchy emerges** — structurally forced by finite-dim $D$ having no UV divergence. PARTIAL: $\mathrm{Tr}(h_{\rm off}^2)$ (bond-coupling intertwiner Frobenius norm-squared) IS chemistry-meaningful (H₂ 0.37, NaH 0.31, LiH 0.10 ratio to full), but as standard linear-algebra invariant, not as emergent spectral-action content. Combined with M-vS-2 Q2 NEGATIVE (monotone $S(D)(R)$ doesn't bind, v3.87.0), **spectral action is decisively the wrong functional for chemistry observables at finite cutoff**; CC machinery requires continuum limit. See `debug/sprint_spectral_action_expansion_chemistry_diagnostic_memo.md`. |
| Camporesi-Higuchi κ-parity Z₂ as relativistic chemistry tapering stabilizer (Sprint CH κ-parity, 2026-06-07) | 1 | $P_\kappa = \prod_{q:\kappa_q < 0} Z_q$ does NOT commute with relativistic Tier 2 chemistry $H_{\rm rel}$ on LiH_rel/BeH_rel/CaH_rel. Commutator residuals 7–9 OoM above $10^{-10}$ gate (LiH_rel $5.07\times10^{-2}$, BeH_rel $1.29\times10^{-1}$, CaH_rel $3.38\times10^{-2}$) with PK on/off and Breit on/off. **Mechanism (clean structural):** jj-coupled full-Gaunt $X_k$ angular coefficient has parity selection $(l_a + l_c + k)$ even with NO κ-dependence, so Coulomb operator freely couples $p_{3/2}$ ($\kappa = -2$) with $p_{1/2}$ ($\kappa = +1$) at same $l = 1$, flipping κ-sign. **38% of LiH_rel ERI tuples carry odd $\Delta N_{\kappa<0}$.** Dirac-Coulomb operator conserves $j$ and $m_j$ but NOT κ-branch. Relativistic-chemistry analog of H1 Yukawa non-selection theorem + W1e period-class structural disjointness. ΔQ = 0 from this tapering. Scaffold + audit module `geovac/relativistic_tapering.py` shipped for future Kramers / $m_j$-parity probes ($m_j$ IS conserved so those might fare better). See `debug/sprint_ch_kappa_parity_z2_memo.md`. |
| Direct-basis m_j-parity Z₂ as relativistic chemistry tapering stabilizer (Sprint m_j-parity direct, 2026-06-08) | 1 | $P_{m_j} = \prod_{q:m_j(q)<0} Z_q$ in original Dirac basis also does NOT commute with $H_{\rm rel}$. Residuals 6–24 ×10⁻³ across LiH_rel/BeH_rel/CaH_rel — same order as κ-parity sprint. **Mechanism (sharper):** total $M_J$ conservation in the jj-coupled ERI is a SUM constraint ($m_j^a+m_j^b = m_j^c+m_j^d$), NOT a parity constraint. Concrete violation: $(+3/2)+(-1/2)\to(+1/2)+(+1/2)$ preserves $M_J=1$ but flips $\Delta N_{m_j<0}=+1$. Joint with κ-parity NEGATIVE: **original-basis Z-string parities in relativistic chemistry fail because the jj-coupled Coulomb freely couples sign-counted sectors under M_J/κ-branch sum-conservation rules**. The structural distinction: non-rel Hopf m_l Z₂ DOES commute because rotation to (sym, antisym) basis isolates the antisym sector cleanly; the relativistic analog (rotated-basis m_j → −m_j) is the named follow-on but requires `composed_qubit_relativistic` refactor to expose dense h1 + densify eri_sparse (~2-3 day sprint). See `debug/sprint_mj_parity_z2_memo.md`. |
| Rotated-basis m_j-parity Z₂ as relativistic chemistry tapering stabilizer (Sprint m_j-parity rotated, 2026-06-08) | 1 | $P_{m_j}^{\rm rot}$ on the m_j ↔ −m_j (sym, antisym) rotated basis fails too (residuals 1.7–6.8×10⁻², densification bit-exact PASS rules out implementation bug); the 4-orbital product of 3-j sign factors $(-1)^{j_a+j_b+j_c+j_d}$ is not forced even for half-integer j, whereas the non-rel integer-l analog IS forced by the Gaunt parity selection rule — closes the three-sprint relativistic-Z₂ tapering thread (κ-parity v3.92.0, m_j-direct v3.94.0, m_j-rotated v3.95.0). See `debug/sprint_mj_parity_rotated_memo.md`. |
| Spectral action $S(D)(R)$ of assembled MvS Dirac binds LiH (Sprint M-vS-2 + R-sweep, 2026-06-07) | 1 | At default `lih_spec()` $n_{\max}=2$, the spectral action $S(D)(R) = \mathrm{Tr}\,\exp(-D^2/\Lambda^2)$ of the bit-exactly-assembled Marcolli-vS gauge-network Dirac is **monotone increasing** in $R$ at every $\Lambda \in \{1, 2, 4\}$ over $R \in [2.0, 8.0]$ bohr (10 panel points). $\mathrm{Tr}(D^2)$ is monotone decreasing. $E_{\mathrm{FCI}}$ is monotone decreasing (over-binding signature, W1e wall). **No interior minimum at any tested $\Lambda$ for any of the five observables.** Same shape as $E_{\mathrm{FCI}}$: the M-vS-native spectral-action observable does NOT autonomously bind chemistry where chemistry-style FCI fails to bind. **W1e is at the PROJECTION step (continuous Level-4 PK-composed → second-quantized integrals), not at the EVALUATION step (FCI vs spectral action).** Closes the reconciliation question opened mid-session and confirms the multi-focal-composition wall pattern is independent of the evaluation choice on the gauge-network data. See `debug/sprint_mvs2_lih_default_plus_rsweep_memo.md`. |
| Non-abelian M-vS gauge group reduces Pauli count beyond Z₂ Hopf-U(1) tapering (Sprint M-vS Gauge, 2026-06-07) | 2 | 5 gauge candidates tested on default LiH (M=15, Q=30): identity → 909 Pauli pre-taper, **813 post-Z₂ on 25 qubits** (the OPTIMUM). Per-sub-block h1 diag → 2069 pre/3925 post-Z₂ (2.3× denser). Per-vertex NO from FCI 1-RDM → 17173 (18.9× denser). Random block-unitary → 25317 (27.8× denser). H₂ cross-check matches pattern (514 → 1158, 2.25× denser, FCI bit-exact). **Z₂-tapered identity is optimum across all tested candidates.** Structural reason: tapering requires Hamiltonian SYMMETRY; M-vS gauge U(H_v) per vertex is a basis-change FREEDOM, not a symmetry. Hopf m_l → −m_l Z₂ is the only discrete symmetry of the GeoVac chemistry construction; the continuous non-abelian extension has no Pauli-reduction-side content. Closes one of three "M-vS upgrades chemistry" candidate paths NEGATIVE. See `debug/sprint_mvs_gauge_pauli_reduction_memo.md`. |
| K⁺ compression of the Krein Dirac as a Lorentzian quantum-metric device (P45 descope, 2026-06-09) | 1 | Krein-self-adjointness of $i\,D_{GV}\otimes I$ forces $\{J, D_{GV}\otimes I\}=0$, so $P_+ D_{GV} P_+ = 0$ exactly and the restricted Lipschitz seminorm ≡ 0 on the entire operator system (bit-exact at (2,3),(3,5); kernel 42/42, 275/275). "First Lorentzian propinquity theorem" claim withdrawn; falsifier frozen in `tests/test_p45_kplus_degeneracy.py`. See `debug/sprint_p45_hardening_phase1_memo.md`. |
| Momentum-diagonal temporal multipliers as a metric temporal algebra (P45, 2026-06-09) | 1 | $g_p(\omega_k)$ are functions of momentum, not time — they commute with the Fourier-diagonal $D_t$ exactly, so time is Lipschitz-invisible by construction (the celebrated "L3 structural identity" is the diagnosis, not a feature). Repair requires Toeplitz compressions of $e^{iqt}$ (Connes-vS S¹ pattern). Same memo. |
| Grab-bag / single-weight PSLQ bases for weight-inhomogeneous graph-QED constants (2026-06-11) | 1 | S_min's 15 "irreducibility" failures were a basis-coverage artifact (the bases held 2/8 of the weight-5 level-2 monomials); weight-grade the object first, then PSLQ against complete weight-homogeneous bases. See `debug/smin_dossier_round1_memo.md`. |
| Levin/EM series acceleration on log-modulated summands (2026-06-11) | 3 | mpmath nsum-levin silently mis-converges when the summand carries a log factor (harmonic/digamma growth), with precision-DEPENDENT error — two runs at different dps disagreeing is the tripwire. Poisoned the S^(3) trailing-1 t3 evaluator, the factorized anchor (both stage-1 figures wrong), and the published N^−1.31 "power law" ((ln N)²/N² masquerade). Fix: remove the log by Abel summation, or rigorous brackets with no acceleration; cached term arrays must honor nsum's precision contract. See `debug/sprint_s3_closure_memo.md`. |
| Nested adaptive nsum cascade for depth-≥4 multiple-t-values (S^(4) stage-1, 2026-06-13) | 1 | A d−1-level nested `mpmath.nsum(levin)` cascade (each level's terms are themselves accelerated sums) is intractable past ONE acceleration layer: tractable at depth 3, catastrophic at depth 4 (even fast-decay t4(4,4,3,2) at 30 dps never returned; 13 CPU-h, 0/40 t4). Use the single-nsum architecture (largest var = closed Hurwitz tail, smallest = closed partial; one numeric layer). See `debug/sprint_s4_scoping_memo.md` §S1.6b. |
| `mpmath.sumem` (auto Euler-Maclaurin) for log-modulated trailing-t tails (S^(4) stage-1, 2026-06-13) | 1 | Returned a TWO-PRECISION-STABLE but WRONG value (2.4e-8 off at b1=4; ~1e+175 garbage with a shifted start) — boundary mishandling at the e_k leading zeros. **sumem two-precision-stable ≠ correct** (companion to the Levin/log row). Validate against a rigorous partial-sum ground truth, not self-consistency. See `debug/sprint_s4_scoping_memo.md` §S1.6d. |
| float64-contaminated terms inside a high-precision Levin sum (S^(4) stage-1, 2026-06-13) | 1 | `int ** (-int)` in a prefix array silently yields float64; Levin amplifies the 1e-16 jitter by its condition number (worst on the slowest series), giving a weight-graded, precision-dependent error. Every power inside an accelerated sum must be `mpf`. See `debug/sprint_s4_scoping_memo.md` §S1.6. |
| Brute high-precision summation of b1=2 high-log trailing multiple-t-values (S^(4) stage-1, 2026-06-13) | 1 | Four methods (Abel/Levin, sumem, manual E-M, analytic-tail agent) all under-converge / are wrong / are impractically slow — this is the known-hard MZV-computation problem. Reframe: these are LOW-WEIGHT hence classically reducible, so identify them SYMBOLICALLY (stage 2) rather than sum them numerically. See `debug/sprint_s4_scoping_memo.md` §S1.6f. |
| sympy exact-Q rank for MZV-scale relation matrices (S^(4) stage-2, 2026-06-13) | 1 | sympy `Matrix.rank()` over Q is intractable at weight 11-13 (hundreds-to-thousands of admissible words; >17 min, no result). Use mod-p (large prime) streaming Gaussian elimination, cross-checked at a second prime; project to the target subspace during row construction. Standard for MZV rank computations. See `debug/sprint_s4_stage2_memo.md`. |
| SO(4) Wigner-D critical points predict LiH R_eq (harmonic phase-lock probe, 2026-03-11; surfaced 2026-06-16) | 1 | Hypothesis: critical points of D^n_{(l'm'),(lm)}(γ) map via inverse-stereographic γ→R to LiH R_eq≈3.015 bohr (a closed-form R_eq from SO(4) rep theory). Result: NONE — 0 strong/near hits across 5 elements × 5 p₀. The incidental byproduct (Paper 8 Thm 1 σ-bond identities D²_(1,0),(1,0)≡1, D²_(0,0),(1,0)≡0) is real and now backed by `tests/test_paper8_sigma_bond_selection.py`. Archived probe `debug/archive/test_harmonic_phase_lock.py`. |
| Paper 56 closed-immersion injectivity via per-sector η period map (2026-06-16) | 1 | Genuine M3 period-vector Gram is rank-1, det 0 (per-sector content is a single scalar η_{(n,l)} → collinear; collapses like M1/M2). The `gram=eye(n)` backing was tautological. C4 corrected to the abelianized/rank-1 image (Reading A); positive injectivity would need a sector-resolved rank-≥2 period map that does not exist. See debug/paper56_injection_validation_memo.md. |
| Nested 2D adaptive quadrature for two-center overlap SUPPORT questions (Topos-3 attempt, 2026-07-05) | 1 | Support/connectivity needs exact zeros; quadrature cannot prove a zero and costs hours with no partial output (machinery correct — ⟨1s\|1s⟩(R) to 12 digits — cost disqualifying). Use the Mulliken/Ruedenberg auxiliary-integral closed forms (A_n/B_n): exact, fast, decidable. See CHANGELOG v4.69.0. |
| Graph counting/degeneracy measure as Born-rule generator (WH8 Step-1, 2026-07-01) | 1 | Counting = Born exactly on the flat locus and only there (exact-rational TV=1/3 generic 4-multiplet); TV=0.86 vs the He graph-native CI ground state (90.8% on 1s²); the locus is dynamically unstable under the graph's own H (t², exponent 2.00). Born measure = the observation projection's exchange constant, Gleason-unique. Complements the 2026-05-26 derivation-direction closure (Paper 34 §VIII). See debug/sprint_wh8_born_probe_memo.md. |
| Overlap-slope law for the balanced-solver R_eq tilt (2026-07-06) | 1 | ε'(R) ∝ 1s–1s bond-overlap slope S'(R) FALSIFIED: the R²=0.996 fit was an intercept-driven curve-fit artifact (pointwise ratio ε'/S' spans 114%, changes sign); ε'(R) is ~linear while any two-center overlap slope is exponential. The near-equilibrium residual is a low-order curvature-mismatch polynomial, not overlap-shaped. See debug/sprint_chem_error_projection_memo.md. |
| Löwdin retrofit of GeoVac integrals — the "sparsity-destroying option" (2026-07-07) | 1 | Restoring the neglected overlap S + Löwdin on the balanced LiH integrals gives garbage (E=−54 Ha, no interior minimum, S non-PSD S_min=−0.037, 17.9× Pauli): the builder's h1/eri are not clean ⟨i\|ĥ\|j⟩ of a basis with a computable S (h1 diag = isolated-atom −Z²/2n²; cross terms = multipole/operator-approx surrogates). Doing it right = rebuild all integrals consistently = standard molecular Coulomb-Sturmian QC (Avery/Herbst-Avery-Dreuw), shedding GeoVac's sparsity. A replacement of GeoVac, not a modification. See debug/sprint_commutator_and_explorer_memo.md §7. |
| Non-orthogonal fermionic encoding to preserve Gaunt l-sparsity (2026-07-07) | 1 | STOP: the overlap metric never disappears — pushed into operators/states/coefficients it always lands as a dense S⁻¹/S⁻¹ᐟ² contraction (dual-basis theorem, Artacho–del Bosch PRA 43/1991). The one direct non-orthogonal JW (Marruzzo 2025, arXiv:2509.12680) trades Löwdin S⁻¹ᐟ² for biorthogonal S⁻¹ which densifies *as badly* (M²/M⁴). Löwdin preserves m-selection (S m-block-diagonal ⇒ S⁻¹ᐟ² too) but destroys within-m l-selection *intrinsically* (l-dense two-center overlap). Only NOCI/VB subspace methods keep native integral sparsity, relocating the cost to a device-measured many-body overlap S_IJ. The multi-focal wall = non-commuting center-projections; Löwdin = forcing commutation = densification. See debug/sprint_commutator_and_explorer_memo.md. |
| "Exact up to one known seed" as the two-center ERI deliverable (2026-08-12) | 1 | The seed set is NOT uniform across classes — it GROWS with difficulty: (AA\|BB) elementary, hybrid {E₁,ln}, exchange {E₁,ln,γ}. Phase 0 Q2's "plausibly just {e^a·E₁(a)}" was a statement about the Neumann *route*, not about each class on its own support; inheriting it produced two wrong claims (E₁ attributed to (AA\|BB), which has none; the hybrid log missed by checking only one of two r_A endpoints). Re-ask the seed question per class, on that class's own support. See docs/neumann_general_m_build_plan.md §8.4.2/§8.5.2. |
| Basis compactness as a quantum-resource advantage for Slater/Sturmian (QC-1, 2026-08-12) | 1 | TESTED NEGATIVE. Qubits = 2M with M the **contracted**-function count, and contraction depth does not enter M — so it is free in qubit terms, and a Slater function IS a contracted Gaussian. Held at M=2 (4 qubits, 26 Pauli every row), varying only contraction depth reproduces the entire apparent 0.157 Ha "Slater advantage": k=1 −0.991219, k=3 −1.138757 (the STO-3G construction, already 94% of the gap), k=10 −1.147769. So a contracted Gaussian matches Slater at matched M: **no qubit and no Pauli advantage**. Slater buys accuracy per PRIMITIVE, the one axis that does not enter qubit cost. With sparsity already out (N3b), the native two-center ERI engine has NO established quantum-resource advantage. Process note: leg 1 PASSED its own pre-registered gate at both testable points — the comparison (uncontracted single primitives) was the flaw, not the measurement. See debug/sprint_qc1_basis_compactness_memo.md. |
| Closing the *reducible* half of the three-centre ERI block first and deferring the hard half (Poly-2, 2026-08-14) | 1 | T1=(XX\|YZ) reduces to a 3-centre one-electron problem, T2=(XY\|XZ) does not — but they carry large CANCELLING contributions, so partial coverage is worse than none (BeH₂: drop T2 alone −16.1 Ha vs drop both −0.54 Ha; 8-fold symmetry bit-exact throughout, so it is physics not a solver bug). Independently, closed-form value is all-or-nothing: a part-closed-form part-fitted tensor is not Lindemann-decidable at all. See debug/sprint_poly2_three_center_topology_memo.md. |
| Dropping the three-centre ERI block to reach polyatomics with a two-centre engine (Poly-0, 2026-08-13) | 1 | Water’s 3-centre block looks droppable at 13.7% of Σ|g| and 420/2401 entries, but removing it costs 2.35 Ha = 1467× chemical accuracy — and the sign is a variational catastrophe (those terms are mostly repulsive, so deleting them over-binds *below* the true energy). Norm share is the wrong proxy; the linear BeH₂ control fails the same way (−0.54 Ha), so this is “three centres”, not “bent”. See debug/sprint_decided_census_and_polyatomic_scoping_memo.md §3. |
| Point-group symmetry (gerade lever) to rescue polyatomic ground-state metric conditioning (water C₂ᵥ, 2026-08-18) | 1 | The H₂⁺ gerade lever (Paper 60, flat cond≈2 ground-state block) is an *equivalent-two-center* property, NOT a symmetry property. Water's totally-symmetric A₁ block holds the ground state AND the O↔H coupling between symmetry-*inequivalent* centers, which C₂ᵥ can't remove: cond(A₁)~N^1.97 (19.9→698), not flat; zeroing the O↔H block restores cond≈2. Any polyatomic with a symmetry-unique heavy atom reinstates the growth. See debug/sturmian_sw_water_conditioning.py. |
| Brute high-precision T2 by integrating the fibre over the family (2026-08-20) | 1 | Reaching ≥30 digits (for a decisive weight-3 PSLQ) by integrating the exact/resummed two-mass fibre over u+ρ is computationally infeasible — small-c fibre cost × many nodes (Φ(0.3) won't complete moderate Nu in ~2 min) and the outer quadrature may cap ~14 digits (per the 2D (s,t) result). The analytic closed-form (algebraic-Stokes trans-series) route is the path, not brute precision. See debug/sprint_T2_zhou_bd_adaptation_memo.md §6. |
| ℚ(i) seam (P56 Dirac ↔ P59 T2) as a shared mechanism (2026-08-21) | 4 | All four candidate common causes fail (metaplectic=pattern-only, level-tower=route-(b)-only, KMS/μ₄=route-(a)-only, real-forms/Wick-base-change=pun falsified by the compact-but-pure-Tate scalar sector); verdict CONVERGENT — upgrade needs a natural comparison map or β(2) measured in T2 at ≥32 digits. See debug/sprint_qi_seam_audit_memo.md. |
| Seam involution/fixed-point mechanism — τ=i pinned by a physical ℤ₂ (2026-08-21) | 1 | The physical s↔t involution is ρ↦1/ρ (not 1−ρ); its ℤ[i] fixed point (ρ=−1) is unphysical, its physical fixed locus is the pure-Tate cusp ρ=1, and "ℤ₂ pins ℤ[i]" is ~1 bit of PSL₂(ℤ) torsion. Salvage: T2 lives on X₀(2); the audit's T-1 polarisation discriminator is void (h(ℚ(i))=1) — functoriality only. See debug/aha_track2a_findings.md. |
| Low-rank/Woodbury flattening of the unique-center SW metric penalty (2026-08-21) | 1 | The O↔H coupling spectrum has linearly growing rank (Szegő: σ_k discretize the symbol range; 1−σ_k ≈ c_sym(kπ)²/n²), so exact rank-r treatment divides κ by (r+1)² only — constant-factor 39–75×, exponent unchanged; flattening needs r∝n = the sparsity-destroying orthogonalization. See debug/aha_track1_findings.md. |
| Analytic momentum-space factorization as a 1-norm lever ("analytic THC", 2026-08-21) | 1 | The λ wins (0.76–0.94× at 3–5 orbitals) are the generic density-fitting advantage: eigen-Cholesky DF on the same tensor matches within 1–13% at rank ≤ n_orb² (3–15 leaves) vs 25k–43k momentum leaves; and it is not THC (full-rank leaves). Absolute-convention λ can never win (proven inequality chain). Normal-ordering variant deferred/open. See debug/probeB_findings.md. |
| HO total-quanta conservation as an entanglement-rigidity mechanism (Papers 24 + 27, 2026-08-22) | 1 | **RETRACTED published result.** The Moshinsky–Talmi *bracket* conserves N_tot; the potential *matrix element* does not — a central V(r_rel) couples different relative-n (n − n′ = (N_bra − N_ket)/2). (Magnitude rhetoric corrected 2026-08-29, cert-3 item 3: the earlier "~31×" (+17.3 vs −0.55 MeV at b=1) is a near-zero-denominator artifact — the b=1 diagonal sits on a zero crossing; at the production convention (b=2.0364, ħω=10 MeV) the coupling is 0.48× the diagonal. The retraction's conclusion is untouched — the load-bearing evidence is the measured commutator 0.74 and S ≠ 0, not any magnitude ratio.) The published S = 0 was an undocumented `if N_bra != N_ket: return 0.0` in `geovac/nuclear/moshinsky.py`, live since v2.7.0; corrected S = 0.0671/0.0716/0.0833 nats, commutator 0.74/0.63/0.67. Both papers self-contradicted (each called 1/r₁₂ non-conserving while quantifying over *any* central V). Tell: E₀ came out exactly basis-independent — that was the guard, not physics. See CHANGELOG v5.0.0. |
| Spectrum-aware QSVT interpolation as a scaling change for S^(−1/2) (2026-08-21) | 1 | Provably constant-factor only (8–10×): Bernstein floors are Θ(κ) for both the interpolation and interval problems — the quadratically-clustered bottom eigenvalues are spaced at exactly the x^(−1/2) variation scale. Real but modest; the PSD-shift √κ variant (amplification-gated) is the open descendant. See debug/probeA_findings.md. |
| TC three-body operator collapse via Gaunt/6j selection rules (2026-08-23) | 1 | The plane-wave TC two-body collapse (Luo–Alavi) is ABELIAN — two correlator momenta at a shared vertex add to one resultant. GeoVac's Gaunt/6j analog is NON-ABELIAN (Y·Y = Σ_Λ, a CG multiplet), so the 3-body operator does NOT collapse: shared-vertex rank grows 4→9→16, PW-mimic discards 14.5–28.4% of the norm. The compact S³/SO(4) that gives GeoVac discrete structure puts it on the Gaussian (3-body) side, not the plane-wave (2-body) side. xTC (1-RDM contraction) is the route; it inherits the ~5% Gaunt sparsity. See debug/sprint_tc_threebody_collapse_memo.md. |
| Elliptic/CM-adapted basis for chemical accuracy (2026-08-23) | 3 | The bond's genus-1 elliptic period (Paper 59) does NOT double as a state-space basis principle. CM exponent-placement is variationally generic (β\* generic, s-only AND s+p with angular correlation IN); a grid-min-at-√2 coincidence was audited to a null. The accuracy gap is the *electron–electron* cusp (angular/F12 channel), which the *radial* elliptic period cannot reach — Sturmians fix only the *nuclear* cusp, no better than Gaussians on the e-e one. Built a validated l>0 two-center engine to measure it (not infer). See debug/sprint_elliptic_basis_pilot_memo.md. |
| Symmetrising the TC operator to dodge the non-Hermitian quantum axis (2026-08-23) | 1 | The Hermitised (H+H†)/2 is cheap (Pauli→plain, 1-norm 0.98×, κ_V=1) but a DIFFERENT, less accurate operator: it overshoots past exact and worsens with basis (Li ns5 γ=1: genuine TC +7.7 mHa above exact → sym −21.4 below — wrong side and farther), with no γ-stationary anchor (E_TC monotone in γ). Run the native non-Hermitian operator instead — it is affordable: QEVE costs κ_V linearly and κ_V=O(1) (Low–Su 2401.06240; corroborated 2511.21867). Deleting K over-binds +0.6 Ha; folding H†H returns the min singular value, not the ground eigenvalue. See debug/sprint_tc_quantum_cost_measure_memo.md. |
| Cheap + accurate electron-cusp on the Coulomb-Sturmian basis (2026-08-23) | 3 | The cheap and the accurate cusp treatments do NOT co-locate. (A) No internal single-parameter criterion selects the accurate geminal width for the native non-Herm TC: variance/energy criteria are monotone↑ in γ → over-transcorrelate (overshoot −28..−55 mHa), non-normality/left-right monotone↓ → under-correlate (+23..+40 mHa), the accurate γ≈0.8–0.9 (over/under crossover) is selected by neither; Kato cusp is γ-independent, no energy stationary point. Accuracy needs the exact energy or a flexible variance-optimized Jastrow (Haupt 2302.13683; López Ríos–Alavi 2506.04895) — imported general-TC machinery, TESTED v5.0.8: the PHYSICAL variance-optimum caps ~8 mHa (real ~3× cheap improvement, not chemical accuracy; the −0.5 mHa flexible result was an unphysical near-collinear-exponent conditioning artifact caught by a u≤0 audit); sub-mHa accuracy is in the geminal-ENLARGED space (R12-CI 0.80 mHa same basis) = the κ(S)-limited part. (B) The accurate variational R12-CI (0.45–0.80 mHa @ q≈6–8) is conditioning-limited: geminal 93% collinear w/ its reference pair → κ(S)≈180–250, offsetting the ~18× compactness in any NOQE encoding (same non-orthogonality wall as Löwdin/SW, [[two_kinds_of_sparsity]]). R12-CI-as-NOQE is novel but not cheap as-is. See debug/sprint_{tc_gamma_selection,r12ci_encoding,tc_f12_qc_priorart}_memo.md. |
| Fixed / physics-determined GLOBAL γ for the cheap TC dressing (2026-08-24) | 1 | No fixed/tabulated global γ rescues the cheap non-Herm operator: F12-standard γ=1.0 gives 5/2/**59** mHa across He/Li/Be (Be 33× worse than Li), γ=k gives 17/12/86 — all scatter, Be always bad, and the accurate per-atom γ is a non-transferable razor's-edge crossing (0.83/0.97/0.60). "Determine-and-tabulate γ" = F12, but F12's fixed γ works only VARIATIONALLY (R12-CI, CI coeffs adapt = the κ(S)≈200 overlap wall); the cheap dressing has no adaptive freedom. See debug/sprint_xtc_accuracy_gamma_memo.md. |
| Position-dependent γ(r)∝n^{1/3} baked into the cheap non-Herm TC operator (2026-08-24) | 1 | The literature's *determined* correlation length (local range-separation μ(r), electron-avoidance radius → n^{1/3}; Giner 2018 / Wagner–Gori-Giorgi 2014) is real, but baked into the cheap non-Hermitian dressing it makes accuracy AND fragility WORSE across He/Li/Be (best −9/−35/+59 mHa, slopes 80/134/348 vs global 40/43/253; machinery validated bit-for-bit vs a flat-shape control). The non-Herm convective term feeds on the correlation factor's spatial gradients, so position-dependence amplifies the fragility; determined γ(r) belongs on the variational/range-separated side, not the cheap dressing. See debug/sprint_xtc_accuracy_gamma_memo.md. |
| Q̂₁₂ strong orthogonality as a quantum-encoding win for R12-CI (2026-08-26) | 1 | The projection works exactly and needs NO RI — the occupied-pair space IS the orbital-pair basis, so it is a congruence transform of the assembled (H, M), and it *removes* the geminal's κ multiplier (177→34.4). But it is energy-invariant by construction (|dE|=1e-15), so it can only buy encoding cost, and the LCU 1-norm penalty (7.6–14.8×) exceeds the κ gain (2.2–7.3×): net 0.15–0.96, cost conservation in a 5th currency. Mechanism is one number: the projection subtracts ~95% of the geminal, so the residual renormalises by ~4.7× — the same collinearity that makes κ bad makes the projection expensive. See debug/sprint_r12ci_gamma_transfer_memo.md §1. |
| Per-pair γ / a second correlation length as the many-electron cusp fix (2026-08-26) | 1 | FALSIFIED: the hypothesis that distinct orbital-pair types (1s1s tight vs 1s2s/2s2s diffuse) want distinct ranges predicted the 2nd geminal would help Li ≫ Li⁺; measured **0.68× — Li gains LESS** (duplicate-γ control exactly −0.0000 mHa, so the machinery is not manufacturing energy). The useful negative underneath: a 2nd correlation length buys **<0.6 mHa** on top of 16–23 mHa for either system, so the single-γ ansatz is NOT the limitation and correlation-factor flexibility is not the axis costing accuracy. See debug/sprint_r12ci_gamma_transfer_memo.md §8. |
| Hydrogenic per-n scaling (k_n = Z/n) as an L²-orthonormal Sturmian replacement (2026-08-26) | 1 | It fixes conditioning perfectly (κ = 1.0000 exactly, vs 34→375 for shared-k) and the accuracy collapses AND **plateaus** near 60 mHa instead of converging — the bound hydrogenic set is incomplete (no continuum), while the shared-k Sturmian set is complete. **Non-orthogonality is the price of completeness**; the shared-k κ wall cannot be bought out by this route. (Distinct from free per-shell λ, which is complete and DOES work — same memo §9.) See debug/sprint_r12ci_gamma_transfer_memo.md §2. |
| Explicit r₁₂ (James–Coolidge) on the PROLATE two-electron basis with FD kinetic energy (2026-03-13/14) | 2 | **Recorded 2026-09-18: this was missing from the ledger entirely**, so a new sprint could have re-derived it. r₁₂^p added to Paper 12's (ξ,η) basis, α-optimized, Numba 5D kernels. Explicit correlation IS transformative on this substrate: p=1 at **6** functions equals p=0 at **27** (both 79.0% of D_e), and p=2 reaches **94.7% at 9 functions** (C1, j=1,l=0,p=2, α=1.18). It did NOT reach 99%. **CORRECTED 2026-09-18 — this row's original diagnosis was wrong in two ways, both inherited from the March doc without checking the code.** (i) The fix is **not unbuilt**: `compute_hamiltonian_matrix(kinetic_method=...)` defaults to `'analytical'` (5D IBP, Numba kernel + Python fallback agreeing to 3e-12), `'fd'` is retained only "for comparison", and `solve_hylleraas` has no such parameter and calls the builder positionally — so **analytical is the only path any solver caller can reach.** (ii) The 94.7% the fix was supposed to restore is itself an **FD coarse-grid artifact**. Measured on a grid ladder at C1 (j=1,l=0,p=2, N=9, α=1.18): FD *falls* 98.11 → 87.23 → 85.54 → 86.29 → 85.87% (12/20/30/40/50) while analytical *rises* 72.73 → 77.44 → 81.04 → 82.95 → 84.02 → 84.73%; the two meet at **~85.9–86%**. So 9 functions support ~86%, and March's 94.7% and its 101.6% variational violation are the **same FD error at two severities** — one flattering, one impossible. FD was never the bottleneck to 99%; it was the source of the number that made 99% look close. The real limit at N=9 is **basis size**, since the same ladder converges the V_ee quadrature too. **What survives, and is encouraging:** explicit r₁₂ does work on this substrate — at matched grid, 9 → 18 functions gives 89.24 → 90.63% and still climbing (C2, analytical), against N=9's ~86% ceiling. Also recorded: the analytical p>0 path had **no test whatsoever** despite being the only reachable one. Do NOT import the hyperspherical/graph cusp negatives as bounds on this substrate — they name α, θ₁₂, S⁵ 1/d³ or adiabatic multiplicativity, none of which exist here. See debug/archive/chemistry_qc_arc/PROLATE_STRESS_TESTS.md §Phase 9–10; debug/data/hylleraas_convergence.txt. |
| Pairing explicit r₁₂ with the Neumann algebraic V_ee by calling the existing path (2026-09-18) | 1 | The Neumann V_ee **cannot see the r₁₂ factor**: `compute_vee_matrix_neumann` depends on the basis only through the index tuples (j,k,l,m), and returns a **bit-identical matrix for p = 0, 1, 2 and 7** (max\|dV_ee\| = 0.000e+00) — the same V_ee for physically different functions. Its docstring said "p = 0 only for now" and nothing enforced it, so `solve_hylleraas(..., vee_method='neumann')` on a p>0 basis silently returned **E = −0.9035 Ha = −55.3% of D_e** (unbound) with no exception. Guarded 2026-09-18 (raises `NotImplementedError`; fire-tested 4/4, p=0 path unaffected, 89 tests green). Consequence for any future attempt: prolate + Neumann V_ee + explicit r₁₂ requires **extending the A_n/B_l/X_l moments to carry r₁₂**, not calling the existing path. The separate numerical-V_ee attempt is in Paper 12 §"Why r₁₂ basis functions help only partially" (86.8% at 18 fns, saturating under grid refinement; 7D integrals with an added radial singularity) — and that section explicitly says the comparison "says nothing about the cusp in either direction". |

### Two-block (per-BLOCK) radial exponent set for Paper 12's H2 prolate CI (2026-09-18)

**Count: 1. Verdict: NEGATIVE on accuracy, POSITIVE-and-free on conditioning.**

**What was tried.** A two-block radial exponent -- degree `j <= j_split` gets a1,
above it a2, via an `alpha_of(j)` map -- for the re-based prolate two-electron CI,
at FIXED function count. Motivated by a real measured signal: alpha_opt drifts
upward with basis size (~1.20-1.25 at (4,4) mu<=1, 1.40 at (5,5) mu<=1), which is
the signature of one exponent straining to serve functions of different effective
range, the same mechanism as Li's per-shell-lambda result (48.47 mHa there).

**The accuracy result: the gain vanishes as the basis grows.** Each side at its
OWN optimum, equal function count, all points variational with every function kept:

| rung | N | single alpha (own optimum) | best two-block | gain |
|:--|--:|:--|:--|--:|
| (2,2) mu<=1 | 90 | a=1.05, 1.8077 mHa | 1.50/1.10 j<=1, 1.610 | +0.198 mHa |
| (3,3) mu<=1 | 256 | a=1.15, 1.3015 mHa | 1.45/1.12 j<=1, 1.310 | **-0.009 mHa** |
| (4,4) mu<=1 | 650 | a=1.20, 1.1118 mHa | 1.55/1.20 j<=2, 1.107 | **+0.005 mHa** |

15 points scanned at (3,3) (**none wins**), six at (4,4). The (2,2) win is
discounted: at j_max=2 with j_split=1, block 2 holds a SINGLE radial degree, so
that row is 2+1, not two blocks. **Beyond the smallest rung the two schemes are
equivalent to within 0.01 mHa** (0.7% and 0.43% of the respective residuals).

**The mechanism, and it is the decisive evidence.** The (4,4) two-block optimum is
a **PLATEAU, not a point** -- 1.107 / 1.108 / 1.110 mHa across three quite
different pairs (1.55/1.20, 1.40/1.20, 1.50/1.15), flat to 3 uHa over a wide
region of (a1,a2). An optimum that flat is direct evidence the second exponent has
no work to do at this basis size. So the alpha_opt drift that motivated the axis is
NOT relievable strain.

**How this differs from the `k_n = Z/n` row (per-FUNCTION exponents).** That one
fixed conditioning perfectly (kappa = 1.0000) and DESTROYED completeness,
plateauing accuracy near 60 mHa. Per-BLOCK exponents do **not**: no completeness
loss, no plateau, variational everywhere with all functions kept. They simply buy
nothing. The two failure modes are distinct and should not be conflated.

**THE USEFUL BY-PRODUCT, worth more than the negative: the "47x two-block
conditioning penalty" NEVER EXISTED.** It was measured on RAW cond, which is
dominated by diagonal norm-spread -- exactly what `_normalized_solve`'s diagonal
congruence strips by construction (Paper 12 sec:recondition states this: the solve
runs "on the unit-normalized (correlation) matrices ... removes the norm-spread
inflation of cond"). On the metric that GOVERNS THE SOLVE the two-block **monomial**
overlap is **544x better** than single-block at (3,3) (1.957e8 vs 1.065e11) and 78x
better at (4,4). Re-based, two-block is also better: 1.098e5 vs 2.237e5 at (3,3),
1.323e6 vs 5.445e6 at (4,4). Two distinct decay rates make the functions LESS
linearly dependent, not more. Independently reproduced by the parent session:
cond(norm) 1.065e11 / 1.957e8, ratio 544.1x (raw differs 1-17% run to run, which is
itself evidence the raw metric is unstable to compute on a near-indefinite matrix).

**Two predictions of the parent session's, both REFUTED by measurement:**
(i) "block-diagonal re-basing fixes within-block conditioning but leaves a
cross-block penalty" -- refuted in both halves; the second exponent *removes* the
block-diagonal restriction penalty (4.863e8 -> 1.098e5 at (3,3); 1.267e11 ->
1.323e6 at (4,4), a factor of 95,767) rather than adding a cross-block one.
(ii) "the accuracy prize is ~0.1 mHa" -- measured ~0.005; wrong by ~20x, and in the
OPTIMISTIC direction, breaking a run of six pessimistic misses.

**Caveat, so "two-block conditions better" is not over-read:** conditioning depends
on the exponent PAIR, not on two-block-ness. At the energy-optimal pairs two-block
is 5-70x *worse* than single-alpha (4.80e8 at 1.40/1.20 vs 6.87e6). All harmless,
all far inside float64 -- but it is a statement about a pair, not a law.

**Scope, honestly.** mu<=1 only, at (2,2)/(3,3)/(4,4). (5,5) NOT reached (a two-block
(4,4) point costs 477-621 s; the X-table alone is 8-11x the single-rate build).
mu<=2 untested -- no reason an azimuthal channel should change a radial-exponent
answer, but it is not measured.

**Lesson.** Before concluding a basis is too ill-conditioned to use, check WHICH
cond the solver actually sees. A raw condition number can be six orders worse than
the one governing the eigenproblem, and this corpus nearly spent a sprint on that
gap. Record: `debug/sprint_explicit_correlation_scoping_memo.md` Sec. 8;
driver `debug/multiexp_twoblock_energy.py`; machinery `debug/multiexp_overlap_poc.py`
+ `debug/multiexp_vee_xtable.py`; CHANGELOG v5.14.2.

### R-adaptive shared bond exponent Z_orb(R) to heal the balanced-LiH R_eq drift (2026-09-20)

**Count:** 1. **Verdict:** non-variational by construction — an honest negative
that *strengthens* the wall.

**What was tried.** The balanced-LiH bond-length drift (8.8% at n_max=3) was
localized (v5.14.8) to the cross-center V_ne R-slope, mechanism named as the fixed
Z_orb=1 bond orbital not contracting toward the bond as R changes. The obvious
test: let the bond exponent relax R-adaptively (set the bond block's shared Z_orb,
re-optimize per R) and check whether the drift collapses.

**Why it failed.** Setting Z_orb>1 and re-solving the balanced FCI produces
energies *below* the exact floor (E(R_true) = −9.565 vs exact −8.071 at Z_orb=2.3;
z* pegs at the grid ceiling at every R). Cause: the balanced construction's
one-body term is the hydrogenic baseline −Z_orb²/(2n²)
(`balanced_coupled.py:503`), which ties Z_orb to the *assumed nuclear charge*.
Cranking Z_orb on the physical Z=1 H centre deepens h1 unphysically (trace
−11.0→−19.6 Ha) — the code believes the nucleus got stronger. So Z_orb is not a
free variational parameter here.

**Lesson.** Do not heal the composed/balanced R_eq drift with an orbital-exponent
knob: the parameter-free construction cannot express orbital contraction without
replacing its one-body term with true kinetic+nuclear integrals — i.e. becoming a
variational (non-parameter-free) method. The genuine cure is the prolate-native
(variational, contraction-capable) route, not a knob on the composed recipe.
Distinct from the 2026-06-01 NaH Z_orb scan (fixed Z_orb per curve, binding
question). The mechanism is analytically pinned (cross-attraction slope →
point-charge limit = required force). Record:
`debug/sprint_balanced_reqdrift_mechanism_memo.md`; CHANGELOG v5.15.2.

---

### g_Vee speedup by algebra instead of sparsity — cancellation/pair-space route and the γ-series one-kernel route (2026-09-25) | 2

**Context.** In the LiH many-determinant explicit-r12 "marriage" engine, g_Vee
(the (F−F̄)²V_ee 216-triple sum) is ~all the wall time and memory; on 31 GB RAM the
π/M=16 reference was capped at truncation 1e-2 (dense kept-pair field
~1.4·nact³·NG·8 B; trunc 5e-3 OS-killed). Following the project's algebraic-first
history, two algebraic levers were tested BEFORE engineering an O(nnz) rewrite.

**(1) Cancellation / cheap pair-space route — STOP (small lever).** |F2Vee|/|g_Vee|
= 65 (heavy cancellation), but no topology class can be dropped (class nets −52..+29
Ha summing to 0.646; the triangle class alone is ~241 mHa in E_R12). Graph-
disconnected (PAIR) terms ARE reproduced exactly by a Σ T·W·W pair-space contraction
(8e-9 Ha in E, 0.2 s vs 86 s) — but they are only 9.3% (π) / 0.3% (σ) of the wall
time and hold none of the dense field. Below the 20% STOP line.

**(2) γ-derivative / power-series one-kernel route — STOP (cost).** Every geminal
kernel is a γ-derivative of the Yukawa kernel (identities verified on the grid to
FD accuracy), and the series e^{−γr12}=Σ(−γ)^k r12^k/k! over EXACT per-power pieces
(even powers via one-electron moments, odd via mode-m Neumann; ~1e-15) DOES
converge and DOES sidestep the prolate spheroidal-wave-function obstacle: 18 terms
(1s control) / 30–35 terms (real signed ρ01·ρ11) for 1e-6, float64-safe (max term
≤59× |W|). But solve count grows ~n³ (130 at n=11), so 35 terms cost ~100× the
single kernel matvec it replaces — and that matvec was never the bottleneck.

**Lesson.** The g_Vee wall is SPARSITY, not missing algebra: the dense field is owned
by TREE4 terms (star/chain into a kept vertex, e.g. f12·f13/r34), not the triangle;
all non-triangle classes are message-passing contractions over T's nonzeros. Unique
index triples: 1,156 at trunc 1e-2 (vs nact³ 262k), 56,644 at 1e-3 (vs 7.5M) —
~4.3 GB vs 267 GB. The cure is the O(nnz) rewrite (sparse compound fields + T-
restricted triangle Coulomb solves). Record: `debug/lih_gvee_diag.py`,
`debug/data/lih_gvee_diag.log`, `debug/lih_pi_m16_build_plan.md`.

---

### RE-INTERPRETATION of "Schwartz-tail hot-node patch on He Z=2 graph-native CI (CUSP-2)" (2026-09-25) | 0 (correction, not a new dead end)

The CUSP-2 row concluded "0.20% floor is small-Z graph-validity-boundary artifact (Z_c~1.84), not cusp".
RE-INTERPRETED 2026-09-25 (PI-approved He retraction): the "small-Z graph-validity artifact (Z_c~1.84)" and the
"Z=10 sign flip" were produced by the non-physical (1/16)A one-body hop that `geovac.casimir_ci._build_graph_h1`
adds on top of the exact hydrogenic diagonal (in the k=Z basis T+V_ne is exactly diagonal, so the hop is not part
of the atom's Hamiltonian). On He's PHYSICAL Hamiltonian (`h1_method='exact'`) there is no Z_c: the energy stays
above exact for all Z in [1,3] (smallest excess +10.7 mHa), and the n_max-extrapolation intercept is c = +54.2 mHa
(hop model: +6.0), set by the missing-continuum incompleteness of the fixed-k=Z hydrogenic basis. The physical
fixed-k CI reaches 1.881% at n_max=7 (above the HF limit), not 0.216%. The NEGATIVE RESULT ITSELF STANDS: a
Schwartz-tail correction does not help; only its stated mechanism is replaced. Record: `debug/he_graph_regression.py`,
`debug/data/he_graph_regression.log`; Paper 13 + paper_fci_atoms (remediated 2026-09-25); CHANGELOG v5.16.0.

### Multi-geminal linear expansion / quadratic F^2 term as the lever for the LiH marriage gap (2026-09-26)
| Multi-geminal linear expansion and quadratic F^2 term for the LiH r12 marriage | 2 | Hypothesis (after the pi marriage reached -8.0435 vs VMC-Pade -8.047) that the gap was the single-geminal / linear-in-F ansatz. VMC linear-method test on the trunc-1e-2 pi reference: the gap is geminal SHAPE, not count -- r e^{-gamma r} delivers about half the Kato e-e cusp at its variational amplitude, a single e^{-2r} geminal closes the whole gap to Pade (-8.04781 vs -8.04244), extra geminals saturate at +1.4 mHa by k=2, and F^2 adds 0.013 mHa. Lesson: choose a cusp-correct short-range (Slater-type) geminal before adding geminals. Record: `debug/lih_multigeminal_*.py`, `debug/data/multigeminal_vmc.log`; CHANGELOG v5.16.0. |

---

### RE-INTERPRETATION of "Naive de-compactification of the finite-R Dirichlet disk (Paper 53 B3)" (2026-09-29) | 0 (correction; the negative is WITHDRAWN)

The B3 row concluded that the finite-R Dirichlet disk carries a boundary obstruction that R→∞ does not remove
("collar error stays ~0.26"), and Paper 53 later restated it as a non-decaying interior rate Λ^{+0.07}.
RE-INTERPRETED 2026-09-29 (Paper 53 rebuild, PI-approved): the obstruction was a floating-point artifact of
evaluating the 0/0 Markov–Cesàro ratio g = num/den EXACTLY at the grid point ρ = R, where J_0(a_j) is ~1e-16
rounding noise. Moving that one point off the boundary, the sup error decays (agent: 0.237 → 0.070 over
Λ = 100 → 1600, ~Λ^{-0.44}; PM independent code, f = ρ²: 0.47 → 0.27 → 0.14, the same exponent), and the
collar error does not reproduce (~1e-11). The negative result itself is WITHDRAWN: no disk obstruction is
established; the disk (and the cone α ≠ 1) is OPEN. A separate defect surfaced in the same pass: the
Markov–Cesàro map is NOT positivity-preserving (a non-negative ring reconstructs negative at s = 2 and s = 4);
the earlier positivity claim was checked only on f = (ρ/R)². What stands: state-space convergence on the
FLAT plane by a positive squared-window reconstruction (Paper 53 thm:plane_gh, facts [INTERNAL THEOREM], GH
step [ARGUED]). Record: Paper 53 (rebuilt), Paper 51 lem:L6_backbone → [OPEN], tests
`tests/test_paper53_disk_obstruction.py` (pins the ρ = R artifact), `tests/test_paper53_flat_plane_squared_window.py`;
CHANGELOG v5.17.9.

### r12 t^2 (electron-electron-nucleus) geminal for the LiH residual (2026-10-05) | 1
**Hypothesis (Paper 19, 2026-09-22..27):** the 21.5 mHa between the analytic marriage (-8.049045) and exact
(-8.0705) is e-e-n correlation a pure u(r12) geminal cannot carry; an r12 t^2-type geminal through the RI-free
reductions would reach the -8.062 additive-F12 target.
**Result: STOP.** The machinery works -- u t^2 g(u) = k(u)[r1A^2 + r2A^2 - 2 r1A r2A] is an exact rank-3 sum of
one-electron weights x a two-body kernel, every energy piece (incl. the kinetic Laplacian and triangles) reduces to
reweighted pair densities, validated vs i.i.d. Monte-Carlo to <= 1.8 sigma on the 2-MO reference. But the payoff is
not there: in the Li+ core Hylleraas calculation behind the -8.062 estimate, u t^2 adds 0.35 mHa on top of
{u, u^2, s, t^2} (He 0.21, H- 0.15); the ~10 mHa t^2 increment is radial correlation the orbital reference already
carries. Molecular-analog estimate 0.3-3 mHa vs the 21.5 mHa gap. Leading candidates for the residual: the CI
coefficients frozen in the 2x2 problem (analog: 1.9-9 mHa per pair when relaxed) and the orbital basis behind the
-8.032 ceiling. Same family as the per-pair-gamma (2026-08-26) and multi-geminal/F^2 (2026-09-26) rows: correlation-
factor flexibility beyond the u-shape is not where the residual lives. Record: debug/sprint_r12t2_step1_memo.md;
debug/r12t2_step1_*.py; Paper 19 (residual paragraph corrected 2026-10-05).


### GeoVac-native bricks (hydrogenic Z/n, Coulomb Sturmian) as a better molecular basis than Gaussians at equal size (water, 2026-10-11) | 4
**Hypothesis (PI-directed, after v5.20.11):** the 41 mHa that a tuned Slater DZP gains over cc-pVDZ on water
(24 functions, frozen-core CCSD(T)) carries over to GeoVac's own zero-parameter bricks: hydrogenic orbitals
(composed_qubit's a = Z/n radial rule) or Avery's Coulomb Sturmians, with a qubit-resource bonus.
**Result: NEGATIVE, four kits.** Same 24-function count (O n<=3, H n<=2), same frozen-core CCSD(T) and
Pauli/1-norm pipeline. CCSD(T) fc: Sturmian one k per atom -74.5603 (worse than STO-3G, -75.0123);
hydrogenic Z_eff = 6 on O n>=2 (composed's screening rule) -75.9471; hydrogenic bare Z -76.0452; two-scale
Sturmian (O core kc = 7.79, valence kv = 2.28, fixed on the atom) -76.1113 -- the best native kit, still
130 mHa above cc-pVDZ (-76.2410) and 171 mHa above the tuned Slater DZP. Every 24-function kit has the same
Pauli count (107,382 fc), and the 1-norm RISES with accuracy across them (405 -> 706 Ha), so the lower native
1-norms buy nothing at matched size.
**Mechanism (O-atom diagnostic):** one shared k cannot serve core and valence (atom 3.4 Ha above tuned
primitives). Hydrogenic orbitals weld their radial nodes in place for orthogonality to a same-Z 1s; with the
contractions released the O atom is -74.757 vs bare -74.557 and Z_eff -74.420, so the fixed node structure
costs 200-340 mHa and screening moves the valence nodes away from the Z = 8 core. Sturmians at shared k span
the same space as their STO primitives (no contraction penalty), so the two-scale kit is limited only by
having two exponents. The v5.20.11 win came from exponent tuning, not from the hydrogen-like shape.
Lesson: GeoVac's case does not rest on its radial bricks being better chemistry bricks; it rests on the
one-centre structure (Gaunt selection rules, composed block sparsity). Record: debug/water_barrier_memo.md
steps 4-5; builders + slow hydrogenic-spectrum test in tests/test_water_ccsd.py; debug/water_qubit_resources.py;
CHANGELOG v5.20.12.
| Generic three-electron chain fibre as a combination of K3, elliptic and Tate periods (P3e-2, 2026-10-14; filed by `/walls` 2026-10-16) | 1 | At the generic mass triple (1,2,4) a 320-digit PSLQ (stability check at 260) finds no relation among the chain fibre, K3 periods and powers of pi, nor among K3 periods, elliptic periods and quasi-periods, and Tate numbers (log 2, log 3), while the positive control recovers its exact relation (denominator 363825) in every basis. Lesson: the generic fibre carries content beyond the K3 and elliptic periods, the three-electron analogue of Paper 59 extension; OPEN-LEANING — widen the basis (dilogarithms of mass ratios, products of elliptic periods) and the mass triples before widening the computation. Record `docs/predictions/2026-10-13_three_electron_k3.md`; Paper 59 `sec:three_electron`; walls register PERIODS-TRANSCENDENCE. |

### RE-INTERPRETATION of "Sturmian basis for deuteron polarizability with Minnesota NN (2026-06-01)" (2026-10-20) | 0 (correction of the mechanism; the polarizability negative stands)

The row's v2 lesson, "Minnesota is an effective interaction for HO" (the cause given for 20x overbinding in a
Sturmian basis), is not supported by its own script. Read 2026-10-20 (PM, after a scoping agent flagged it):
`debug/deuteron_sturmian_v2.py` line 34 labels as triplet the parameters -91.4 MeV, 0.465 fm^-2, which are
close to Minnesota's SINGLET term (published triplet: -178 MeV, 0.639 fm^-2); and it builds the basis
x^{l+1} L_n^{2l+1}(x) e^{-x/2}, which is orthogonal only with weight 1/r, while setting the overlap matrix to
the identity (line ~115) and normalizing with the matching wrong Gamma factor. Either defect alone
invalidates the energies. What stands: the polarizability negative (sum-over-states is fragile for a
continuum response; LIT is the right method), and the v1 grid failure. What is withdrawn: the claim that
Minnesota cannot be used in a Sturmian basis; untested. Consequence: the 2026-10-20 deuteron-radius door
(`docs/predictions/2026-10-20_deuteron_radius.md`) uses MT-III and a correctly orthonormal Laguerre basis
(L_n^{(2l+2)}), for independent reasons (published parameters, rational matrix elements).

### Frozen Li+ core as a Gaussian contact series matched to atomic levels only (CE, 2026-10-20) | 1

A frozen Li+ HF core was written as V_eff = -1/r + sum_{l<L} P_l sum_{k<=K} c_lk (r/a)^(2k) exp(-(r/a)^2),
a = 0.6, with the K+1 coefficients per channel fixed so the K+1 lowest atomic levels of that channel are exact
(no molecular data), and tested on LiH+ against the exact frozen-core operator F = T - 3/r + 2J - K on the
space orthogonal to the core. The registration (`docs/predictions/2026-10-20_core_eft.md`) is VOID because a
shared solver control failed, so the numbers are would-have verdicts; they do not depend on that control.
X-state error ratio per added order K (L = 3): 1.75, 2.18, 2.63 at R = 4, 6, 10 for the first step (registered
bar 3). Adding the p channel helps (15.9x at R = 6); adding d makes every error worse (contacts of size 10-40
fitting a 4e-8 defect). K = 3 is not constructible in double precision. Paper 17's PK form A exp(-7 r^2)/r^2 on
l = 0, refit to the 2s level, errs less than the contact series at R >= 3 (0.86 to 0.12 of it).
Lesson: energy-only matching on bound atomic levels fixes exterior phases only; the proton's field probes the
core interior, where a smooth contact series has the wrong wave function. A transferable core operator needs
matching data that couples to an external field (the role norm conservation plays for pseudopotentials,
Hamann-Schlueter-Chiang 1979). This is not a seventh PK reshape: the composed builder was not touched.
Drivers `debug/core_eft_A.py`, `debug/core_eft_B.py`; CHANGELOG v5.21.3.

### The kite operator as a chemistry-precision evaluator (KS, 2026-10-28) | 1

Record OE (v5.21.15) found that the kite's Picard-Fuchs operator rebuilds Y faster than a 60-digit quadrature grid.
Record KS (`docs/predictions/2026-10-28_kite_speed_test.md`, registered before timing) asked whether that holds at
chemistry precision, 1e-12, against float64 tanh-sinh quadrature graded at the ends and split along the ridge.
It does not: with the operator already given, the quadrature is about 500 times faster (0.033 s against 16 s of
processor time on one core), and about 3e5 times faster with the operator's derivation counted. The operator's Taylor
walk diverges at 20 to 40 working digits, so it cannot run below 60 digits at all (KS2 failed). The two routes agree on
Y to 7e-14. Lesson: the operator is a statement about structure and a high-precision evaluator, not a chemistry
shortcut; at double precision a plain graded quadrature wins. One parameter set, one machine. Scripts
`debug/ks_*.py`; Paper 59 `sec:f12`, the [MEASURED] paragraph after the operator-evaluator guard; CHANGELOG v5.21.20.

### Guessing a bond-angle ODE from floating-point Legendre coefficients (AO, 2026-10-28) | 1

Record AO (`docs/predictions/2026-10-28_angle_operator.md`, registered before the search) looked for the linear ODE in
x = cos(gamma) of the three-centre integral (XY|XZ) from 141 Legendre coefficients at 110 digits, by an SVD null-vector
search over sum a_ij x^j T^i, T = (1 - x^2) d/dx. Nothing was found within about 100 unknowns (STOP, both cases). The
controls then showed why this route cannot work at any affordable size: the functions are so smooth away from the
singular point that fake low-order operators fit them to the data's own precision (a known order-4 control at 200
digits and 501 coefficients: spectrum falling smoothly to 1e-120, no gap above 4.9 decades). Lesson: guess from exact
data. Splitting each coefficient exactly into rational numbers times a few fixed constants and searching mod primes
(record NA) found the one-electron operator at once (order 8, degree 31). The guessing literature works from exact
data for this reason (Bluemlein-Kauers-Klein-Schneider 2009; Bostan et al. 2009). Scripts `debug/ao_*.py`; CHANGELOG
v5.21.21.

### RE-INTERPRETATION of "GeoVac-native bricks ... vs cc-pVDZ at equal size, water (2026-10-11)" (SL, 2026-10-30) | 0 (the row's lesson stands; its 130 mHa figure is re-read)

The row's mechanism paragraph already said the two-scale Sturmian kit "is limited only by having two exponents."
The pre-registered scale ladder (record `docs/predictions/2026-10-30_scale_ladder.md`, GO; CHANGELOG v5.21.25)
measured that limit. Same 24 functions, same Slater-type primitives, same frozen-core CCSD(T). Releasing the O
exponents one group at a time, each set on the free O atom and none on water: R2 (the kit) -76.1113, R3 -76.1085,
R4 -76.1246, R5 -76.2441; with H exponents from H2 RHF, R5H -76.2480. cc-pVDZ is -76.2410. So the 130 mHa was the
exponent count, not the primitive family, and five atom-set scales beat cc-pVDZ at equal size by 3 to 7 mHa.
What does not move: Slater DZP, with water-tuned polarization and two H s exponents, is still 34 mHa below R5H;
the Pauli count is the same for every 24-function kit; and the row's lesson that GeoVac's case rests on one-centre
structure, not on its bricks being better chemistry bricks, is unchanged. Two further facts from the ladder: the
split between the two p exponents carries 0.90 of the gain on the atom and on water alike, and rung R3 is
non-monotone (atom down 3.4 mHa, water up 2.85 mHa), so the atom-to-water transfer is not one ratio per ladder.

### Reading the CCM Yukawa coefficient at finite cutoff from the compressed spectral action on the true CH window (YC, 2026-10-29) | 1

Record YC (`docs/predictions/2026-10-29_ccm_yukawa_coefficient_window.md`, registered and committed alone as 0295f53a
before scoring; GO) asked whether GeoVac's truncated outer factor moves the coefficient 4 in Chamseddine-Connes-Marcolli's
Y_2 = 4 g^2. The instrument is the Dabrowski-Dossena product D_GV (x) gamma_F + 1 (x) D_F on the true Camporesi-Higuchi
window, with one compressed multiplier pair feeding the gauge and the Higgs fluctuation, and the continuum reference by
two agreeing routes. Scored at tau = t (n_max + 1/2)^2 in {1, 4} and n_max = 2..5: c is never within 1e-3 of 4
(smallest miss 0.499; c runs from 2.00 to -105), the pure-gauge companion is 1.9 to 15 times the scored gauge
functional, and the miss grows with n_max. Mechanism (lit memo `debug/lit_scan/gauge_invariant_truncation_memo.md`,
derived there and checked on the truncated circle): compressing a function onto a fixed spectral window leaves no unitary
but the constants acting (Choi's multiplicative domain; Dong, SIGMA 18, 060, computes the truncated circle's gauge
group as U(1) x (U(1) x| Z_2) at every n), and the epsilon^2 pure-gauge term is an exact edge-crossing sum weighted by
f' at the window edge, suppressed at fixed t and not at fixed tau. It is the same defect as the order-zero and
order-one failure on the true window (Paper 32). Lesson: the naive compressed spectral action is not a gauge-invariant
instrument at finite cutoff, so it cannot read a ratio of gauge to Higgs normalizations; this says nothing about
whether the outer factor moves the 4. Every known repair changes the object: fluctuate before truncating (the window
moves with the gauge field), pass to the C*-envelope M_N with gauge group U(N), the fuzzy sphere (needs truncated
functions to form a matrix algebra; no associative odd-sphere analogue), or gauge networks (need sites). OPEN: a gauge
theory on a fixed spectral window with a nontrivial local gauge group. Cluster candidate for the walls register: the
order-zero and order-one defect of the true window (Paper 32, `tests/test_true_window_real_structure.py`). Scope:
commutative-factor compression only; WH1's almost-commutative convergence and Paper 32's H1 theorem are untouched.
Drivers `debug/graded_ac/`; CHANGELOG v5.21.27.

### RE-INTERPRETATION of "Single-axis N_φ-sweep for G4-6a refined A-coefficient extraction (2026-05-29)" and "Isotropic multi-axis refinement for A-coefficient extraction (2026-05-31)" (/qa group5, 2026-11-07) | 0 (the UV-recovery negatives stand; the target they were graded against is withdrawn)

Both rows graded the discrete cone-tip extraction against a per-t continuum target tip(t) = 1/(24 pi t) + const,
built by combining the dimensionless Sommerfeld-Cheeger derivative with a 1/(4 pi t) planar prefactor. That target
is dimensionally wrong: the Sommerfeld-Cheeger term is the t^0 coefficient of the 2D heat trace, and the exact
continuum tip (Bessel zeros on the unit disk, alpha in {1/2, 2/3, 3/2, 2}, t/R^2 in {0.01, 0.02, 0.05}) is 0.166667
at every t, against 1.49, 0.83, 0.43 from the withdrawn formula. So the lesson "A = 1/(24 pi) supplied analytically by
Theorem 1" is withdrawn: there is no A coefficient to extract. What stands: the discrete per-t tip recovery at the
lattice scale fails (FD undershoots and the spectral scheme overshoots the t-independent 1/6), and refinement in the
azimuthal direction does not cure it. Paper 51's per-t UV-target paragraph is withdrawn; record CHANGELOG v6.5.0.
| RE-INTERPRETATION of the single-constant graph-to-continuum QED projection row (2026-11-07): measured with an SO(4) channel count that paired mixed-sign spinor content; with the corrected count C×F₂ stays near 150× α/(2π) instead of growing, and C_VP/C_SE is 0.137, not ≈ 3/29. The negative (no convergence to α/(2π)) stands | 0 | See `docs/failed_approaches_ledger.md`; Paper 28; `debug/sprint_w_channel_count_correction_memo.md`. Full: the count W(n1,n2,q) is 0 or 2 inside the model window (I = 2 min); C_VP n_max=2..5 = 0.0632, 0.0926, 0.1098, 0.1195; C_SE = 0.503, 0.671, 0.793, 0.890; C×F₂/(α/2π) = 128.0, 149.3, 150.2, 143.6; graph/continuum VP at n_max=3 ~11× (was ~35×). |
| Fixed atom-set exponential (Slater) basis against ANO-R1 on a heavy-atom panel (HP, 2026-11-12) | 1 | Pre-registered: exponents set on the free atoms, nothing tuned on the molecule. On CH4, NH3, H2O, HF the Slater basis lands 11.0, 14.6, 19.0, 27.3 mHa below cc-pVDZ at fc-CCSD(T), but the same-size ANO-R1 Gaussian lands lower on all four (by 3.8, 4.4, 4.7, 1.0 mHa) with a 1.19-1.42x smaller double-factorized 1-norm. The atoms' 15.3 mHa spread of margins compresses to 3.7 mHa in the molecules. Lesson: in the Gaussian pack, a fixed exponential basis shows no separation from the best contracted Gaussians; Paper 62's water margin was against cc-pVDZ, not against ANO. Record `docs/predictions/2026-11-12_heavy_atom_panel.md`; CHANGELOG v6.7.17. |
| Peeling a found right factor off the hard four-centre key recurrences (diagnostic on FX's unscored geometry C1, 2026-11-18) | 1 | Idea: apply an already-found key operator A to an unfound key's coefficient function and search for the smaller quotient. Controls pass on both primes (AB: (4,26) from (10,76) gives quotient order 6; non-dividing factors leave the order unchanged; a wrong quotient is caught). On C1, 22 proportional classes covering the 63 unfound keys against all 8 found operators (176 pairs per prime, R <= 32, window 1300): 0 keys become findable (depth-2 0/16, single-E1 0/30, E1xE1 0/6, ln 0/4, pure-exp 0/7), and no found operator annihilates any unfound key. The control shows why: the order-6 quotient of the (10,76) carrier has degree 178 and needs 744 ansatz columns against 612 for the carrier itself, so lowering the order raised the cost (order-degree trade, Chen-Jaroschek-Kauers-Singer). Lesson: the hard keys need more rows (larger L) or a structural route, not right-factor peeling. Also: no published factoriser (Lairez periods, ore_algebra facto, Maple DFactor) runs on this machine or takes mod-p operators. `debug/peel_diag.py`, `debug/data/peel_diag_C1_summary.json`; record FXK `docs/predictions/2026-11-17_fxk_per_key_recurrence.md`. |
| RE-INTERPRETATION of the Sturmian CI (Coulomb, generalized) row (2026-11-26) | 0 | The He energies behind it (Paper 8 tab:sturmian_he) came from geovac/sturmian_solver.py Slater R^k that counted one grid point twice, 3-31% high, so every energy was 40-55 mHa too high; corrected values: standard 1.61/1.51%, Coulomb Sturmian 0.97/0.16%, generalized 0.71/0.46% at n_max = 2/3. The ranking and the crossover stand; the Sturmian advantage is larger than recorded. The Loewdin 1-norm inflation figures (2.8-4.5x) were not re-measured. Found by a /weave second-route test; see `docs/failed_approaches_ledger.md`, tests/test_paper8_sturmian_he_table.py. |
| RE-CHECK of the W1e cross-block h1 row (2026-11-26) | 0 | geovac/cross_block_h1.py's default quadrature (80x100, box 20) carries element errors up to ~0.07 Ha against a converged grid (found by a /weave twin cross-check vs shibuya_wulfman), but the LiH PES it feeds moves by <= 7 mHa; at 800x1600 (converged to < 0.3 mHa) the panel stays monotone with E(2.5) - E(5.0) = -1.119 Ha, 16.7x the 0.067 Ha reference (16.5x at the default grid). The negative stands at its stated number. `debug/w1e_crossblock_recheck.py`, `debug/data/w1e_crossblock_recheck.json`. |
| RE-MEASUREMENT of the Sturmian CI row's 1-norm inflation (2026-11-26) | 0 | With the corrected R^k (v6.20.0): Paper 8's protocol (k = 1.812, identity excluded) gives Sturmian 25.3 / 235 Ha vs standard 10.8 / 72.6 Ha, inflation 2.3x / 3.2x (was 26.3 / 242, 2.4x / 3.3x); the original BU-2 protocol (k = 1.812 / 2.180, identity included) gives 2.75x / 4.35x (the row's 2.8-4.5x). At the energy-optimal k the n_max = 3 factor is 3.7x (excluded). The inflation grows with n_max under every convention; the row's lesson stands. `debug/remeasure_p8/remeasure_p8_bu2_rk_fix.py`, `debug/data/remeasure_p8_bu2_rk_fix.json`. |
