# Paper 7 -- SMALL debt (/qa)

## SMALL sweep

- (run 1 L0b, R8) L135 "what is the radius of this sphere?" -- antecedent reads as the lattice's sphere (W1-adjacent);
  reword to "the sphere onto which Fock's projection maps momentum space".
- (run 1 L0b, R9) L300 "the prefactor Z/(2 pi^2) being the Fourier transform of -Z/r" -- the transform is
  -Z/(2 pi^2) (tests/test_paper7_fock_kernel.py::coulomb_ft_prefactor); say "minus the Fourier coefficient of -Z/r".
- (run 1 L0b B2) Appendix item 9 "All identities verified at concrete floating-point values" -- the test checks only
  the unit-sphere constraint and chordal identity at one point pair.
- (run 1 L0b B3) L1053 "density overlap formula (Sec. V)" -- owner is sec:vee_s3 (Sec. VI); add [PRIOR ART] Parseval.
- (run 1 L0b B4) L416, L598-602, L852 "s-orbital pairs" underclaims: Parseval monopole F^0 holds for any pair; F^k, G^k
  (k > 0) need the 3-D convolution.
- (run 1 L0b B8) L693-694 even nu attributed to exchange; L = 0 parity gives even nu, exchange picks the singlet.
- (run 1 L0b B12) L1004 "18 tests implemented in sympy ... each verifies a specific algebraic identity" -- 17 sympy + one
  numerical; ten limiting-case/definitional/non-discriminating.
- (run 1 L0b) L1071 "1,218 singlet configurations" -- no test or disclosure; add to the "measured values not re-run" line.
- (run 1 R1) Title "Recovering the Schrodinger Equation on a Scale-Invariant Label Lattice": the recovery is Fock's
  projection acting on the label set; body consistent, title shorthand. Leave unless a lens grades it LARGE (W1).
- (run 1 R1) L42 intro "central results" list omits the continuum result (item 5); L51 roadmap omits sec:continuum
  and sec:N_electron.
- (run 1 R1) L133 "[MEASURED] ... tracks the residue of n_max modulo 3" vs L127/L131 [INTERNAL THEOREM] for the same
  mod-3 dependence.
- (run 1 R2) L49 "These claims are supported by a suite of 18 symbolic checks" -- "these" includes item 1 (lambda_max,
  the wall), which rests on Paper 0 sec. VI and test_graph_s3_nonconvergence.py, not the 18 checks.
- (run 1 R2, NIT surface) Paper 57 J13 "That exponential of pi is the whole continuum price" drops the owner's
  "non-relativistic one-electron, squared quantities only" scope (names its owner).
- (run 1 R1, NIT) L195 "the algebraic engine behind the emergence of the Coulomb potential" -- dual-description form.
- (run 1 L3) Appendix items 14 and 16 test the same identity (Delta cos chi = -3 cos chi; 16 on the Fock image
  (p0^2-p^2)/(p0^2+p^2)); item 11 is definitional (derivative of Omega's definition). "Ten of eighteen" holds with
  11 counted definitional and 14 discriminating; say so in the appendix (independent discriminating checks: seven).
- (run 1 L3) test_lattice_spectrum::test_csat_samples_understate... is one-sided (C_sat + 0.05 stays green); the
  closed form is pinned two-sided in test_paper1_block_spectrum -- cite it beside the 591-cutoff sentence.
- (run 1 L3) He -11/4, 27/16, -729/256 tagged [SYMBOLIC PROOF] but guarded by float checks (1e-10, 1e-6) in
  test_casimir_ci; an exact-Fraction assertion would match the tag (guard owed; PM may build).
- (run 1 L3, upgrade) ~L860 H2+ parenthetical "asserts only ... error below 0.01% and R_eq within 1%" is stale and
  understates: test_paper11_spectral_radial asserts 1e-13 Ha; test_paper11_h2plus_pins pins R_eq to 1e-5 of 1.99719.
- (run 1 L5 #2, NITs naming the owner) "energies follow from n^2-1 through the energy shell" without the kernel step:
  Paper 11 L36-38, L119-120, L1039; Paper 34 L453-455; Paper 55 L148-149; Paper 18 L194-195, L3024-3026. Credit/qualifier
  drops: Paper 0 L837 "developed in Paper 7" (audited); Paper 22 L658-660 (add fock1935); Paper 15 L95-97 "18/18 symbolic
  checks"; Paper 29 L1022 bibitem note; Paper 24 L90-91; Paper 19 L471; Paper 32 L4972 and Paper 57 L624 "Paper 7's
  chordal-distance identity" (Fock's); FCI-M L78-81; claims_register row 1 (ten-of-18, fock_kernel test);
  topic_to_paper_lookup L12. Field guide L201, L544; group3 synthesis L183-190, L1345, L463.
- (run 1 L5 #2, NIT code) geovac/nuclear/harmonic_shell.py L10, spin_orbit.py L11 "Paper 7 (S^3 proof)";
  lattice_index.py L26 and benchmark.py L698 "Paper 7, Eq. 14" (graph-native kinetic term).
- (run 1 L5 #2, off-family, for the PM) Paper 32 L2011 "Paper 7's g_3^Dirac" (Paper 2's?); Paper 24 L92-94 Paper 18
  "calibration exchange constant" pi (layer withdrawn 2026-10-19); bibitem titles of Paper 7 at Paper 55 L3275, field
  guide L1150, Paper 57 L716 (C11 outside the paper_7 gate scope).
- (run 1 L5 #1) group3 synthesis L641-668 lists Paper 7's contributions (a)-(d) without item 5 (continuum release).
- (run 1 R3) Measured range of the lambda_max saturation stated three ways: abstract "through n_max = 30", intro item 1
  "30 and 70", New Contributions item 1 "through n_max = 30" then 591 cutoffs to 600 (test_lattice_spectrum also pins
  1000); the "[MEASURED] ... through 30" lead-in also introduces the [INTERNAL THEOREM] item (i).
- (run 1 second L5, SMALL code/docstring) Slater-integral credit to Paper 7 (owner has only Parseval F^0, s-pairs):
  Paper 34 L1368 "F^k and G^k ... (Paper 7 sec. VI.B, Paper 12)"; geovac/hypergeometric_slater.py L32, L299;
  geovac/composed_qubit.py L244. Lattice nodes placed as points on S^3 (owner: no node-to-point identification):
  geovac/hopf_bundle.py L8, L11; geovac/lattice_index.py L210.
- (run 1 second L5, off-family) tests/test_trunk_qa_kappa.py L230 "the 'derivation' asserted in Paper 7" (now an
  Observation); group3 synthesis L526-528 calibration-pi wording vs the 2026-10-19 withdrawal (check against Paper 18).
- (run 1 second L5, NITs naming the owner) Paper 50 L277-279, Paper 35 L178-180 and L654, Paper 23 L268-270, Paper 18
  L2946, FCI-M L570/L694, field guide L412, Avery map L84-85, claims_register row 2, group2 synthesis L224-225;
  geovac_story.md L18-19 "two descriptions of the same thing" (true at the label level only).
- (run 1 second L5) Appendix module II: describe items 14 and 16 as the same identity (Summary list now says so).

## Open (blocked)

- (run 1 L0b, upgrade candidate) New Contributions item 4 "adjacency nonzeros scale as V^{1.07}": bounded degree
  d_max = 4 gives nnz(A) <= 4V exactly. A strengthening of a figure Paper 1 owns; route through Paper 1 (trunk run).
