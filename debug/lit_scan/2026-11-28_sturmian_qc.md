# Lit scan 2026-11-28: Sturmian / exponential bases on quantum computers

Scope: 2024 to now. Topics: Sturmian bases on QC; isoenergetic or secular-matrix and generalized-eigenproblem block encodings; Slater/ETO vs Gaussian for qubit Hamiltonians; matched-accuracy cost; hyperspherical harmonics in quantum algorithms; J. E. Avery recent work.
Anchors: Paper 60 Sec. "The quantum algorithm and its novelty" (prior-art OBSERVATION) and abstract; Paper 14 (composed Pauli count linear in Q); Paper 62 (Slater DZP vs Gaussians at matched accuracy).
Checked against the Paper 60 bibliography and a grep of `papers/` for every item below. All are NEW (none cited anywhere in the corpus).
Quotes are from the arXiv/journal abstract pages (fetched), except item 3, which comes from the paper's own text (PDF, Sec. 1.2.5). Each quote is short because the fetch tool caps quotes.

## Verdict counts
- SCOOP: 0
- CONTRADICT: 0. No 2024-2026 paper gives Pauli counts, 1-norms or QWC groups for a Slater, ETO or Sturmian qubit Hamiltonian, so none of our comparisons is contradicted.
- SUPPORT: 3 (items 1-3)
- ADJACENT: 10 (items 4-13)
- Null searches: Sturmian + qubit/VQE/QPE; hyperspherical harmonics + qubit encoding; Avery 2024-2026 on Sturmians.

## SUPPORT

**1. Ollitrault, Gonthier, Rocca, Anselmetti, Degroote, Moll, Santagati, Streif, "Improving the runtime of quantum phase estimation for chemistry through basis set optimization", arXiv:2509.05733 (Sep 2025); J. Chem. Theory Comput. 21(23), 12034 (2025).**
https://arxiv.org/abs/2509.05733
- "Although this method leads to a reduction in the 1-norm up to 10%" (about optimizing the Gaussian contraction coefficients; the abstract adds that the gain depends on the system and shrinks as molecules grow).
- "employing a large-basis-set frozen natural orbital (FNO) strategy results in a substantial reduction in QPE resources" (the abstract reports up to 80% lower lambda and 55% fewer orbitals at the same accuracy, on 58 molecules).
- Touches: Paper 62 (matched-accuracy cost of basis choice) and the Paper 60 / §1.5 matched-accuracy caveat. It supports the point that what sets the cost at matched accuracy is how much accuracy each orbital carries, not how the integrals are tuned. **Action for the benchmarking rule:** an FNO truncation of a large Gaussian basis is now a published strongest-baseline lever. Paper 62's ANO-R2 truncation is close to it but is not the same thing. Check whether Paper 62's "at most 4.7x terms" bracket should name FNO-from-large-basis as the baseline it has not yet faced.

**2. Deb and Prasannaa, "Better accuracy with fewer qubits: Single-particle basis set optimization for quantum chemistry on quantum computers", arXiv:2608.02119 (Aug 2026; v3 Nov 2026).**
https://arxiv.org/abs/2608.02119
- "better/comparable energies with fewer qubits relative to higher quality bases"; "In the case of Li, the MSTO bases surpass the performance of cc-pVQZ bases."
- Touches: Paper 62's thesis that a basis carrying more accuracy per function lowers the cost at matched accuracy. Their "MSTO-kG" bases are re-optimized STO-kG contractions, which are Gaussian fits of Slater shapes. Resources are given as qubits, CX counts and T counts; there are no Pauli counts or 1-norms. Their tables disagree internally on Li cc-pVDZ Pauli counts (22,167 vs 131,328), so treat their resource numbers with care. Note that Li-atom FCI against cc-pVQZ is a weak test, because cc-pV*Z bases are built for valence correlation.

**3. G. H. Low, "Multivariate Quantum Signal Processing", arXiv:2610.01125 (Oct 2026), Sec. 1.2.5 (quoted from the PDF).**
https://arxiv.org/abs/2610.01125
- "The generalized eigenvalue problem is significantly more challenging." and "even using our improved weighted-cost linear differential equation solver at this point would not avoid the multiplicative cost of block-encoding B-1/2 from B."
- Touches: Paper 60's statement that the metric-conditioning multiplier is the documented cost risk of the generalized-eigenproblem genre, and that the atomic isoenergetic form escapes it. This is a 2026 primary source stating that risk, and it could sit alongside liang2022 and baek2023. MQSP gives each oracle its own weighted query cost (the abstract's eq. 1.75 has Q_B scaling with the conditioning of B). If Paper 60's molecular section prices the returned metric, this is the current best rate to cite. It also cites Low and Su, "Quantum eigenvalue processing", SIAM J. Comput. 55(1), 135 (2026), and Shao and Liu, Proc. R. Soc. A 478, 20210797 (2022), as other GEP routes. Shao and Liu is also missing from Paper 60.

## ADJACENT

**4. Li, Ong, Lin, Chen, Lin, Hsieh, "Quantum Algorithm for Low-Energy Effective Hamiltonians and Subspace Eigenvalue Problem", arXiv:2510.08088 (Oct 2025; v3 Aug 2026).** https://arxiv.org/abs/2510.08088
- Fault-tolerant algorithm for the energy-dependent Feshbach effective Hamiltonian, which finds eigenvalues "through a local secant fixed-point search". The abstract says this takes O(log log 1/eps) evaluations of the effective Hamiltonian.
- Touches: Paper 60's novelty OBSERVATION (no Sturmian basis plus quantum eigenvalue routine plus isoenergetic inversion). The novelty claim **survives**: this paper uses no Sturmian basis, and it is a forward self-consistency in E, not "fix E, solve for the scale". But it bears on Paper 60's framing that an outer energy search "would otherwise multiply the cost". Here a published quantum outer energy search costs only a log-log factor of evaluations, although each evaluation is QSVT-heavy (O~(d^3/(g^2 eps))). Recommend citing it and softening "multiply" to name what the cost is multiplied by.

**5. Georges, Bothe, Sünderhauf, Berntson, Izsák, Ivanov, "Quantum simulations of chemistry in first quantization with any basis set", npj Quantum Inf. 11, 55 (2025); arXiv:2408.03145.** https://arxiv.org/abs/2408.03145
- "solve the generic ground-state chemistry problem in first quantization using any basis set". This is a host into which a Sturmian or STO basis could be loaded. It has no basis comparison at matched accuracy.

**6. Hakim, Prayitno, Choong, Sarwono, Kwek, "Quantum Slater-exponent optimization for electronic-structure calculations on simulated NISQ computers", Phys. Rev. A 113, 022610 (12 Feb 2026).** https://journals.aps.org/pra/abstract/10.1103/jt1n-44dr
- Puts STOs inside VQE and optimizes the exponents at fixed qubit count. The abstract text came via search snippets (the APS page returned 403), so the following is unverified on the primary page: "enhancing accuracy compared with the standard methods while maintaining the same number of qubits". It reports no Pauli counts or 1-norms. It is the closest STO-on-QC paper, but it touches nothing we claim numerically.

**7. S. Bolos, "Amplitude Encoding of Slater-Type Orbitals via Matrix Product States...", arXiv:2604.26314 (Apr 2026).** https://arxiv.org/abs/2604.26314
- STOs "have been largely replaced by Gaussian-type orbitals in computational chemistry". The paper is about state preparation and grid integrals on IBM Heron, not Hamiltonian cost.

**8. Haidar, Nogueira, Karr, "Quantum Computing Approach to Atomic and Molecular Three-Body Systems", arXiv:2510.18005 (Oct 2025).** https://arxiv.org/abs/2510.18005
- First-quantized NI-DUCC-VQE for He, H-, H2+ and HD+, with errors down to about 1e-11 a.u. The basis is reported elsewhere as sampled-exponent exponential functions, which is not verified on the abstract page. The abstract says only "our approach can be extended to more complex systems with larger basis sets". This is the nearest QC treatment of the few-body Coulomb problem with exponential functions. It has no hyperspherical harmonics.

**9. Per, Rhodes, Srikumar, Dai, "Chemically-Accurate Prediction of the Ionisation Potential of Helium Using a Quantum Processor", arXiv:2502.02023 (Feb 2025).** https://arxiv.org/abs/2502.02023
- Uses a qubit-efficient encoding for He on a Quantinuum device; the result "agrees with the experimentally measured value to within true chemical accuracy". The basis is not stated in the abstract.

**10. Traore et al. (Piquemal, Giner, Toulouse), "Shortcut to chemically accurate quantum computing via density-based basis-set correction", Commun. Chem. 7, 269 (2024); arXiv:2405.11567.** https://arxiv.org/abs/2405.11567
- A matched-accuracy lever that corrects the energy rather than the basis (brute force otherwise needs "hundreds of logical qubits"). It is a competitor in kind to Paper 62's basis-quality argument.

**11. Feniou, Cherfan, Zylberman, Claudon, Piquemal, Giner, "Real-space chemistry on quantum computers: a fault-tolerant algorithm with adaptive grids and a transcorrelated extension", Digital Discovery 5, 5097 (Sep 2026).** https://pmc.ncbi.nlm.nih.gov/articles/PMC13651879/
- The motivation is that chemical accuracy needs "far more basis functions than particles". It is an alternative to compact bases.

**12. Kronenberger, Erakovic, Reiher, "Trotter Error and Orbital Transformations in Quantum Phase Estimation", arXiv:2602.18913 (Feb 2026).** https://arxiv.org/abs/2602.18913
- "localised orbitals yielding lowest circuit depths". This is context for Paper 14's locality and block structure. It has no Pauli-count scaling claim.

**13. Wang, Dowdle, Whitfield, "Encoding electronic ground-state information with variational even-tempered basis sets", arXiv:2511.03579 (Nov 2025).** https://arxiv.org/abs/2511.03579
- Two-parameter Gaussian bases (it "requires only primitive S-subshell Gaussian-type orbitals"). For H2 the abstract places them nearer cc-pV5Z than cc-pVTZ at aug-cc-pVDZ size. This is a Gaussian counterpart to Paper 62's equal-size Slater result and a possible strongest same-size Gaussian control.

## Null results (searched, nothing found)
- **Sturmian / generalized Sturmian on QC (VQE, QPE, block encoding), 2024-2026: none.** Paper 60's prior-art OBSERVATION stands. The newest Sturmian items are classical (an N-dimensional Coulomb-Sturmian basis with non-integer quantum numbers, Phys. Scr., 2025-26; Bağcı's noninteger-STO HF optimization, arXiv:2512.24509).
- **Hyperspherical harmonics in quantum algorithms: none.** Hits were classical few-body work (e.g. arXiv:2603.12668, 2408.08522). arXiv:2609.00349 uses a "hyperspherical-coordinate parameterization" of VQE amplitudes for the interacting boson model. That is a parameterization, not an HH basis, and it was not verified on the primary page.
- **Pauli counts exactly linear in Q across molecules: no competing or contradicting claim.** The literature states O(N^4) in general. Linear term counts are reported only for short-range lattice models (e.g. nuclear lattice, arXiv:2507.14690) or after truncating the interaction range between localized orbitals. Paper 14's claim is neither scooped nor contradicted.
- **STO/ETO vs GTO Pauli counts, 1-norms or QWC groups at matched accuracy: none.** Paper 62's comparison appears to be unoccupied ground.
- **J. E. Avery 2024-2026:** no arXiv paper on Sturmians or QC was found (the arXiv author page `avery_j_1` is a different person). His KU research profile lists Sturmian activity from 2003 to 2018. A 2024 ACM paper (Dornonville de la Cour, Johnsen, Avery) on GPU dualization of fullerene graphs appeared in search but was not verified on its primary page. It does not overlap with us.

## Recommended follow-ups (PI/PM decisions)
1. Paper 60 Sec. quantum: consider citing Low 2026 (item 3) and Shao and Liu 2022 next to liang2022/baek2023. Cite item 4 and replace "multiply the cost" with the actual dependence.
2. Paper 62: name FNO-from-large-basis (item 1) as a baseline lever, or measure it, under the strongest-baseline rule.
