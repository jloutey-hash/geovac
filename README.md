# GeoVac: the price list of leaving a compact world

![Status](https://img.shields.io/badge/Status-Research-blue) ![Version](https://img.shields.io/badge/Version-6.7.25-blue) ![License](https://img.shields.io/badge/License-MIT-orange) [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.18738360-blue)](https://doi.org/10.5281/zenodo.18738360)

Inside the hydrogen atom there is a sphere. Fock showed in 1935 that the atom's bound states are the harmonics of a three-dimensional sphere, and on that sphere everything is counted in whole numbers and fractions: the labels (n, l, m), how many states share an energy, which transitions are allowed. GeoVac starts from that exact, compact picture and asks one question of everything it studies: **when you leave it, what does it cost?**

Each way of leaving has a price, and the price is a kind of number. Measuring the sphere costs π. Adding a second nucleus costs logarithms. With a third, the integral leaves the two-centre class (as a function of the bond angle, assuming the constants it is built from are independent), over an elliptic radial core that two linked two-centre densities already give, and there the geometry stops climbing. Linking more electrons together keeps climbing, onto the same K3 and Calabi–Yau rungs as the banana Feynman integrals of particle physics (checked up to five linked densities). The project's record of these prices is [`docs/atlas.md`](docs/atlas.md): one row per way out, with what breaks, what survives and what it costs.

Two things this is not. It is not a new foundation for quantum mechanics: the sphere and the Schrödinger equation are two descriptions of the same mathematics. And it is not a replacement for production quantum chemistry: its own Hamiltonian builder is a fast, cheap estimator, compared with Gaussian bases at matched qubit counts, not at matched accuracy. The one matched-accuracy comparison (Paper 62: water, with a tuned Slater basis) finds that the cheapest contracted Gaussian basis measured that reaches the same accuracy costs at most 4.7 times the Pauli terms, and how much depends on the Gaussian family. No result here is externally peer-reviewed; every headline claim, with its evidence and what would refute it, is in [`docs/claims_register.md`](docs/claims_register.md).

## Where to start

| If you are | Start here | Then |
|:--|:--|:--|
| new to all of this | [`docs/geovac_story.md`](docs/geovac_story.md), the project in plain language, one page | [`papers/synthesis/geovac_field_guide.pdf`](papers/synthesis/geovac_field_guide.pdf), the longer story; [`papers/INDEX.md`](papers/INDEX.md), the status of every paper |
| a quantum chemist (Slater and Sturmian integrals) | Paper 58: exact two-centre integrals, how complex each one is | Papers 59 and 12; certified high-precision values in [`docs/certified_reference_values.md`](docs/certified_reference_values.md) |
| working on periods or Feynman integrals | [`papers/synthesis/period_ladder.pdf`](papers/synthesis/period_ladder.pdf), nine pages: the integrals of quantum chemistry sorted by the kind of number they make | Paper 63 (the ladder itself); Papers 59 and 61; [`docs/atlas.md`](docs/atlas.md); Papers 55 and 28 for the sphere's own zeta values |
| after qubit Hamiltonians | *Qubit Hamiltonians* below, and the [downloads page](https://jloutey-hash.github.io/geovac/downloads/index.html) (FCIDUMP and Pauli lists) | Papers 14, 20 and 62; the [resource dashboard](https://jloutey-hash.github.io/geovac/) |
| working in noncommutative geometry | [`docs/outreach/note_n1_su2_truncations.pdf`](docs/outreach/note_n1_su2_truncations.pdf), four pages | Papers 38, 45 and 32 |

> **Coming from Avery & Avery, *Hyperspherical Harmonics and Their Physical Applications* (World Scientific 2017)?** [`docs/outreach/avery_hyperspherical_map.pdf`](docs/outreach/avery_hyperspherical_map.pdf) maps what GeoVac builds on in that book, chapter by chapter: from the S³ label set through Fock's projection to generalized Sturmians, the Shibuya–Wulfman metric, and the quantum encoding of the isoenergetic secular equation.

The repository keeps its negative results and closed dead ends on purpose: [`docs/failed_approaches_ledger.md`](docs/failed_approaches_ledger.md) is part of the record.

---

## Qubit Hamiltonians

GeoVac constructs **structurally sparse qubit Hamiltonians** for molecular quantum simulation. The angular momentum selection rules within each same-centre block of the composed builder enforce block-diagonal electron repulsion integrals, producing Hamiltonians whose Pauli count is **exactly linear in the qubit count across molecules at fixed basis** (N_Pauli = 27.90 × Q main-group, 30.03 × Q d-block) — **51× to 317× fewer Pauli terms** than Gaussian baselines at equal qubits for H₂O (n_max = 1–3; identity-included on both sides), and 76× fewer than cc-pVDZ for LiH (each at its own qubit count: Q = 30 vs 36) (Papers 14, 20). These comparisons are at matched qubit counts, not matched accuracy; the accuracy ceilings of the underlying basis are stated plainly in *Scope and Limitations* below and in [`docs/claims_register.md`](docs/claims_register.md).

```python
from geovac.ecosystem_export import hamiltonian
h = hamiltonian('LiH', R=3.015)  # 838 Pauli terms, 30 qubits
op_qiskit = h.to_qiskit()    # SparsePauliOp
op_of = h.to_openfermion()   # QubitOperator
op_pl = h.to_pennylane()     # qml.Hamiltonian
```

Install the standalone Hamiltonian package (not on PyPI; installs from this repo):
`pip install "geovac-hamiltonians @ git+https://github.com/jloutey-hash/geovac.git#subdirectory=geovac-hamiltonians"`

---

## Headline Numbers

| Metric | Value |
|:-------|:------|
| Library | **37 systems** via the `hamiltonian()` API (35 composed molecules + He + H₂), three periodic-table rows |
| Pauli count | **N_Pauli = 27.90 × Q**, exactly linear across molecules at fixed basis (30.03 × Q d-block); within-molecule basis exponent 3.17 (small-basis fit; local slope ~3.8 by n_max = 4) |
| Advantage vs Gaussian | **51×–317×** fewer Pauli terms at equal qubits (H₂O, n_max = 1–3); **76×** vs cc-pVDZ (LiH) |
| LiH vs STO-3G | unfavourable on raw counts: 838 Pauli @ Q = 30 vs 631 raw @ Q = 12 (1.33× MORE; 3.0× MORE than STO-3G's 276 reduced); 1-norm 34.0 vs 16.5 Ha (about twice, identity included); 2.8× fewer QWC groups (64 vs 177) |
| He accuracy | **0.022%** raw (2D variational, properly variational); **0.020%** with the Schwartz cusp tail, still above exact; zero free parameters |
| H₂ accuracy | **99.97% D_e** (0.053 mHa; prolate explicit-r₁₂ CI, exact integrals, Paper 12); 96.0% via the Level-4 hyperspherical treatment on an unconverged inner hyperradial wall (Paper 15) |
| Algebraic integrals | Exact hypergeometric R^k evaluator eliminates grid quadrature for Slater integrals |
| Mathematical foundation | Fock 1935 S³ conformal equivalence, **18 symbolic checks of the continuum chain** (ten limiting-case or definitional) |

---

## Quantum Encoding Summary

| Metric | GeoVac (Composed) | Gaussian Baselines | Advantage |
|--------|:-----------------:|:------------------:|:---------:|
| Pauli count across molecules (fixed basis) | 27.90 × Q, exactly linear | O(Q^3.9–4.3) | Structural |
| H₂O, equal qubits (n_max = 1–3) | — | — | 51×–317× |
| LiH vs cc-pVDZ | 838 terms | 63,519 | 76× |
| Atomic path (He), equal qubits | — | — | 0.56× at Q = 10 (unfavorable) to 1.5× at Q = 28; 1-norm 3.1×/5.6× lower (identity excluded on both sides), at a 55–58 mHa worse He energy |

### Market Test: GeoVac LiH vs Minimal-Basis STO-3G

| Metric | GeoVac LiH (Q=30) | Gaussian STO-3G | Comparison |
|--------|:-----------------:|:---------------------:|:---------:|
| Pauli terms | 838 | 631 raw / 276 reduced | 1.33× more than raw; 3.0× more than reduced |
| QWC groups | 64 | 177 | 2.8× fewer |
| 1-norm (λ, identity included) | 34.0 Ha | 16.5 Ha | ~2× higher |

The decisive wins are the exact Q-linearity across molecules and the 76× reduction vs cc-pVDZ, not the comparison with minimal-basis STO-3G (all counts under the exact global-M_L rule, 2026-08-29).

---

## Why This Matters for Quantum Computing

The Pauli term count and 1-norm are the dominant cost factors for near-term (VQE/NISQ) and fault-tolerant (QPE) quantum simulation respectively. GeoVac's structural sparsity — from Gaunt selection rules within the composed builder's same-centre blocks, not post-hoc optimization — produces qubit Hamiltonians that are structurally cheaper to simulate than Gaussian-basis alternatives at the same qubit count (cheaper per qubit, not more accurate per qubit — see *Scope and Limitations*). The sparsity is compatible with tapering and tensor factorization; it does not carry over into a measurement-grouping scaling advantage (the QWC group-count exponent sits inside the Gaussian band, Paper 14). See Paper 14 for the encoding theory and Paper 20 for resource benchmarks.

**Universal vs Coulomb-specific (Paper 22):** The angular sparsity guarantees are universal across spherical fermion systems — they hold for Coulomb, harmonic oscillator, Woods-Saxon, and any other radial potential, depending only on l_max. ERI density at l_max=3 is verified at 6.06% (global-M_L rule; the earlier 1.44% was the retired pair-diagonal rule) regardless of V(r). The S³ conformal projection and Hopf bundle structure are Coulomb-specific (by the Fock rigidity theorem, Paper 23). The sparsity extends to nuclear shell model Hamiltonians (Paper 23: deuteron 16 qubits / 688 Pauli, He-4 16 qubits / 904 Pauli); the conformal machinery does not.

**The HO has its own discretization (Paper 24):** The 3D harmonic oscillator has a discrete graph encoding on the holomorphic sector of S⁵ via the Bargmann-Segal transform, parallel to the S³ label lattice of the Coulomb problem (Fock's projection; Paper 7). The Bargmann graph is **bit-exactly π-free** in exact rational arithmetic at every finite N_max. In the Kustaanheimo–Stiefel frame the Coulomb problem is itself a constrained 4D oscillator, and π enters both sides the same ways (a measure and spectral sums), so the two differ in representation theory and arithmetic, not in where π enters.

---

## Molecule Library (37 systems)

| Row | Molecules |
|:---:|:----------|
| 1st (Z=1-10) | H₂, He, LiH, BeH₂, H₂O, HF, NH₃, CH₄ |
| 2nd (Z=11-18) | NaH, MgH₂, HCl, H₂S, PH₃, SiH₄ |
| 3rd (Z=19-36) | KH, CaH₂, GeH₄, AsH₃, H₂Se, HBr |
| Heavier hydrides (frozen cores) | SrH, BaH |
| Multi-center | LiF, CO, N₂, F₂, NaCl |
| Transition metals | ScH, TiH, VH, CrH, MnH, FeH, CoH, NiH, CuH, ZnH |

Isostructural invariance: molecules with the same block topology produce identical Pauli counts regardless of atomic species. The composed count is N_Pauli = 27.90 × Q (main-group) and 30.03 × Q (d-block), exactly linear across molecules at fixed basis. Current per-molecule counts: `hamiltonian(name).n_terms` and Papers 14/20.

### Nuclear Systems (Paper 23)

| System | Qubits | Pauli terms | 1-norm | Notes |
|:-------|:------:|:-----------:|:------:|:------|
| Deuteron (1p+1n) | 16 | 688 | see Paper 23 | Minnesota potential, two-species JW |
| He-4 (2p+2n) | 16 | 904 | see Paper 23 | Same Q, 12.25× Hilbert space |
| Composed nuclear-electronic (deuteron block + 1e) | 26 | 710 | see Paper 23 | Nuclear + electronic block architecture; proton-spin hyperfine inputs |

(Counts corrected 2026-08-22, v5.0.0; the earlier 592 / 712 / 614 carried a Moshinsky N_tot guard.)

---

## Classical Validation Benchmarks

| System | Method | Result | Paper |
|:-------|:-------|:-------|:-----:|
| He (2e) | 2D variational (raw) / + Schwartz cusp tail | **0.022%** / **0.020%** error (both above exact) | 13 |
| He (2e) | Fixed-k = Z hydrogenic CI, physical Hamiltonian (n_max = 7) | **1.88%** (zero parameters, exact integrals; above the HF limit) | 13 |
| H₂ (2e) | Prolate explicit-r₁₂ CI, exact integrals | **99.97% D_e** (0.053 mHa) | 12 |
| H₂ (2e) | Mol-frame hyperspherical | **96.0% D_e** (inner wall R_e,min = 0.3 bohr, not converged) | 15 |
| HeH⁺ (2e) | Prolate explicit-r₁₂ CI | **R_eq −0.5%** at l = 3; energy ~1 mHa from the Kolos–Peek reference (the hyperspherical 93.1% is an adiabatic, non-variational over-binding; the consistent variational value is ~5% of D_e, Paper 15) | 12 |
| LiH (4e) | Prolate all-electron, analytic core (Route C) | **R_eq +0.2%**; energy −8.0585 Ha (analytic explicit-r₁₂ + electron–nucleus factors, variational) | 19 |
| LiH (4e) | Composed Level 3+4, PK (one atomic empirical input) | **R_eq 5.3%** | 17 |
| BeH₂ (6e) | Composed + exchange coupling | **R_eq ~18%** | 17 |
| H₂O (10e) | Composed 5-block | **R_eq 19.4%** | 17 |
| LiH (4e) | Balanced coupled, n_max=3 | **0.20% energy** (crosses past exact at n_max=4) | 19 |

---

## Quick Start

### Installation
```bash
git clone https://github.com/jloutey-hash/geovac.git
cd geovac
pip install -e .
```

### Qubit Hamiltonians (Main API)
```python
from geovac.ecosystem_export import hamiltonian

# Any of the 37 library systems
h = hamiltonian('LiH', R=3.015)
print(f"Qubits: {h.n_qubits}, Pauli terms: {h.n_terms}")
op = h.to_qiskit()  # or .to_openfermion(), .to_pennylane()

# Transition metal hydrides
h_fe = hamiltonian('FeH')
print(f"FeH: Q={h_fe.n_qubits}, Pauli={h_fe.n_terms}")
```

### Atomic Calculations
```python
from geovac import LatticeIndex

# Helium Full CI
idx = LatticeIndex(n_electrons=2, max_n=5, nuclear_charge=2,
                   vee_method='slater_full')  # physical one-body h1 (the default)
E, psi = idx.compute_ground_state()
print(f"He FCI: {E[0]:.6f} Ha")  # accuracy vs cutoff: see Paper 13
```

### Precision He (2D Variational)
```python
from geovac.level3_variational import solve_he_variational_2d

result = solve_he_variational_2d(Z=2, n_basis_R=25, n_basis_alpha=40, l_max=4)
print(f"He: {result['energies'][0]:.6f} Ha, error: {result['error_pct']:.4f}%")
```

---

## The Math.OA / NCG / Periods Arc

Beyond the quantum-computing applications above, the framework's mathematical structure has been worked out as a discrete almost-commutative spectral triple in the Marcolli–van Suijlekom gauge-network lineage (with the Perez-Sanchez 2024/2025 correction). The math.OA-facing arc lives in `papers/group1_operator_algebras/` and its synthesis; highlights:

- **Paper 38** State-space Gromov–Hausdorff convergence of truncated Dirac triples on SU(2) (Paper 38, main theorem: Fejér-kernel bound with constant 4/π, a kernel constant; O(1/n), at most π²/(n+1), [INTERNAL THEOREM] with a tapered amplitude) — **unconditional for the commutative factor** on the true Camporesi–Higuchi window, and for a fixed matrix factor C(S³)⊗M_k at the same rate; a band-limited gauge field's truncated spectrum converges, its metric convergence is open (2026-06-10: translation-seminorm metrization; kernel condition proved on the truthful substrate; dual direction via an exact-fit spinor lifted state)
- **Paper 45** Degeneracy theorem: the natural K⁺-compression route to a "Lorentzian propinquity" annihilates the spatial Dirac — the seminorm vanishes identically (bit-exact falsifier frozen in `tests/`). An earlier convergence claim through this device is **retracted** (2026-06-09; see the paper's History remark)
- **Papers 46–49** (Lorentzian metric-level claims built on the retracted quantity) are archived in `papers/archive/` (2026-09-14; see `docs/retired_papers.md`); the norm-resolvent arrow (Paper 47) and the cocycle-deficit algebra (Paper 49) survive
- **Paper 50** Re-derives the Klebanov–Pufu–Safdi continuum F-theorem values on S³ + S⁵ in closed Hurwitz form (continuum spectra; the truncation never enters)
- **Paper 56** Tannakian reconstruction closed at finite cutoff (5,864 bit-exact zero residuals); infinite-cutoff motivic-Galois identification open
- **Paper 55** A census of the S³ spectral-zeta and heat-trace transcendentals: they sit in pure-Tate / level-4 cyclotomic mixed-Tate rings (chemistry seeds, spectral determinants and Paper 61's elliptic period lie outside the census)

The "C-arc closure" sprints of June 2026 placed the Forced-Count dimension count, non-selection results and Observations in Paper 32 §VIII (tally there) — formal characterizations of where the structural skeleton ends and calibration data begins. Reader's on-ramp: `papers/synthesis/geovac_field_guide.tex`.

### Claims and verification status

**No result in this repository is externally peer-reviewed.** Every headline claim, its verification tier (symbolic proof / measured / panel-verified / internal theorem / conditional / observation / retracted), and its falsifier is catalogued in **[`docs/claims_register.md`](docs/claims_register.md)** — start there before citing anything. Project-internal vocabulary is mapped to standard terminology in [`docs/vocabulary_translation.md`](docs/vocabulary_translation.md). Two self-contained front-door notes for external readers: [`docs/outreach/`](docs/outreach/) (a 3-page math.OA summary and a 2-page periods note with ten-minute-checkable identities).


---

## Paper Series

| # | Title | Key Result |
|:-:|-------|------------|
| 0 | Geometric Packing | Packing count equal to the 2l+1 angular degeneracy; κ = −1/16 matched (an Observation) |
| 1 | Spectral Graph Theory | Eigenvalue methods, O(N) scaling |
| **7** | **Dimensionless Vacuum** | **Fock S³ chain (18 symbolic checks, ten limiting-case or definitional), SO(3N) label set (prior art, Avery)** |
| **14** | **Qubit Hamiltonians** | **N_Pauli = 27.90 × Q exactly linear; 51×–317× vs Gaussian at equal qubits (H₂O)** |
| **16** | **Chemical Periodicity** | **S_N representation theory, atomic classifier** |
| 6 | Quantum Dynamics (archived) | Rabi, spectroscopy, AIMD at O(V) |
| 11 | Molecular Fock Projection | Prolate spheroidal lattice, H₂⁺ to machine precision |
| **12** | Algebraic V_ee | Neumann expansion; H₂ 99.97% D_e (explicit r₁₂, 0.053 mHa), 99.81% re-based CI (larger truncation, optimal exponent), 92.4% σ-only |
| **13** | Hyperspherical Lattice | He 0.022% (variational) / 0.020% (with cusp tail, still above exact), fiber bundle, algebraic structure |
| **15** | Level 4 Geometry | H₂ 96.0% D_e (structural N-electron treatment; unconverged inner wall); HeH⁺ adiabatic 93.1% is non-variational (variational ~5%) |
| **17** | Composed Geometries | LiH 5.3%, BeH₂ ~18%; PK with one atomic empirical input |
| **18** | Exchange Constants | Weyl-Selberg taxonomy, π-free graph principle |
| **22** | **Angular Sparsity Theorem** | **Potential-independent ERI density (6.06% at l_max=3, global-M_L rule)** |
| **24** | **Bargmann-Segal Lattice** | **π-free HO discretization on S⁵ Hardy space** |
| FCI-A | Full CI (Atoms) | Atomic FCI benchmarks (current values in the paper) |
| **19** | Balanced Coupled | 0.20% energy at n_max=3 (crosses past exact at n_max=4), PK-free, 3-molecule census |
| **20** | Resource Benchmarks | 37-system library, Gaussian comparison, `pip install` |
| **23** | **Nuclear Shell Hamiltonians** | **Deuteron/He-4 qubit encoding, Fock rigidity theorem** |
| 21 | Synthesis (archived) | S³ proof chain, exchange constants, research program |
| **2** | **Fine Structure Constant** | **K = π(B + F − Δ) matches 1/α to 4.8×10⁻⁷ (its cubic's root to 8.8×10⁻⁸); ingredients are spectral data of S³; in a 1.92×10⁹-formula look-elsewhere search ten formulas match more closely; the combination rule is an Observation, not derived** |
| 8-9 | Bond Sphere + Sturmian | Archived 2026-12-02; its guardrail theorem, He Sturmian CI and LiH weights are in Paper 60 |
| 28, 30 | Periods of Dirac spectral sums on S³ / Wilson lattice gauge theory | Wilson theory on the label graphs: exactly solvable on the scalar graph, compact U(1) on the Dirac Rule-B graph (Papers 25 and 41 archived into Paper 30) |
| 29 | Ramanujan Hopf | Graph-RH for GeoVac Hopf graphs; Ihara zeta closed forms |
| **32** | **Spectral Triple** | **Explicit construction; §VIII non-selection results and Observations (tally in the paper)** |
| 33, 36 | Selection rules of the vector-photon vertex / Hydrogen Lamb shift | physical vertex rule (ground state couples; Ward–Takahashi exact), the vertex model's 1+6+1 partition does not survive; leading one-loop Lamb shift assembled from standard expressions (−0.534%), Coulomb-Sturmian Bethe logarithms |
| 34, 35 | Projection taxonomy / Time as projection | Two-layer framework; 28 projections × three-axis tagging |
| **38** | **SU(2) state-space GH convergence** | **Unconditional for the commutative factor; compression/lifted-state proof, translation seminorm (see claims register)** |
| 39, 40 | Tensor / Unified convergence | Same-manifold tensor case; extension to compact Lie groups (general-G convergence conditional; whether the Fejér-moment constant is group-independent is open) |
| 42 | Modular Hamiltonian | Finite-cutoff modular structure; Krein-(3,1) carrier in §11 (Paper 43 archived into it) |
| **45** | **Lorentzian degeneracy theorem** | **K⁺ compression annihilates the spatial Dirac; earlier convergence claim retracted 2026-06-09** |
| 46–49 | Lorentzian metric arc (archived) | Archived 2026-09-14; norm-resolvent arrow + cocycle-deficit algebra survive |
| 50 | CFT₃ partition function | Closed-form re-derivation of the continuum KPS F-theorem values |
| 51, 53 | Spinor-cone replica derivative / flat-plane truncations | convergent discrete replica derivative (Theorem L6); S³ spectral action two-term-exact (Chamseddine–Connes; alternative proof); flat-plane state-space GH theorem, disk-with-cone open |
| **55** | **Periods of GeoVac** | **Cyclotomic mixed-Tate at level 4 (a census of S³ spectral data); master Mellin engine census** |
| **56** | **Tannakian Substrate** | **Finite-cutoff Tannakian reconstruction (5,864 bit-exact residuals); infinite-cutoff motivic-Galois identification open** |
| 57 | Forced/free seam | forced/free catalogue (per-entry status and counts: `docs/forced_free_seam.md`; door-indexed view: `docs/atlas.md`); P5 packing-reachability is an internal-consistency check, not a discriminator |
| **58** | **l-Selection Sparsity Is an Atomic-Sector Property: The Abelian Residue of Multi-Center Bonding** | **Of the per-center angular labels only the axial m-rule is forced cross-center; exact-arithmetic census (ERI row counted, (AA\|BB) decided) using the classical two-centre closed forms; exchange equation in R of order exactly 9 proved for seven integrals (weight two for 0 < a < b); NaH binds in a seven-orbital basis at the cost of the sparsity** |
| **59** | **Two linked two-centre densities: the elliptic rung** | **The radial core of the three-centre integral (XY\|XZ) is an elliptic Bessel moment, as two linked two-centre densities give; as a function of the bond angle the integral leaves the two-centre class, assuming its constants linearly independent; water's bond-angle equations** |
| 60 | Sturmian secular equation as a quantum algorithm | Metric-free eigenproblem for atoms; two-centre Sturmian H₂ |
| 61 | Bessel-moment periods | The number theory of the three-centre integral (modular family, CM points) |
| 62 | Water at equal size | Slater versus Gaussian bases at equal size; the matched-accuracy Pauli cost of a contracted Gaussian basis is at most 4.7×, depending on the family; frozen natural orbitals from cc-pVTZ reach it at 0.37× the terms (Gaussian side only compressed) |
| **63** | **The density-graph ladder** | **Proved for 3 ≤ n ≤ 8, Coulomb kernels, one free scale: the fibre of a tree of n linked densities reaches rung n at the paper's fingerprint weights, and for centre derivatives of degree at most two with a nonzero leading coefficient Π (in general a conjecture); the rungs are elliptic, K3, Calabi–Yau, those of the banana integrals for up to five densities** |

---

## Scope and Limitations

### What GeoVac Does Well
- **Structurally sparse qubit Hamiltonians:** Pauli count exactly linear in Q across molecules (27.90 × Q), 51×–317× fewer terms than Gaussian at equal qubits (H₂O)
- **Block-diagonal ERIs:** Gaunt selection rules enforce the sparsity within the composed builder's same-centre blocks (the genuine cross-centre tensor is l-dense, Paper 58)
- **Classical benchmarks:** H₂ 99.97% D_e (Paper 12), LiH R_eq +0.2% (Route C, Paper 19), He 0.022% raw / 0.020% with the cusp tail (still above exact)
- **Algebraic Slater integrals:** Exact hypergeometric R^k evaluator eliminates grid quadrature (machine precision, 8x speedup)
- **Zero molecular fitting parameters** — all from nuclear charges and geometry, plus one empirical atomic input to the composed PK (the first ionization energy) (disclosed exception: Paper 17's PK barrier-width formula was chosen against the LiH bond length)

### Current Limitations
- **Classical PES accuracy:** R_eq errors of 5.3-19.4% for composed molecules (PK structural overcounting). Optimal for fixed-geometry quantum simulation, not geometry optimization.
- **Transition metals:** Full first series implemented as hydrides (v2.8.0); non-hydride TM molecules not yet built
- **Polyatomic accuracy:** H₂O R_eq 19.4% (composed; PK with one empirical atomic input)

### What GeoVac Does NOT Replace
- Production quantum chemistry for general molecules
- Gaussian basis integral technology for large systems
- Density functional theory for extended systems

---

## Development Methodology

GeoVac is developed using an **AI-augmented agentic research workflow**. The principal investigator (J. Loutey) provides scientific direction, physical intuition, and quality control. Implementation, numerical exploration, and documentation drafting are performed collaboratively with large language models (Anthropic Claude). All physics results are validated against known analytical solutions, NIST reference data, and a symbolic suite (18 symbolic checks of Fock's S³ conformal chain, ten of them limiting-case or definitional). No result is accepted on the basis of LLM output alone.

This workflow is itself a research contribution — an experiment in whether agentic AI tools can accelerate independent scientific research. The project has no institutional affiliation. Primary dissemination is via GitHub and Zenodo (DOI-stamped releases).

---

## Citation

```
@software{geovac2026,
  author    = {J. Loutey},
  title     = {GeoVac: Structurally Sparse Qubit Hamiltonians from Graph Theory},
  year      = {2026},
  version   = {6.7.25},
  doi       = {10.5281/zenodo.18738360},
  url       = {https://github.com/jloutey-hash/geovac}
}
```

If adapting the acknowledgment for academic papers:

> Computational implementation and documentation drafting were performed with the assistance of large language models (Anthropic Claude) under the author's scientific direction. All results were validated against analytical benchmarks and symbolic check suites.

---

## License

The code is under the MIT License (see [LICENSE](LICENSE)). The Zenodo deposit, which bundles the papers with the code, is released under CC-BY-4.0.

**Contact:** Issues and contributions welcome at [https://github.com/jloutey-hash/geovac/issues](https://github.com/jloutey-hash/geovac/issues)
