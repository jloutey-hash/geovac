# Spectral truncations and their convergence: literature scan, 2024 to 2026-11

Date 2026-11-28. Read-only scan. Anchors: Paper 38 and Paper 40 (group1), their bibliographies, and the earlier scans `gauge_invariant_truncation_memo.md` and `prior_art_truncation_symmetries_memo.md`. The list below gives only work that is **not in the Paper 38 or Paper 40 bibliography**. Items the earlier scans already found are marked (prev. scan). Quotes are verbatim from the primary source (arXiv abstract or HTML). The fetch tool caps quotes at 125 characters, so some are clauses.

## Verdict

- **SCOOP: none.** No 2024-2026 work gives a quantitative rate for Dirac (Camporesi-Higuchi) truncations of S^3/SU(2). None proves a lower bound d_GH >= c/n, proves convergence in the Dirac-commutator seminorm, or proves metric convergence of inner fluctuations on a truncation.
- **CONTRADICT: none.**
- **Solved OPEN items: none.** P38 (i), the lower bound and best constant, is still open. So is (iv), the Dirac seminorm and the gauge-sector metric.
- **One prior-art gap to fix (classical, outside the date window):** Cartwright-Kucharski (1988) give Jackson's theorem with a Jackson-type kernel on any compact connected Lie group. Borda (2021) states in print that the plain Fejér kernel loses a logarithmic factor on Lipschitz functions in sup norm, and that Jackson-type kernels remove it. Our Fejér rate (4/π) log n/n and the tapered rate π²/(n+1) are therefore the known Fejér-versus-Jackson dichotomy. P38 should cite this, not only Korovkin.
- **Paper 38 bibliography gap:** Leimbach (complete GH convergence, Kerr) is in Paper 40's bibliography but missing from Paper 38's. It bears on prop:matrix_extension.

## Hits

### 1. Camper, Giannakis, Hoefer, "Convergence of spectral smoothings from compact quantum group actions", arXiv:2609.40189 (2026-09-30). **SUPPORT / ADJACENT**
URL: https://arxiv.org/abs/2609.40189
- Quote (abstract): approximate identities "in L^1(𝔾) may be used for approximations of the original space 𝒜 under the quantum Gromov-Hausdorff distance."
- Quote (Cor. 3.10): "in the both the complete and the quantum Gromov-Hausdorff distance".
- Quote (Cor. 4.2): "Then, d∗φt(e)→0 as t→∞."
- What it says: the GH error is controlled by γ_t, which is bounded by the first moment d∗φ_t(e) of the smoothing kernel. This is the same mechanism as our γ_n, the Fejér-kernel mass-concentration moment. They give no closed form and no rate, and they treat no SU(2) or Dirac case.
- What it touches: P38's bound d <= γ_n with γ_n → 0 (SUPPORT, an independent statement of the same moment mechanism). It also proves complete-GH convergence, the supremum over all matrix levels. That is ADJACENT to prop:matrix_extension (uniform in k), but it is not the same object: they take matricial state spaces of C(G), while we take C(S^3)⊗M_k with SU(2)_R acting on the matrices. Cite it in P38.

### 2. Peng and Wang, "Quantum Gromov-Hausdorff convergence of spectral truncations for compact quantum groups with proper length functions", arXiv:2604.27475 (v1 2026-04-30, v3 2026-11-14). **ADJACENT (closest to Paper 40)**
URL: https://arxiv.org/abs/2604.27475
- Quote (Thm 1.3): "Let G be a coamenable compact quantum group equipped with a proper length function ℓ."
- The conclusion is quantum-GH convergence of truncations under higher-order commutator seminorms L_ℓ^k. Their D is diagonal on Peter-Weyl blocks, D(u^α_ij) = ℓ(α)u^α_ij, not a spin Dirac operator. SU(N) and SO(N) are worked examples. No rate.
- What it touches: Paper 40 (all compact semisimple G). This is qualitative convergence for SU(N) in a different seminorm, with no window Dirac and no Fejér constant. It does not settle the open question in P40 of whether the Fejér-moment constant is the same for every simple group, and it does not settle Dirac-seminorm convergence (P38 iv). Cite it in P40's related-work section.

### 3. Bhatt, Guin, Sharma, "Gromov-Hausdorff convergence of spectral truncations for noncommutative tori", arXiv:2610.01132 (2026-10-01). **ADJACENT**
URL: https://arxiv.org/abs/2610.01132
- Quote: "We prove the Gromov–Hausdorff convergence of the state spaces, equipped with Connes' distance function, of the operator systems associated with spectral truncations for noncommutative n-tori, n≥2."
- What it touches: the Leimbach-van Suijlekom torus pattern (P38 cites it), now deformed. No rate in the abstract. They also compute C*-envelopes and propagation numbers.

### 4. Verhoeven, "Spectral truncations of SU(2) and the spectral localizer", arXiv:2610.19791 (2026-10-14). **ADJACENT, and the CH window is its object** (prev. scan)
URL: https://arxiv.org/abs/2610.19791
- Quote: "including the C*-envelope and uniform bounds on the propagation number".
- Content (prev. scan, Thm 4.10): for the Dirac truncation of SU(2), the C*-envelope is M_N and 2 <= prop <= 8. There is no GH convergence result and no gauge treatment.
- What it touches: P38's operator-system description of the true window, and the line-182 context, where prop = 2 is stated for S^1 only. Recommend citing it in P38 as the operator-system invariants of the same window. P38 does not cite it now.

### 5. Latrémolière, "Metric spectral geometry of Z^d-crossed products beyond equicontinuity", arXiv:2610.05952 (2026-10-05). **ADJACENT**
URL: https://arxiv.org/abs/2610.05952
- Quote: "We also establish a general finite-mode criterion for convergence in the spectral propinquity."
- What it touches: P38's [OPEN] tunnel / spectral-propinquity remark (line ~905). A finite-mode criterion might be a route to propinquity, as opposed to state-space GH, for finite truncations. Its hypotheses were not checked against the CH window. Worth a full read before any propinquity claim.

### 6. Latrémolière, "How to approximate the flat spectral triple of a quantum torus by fuzzy tori: a twisted tale", arXiv:2607.01681 (2026). **ADJACENT** (prev. scan)
This is spectral propinquity for matrix approximants. Prev. scan quote: discrete calculus is non-local, so "the Leibniz rule fails". It is relevant to order-zero and order-one failure on truncations.

### 7. Connes and van Suijlekom, "Quadratic forms, real zeros and echoes of the spectral action", arXiv:2511.23257 (2025-11-28; CMP 406 (2025) 312 per the author's page). **ADJACENT**
URL: https://arxiv.org/abs/2511.23257
- Quote: "the resulting matrices exhibit a structure previously encountered in perturbative expansions of the spectral action".
- What it touches: the finite-cutoff spectral-action structure. Its subject is finite truncations of quadratic forms related to the zeta function. It is not a truncated triple and gives no Yukawa coefficient. It does not affect the YC obstruction.

### 8. Hekkelman, "Trace formulas in noncommutative geometry", arXiv:2506.21950 (2025-06-27, thesis-type survey). **ADJACENT**
URL: https://arxiv.org/abs/2506.21950
- Quote: "an approximation of the noncommutative integral for spectrally truncated spectral triples".
- This collects the Hekkelman-McDonald integral and the Szegő limit results (JFA 2025, already cited in P38).

### 9. Kaad and Kyed, "The quantum metric structure of quantum SU(2)", arXiv:2205.06043 (v3 2025-03; EMS Memoirs 18, 2025). **ADJACENT**
URL: https://arxiv.org/abs/2205.06043
- Quote: "We introduce a two parameter family of Dirac operators on quantum SU(2) and analyse their properties from the point of view of non-commutative metric geometry."
- They recover the round 3-sphere in a special case, using a quantum Berezin transform. This is a q-deformation, not a spectral truncation, and gives no rate. It is relevant only if P38 discusses SU_q(2).

### 10. Barrett and Burridge, "Fuzzy geometries with an internal space", arXiv:2604.19549 (2026). **ADJACENT** (prev. scan)
Inner fluctuations on matrix geometries. Quote (via search, abstract): "For a spectral triple with a matrix geometry as the 'manifold' this is no longer true." Here "this" is the gauge-field reading of inner fluctuations. It addresses the gauge sector on matrix algebras, not on operator-system windows, and does not close P38 (iv).

### 11. Chamseddine, "Hearing the shape of the universe", arXiv:2511.05909 (2025-11-08). **ADJACENT (review)**
A review of the spectral action and the gauge-Higgs sector. It does not treat truncated triples or a finite-cutoff Yukawa coefficient, so the YC obstruction (Choi; Dong) stands.

## Classical prior art missing from P38 (outside the date window)

### A. Borda, "Berry-Esseen smoothing inequality for the Wasserstein metric on compact Lie groups", J. Fourier Anal. Appl. 27 (2021) 13, arXiv:2005.04925. **SUPPORT (prior art for the kernel dichotomy)**
- Quote (p. 14, ellipsis is mine): "in the case p = 1 we necessarily lose a logarithmic factor in M; the reason is that the Fejér kernel does not approximate Lipschitz functions optimally in the supremum norm."
- Quote (same page): "An elegant proof of Jackson's theorem on an arbitrary compact, connected Lie group was nevertheless found by Cartwright and Kucharski".
- What it touches: P38's γ_n ~ (4/π) log n/n reading as "a kernel constant, not the rate", and eq:korovkin_rate (taper gives O(1/n)). The log loss of Fejér, and its removal by Jackson-type kernels on any compact connected Lie group, is published. Our explicit constants (4/π, π², b ≈ 4.109) appear to be ours. The O(1/n) Jackson-type approximation rate on SU(2) is classical. P38 should credit Cartwright-Kucharski and Borda next to the taper result. Paper 40 should too, for the "all compact semisimple G" taper.

### B. Cartwright and Kucharski, "Jackson's theorem for compact connected Lie groups", J. Approx. Theory 55 (1988) 352-359.
Seen only through Borda's reference [12]; the primary text was not fetched. Verify before citing.

## Search coverage and gaps

Searched: operator-system truncations; state-space GH, quantum GH and propinquity for truncations (2024-2026); Fejér and Jackson kernels on SU(2) and compact Lie groups; Dirac truncations of S^2 and S^3; gauge groups and inner fluctuations on truncations; real structure and order-one under truncation; spectral action at finite cutoff and the Yukawa coefficient; van Suijlekom's publication list. Nothing 2024+ on the real structure or order-one condition for spectral truncations turned up beyond Glaser-Stern (prev. scan). The KO-3 sign and Toeplitz boundary-term results in P38 have no competitor found. Not read in full: 2609.40189 (last 16k characters), 2604.27475 (proof sections), 2610.05952 (body).
