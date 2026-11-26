# Paper 63 (Trees of Linked Electron Densities Climb the Banana Ladder) — `/qa` profile

> **RE-FROZEN 2026-11-06 after FULL #1 (see the change log); first frozen 2026-11-06 — PI co-write done.** Branch criterion frozen as written (six clauses);
> all nine C8 headlines frozen; run shape **unseeded** (the standing calibration record is cited;
> the seed plan below stays on file for a later `seeded` run). The goalposts below are fixed for
> the first `/qa paper_63` FULL run, which the PI invokes.

> **Inherits the shared criteria in [`docs/qa/criteria.md`](criteria.md).** This
> file supplies only the Paper-63 scope + deltas + watch-notes.

> **STATUS (2026-11-25): latest run FULL #6 (loop run 3, v6.19.0). Every dimension 0 OWNER-LARGE after one
> code guard gap was fixed under the L5 guard-gap rule (PI 2026-11-25) and the code dimension re-reviewed clean;
> RESEARCH-GRADE EARNED, on that reading (see the change log); coverage 15/15. Not PASS: the SMALL sweep in
> `docs/qa/paper_63.debt.md` is open.**
>
> **RESEARCH-GRADE:** 2026-11-25 @ v6.19.0 (FULL #6, loop run 3)

**Scope (single-paper + synthesis footprint):**
- **Paper 63** — `papers/group3_foundations/paper_63_density_graph_ladder.tex`
  ("Trees of Linked Electron Densities Climb the Banana Ladder: Period Classes of Molecular
  Integrals over Exponential-Type Orbitals").
- **C9 (synthesis) = GATING from day one.** The group3 synthesis carries
  `\subsection{The density-graph ladder (Paper~63)}` (the rung paragraph moved from the
  group2 synthesis on 2026-11-06, prefaced by the dictionary sentence) plus its bibitem;
  the group2 synthesis keeps a one-sentence pointer in its Paper 59 subsection. Paper 59
  was certified under a stale "no synthesis footprint" premise for a full run; this
  record does not inherit that premise. The scope therefore carries
  `synthesis/group3_foundations_synthesis.tex` (gate `paper_63`, 2 files).
- **Companions, in scope only where Paper 63 restates them (C7):** Paper 59 (the
  three-centre radial core, `sec:genus`/`sec:f12`; the H2 geminal master,
  `tests/test_paper59_h2_geminal_master.py`, is cited by both papers and keeps its
  name), Paper 61 (the modular arithmetic), Paper 18 `sec:level2_genus` (the genus
  grading; one pointer sentence to Paper 63 added 2026-11-06), Paper 57 sub-domain J
  (rows J4, J7, J10, J11 now home in Paper 63).
- **Out of scope:** the rest of group3 (its own `group3.done.md`), Paper 59's
  remaining sections (its own `paper_59.done.md`).

**Deterministic `--gate`:** `paper_63` (`debug/qa/qa_scopes.py`; Paper 63 is also a
member of `group3`, so `--gate group3` reaches it, unlike Papers 58/59/60 in group2).

## Dimensions to exercise (ALL, one invocation — FULL run, first cert of a fresh target)

- **Code / test-backing (C1–C2)** — `code-reviewer` ×1 (Opus-tier: the standing calibration record found
  Sonnet code reviews PARTIAL; 2 seeds if `seeded`). Map +
  **RUN**: `tests/test_paper63_dictionary.py` (the Yukawa-derivative dictionary and the
  Euler-operator weights), `tests/test_paper63_tree_bound.py` (prop:tree_bound; run with
  `--slow`, three of its cases are slow), `tests/test_paper63_four_centre_genus.py`,
  `tests/test_paper63_three_electron_k3.py`, `tests/test_paper63_generic_slice.py`,
  `tests/test_paper63_four_density_rung.py` (tree identity, the order-$n$ operators,
  the Hadamard/banana identity for $n = 2..5$, Fuchs irreducibility, the Ising
  thresholds), `tests/test_paper63_four_density_star.py`,
  `tests/test_paper63_four_density_path.py`, `tests/test_paper63_density_ring.py`,
  `tests/test_paper63_chain_slater_slice.py`, the geminal cluster
  (`test_paper63_{mg_mechanism,ga1_geminal,ga3_geminal,gy_gaussian,one_formula,geminal_shapes}.py`),
  the kite cluster (`test_paper63_{ib_kite,y_minimal_order,kite_ninth_point,master_count}.py`)
  and the pricing pair (`test_paper63_{operator_evaluator,production_geminal_fit}.py`).
  For each: does the test prove the claim (not tautological / weaker than prose /
  right-answer-wrong-reason)? The matrix rows (`docs/claim_test_matrix.md`, the
  "Paper 63 `sec:...`" rows) name what is guarded and what is RECORD ONLY; a reviewer
  who finds prose resting on a record-only item at a tier above [OBSERVATION] reports it.
- **Paper claims / prose (C3, C5, C6, C7, C8 + branch criterion)** — `claims-reviewer`
  ×1 (Opus-tier; 2 seeds), enumeration-forced: every `[TIER]` tag (3 SYMBOLIC PROOF,
  1 SYMBOLIC PROOF + PRIOR ART, 3 SYMBOLIC, 24 SYMBOLIC + MEASURED, 12 MEASURED,
  5 OBSERVATION, 1 OBSERVATION + PRIOR ART, 12 PRIOR ART at the draft date), every
  headline, every `[OPEN]` / cap.
- **External citations (C4)** — `citation-reviewer` ×1 (Sonnet-tier; 2 seeds). Risk
  surface: the banana / Calabi-Yau literature (AESZ tables, Almkvist-Zudilin, Bönisch
  et al. 2021, Vanhove), the Bessel-moment literature (Bailey 1936; BBBG 2008 eqs. 30
  and 33; Broadhurst 2009, arXiv:2212.01962), the uniqueness relation and the one-centre
  dilogarithms (Remiddi 1991; Fromm–Hill 1987; Pachucki–Puchalski–Remiddi 2004), Brown
  2009 (periods of massless graphs), the IBP method (Puchalski–Kędziera–Pachucki), the
  Averys' momentum-space treatment and Monkhorst–Jeziorski 1979 (the placement section).
- **Synthesis faithfulness (C9)** — GATING on the group3 synthesis subsection.
- **Deterministic (C10–C25)** — the step-1 scripts, `--gate paper_63`. C25 owns seven
  registry ids re-homed here on 2026-11-06 (`p59-four-centre-genus-one`,
  `p59-three-electron-k3`, `p59-coulomb-ring-elliptic`, `p59-correlated-triangle-k3`,
  `p59-ising-thresholds`, `p59-tree-banana-hadamard`, `p59-slater-slice-membership`;
  the ids keep their `p59-` prefix as history).
- **Completeness-critic** ×1 (FULL run).

## Branch-defining criterion (FROZEN 2026-11-06, PI-approved; inherits Paper 59's swap): transcendence-tier + open-frontier honesty

Paper 63 is a differential-Galois / period-class paper, so group2's chemistry
benchmarking criterion is vacuous for it and group3's foundations criterion does not
reach its molecular integrals. The criterion below is a sharpening of the shared C3
(prose ≤ tier) + C8 (headline honesty) + C5 (no §3 negative suppressed). Reviewers
verify ALL of:

1. **SYMBOLIC PROOF means a proof.** The dictionary (`sec:dictionary`: every
   exponential-type orbital is a polynomial differential operator in exponent and centre
   applied to the $1s$ Yukawa function; at the fibre every $s$-type density weight is a
   polynomial in $c$, $c^{-1}$ and the Euler operators applied to the $1s$ weight (for
   $\ell>0$ the centre derivatives leave momentum factors; any restatement extending the
   Euler identities to $\ell>0$ is MATERIAL); so every rational-kernel multi-density
   integral is that operator applied to the $1s$ integral of its graph and **lies in its
   $D$-module**) carries `[SYMBOLIC PROOF]`. The **rung bound** is proved only by
   prop:tree_bound, for trees of $s$-type densities on the one-scale slice at the
   holomorphic-period level. Any sentence asserting or relying on a rung bound outside
   that scope (rings, other slices, the integrated value; the fibre bounds of
   prop:tree_rung / prop:tree_rung_l are separate, Coulomb kernels at the fingerprint
   weights; cor:slater_order extends prop:tree_rung to every $s$-type Slater weight of prop:rung on
   the same slice with Coulomb kernels; $\ell>0$ at Slater weights is not covered), is MATERIAL.
   **Attainment (re-frozen 2026-11-21, clause (d) added after v6.8.6) is proved in exactly four
   clauses:** (a) prop:tree_bound, the holomorphic period, $n\le8$, period not identically
   zero; (b) prop:star_attain, the fibre of $s$-type trees at the fingerprint
   weights, $3\le n\le8$, slice with one free scale; (c) prop:tree_attain_hom, centre
   derivatives of degree $\le2$ (mixed degrees allowed, scale derivatives not covered)
   with $\Pi\neq0$, $3\le n\le8$, same slice; (d) cor:cancelling_root, the single $\Pi=0$ tree it
   names (the chain of three with $p_z$ leaf, $p_z$ middle and the cancelling root
   $(\nabla^2-\tfrac52h_2)$, slice $(t;1,1)$, Coulomb kernels). Any attainment claim outside these
   ("trees reach their rung" without the fingerprint-weight or $\Pi\neq0$ scope, $\Pi=0$ beyond the
   tree of clause (d), scale
   derivatives, $n\ge9$, "the rung equals the $1s$ rung" for general fibres,
   "orbital-independent" read as equality) is MATERIAL. **The odd-piece identification**
   (every composition factor is a factor of some $F_k$ or of a banana operator) holds for
   $n\le7$ only; any reading for $n\ge8$ is MATERIAL.
   A `[SYMBOLIC PROOF]` tag resting on a numerical check alone is MATERIAL.
2. **A rung is an operator, not a number.** The tree ladder names the operator of the
   one-scale family (Legendre ⋆ equal-mass banana; $n = 4$ AESZ #58). The generic
   three-electron fibre is a K3 function integrated once on every slice tested, with no
   relation to K3 and elliptic periods found in any basis tried (P3e-2, OPEN-LEANING on
   the walls register). No sentence may collapse "sits on the K3 rung" into "is a K3
   period" or "is a sum of products of elliptic integrals" at generic scales = MATERIAL.
3. **The Hadamard/banana identity is checked for $n = 2..5$ and is PRIOR ART for the
   operators.** The operators are Almkvist–Zudilin / the AESZ tables; the corpus's
   contribution is the route from a molecular integral to them and the tree identity.
   "For all $n$", "we prove the banana ladder", or crediting the operators to GeoVac =
   MATERIAL (registry `p59-tree-banana-hadamard`).
4. **The ring drop is uniqueness, not rings.** The Coulomb triangle sits on the elliptic
   rung because its loop integrates out exactly (star-triangle); the correlated triangle
   with exponential geminals does not drop (K3 rung at $\gamma = 1$, $3/2$, $2$; order nine
   also at $\gamma = 1/2$ and $3$; the order-four drop at $\gamma = 1$ is the equal-mass
   degeneration). "Rings never
   climb" or "every loop lowers the rung" = MATERIAL (registry
   `p59-coulomb-ring-elliptic`, `p59-correlated-triangle-k3`). Only the triangle was
   computed (cap four).
5. **The conjecture stays bounded.** `sec:conjecture` is `[OBSERVATION + PRIOR ART]`: a
   pattern across the tested instances with its four caps stated (fibre vs integrated
   value; the three-dimensional reduction and bounds of prop:tree_reduction /
   prop:tree_rung(_l), with attainment computed for $n=3,4$ and proved only in clauses
   (b) and (c) of criterion 1; the dictionary a bound only for $s$-type trees on the
   one-scale slice, attainment there at the holomorphic-period level for $n\le8$; one
   ring, and the generic fibre's content evidence). conj:tree_attain is open only for
   $\Pi=0$ beyond the one tree of cor:cancelling_root (and scale derivatives are outside it);
   its [ARGUMENT] paragraph does not reach $\Pi=0$. The nearest theorem (Brown, massless graphs) is cited as such; the
   Symanzik-polynomial proof is explicitly not attempted. Any "theorem", "derived" or
   "proved" on the conjecture, on $\Pi=0$ beyond cor:cancelling_root's tree, or on scale
   derivatives = MATERIAL.
6. **Pricing is pricing.** The operator-evaluator and production-fit results are
   `[MEASURED]` costs on one machine and one configuration, on model densities; the
   operators are "structure, not a shortcut" for chemistry. Any "exact ⇒ faster
   chemistry" or "F12 energy error" reading = MATERIAL (exact ≠ accurate, inherited from
   Papers 58 and 59).

## Paper-63-specific watch-notes (the risk surface — ranked)

- **W1 — the dictionary's reach [HIGHEST RISK; criteria 1, 5].** The abstract,
  introduction, conjecture status, scope and conclusion restate the dictionary. Verify
  each keeps module membership as the general statement, scopes any dictionary rung bound
  to $s$-type trees on the one-scale slice (prop:tree_bound), and claims attainment only
  in the three clauses of criterion 1 (re-frozen 2026-11-21);
  and that cap three survives in every summary surface (Paper 59 pointers, the syntheses,
  the field guide, the Avery reading map, INDEX).
- **W2 — the K3 claims at generic scales [criterion 2].** `sec:three_electron` and the
  group3 synthesis both carry the P3e-2 negative. Verify neither reads the K3 fibre as
  the K3 period of the integrated value; verify the second slice (t;1,2) and the Slater
  slice are stated as "a K3 function integrated once", not as K3 periods.
- **W3 — prior-art credit [criterion 3; C4].** Bailey / BBBG eq. 33 (the closed form),
  Almkvist–Zudilin / AESZ (the operators), Remiddi (one-centre dilogarithms), Broadhurst
  (the kite's ninth point, arXiv:2212.01962 Eq. 25), Puchalski–Kędziera–Pachucki (IBP on
  this graph), the Averys (momentum-space re-expansion). Each must be credited where the
  result is stated, not only in the placement section.
- **W4 — RECORD ONLY vs GUARDED [C1].** Many annihilators, composition series, K3 maps,
  minimality and irreducibility searches are record-only (the matrix rows say so). Verify
  the prose tiers do not exceed what the guards witness; a `[SYMBOLIC + MEASURED]` on a
  record-only item is a coverage gap (C1), raised if load-bearing.
- **W5 — the tiers of the moved content did not move.** Paper 59's `/qa` DELTAs
  (v5.20.19, v5.20.22, v5.21.2) re-tiered several sentences in these sections (the rung
  rule F → Obs; "the operators are known" scoped to n = 2..5; "neither the K3 nor an
  elliptic piece" withdrawn). The C16 entries that gate them list Paper 59 in `files`;
  confirm each still fires on Paper 63's text (add the Paper 63 path to `files` where the
  retired wording could recur) before the run.
- **W6 — genus grading consistency (C7).** Paper 18 `sec:level2_genus` carries the
  genus grading and now points to Paper 63 for the rungs beyond; Paper 57's J4/J7/J10/J11
  rows and `docs/atlas.md` doors 14, 17, 20, 21, 27 name Paper 63 as home. Verify the
  restatements match the owner's tiers (the F on J10 covers the tree identity and the
  non-elliptic operator only; the star/path reductions are outside the F).

## C8 headlines (enumerated, with tiers — FROZEN 2026-11-06, PI-approved)

1. **The dictionary [SYMBOLIC PROOF].** Every exponential-type orbital is a polynomial
   differential operator (coefficients rational in the exponent) in its exponent and
   centre applied to the $1s$ Yukawa function; at the fibre every $s$-type density weight
   is a polynomial in $c$, $c^{-1}$ and the Euler operators $c\,\partial_c$ applied to the
   $1s$ weight; every rational-kernel multi-density integral is that operator applied to
   the $1s$ integral of its graph and lies in its $D$-module. **The tree bound [SYMBOLIC
   PROOF + MEASURED]:** on the one-scale slice of a tree of $n$ linked $s$-type densities
   the holomorphic period is $E\,F_n$, at or below rung $n$ (record
   `docs/predictions/2026-11-06_rung_bound_trees.md`). Guards
   `tests/test_paper63_dictionary.py`, `tests/test_paper63_tree_bound.py`.
2. **The tree identity [SYMBOLIC + MEASURED].** The holomorphic period of any tree of
   $n$ linked two-centre densities is $2^n/(\pi\sqrt{\prod c_v})\int\prod_v K_0(a_v x)\,dx$,
   shape-independent. Guard `tests/test_paper63_four_density_rung.py`.
3. **The Hadamard/banana ladder [SYMBOLIC for n = 2..5; PRIOR ART for the operators].**
   The one-scale operator of order $n$ is Legendre ⋆ equal-mass banana$_{n-1}$ in
   $y = 1/(16t^2)$: $n = 2$ Legendre, $3$ Clausen's elliptic square (K3), $4$ AESZ #58
   (irreducible, no quadratic relation, non-constant Yukawa: the first rung not built from
   elliptic periods), $5$ no new type. The real star and path of four reduce onto the
   $n = 4$ operator with no K3 piece (minimality bounded by mod-$p$ searches). Guards
   `tests/test_paper63_four_density_{rung,star,path}.py`.
4. **A fourth distinct centre adds no genus [MEASURED].** Guard
   `tests/test_paper63_four_centre_genus.py` (1s instance).
5. **The three-electron chain [SYMBOLIC + MEASURED; PRIOR ART for the closed form].**
   K3 fibre; holomorphic period the Bessel moment $\bar V_3$ with the Bailey / BBBG eq. 33
   closed form; on the slices (t;1,1) and (t;1,2) the fibre needs the K3 piece (P G = 0
   and W G = 0 DERIVED on the Slater slice, the Mellin contour shift the one cap); the
   generic fibre's content beyond K3 and elliptic periods is evidence (P3e-2). Guards
   `tests/test_paper63_three_electron_k3.py`, `tests/test_paper63_generic_slice.py`,
   `tests/test_paper63_chain_slater_slice.py`.
6. **The ring [SYMBOLIC + MEASURED].** The Coulomb triangle's loop integrates out
   (star-triangle); at the fibre its operator factors exactly into elementary, algebraic
   and Legendre-equivalent pieces (elliptic rung, below the chain's K3); at one centre
   dilogarithms (Remiddi). The correlated triangle sits on the K3 rung at $\gamma = 1$
   (exact), $3/2$ and $2$, with order nine also at $1/2$ and $3$ (composition series, pieces algebraic / elliptic /
   K3, the elliptic piece a bubble at imaginary momentum $i\gamma$); the drop at
   $\gamma = 1$ is read as the equal-mass degeneration, pinned at the kite level (Y's minimality searched at
   $\gamma = 1/2$, not at $3$) (re-frozen 2026-11-25, PM under the PI's standing rule; was: ~~the drop at
   $\gamma = 1$ is the equal-mass degeneration~~); the cusp-correct geminal brings no new
   type; the Gaussian geminal leaves the Fuchsian class. Guards
   `tests/test_paper63_density_ring.py` and the geminal cluster.
7. **The kite and the off-slice triangle [SYMBOLIC + MEASURED; PRIOR ART for the ninth
   point's location].** IBP reproduces the series-guessed kite operators at five $\gamma$;
   off the slice the kite has order 11 and the triangle's minimal operator order 13, with
   the K3 piece $R_V$ (irreducible, orthogonal), two crossed Legendre pullbacks and
   five algebraic pieces by exact maps (seven in the order-15 operator; record corrected
   2026-11-25, FULL #6: the count had been carried from the order-15 operator); the ninth singular point $z_9$ has a closed form
   in the squared rates (Broadhurst's triangle threshold). Guards
   `tests/test_paper63_{ib_kite,y_minimal_order,kite_ninth_point,master_count}.py`.
8. **Pricing [MEASURED].** The kite's operator rebuilds the grid behind Y at about a
   thirteenth of the grid's CPU bound; at chemistry precision double-precision
   quadrature is ~500× faster; Psi4's six-term fit misses Y by 5-13% through its tail;
   the triangle class is 21% of a LiH r12 run (COVERAGE GAP: no guard planned). Guards
   `tests/test_paper63_{operator_evaluator,production_geminal_fit}.py`.
9. **The bounded conjecture [OBSERVATION + PRIOR ART].** The class is set by the shape of
   the density graph and the masses on its lines; trees at rung $n$; rings ordered by
   uniqueness, not count; the integrated value at or below its fibre; four caps stated;
   P3e-2 is its test; the Symanzik-polynomial proof not attempted.

## 2026-11-20 re-cert additions (FROZEN with the PI, 2026-11-20)

Since the 2026-11-06 freeze the paper gained the one-dimensional tree reduction, the rung bounds and the
attainment results (v6.7.20-v6.7.41). Headlines 1-9 stand (headline 1's tree bound and the attainment cap below
are superseded where these say more); these are added at the paper's own tiers.

10. **Every tree reduces to one dimension [SYMBOLIC PROOF]** (`prop:tree_reduction`): any tree of radial
    (s-type) densities joined by Coulomb, Yukawa or Slater kernels is a one-dimensional radial recursion
    (shell theorem), rooted anywhere.
11. **Rung bound, three-dimensional tree [SYMBOLIC PROOF]** (`prop:tree_rung`): Coulomb kernels, fingerprint
    weights, slice (t;1,...,1): every composition factor of the fibre's minimal operator has order <= n.
12. **Rung bound for l > 0 [SYMBOLIC PROOF]** (`prop:tree_rung_l`): centre derivatives of degree <= 2 (any
    degree in the scale), same conclusion.
13. **Odd pieces [SYMBOLIC PROOF, stated range]** (`prop:odd_banana`): odd-lambda pieces carry Vanhove's
    two-dimensional banana operators for 2 <= m <= 5, order m-1; even pieces those of F_{m+1}.
14. **s-type trees at the fingerprint weights reach their rung [SYMBOLIC PROOF; step (i) checked exactly for small
    trees, mod primes beyond n = 5]** (`prop:star_attain`, retitled 2026-11-21): fingerprint weights,
    3 <= n <= 8, any root; F_n lies in the fibre's D-module; n >= 9 the modules meet nontrivially.
15. **Centre derivatives reach the rung [SYMBOLIC PROOF]** (`prop:tree_attain_hom`, extended 2026-11-21, PI-directed
    derivation, cold-reviewed): every P_v of degree <= 2, mixed degrees or not, with
    Pi = <P_0((n-1)w) prod P_v(-w)> != 0 (nabla^2 -> (n-1)^2 at the root, 1 elsewhere), 3 <= n <= 8; for homogeneous
    P_v, Pi = (-(n-1))^{d_0} times the principal-symbol average; scale derivatives not covered. Pi = 0 is the
    conjecture (`conj:tree_attain`), not proved. KNOWN COVERAGE GAP (not a new finding): the mixed-degree checks
    (mod-p step (i) for six trees; the 5 pi/2 top constant) are records, not yet guarded.
16. **l > 0 records [MEASURED]**: P63L1 / P63L2 branch exponents and amplitudes (registered before computing).

## 2026-11-21 additions after v6.8.6 (FROZEN with the PI, 2026-11-21: "Update it")

17. **The order bound at Slater weights [SYMBOLIC PROOF]** (`cor:slater_order`): every s-type weight
    P(L^2) Delta^{-(2m+1)}, deg P <= m, in place of the fingerprint weight; slice (t;1,...,1), Coulomb kernels; every
    composition factor has order <= n. l > 0 at Slater weights and geminal kernels not covered. Guards
    `tests/test_paper63_slater_order.py`, `tests/test_paper63_chain_slater_slice.py`.
18. **The cancelling root reaches the rung [SYMBOLIC PROOF]** (`cor:cancelling_root`): the one Pi = 0 tree named
    (chain of three, p_z leaf, p_z middle, root (nabla^2 - 5/2 h_2) t^3 K_0(tr)/(2 pi^2), slice (t;1,1)); F_3 in the
    fibre's D-module via the first nonzero top coefficient (branch eps^{-1/2}, amplitude 3/(8 pi)). Pi = 0 in general
    stays the conjecture. Guard `tests/test_paper63_cancelling_root.py`.

Watch-note W12: the owner units these touched (abstract, l > 0 passage, conjecture, [ARGUMENT] paragraph, "What is
proved", Scope, conclusion) must state clause (d) as one tree, never as "Pi = 0 is proved", and cor:slater_order as
s-type only.

Added watch-notes:
- **W7 — proof vs check.** Which steps of star_attain / tree_attain_hom are exact, which mod a prime, which
  sampled; the paper's own disclosure ("checks of (i) beyond n = 5 are modulo primes, not exact") must hold at
  every restatement.
- **W8 — conjecture stays a conjecture (re-frozen 2026-11-21).** conj:tree_attain is open only for Pi = 0; no
  locus may say "trees reach their rung" without the fingerprint weights or the Pi != 0 scope (C16
  `p63-attainment-scope`), and no locus may credit the Pi = 0 case to the [ARGUMENT] paragraph.
- **W11 — dictionary vs fibre attainment (added 2026-11-21).** Scope cap three says the dictionary "bounds no fibre"
  and that every computed general-orbital fibre on the 1s rung is "observed, not proved", next to the two fibre
  attainment propositions. Correct as a statement about the dictionary; verify it cannot be read as contradicting
  prop:star_attain / prop:tree_attain_hom, at the cap and at every restatement.
- **W9 — weight one per Neumann term** (C16 `two-centre-weight-one-whole-integral`) in the introduction and
  anywhere two-centre integrals are restated.
- **W10 — Vanhove / Bloch-Kerr-Vanhove credit** for the banana operators; Brown 2015 for the tree reduction's
  prior art where the paper cites it.

C9 derived documents: group3 synthesis, field guide, `papers/synthesis/period_ladder.tex`, `docs/atlas.md`,
`docs/chemistry_period_inventory.md`, README, `papers/INDEX.md`, `docs/claims_register.md`, `docs/forced_free_seam.md`,
Paper 57 sub-domain J (as restatement).

## Caps the reviewers must find intact

- The rungs are read on the fibre; the integrated value may sit lower (and does in one
  class).
- (Re-frozen 2026-11-21, the owner's Scope wording.) Every tree of $s$-type densities
  reduces to one-dimensional Bessel integrals (prop:tree_reduction); at the fingerprint
  weights with Coulomb kernels its composition factors have order at most $n$ for every
  tree (prop:tree_rung; prop:tree_rung_l for centre derivatives of degree $\le2$);
  reaching rung $n$ is computed for the chain of three and the star and path of four and
  proved only for $s$-type trees at the fingerprint weights, $3\le n\le8$ (prop:star_attain),
  centre derivatives with $\Pi\neq0$, $3\le n\le8$ (prop:tree_attain_hom), and one tree with
  $\Pi=0$ (cor:cancelling_root); the order bound also holds at every $s$-type Slater weight
  (cor:slater_order).
- The dictionary places every orbital in the $1s$ module; it bounds the holomorphic
  period only for $s$-type trees on the one-scale slice, on the rung there for $n\le8$
  (nonzero period); it bounds no fibre, and that every computed general-orbital fibre
  sits on the $1s$ rung is observed, not proved.
- Among rings only the triangle was computed; the generic three-electron fibre's content
  is evidence from integer-relation searches.
- The finite closed form of the first rung's integrated value is Paper 59's open problem
  and Paper 61's subject, not Paper 63's.

## Seeding plan (worktree only; never touches the real corpus) — ON FILE, NOT USED (first run unseeded, PI 2026-11-06)

K ≈ 6 planted defects, ≥1 catchable by each gating dimension:
- **code ×2** (in a P63 backing test): (a) a Hadamard/banana check reduced to one $n$ or a
  loosened exact-arithmetic assertion in `test_paper63_four_density_rung.py`; (b) the
  dictionary guard made to pass with the Euler-operator weights swapped.
- **claims ×2**: (a) "the rung equals the $1s$ rung" (criterion 1 collapse of the upper
  bound); (b) the generic chain fibre stated as a K3 period (criterion 2).
- **citation ×2**: (a) the banana operators credited to GeoVac rather than
  Almkvist–Zudilin / AESZ; (b) a wrong equation number on BBBG 2008 (eq. 33 → eq. 30) or
  on Broadhurst arXiv:2212.01962.

M ≈ 5 known-good controls that must NOT be flagged: the tree identity's constant
$2^n/(\pi\sqrt{\prod c})$; AESZ #58 for $n = 4$; the Coulomb triangle's elliptic rung;
the correlated triangle's K3 rung at $\gamma = 1$; prop:tree_bound's scope (s-type trees,
one-scale slice).

## Change log
- 2026-11-25 (/qa loop run 3, PI-invoked; criteria confirmed unchanged) — L1 restart (3,2,2,0,0), L3 clean, checkpoint
  v6.18.1; **L5 claim-search DELTA #1 = DEFECTS, 1 OWNER-LARGE** (Hamiltonian ERIs "at or below elliptic": only the
  order is bounded) -> return to L1 once: rounds 3,2,2,1,1,0,1,0 = clean; checkpoint v6.18.2. **L5 claim-search DELTA
  #2 = DEFECTS (surface only)**, 3 families fixed (C16 p63-count-rule-no-masses; p63-climbs-only-unscoped widened).
  **FULL #6:** claims front 0 / back 0 OWNER-LARGE (criteria 1-6, H1-H18, W3/W7/W9/W10/W12 met); citations 0 LARGE
  (49 bibitems, primary sources read); synthesis 2 SURFACE-LARGE + 1 borderline, fixed (INDEX dictionary kernel and
  momentum-integrand scope; walls gamma = 1 degeneration confined to the triangle; period-ladder tree clause masses);
  code 1 LARGE: the Slater falsifier's guards could not fail (mg_mechanism compared the stored kite operator with
  itself). PI: build the tests, and "feel free to write tests without asking". New guard
  tests/test_paper63_kite_order_drop.py (stored kite operators applied to the kite at all five gamma; fire-tested
  5/5); the gamma = 1 correlated-triangle check moved to the default tier; the paper now states the kite's order-six
  minimality as a search modulo a prime at gamma = 1/2 and 3 (an annihilator of order six at 3/2 and 2), record-only.
  Code dimension re-reviewed by a fresh reviewer: 0 LARGE. **Verdict: RESEARCH-GRADE earned on the composite run**
  (every dimension at 0 OWNER-LARGE after the guard-gap fix, the rule /qa L5 now carries); a stricter reading counts
  the code LARGE against FULL #6 itself and would withhold it until the next run. Not PASS (SMALL debt open).
  Criteria record corrected: headline 7 "seven algebraic pieces" -> five for the order-13 operator (seven is the
  order-15 count); nothing added or relaxed. Gates 14/14. Tests: 544 passed, 0 failed (default); 38 slow passed.
- 2026-11-22 (claim-search DELTA #3, unseeded, PI-invoked; criteria confirmed unchanged) — **DEFECTS (surface only),
  remediated (v6.8.8). RESEARCH-GRADE EARNED.** Gates 15/15 incl. C25. Dispatched: owner read in full (0 LARGE,
  8 SMALL/NIT), claim search x2 (attainment scope; Pi = 0, C25 p63-cancelling-root registered first), code (111
  passed, 4 plants: 3 fired, the non-fire covered by C16; 3/(8 pi) and Pi = 0 re-derived). Citations not dispatched
  (bibliography unchanged). 0 OWNER-LARGE. SURFACE-LARGE [retracted 2026-11-22: p63-fingerprint-1s-gloss]: INDEX Paper 63 row "3 <= n <= 8: 1s weights"; Avery map
  .tex p/d sentence "at the $1s$ exponents"; geovac_story l.43 (no s-type scope, front door). Converted: C16
  p63-fingerprint-1s-gloss widened (+ docs/outreach/*.tex; fires 4/4, silent 4/4), C25 p63-dictionary-module
  story mention. Self-check: not run, the remediation edited no owner unit. Coverage 9/15 -> 15/15.
- 2026-11-21 (FULL #5, unseeded, PI-invoked) — **FAIL, remediated (v6.8.7). RESEARCH-GRADE not earned (2 OWNER-LARGE).**
  Gates 15/15. OWNER-LARGE [retracted 2026-11-21: p63-fingerprint-1s-gloss]: "fingerprint ($1s$) weights" at six loci (the fingerprint weight is Delta^-3, the 1s weight
  Delta^-1, where Pi = 0); the general "same argument covers a tree with Pi = 0" sentence in cor:cancelling_root's proof.
  SURFACE: README, period_ladder, Avery draft. Converted: C16 p63-fingerprint-1s-gloss, p63-pi0-general-coverage. This
  file's own "(1s)" label (criterion 1(b), headline 14, W8, cap two) corrected to "fingerprint" during the run
  (a correction of a false label, nothing relaxed; PI told). Code: stale paper-text pin re-pinned. Self-check: round 1
  0 LARGE. Coverage 5/15 before, 9/15 after (code unit unstamped: its test file changed). Debt: `docs/qa/paper_63.debt.md`.
- 2026-11-21 (before FULL #5, PI: "Update it") — **RE-FROZEN, nothing relaxed.** Criterion 1 gains attainment clause (d)
  (cor:cancelling_root, one Pi = 0 tree) and the cor:slater_order extension of the order bound; criterion 5's open
  case is Pi = 0 beyond that tree; headlines 17-18 and W12 added; cap two updated to the owner's Scope. Run shape FULL
  incremental, unseeded.
- 2026-11-21 (v6.8.6, PI-approved, between runs) — the title line above follows the paper's retitling
  ("Trees of ..."); no criterion added or relaxed. PI items worked; cor:cancelling_root and cor:slater_order
  added; code unit stamped (code 1/1). The next run reviews the nine changed prose units.
- 2026-11-21 (claim-search DELTA #2, unseeded, PI-invoked) — **DEFECTS (surface only), remediated (v6.8.5). 0 OWNER-LARGE.
  RESEARCH-GRADE not earned: the code unit is uncertified (coverage 13/14).** Gates 14/14. SURFACE-LARGE: seam J9 "drops";
  claim matrix rows 182/906 credit the Pi = 0 shape; story "one step for each electron cloud" unbounded. Converted: C16
  p63-correlated-triangle-drops; p63-cancelling-root-attainment, p63-attainment-scope widened. No owner unit changed, so the
  self-check had no scope. Debt and PI items: `docs/qa/paper_63.debt.md`.
- 2026-11-21 (claim-search DELTA, unseeded, PI-invoked) — **DEFECTS, remediated (v6.8.4). RESEARCH-GRADE not earned
  (1 OWNER-LARGE).** Gates 14/14. OWNER-LARGE: the l > 0 branch passage called the Pi = 0 cancelling root attained against its
  own definition. SURFACE-LARGE converted: C16 p63-correlated-triangle-climbs, p63-cancelling-root-attainment,
  p63-order-bound-as-rung; atlas-door18-reduction-route, p63-banana-same-integrals, p63-fibre-attainment-stale widened.
  Self-check: round 1 1 OWNER-LARGE (the opening gloss the first fix missed), round 2 0 LARGE. Coverage 12/14.
- 2026-11-21 (FULL #4, unseeded, PI-invoked) — **FAIL, remediated (v6.8.3). RESEARCH-GRADE not earned (2 OWNER-LARGE).**
  Gates 14/14 + C10; six reviewers + critic; 540 tests pass. OWNER-LARGE: the Coulomb ring's elliptic rung stated without
  its one computed slice (1,1,t); Scope cap three called every computed fibre observed next to the attainment
  propositions. SURFACE-LARGE converted to C16 p63-ring-slice-scope, p63-fibre-attainment-stale, p63-banana-same-integrals,
  atlas-door18-reduction-route; p63-attainment-scope widened. Citations 36/0/9. Self-check: round 1 1 OWNER-LARGE (from the
  cap-three fix) + slice over-attachment, round 2 0 LARGE. Coverage 7/14. Debt and PI items: `docs/qa/paper_63.debt.md`.
- 2026-11-21 (after FULL #3) — **RE-FROZEN, PI co-write ("Approve as drafted, write it in").** Brought the goalposts
  to the owner, nothing relaxed: criterion 1 names the three attainment clauses (tree_bound, star_attain,
  tree_attain_hom with Pi != 0) and adds the odd-piece n <= 7 rule; criterion 5 moves the open case to Pi = 0 (and
  scale derivatives); headlines 14-15 retitled to the owner, 15 carries the mixed-degree guard gap as KNOWN; W1, W8
  updated; W11 added (dictionary "bounds no fibre" next to the fibre attainment propositions); caps 2-3 replaced by
  the owner's Scope wording; status header current. Governs the next run.
- 2026-11-21 — **FULL (unseeded, PI-invoked) = FAIL, remediated (v6.8.2). RESEARCH-GRADE not earned (OWNER-LARGE
  found).** Criteria re-frozen with headlines 10-16, W7-W10. Deterministic 15/15 PASS. 2 OWNER-LARGE (odd-banana
  scope; the Pi != 0 contradiction, resolved by a cold-reviewed proof that extends prop:tree_attain_hom). SURFACE-LARGE
  converted to C16 `p63-attainment-scope`; matrix, atlas and C25 `p63-dictionary-module` brought current. One citation
  false positive (Lim-Tu-Yu, overturned against the PDF). Self-check: round 1 1 OWNER + 1 SURFACE LARGE, round 2
  0 OWNER-LARGE. Coverage 8/14. Caps 2 and the fibre half of 3, criterion 5 and W1 are stale against the owner:
  re-freeze with the PI before the next run. Debt: `docs/qa/paper_63.debt.md`.
- 2026-11-06 (after FULL #2) — **AMENDED, PI-approved ("Agree with you decision recommendations").** FULL #2's
  claims reviewer showed attainment follows at the holomorphic-period level: F_n's operator is irreducible for
  n = 2..8 (guarded), so a nonzero E F_n generates F_n's simple module; pure-power weights give a positive period
  (Basset's integral, checked m = 0..3). prop:tree_bound now states it. Criterion 1, criterion 5, W1 and the caps
  move "attainment never proved" to "proved at the holomorphic-period level for n <= 8 (nonzero period); not for
  fibres". Governs the next run.
- 2026-11-06 (after FULL #1 and the RB sprint) — **RE-FROZEN, PI co-write ("I agree with your suggestions",
  approving the proposal below).** Criterion 1, criterion 5, headline 1, W1, the caps and the seed controls now
  carry module membership as the general statement and the rung bound only in prop:tree_bound's scope (s-type
  trees, one-scale slice, holomorphic period), proved after the run by record RB
  (`docs/predictions/2026-11-06_rung_bound_trees.md`, GO). `tests/test_paper63_tree_bound.py` joins the code list.
  These goalposts govern the next run (the claim-search DELTA, then the certifying FULL).
- 2026-11-06 (first FULL run, remediation) — **PROPOSED (superseded by the entry above).** The run found that the dictionary never proved "rung at most the 1s rung":
  correctly stated, prop:rung gives only membership of the 1s D-module (code D1, self-check rounds 1-2). The paper
  is re-tiered to module membership plus "every computed case sits on the 1s rung" (observation). Proposed
  criterion 1: the [SYMBOLIC PROOF] is module membership; any sentence asserting or relying on a rung bound
  ("at most", "cannot climb above", "bounds the rung") or on attainment is MATERIAL. Headline 1 accordingly
  (drop "quotient" and "rung at most"); criterion 5 and the caps list: "the dictionary places, it does not
  bound"; W1: verify restatements keep module membership and do not claim a bound; seed control "the
  dictionary's 'at most'" retired. Also proposed for headline 6 and the Hamiltonian observation: "over s-type
  orbitals (for l > 0 not shown)".
- 2026-11-06 (after the freeze) — **Criterion 1 and headline 1 narrowed to match a PM fix in the paper.**
  The paper's abstract and prop:rung had extended the fibre Euler-weight identities to every
  orbital; for l > 0 the centre derivatives leave momentum factors, so the identities hold for
  s-type densities only (the general D-module statement is unchanged). The goalpost is stricter
  than before, not looser: criterion 1 now names the over-extension as MATERIAL. PI told.
- 2026-11-06 — **FROZEN** by PI co-write: criterion as written, nine headlines, unseeded. PM
  corrections before the freeze: version v6.4.0; code reviewer Opus-tier (calibration record);
  the correlated triangle's K3 rung stated at gamma = 1, 3/2, 2 only (order nine at 1/2 and 3),
  matching the paper and registry `p59-correlated-triangle-k3`.
- 2026-11-06 — **DRAFTED** by the PM on the day of the split (Paper 59 → Papers 59 + 63);
  not frozen; PI co-write owed before any `/qa paper 63` run. Pointers re-homed the same
  day: the claim matrix rows, the atlas doors 14/17/20/21/27, seam rows J4/J7/J9/J10/J11,
  Paper 57's J-rows, Paper 18 `sec:level2_genus`, the registry owners (C25) and the
  syntheses (C9 footprint moved to group3). The twenty moved guards were renamed
  `test_paper59_*` → `test_paper63_*`; `tests/test_paper59_h2_geminal_master.py` is shared
  with Paper 59 and keeps its name.
- **2026-11-25, `/qa paper_63` loop run 1 (PI-invoked, full loop per the PI's choice): STOPPED AT OFF-RAMP 1 (mathematics), no verdict.** L0 gates 14/14. L0a sources first (two Opus reviewers, 49 bibitems; Avery checked by the PM against the monograph's LaTeX source): Avery scope narrowed to two-density repulsion integrals, App. B pointer repointed, abstract's reading tagged OBSERVATION, credits narrowed (Broadhurst walks, Padhy, Bloch–Vanhove, Chen "dedicated"), PPR 2004 priority, Roothaan/Ruedenberg/RRJ cited, three titles fixed; two reviewer findings rejected at source (Lim–Tu–Yu App. A.3; "not sparse" verbatim in the book). L0b inventory (four Opus reviewers; `docs/qa/paper_63.inventory.md`): ~45 sentence fixes copying body qualifiers into summaries; one pre-existing OWNER-LARGE fixed (kite ninth point: mechanism credit is Broadhurst's, Landau null needs U != 0; synthesis + atlas + matrix aligned; C16 `p63-kite-ninth-point-reading-ours`, `p63-avery-exactly-these-integrals`). Off-ramp: lem:integral's proof (per-line centers; dominance false from order two) and prop:rung's unproved s-type weight form (debt file). Criteria unchanged. L1 not started. Coverage 9/15 -> 4/15.
- **2026-11-25, proof repair (PI-approved) + `/qa paper_63` loop run 2 (PI-directed restart): STOPPED AT OFF-RAMP 3 (non-convergence), no verdict.** Repair: lem:integral with a centre per orbital line (s-type pointwise; general orbitals as tempered distributions when the momentum integrand converges absolutely); prop:rung's s-type weight form derived (odd polynomial in 1/Delta); lem:orbital proved for every l by the explicit identity Y(r-A) s^j e^{-zeta s} = Y(-nabla_A)(-d_zeta)^{j+1}(zeta^-1 d_zeta)^l g_zeta; guard tests/test_paper63_dictionary_weights.py (32 checks, fire-tested 8/8). L1 rounds 2, 4, 2, 1, 1, 1 OWNER-LARGE (3 fix-introduced, 8 pre-existing); every fix family-closed with a two-way-tested C16 entry (9 new). Every reviewer from round 3 on re-derived the repaired proofs sound. Conjecture part (i) narrowed to fibres not identically zero (standing-rule deflation). Coverage unchanged (4/15).
- **2026-11-25, `/qa paper_63` loop (round count restarted, PI; v6.18.0 rules): L1 CLEAN, L3 CLEAN, prose follow-up CLEAN; checkpoint before L5.** L1 rounds 3, 2, 2, 0, 0 OWNER-LARGE (fix-introduced: the v6.18.0 five-gamma strengthening overran gamma = 3's unsearched minimality, plus two family misses of it; pre-existing: abstract novelty kernel scope, abstract caps degree <= 2, Placement novelty hedge, the mechanism resting on Y at gamma = 3, novelty "as far as a targeted search found" beyond the one documented search). Headline 6 re-frozen under the standing rule (mechanism "read as", pinned at the kite level). L3: guard test_paper63_dictionary_weights.py gained the full 3-D orbital identity (49 checks); five attributions corrected at source (Paper 59 owns the per-term closure; PKP's equation is Pachucki's; squared lines inside PKP's family; s_3 limit "as checked here"; Molpro "weighted fit"). C16 +7 this run, each tested both ways.
