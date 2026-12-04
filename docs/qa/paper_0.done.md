# Paper 0 (Counting Angular Momentum Labels by Isotropic Packing) -- `/qa` profile

> **Inherits the shared criteria in [`docs/qa/criteria.md`](criteria.md)** (C1-C25, the verdict rule,
> surface grading, the edit bar, coverage honesty, RESEARCH-GRADE). This file supplies only the
> Paper-0 scope, deltas and watch-notes. The trunk deltas in [`trunk.done.md`](trunk.done.md) that
> touch Paper 0 (C6/C8 graph->S^3 re-pricing; C8 kappa as Observation) are restated below.

> **RESEARCH-GRADE:** 2026-12-04 @ v6.27.20 (loop run 1, claim-search DELTA #2).

> **STATUS: FROZEN (2026-12-04, PI: "Seems good").** Paper 0 has only been reviewed
> inside the `trunk` target (last: FULL incremental 2026-11-03, FAIL, Paper 0 count-vs-label family
> OWNER-LARGE, remediated; trunk not RESEARCH-GRADE). This single-paper target follows `paper_7`
> (RESEARCH-GRADE v6.27.18): the Avery reading map's opening section rests on Paper 0's packing count and
> n^2 grouping, and Paper 7 now names Paper 0 sec. VI as the backing of its lambda_max theorem. It does not
> replace `/qa trunk` (Papers 1, 32, 38 out of scope here).

**Scope (single-paper):**
- **Paper 0** -- `papers/group3_foundations/Paper_0_Geometric_Packing.tex` ("Counting Angular Momentum
  Labels by Isotropic Packing"). Trunk root.
- **C9 target** = the Paper-0 footprint in `papers/synthesis/group3_foundations_synthesis.tex` (the packing
  and graph section, "The kinetic constant", the packing-versus-physics status paragraph).
- **C9 derived documents (contradiction check, never stamped):** the Avery reading map
  (`docs/outreach/avery_hyperspherical_map.tex`, Paper 0 loci), Paper 7's restatements of Paper 0 sec. VI,
  CLAUDE.md sections 1, 1.5 and 4 where they restate Paper 0, `docs/claims_register.md`, `papers/INDEX.md`,
  README, the field guide, `docs/geovac_story.md`.
- **Out of scope:** Papers 1, 7, 32, 38 (canonical owners; in scope only where Paper 0 restates them, C7).

**Deterministic `--gate`:** `paper_0` (added to `debug/qa/qa_scopes.py` with this draft).

## Dimensions exercised (all, one invocation; the loop of criteria.md)

- **Code / test-backing (C1-C2)** -- `code-reviewer`, **Opus** (trunk-root exception). Map + RUN:
  `test_paper0_vertex_count.py`, `test_lattice_spectrum.py`, `test_paper1_block_spectrum.py` (Paper-0-cited
  parts), `test_graph_s3_nonconvergence.py`, `test_paper7_graph_convergence.py` (cited parts),
  `test_trunk_qa_annular.py`, `test_trunk_qa_kappa.py`, `test_dirac_lattice.py` (cited parts). Ask of each:
  what wrong answer would it accept? Restricted-evaluation mandate on every exact count / exact constant.
- **Claims / prose (C3, C5, C6, C8)** -- `claims-reviewer`, enumeration-forced: every bracketed tier tag,
  every axiom and structural choice, the Resulting-structure and What-the-construction-produces subsections,
  the cross-section table, sec. VI (vertex set, edge set, spectral bound), Scope and Limitations, Discussion,
  Conclusions.
- **Citations (C4, C23)** -- `citation-reviewer` (22 bibitems; Opus under the trunk-root rule): spherical
  harmonic count, path/grid-graph spectra (textbook), Fock, Bargmann, the historical-context sources.
- **Synthesis (C9)** -- `claims-reviewer` on the footprint above.
- **Deterministic** -- step-1 scripts, `--gate paper_0`. C21 annotation present: `saturation_c`.
- **Completeness-critic** x1 (FULL runs only).

## Branch-defining criterion (trunk root): counts, not labels or physics; the graph->S^3 wall

The packing construction COUNTS: per-shell capacity 2k-1 equals in number the Y_lm with l = k-1 [SYMBOLIC
PROOF]; assigning m values to positions is a labelling choice; the n grouping and the factor 2 are
[OBSERVATION]s (not forced). The graph's edge Laplacian does **not** converge to Delta_{S^3}. **LARGE:** any
live locus in scope asserting that the packing derives, forces or generates the labels (l, m), n, spin or
the hydrogen spectrum; that the graph Laplacian converges to, reproduces or equals Delta_{S^3} or the Rydberg
ladder; an integer or rational graph spectrum. C16 backstops: `p0-packing-generates-labels`,
`graph-laplacian-converges-to-s3`, `graph-eigenvalues-integer-or-rational`, `kappa-maps-graph-spectrum`,
`saturation-approach-monotone`.

## Paper-0-specific watch-notes (the risk surface -- ranked)

- **W1 -- count vs label [HIGHEST RISK; prior OWNER-LARGE 2026-11-03].** Every summary surface (title,
  abstract, introduction, What the construction produces, Scope, Conclusions) must say the construction
  produces counts equal to the spherical-harmonic counts, with the m assignment a labelling choice; never
  that it produces, derives or forces the quantum numbers.
- **W2 -- axioms and choices.** The two axioms (binary distinguishability, geometric indifference) plus
  structural choices "motivated, not forced"; "forced" language must not reappear for a choice
  (sec. Choices beyond the axioms). No ontological priority (CLAUDE.md 1.5); WH3 register language stays out.
- **W3 -- n and spin.** n = cumulative grouping [OBSERVATION], not forced; the factor 2 from N_init = 2 is a
  counting correspondence, not a derivation of spin; 2n^2 restatements carry both caveats.
- **W4 -- lambda_max saturation [INTERNAL THEOREM].** lambda_max -> 2 d_max = 8 at (C_sat + o(1))/n_max^2,
  C_sat = (pi^2/4)(2+2^{1/3})^2(1+2^{-2/3}) closed form from the l-block grid structure; attained in a mid-l
  block (s-wave block bound 4); a grid band edge carrying no S^3 information; the approach is NOT monotone
  (retired "monotone from below"); the one-sided understatement over 591 cutoffs is MEASURED, not proved.
- **W5 -- kappa / K_vac = -1/16 [OBSERVATION].** Matched, not derived; maps the extremal eigenvalue only,
  not the spectrum; never "universal topological constant"; the content that could have failed is the
  bound, not the target.
- **W6 -- E_n is not a function of the graph Laplacian.** E_n = -Z^2/(2(C+1)) on the labels, the function
  fixed by Fock's projection (Paper 7); the Casimir alone does not fix it. Restatements must match Paper 7's
  current (RESEARCH-GRADE) wording.
- **W7 -- the cross-section recurrence [OBSERVATION].** (l, m) recurs as a basis label across the natural
  geometries; l conserved only for the one-electron atom, a Gaunt-coupled channel label elsewhere; in the
  prolate geometry only m survives. Every row of the cross-section table checked against its owner paper.
- **W8 -- prior-art credit.** Spherical-harmonic counting; path-graph and grid-graph spectra (textbook, the
  FULL #10 credit fix); Fock and Bargmann for the S^3 / SO(4) side; historical-context section claims.
- **W9 -- vertex and edge sets.** sum n^2 vertices; edges change n or m, never l; binary default vs
  1/(n_i n_j) option -- the grid-graph identification holds on the binary default only (Paper 7 item 1).

## C8 headlines (enumerated, with the paper's own tiers -- the frozen goalposts)

1. **Count identity [SYMBOLIC PROOF].** Per-shell capacity 2k-1 = number of Y_lm with l = k-1.
2. **n grouping [OBSERVATION].** Cumulative grouping of the first n shells gives n^2; not forced.
3. **Factor 2 [OBSERVATION].** N_init = 2 read as spin multiplicity; a counting correspondence.
4. **Graph non-convergence [WALL].** l-blocks; does not converge to Delta_{S^3}; node set = exact S^3 label
   set with -Delta_{S^3} = L^2 + A^2 the diagonal Casimir n^2 - 1.
5. **Spectral bound [INTERNAL THEOREM].** lambda_max -> 8, closed-form rate C_sat/n_max^2 (W4).
6. **K_vac = -1/16 [OBSERVATION]** (W5).
7. **E_n via Fock's projection** (Paper 7), not the graph (W6).
8. **Cross-section recurrence [OBSERVATION]** (W7).
9. **Vertex count** sum_{n<=n_max} n^2 (test_paper0_vertex_count.py).

## Change log
- 2026-12-04 -- **drafted** (PM) from `trunk.done.md` (Paper 0 deltas; FULL #9-#12 and the 2026-11-03
  count-vs-label OWNER-LARGE) and a read of the paper's abstract, section map, tier tags and cited tests.
- 2026-12-04 -- **frozen** by the PI as drafted; loop run 1 begins.
- 2026-12-04 -- **loop run 1, L0-L3 clean, pre-L5 checkpoint (v6.27.20).** L0 gates PASS; L0a 0 LARGE; L0b 4 OWNER-LARGE fixed (BeH+ 3.22; Level-3 / core-fiber (l,m) recurrence; Fock-Jacobian 1/16 family across 6 docs; Paper 13 fiber-bundle restatement) + C16 `p0-level3-full-lm-label`, `p0-fock-jacobian-one-sixteenth`; L1 rounds 2, 0 (0 fix-introduced; read clean in round 2: abstract, Sec. I, Sec. V, Sec. VII, Sec. IX); L2 none; L3 code 183 pass, 0 LARGE. L5 next.
- 2026-12-04 -- **loop run 1 = claim-search DELTA #2 DEFECTS (surface only), RESEARCH-GRADE earned (v6.27.20).** L5 #1: 1 OWNER-LARGE (fix-introduced: composed valence fibers are sigma-only at l_max = 2) + 11 SURFACE-LARGE (count-vs-label restatements) fixed + C16 `p0-packing-labels-surface`; return to L1 rounds 1, 0, 0; L5 #2 owner 0, family search 0 OWNER. W7 re-worded by the paper itself (criteria unchanged): the recurrence is full (l, m) at Level 1 only, per-electron (l, m) at Level 4, l alone at Level 3, l without m in the composed fibers as computed, m only at Level 2. The checkpoint commit planned at L4 was blocked by the pre-commit C16 hook (a test name) and folded into this commit. Read clean: abstract, Sec. I, Sec. V, Sec. VII, Sec. IX.
