# Archived production code

One row per module moved out of the live `geovac/` tree (CLAUDE.md sec. 14). Each archived file carries a
header with the same information. If a test breaks after an archive move, find the module here, check the
`Restore` column, and `git log --follow` the archived path to the commit that moved it.

| Date | Module | From | To | Tier | Reason | Tests moved | Shim | Restore |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| 2026-11-26 | `tc_solver` | `geovac/tc_solver.py` | `geovac/_archive/dead_ends/tc_solver.py` | dead_ends | TC Jastrow in the adiabatic hyperspherical (Level 3) He solver; the CLAUDE.md sec. 3 row 'TC Jastrow in adiabatic hyperspherical solver' (~46% error). No importers, no tests. | none | none | `git mv geovac/_archive/dead_ends/tc_solver.py geovac/tc_solver.py` |
| 2026-11-26 | `cusp_correction_dbbsc` | `geovac/cusp_correction_dbbsc.py` | `geovac/_archive/auxiliary/cusp_correction_dbbsc.py` | auxiliary | Density-based basis-set cusp correction, an alternative to geovac/cusp_correction.py (Schwartz); never tested, no importers, no paper. | none | none | `git mv geovac/_archive/auxiliary/cusp_correction_dbbsc.py geovac/cusp_correction_dbbsc.py` |
| 2026-11-26 | `algebraic_zeff` | `geovac/algebraic_zeff.py` | `geovac/_archive/superseded/algebraic_zeff.py` | superseded | Laguerre-spectral Z_eff screening; its only test was already archived (tests/_archive/superseded/test_algebraic_zeff_superseded.py). No live importers, no paper. | none | none | `git mv geovac/_archive/superseded/algebraic_zeff.py geovac/algebraic_zeff.py` |
| 2026-11-26 | `locked_shell` | `geovac/locked_shell.py` | `geovac/_archive/superseded/locked_shell.py` | superseded | LockedShellMolecule; its default active_method='lcao' needs the retired MolecularLatticeIndex and raises NotImplementedError. No importers, no tests. (Its prolate path used geovac/prolate_active_space.py, which stays live.) | none | none | `git mv geovac/_archive/superseded/locked_shell.py geovac/locked_shell.py` |
| 2026-11-26 | `algebraic_slater` | `geovac/algebraic_slater.py` | `geovac/_archive/superseded/algebraic_slater.py` | superseded | Slater F^k by Gauss-Laguerre radial quadrature; superseded by the exact geovac/hypergeometric_slater.py (own tests). No geovac importers; its only consumer was its own test, moved with it. | tests/test_algebraic_exchange.py -> tests/_archive/superseded/test_algebraic_exchange.py | none | `git mv geovac/_archive/superseded/algebraic_slater.py geovac/algebraic_slater.py; git mv tests/_archive/superseded/test_algebraic_exchange.py tests/test_algebraic_exchange.py` |
| 2026-11-26 | `dirac_hamiltonian` | `geovac/dirac_hamiltonian.py` | `geovac/_archive/superseded/dirac_hamiltonian.py` | superseded | Legacy bipartite 2x2 Dirac-on-the-scalar-lattice (Feb 2026, 'experimental'); superseded by geovac/dirac_lattice.py (the (n, kappa, m_j) S^3 spinor lattice used by dirac_vertex, spectral_triple and graph_qed_propagator). No tests, no paper, no consumers; still exported by geovac/__init__.py, so a compatibility shim stays at the old path. | none | shim at old path | `git mv geovac/_archive/superseded/dirac_hamiltonian.py geovac/dirac_hamiltonian.py; delete the shim first` |

Moves of 2026-11-26: chosen by the first `/weave geovac` pass (`docs/weave/2026-11-26_geovac.md`, item 5), PI-approved; each checked first for importers (geovac/, demo/, benchmarks/), tests and paper mentions. `geovac/downfolding.py` was on the candidate list and was NOT moved: geovac/composed_qubit.py calls it when core_method='downfolded'.
**Lesson from these moves (2026-11-26):** an archived file that used relative imports (`from .lattice import ...`)
breaks on the move, because `geovac/_archive/<tier>/` is a different package. `dirac_hamiltonian.py` (1 import) and
`locked_shell.py` (4, inside functions) were rewritten to absolute `from geovac.X import ...` in the same change.
Check `grep -n "from \." <file>` before any future move.

## Tests archived 2026-11-26 (unconditional skips, CLAUDE.md sec. 14)

| Date | Test | From | To | Reason | Restore |
|:--|:--|:--|:--|:--|:--|
| 2026-11-26 | `TestFromMolecular`, `TestPESScan` | `tests/test_frozen_core.py` | `tests/_archive/superseded/test_frozen_core_retired.py` | `FrozenCoreLatticeIndex.from_molecular` needs the retired LCAO `MolecularLatticeIndex` (raises NotImplementedError). | move the classes back into the live file once a natural-geometry `from_molecular` exists |
| 2026-11-26 | `TestH2BondPairGeneralBuilder`, `TestHeGeneralBuilder`, `TestBeH2GeneralBuilder::test_h1_match`, `TestMolecularSpec::{test_h2_bond_pair_spec_blocks, test_he_spec_blocks, test_lih_pk_override}` | `tests/test_general_builder.py` | `tests/_archive/superseded/test_general_builder_retired.py` | `h2_bond_pair_spec`/`he_spec` retired (H2 covered by test_h2_bond_pair_qubit.py); legacy `build_composed_beh2` PK differs ~5% from ab initio PK; `hydride_spec` no longer takes A_pk/B_pk. | move blocks back (methods into their classes) if the factories return |
| 2026-11-26 | `TestFrozenCoreCrossNuclear` | `tests/test_balanced_row2.py` | `tests/_archive/superseded/test_balanced_row2_retired.py` | `_v_cross_frozen_core` removed; placeholder `pass` bodies; physics covered by tests/test_balanced_coupled_*.py. | move class back (it had no live assertions) |
