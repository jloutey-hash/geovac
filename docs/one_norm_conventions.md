# The "1-norm" / lambda conventions in geovac

"The 1-norm" names at least six different quantities in the code and papers. They are not
interchangeable. Created by the 2026-11-26 /weave pass (item 4). Line numbers are as of that date.

## 1. Pauli 1-norm, identity term INCLUDED

lambda = sum over every entry of `qubit_op.terms`, including the constant `()` term (the nuclear
repulsion / frozen-core constant plus the JW identity pieces).

- `geovac/ecosystem_export.py:175` `GeoVacHamiltonian.one_norm` and `:189` `one_norm_full`
  (PK excluded / included).
- `geovac/trotter_bounds.py:57` `pauli_1norm`; `:105` `coefficient_statistics['one_norm']`
  (used by `n_electron_qubit.py:382,448`, `analyze_trotter_cost`).
- `geovac/composed_qubit_relativistic.py:590` `lam_total` (returned as `lambda_total`).
- Inline sums: `geovac/balanced_coupled.py:1126`, `geovac/coupled_composition.py:181`,
  `geovac/pk_partitioning.py:230` (`pk_norm`).
- Paper use: Paper 14 (composed LiH 34.0 Ha vs STO-3G 16.48 Ha, both identity-included; the
  `tab:onenorm` / composed 1-norm tables), Paper 20 (STO-3G LiH row, "about twice its 1-norm"
  34.0 vs 16.5).

## 2. Pauli 1-norm, identity term EXCLUDED ("non-identity")

lambda = sum over `terms` with the `()` key dropped.

- `geovac/composed_qubit_relativistic.py:591` `lam_ni` (`lambda_ni`).
- `geovac/sturmian_l2_encoding.py:150` `jw_lcu_lambda` (and `:183` `atomic_l2_lambda`).
- `geovac/transcorrelated_sturmian.py:596` `lcu_lambda`.
- Registry: the `*_composed_lambda`, `*_balanced_lambda`, `he_n*_lambda`, `lih_rel_n2_lambda`,
  `p23_deuteron_lambda`, `p62_*_lambda_fc` values are non-identity; each composed/balanced entry
  carries its identity-included twin as an alias.
- Paper use: Paper 14 `tab:onenorm` GeoVac He rows (registry `he_n*_lambda`); Paper 14/20
  composed-vs-balanced census caption ("exclude the identity term, on both sides"); Paper 60
  `eq:blowup` (atomic L2 Loewdin lambda); Paper 62 (water, non-identity both sides); Paper 23.

## 3. Spatial-orbital lambda

lambda = sum_pq |h_pq| + sum_pqrs |(pq|rs)| in the Loewdin-orthonormal spatial-orbital basis. No Pauli
expansion, so no identity term.

- `geovac/sturmian_molecular_lambda.py:84` `h2_lambda` (and `lambda_scaling`).
- Paper use: Paper 60 (molecular lambda ~ n_orb^2.2, the standard block-encoding 1-norm).

## 4. Entrywise secular-matrix 1-norm

||M||_1 = sum |M_ij| of the isoenergetic secular matrix (Sturmian; Avery's T).

- `geovac/sturmian_secular.py:414` `solve` (`one_norm`); `geovac/sturmian_variational.py:131` `norms`;
  `geovac/avery_molecular_sturmian.py:212` (`norm1`).
- Paper use: Paper 60 `eq:sublinear`, and the molecular H2 record (MH). Not comparable to 1-3.

## 5. Double-factorization lambda

lambda = lambda_T' (Schatten 1-norm of T') + lambda_DF (1/4 sum of squared leaf sums), Lee et al.
Eqs. (A9), (C11), (C41). Identity / `ecore` is not counted. Rotation-invariant, unlike 1-2.

- `geovac/df_lambda.py:76` `df_lambda`. One test (`tests/test_df_lambda.py`); no paper cites it
  (only `docs/predictions/2026-11-12_heavy_atom_panel.md` and the weave record).

## 6. Trotter commutator cost

Not a 1-norm: the commutator sum over anticommuting Pauli pairs, comm_bound = t^2 sum_{j<k
anticommuting} |c_j||c_k|, set against the 1-norm bound t^2 lambda^2 / 2 (lambda of kind 1, since
the identity coefficient stays in the list; it commutes with everything so adds nothing to the
commutator sum).

- `geovac/trotter_bounds.py:421` `pauli_commutator_bound`; `:559` `analyze_commutator_cost`.
- Paper use: Paper 14 `tab:comm_bound`.

## Rule of thumb

A number called "1-norm" in a comparison needs three labels: kind (1-6 above), identity in/out
(kinds 1-2 only), and basis (spin-orbital Pauli vs spatial-orbital vs secular matrix). The
registry's `convention` field carries the identity label; composed/balanced entries also carry the
other convention as an alias so a cell in the wrong convention reports as a convention mismatch.
