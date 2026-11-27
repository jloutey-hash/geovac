r"""
Finite-cutoff Tannakian reconstruction drivers (TC-2a .. TC-2d)
===============================================================

Backs Paper 56 (the Tannakian substrate on $\mathcal{H}_{\mathrm{GV}}(n_{\max})$):

* TC-2a -- $\mathrm{Aut}^\otimes(\omega)$ on the faithful witness panel equals
  $\mathbb{G}_a^{3N(n_{\max})}$ at finite cutoff (dimension 15 at $n_{\max} = 2$,
  3 at $n_{\max} = 1$), and the solved $\eta$ recovers TC-1e's $\Phi$;
* TC-2b -- the $SL_2$ factor on the Peter--Weyl panel ($\mathrm{Sym}^2 \oplus$
  trivial decomposition of $V_{\mathrm{fund}}^{\otimes 2}$, $\det = 1$, dim 3);
* TC-2c -- the TC-2a pipeline at higher cutoff ($\dim = 3N(n_{\max})$);
* TC-2d -- cofiltered coherence of the restriction maps on parameters.

These functions were promoted verbatim (type hints and docstrings added; no
change to any computation) from the sprint drivers
``debug/archive/q5p_tannakian/compute_q5p_tc2{a,b,c,d}_*.py``, which remain in
place as the sprint record.  Backing tests:
``tests/test_tannakian_aut_equality.py``,
``tests/test_tannakian_sl2_aut_equality.py``,
``tests/test_tannakian_higher_cutoff.py``,
``tests/test_tannakian_cofiltered_coherence.py``.

All arithmetic is exact over $\mathbb{Q}$ (sympy), Layer 1.
"""

from __future__ import annotations

import time
from typing import Any, Dict, List, Sequence, Tuple

from sympy import (
    Integer, Matrix, Symbol, Rational,
    eye as sp_eye, zeros as sp_zeros,
)

from geovac.pro_system import primitive_generators
from geovac.tannakian import (
    FinDimRep, trivial_rep, levi_unipotent_action, _sl2_sym2_action,
)

Gen = Tuple[int, int, int]

__all__ = [
    "build_witness_panel", "hom_basis", "parameterize_eta",
    "collect_naturality_constraints", "add_unit_normalization",
    "solve_linear_system", "extract_solution_structure",
    "verify_phi_recovery", "build_phi_decomposition", "run_sl2_panel_test", "run_combined_sanity_check",
    "run_at_cutoff", "restrict_parameter", "witness_rep_at_cutoff",
    "verify_restriction_on_Vg", "verify_restriction_transitivity",
    "verify_restriction_homomorphism",
]


# =====================================================================
# TC-2a: abelian factor on the faithful witness panel
# =====================================================================


def build_witness_panel(n_max: int) -> Tuple[List[Gen], Dict[Gen, FinDimRep]]:
    r"""Build the faithful witness panel:\ $V_g$ for each primitive
    generator $g$.

    $V_g$ is 2-dim, $X_g^{V_g} = E_{12}$, $X_h^{V_g} = 0$ for $h \ne g$.
    The panel is *faithful*:\ every primitive generator is activated by
    exactly one panel rep, distinguishable.

    Returns
    -------
    gens : list of (n, l, k)
        Canonical ordering of primitive generators at $n_{\max}$.
    panel : dict
        $g \mapsto V_g$ (a `FinDimRep`).
    """
    gens = primitive_generators(n_max)
    E12 = Matrix([[Integer(0), Integer(1)], [Integer(0), Integer(0)]])
    panel = {}
    for g in gens:
        V_g = FinDimRep(
            n_max=n_max, dim=2, endos={g: E12},
            label=f"V_{g[0]}_{g[1]}_{g[2]}",
        )
        panel[g] = V_g
    return gens, panel


def _kron_q(A: Matrix, B: Matrix) -> Matrix:
    r"""Bit-exact Kronecker product $A \otimes B$ over $\mathbb{Q}$,
    $(A \otimes B)_{ik,jl} = A_{ij} B_{kl}$ (row-block / column-block).

    With column-major vectorisation of a $d_W \times d_V$ matrix $F$,
    $\mathrm{vec}(A F B) = (B^T \otimes A) \mathrm{vec}(F)$.  (The TC-2a and
    TC-2b drivers each carried an identical copy of this function.)
    """
    ra, ca = A.rows, A.cols
    rb, cb = B.rows, B.cols
    out = sp_zeros(ra * rb, ca * cb)
    for i in range(ra):
        for j in range(ca):
            aij = A[i, j]
            if aij == 0:
                continue
            for k in range(rb):
                for l in range(cb):
                    out[i * rb + k, j * cb + l] = aij * B[k, l]
    return out


def _vec_to_matrix(v: Matrix, d_W: int, d_V: int) -> Matrix:
    r"""Reconstruct a $d_W \times d_V$ matrix from a column-major
    ``vec`` column vector of length $d_W \cdot d_V$.
    """
    F = sp_zeros(d_W, d_V)
    for idx in range(d_W * d_V):
        i = idx % d_W
        j = idx // d_W
        F[i, j] = v[idx]
    return F


def hom_basis(V: FinDimRep, W: FinDimRep) -> List[Matrix]:
    r"""Bit-exact $\mathbb{Q}$-basis of $\mathrm{Hom}_{\mathrm{Rep}_{\mathrm{fin}}}(V, W)$.

    A morphism $f:\ V \to W$ is a $\dim(W) \times \dim(V)$ matrix
    satisfying $f X_g^V = X_g^W f$ for every primitive generator $g$.
    Vectorising column-major,
    $(X_V^T \otimes I_W - I_V \otimes X_W) \mathrm{vec}(f) = 0$
    for each $g$.

    Stack one block per generator with non-trivial action on $V$ or
    $W$, compute the right null space bit-exactly, reshape back to
    matrices.
    """
    d_V = V.dim
    d_W = W.dim
    I_V = sp_eye(d_V) if d_V > 0 else sp_zeros(0, 0)
    I_W = sp_eye(d_W) if d_W > 0 else sp_zeros(0, 0)
    relevant_gens = set(V.non_zero_endos().keys()) | set(W.non_zero_endos().keys())
    n_entries = d_W * d_V
    if n_entries == 0:
        return []
    blocks = []
    for g in relevant_gens:
        X_V = V.X(g)
        X_W = W.X(g)
        M_g = _kron_q(X_V.T, I_W) - _kron_q(I_V, X_W)
        blocks.append(M_g)
    if not blocks:
        # No active generators; every linear map is a morphism.
        # Basis = standard E_{ij} for all (i, j).
        morphisms = []
        for j in range(d_V):
            for i in range(d_W):
                E = sp_zeros(d_W, d_V)
                E[i, j] = Integer(1)
                morphisms.append(E)
        return morphisms
    M = blocks[0]
    for B in blocks[1:]:
        M = M.col_join(B)
    null_vectors = M.nullspace()
    morphisms = [_vec_to_matrix(v, d_W, d_V) for v in null_vectors]
    return morphisms


def parameterize_eta(
    gens: Sequence[Gen],
) -> Tuple[Dict[Gen, Matrix], Matrix, List[Symbol]]:
    r"""Parameterize $\eta_{V_g}$ on each panel rep by 4 indeterminates,
    and $\eta_T$ by a single indeterminate.

    Returns
    -------
    etas : dict $g \mapsto 2 \times 2$ symbolic matrix.
    eta_T : 1x1 symbolic matrix.
    all_symbols : ordered list of all $4 |gens| + 1$ indeterminates.
    """
    etas = {}
    all_symbols = []
    for g in gens:
        n, l, k = g
        p = Symbol(f"p_{n}_{l}_{k}")
        q = Symbol(f"q_{n}_{l}_{k}")
        r = Symbol(f"r_{n}_{l}_{k}")
        s = Symbol(f"s_{n}_{l}_{k}")
        etas[g] = Matrix([[p, q], [r, s]])
        all_symbols.extend([p, q, r, s])
    eta_T_sym = Symbol("eta_T")
    eta_T_mat = Matrix([[eta_T_sym]])
    all_symbols.append(eta_T_sym)
    return etas, eta_T_mat, all_symbols


def collect_naturality_constraints(
    gens: Sequence[Gen],
    panel: Dict[Gen, FinDimRep],
    etas: Dict[Gen, Matrix],
    eta_T_mat: Matrix,
    n_max: int,
) -> Tuple[List[Any], Dict[Tuple[str, str], int]]:
    r"""Build all naturality constraints $\eta_b \cdot f = f \cdot \eta_a$
    for $f \in \mathrm{Hom}(V_a, V_b)$ on the panel including $T$.

    Constraints are linear in the symbolic entries of $\eta$ (matrices
    over $\mathbb{Q}[symbols]$);\ each ``diff`` matrix entry yields one
    linear equation.

    Returns a list of sympy expressions, each linear in
    `all_symbols` (trivial, identically-zero entries skipped), and the
    morphism count per ordered panel pair.
    """
    T = trivial_rep(n_max, dim=1)
    panel_with_T: Dict[Any, FinDimRep] = dict(panel)
    panel_with_T['_T'] = T
    eta_with_T: Dict[Any, Matrix] = dict(etas)
    eta_with_T['_T'] = eta_T_mat
    labels = list(panel.keys()) + ['_T']
    constraints = []
    n_morphisms_per_pair = {}
    for a_label in labels:
        for b_label in labels:
            V_a = panel_with_T[a_label]
            V_b = panel_with_T[b_label]
            eta_a = eta_with_T[a_label]
            eta_b = eta_with_T[b_label]
            morphs = hom_basis(V_a, V_b)
            n_morphisms_per_pair[(str(a_label), str(b_label))] = len(morphs)
            for f_mat in morphs:
                lhs = eta_b * f_mat
                rhs = f_mat * eta_a
                diff = lhs - rhs
                for i in range(diff.rows):
                    for j in range(diff.cols):
                        entry = diff[i, j].expand()
                        if entry != 0:
                            constraints.append(entry)
    return constraints, n_morphisms_per_pair


def add_unit_normalization(constraints: List[Any], eta_T_mat: Matrix) -> None:
    """Add the constraint $\\eta_T = 1$ (in place)."""
    constraints.append(eta_T_mat[0, 0] - Integer(1))


def solve_linear_system(
    constraints: List[Any], all_symbols: List[Symbol],
) -> Dict[str, Any]:
    r"""Solve $A v = b$ bit-exactly where each constraint is linear in
    ``all_symbols``.

    Returns rank, augmented-rank, nullity, and consistency flag.
    """
    from sympy import linear_eq_to_matrix
    A, b = linear_eq_to_matrix(constraints, all_symbols)
    rank_A = A.rank()
    aug = A.row_join(b)
    rank_aug = aug.rank()
    consistent = (rank_A == rank_aug)
    n_vars = len(all_symbols)
    nullity = n_vars - rank_A
    return {
        'n_constraints_kept': len(constraints),
        'A_shape': [A.rows, A.cols],
        'rank_A': rank_A,
        'rank_aug': rank_aug,
        'consistent': consistent,
        'n_vars': n_vars,
        'nullity': nullity,
        'dim_solution_variety': nullity if consistent else None,
    }


def extract_solution_structure(
    constraints: List[Any],
    all_symbols: List[Symbol],
    gens: Sequence[Gen],
    etas: Dict[Gen, Matrix],
    eta_T_mat: Matrix,
) -> Dict[str, Any]:
    r"""Solve the system in closed form and report which symbols are free
    and which are determined.

    Uses `sympy.solve` (linear; bit-exact). Returns a dict with the free
    symbols and each panel rep's solved $\eta$ (as strings).
    """
    from sympy import solve
    sol = solve(constraints, all_symbols, dict=True)
    if not sol:
        return {'error': 'no solution found'}
    sol_dict = sol[0]
    # Free variables: symbols not eliminated, or appearing in a solved RHS.
    free_vars = set()
    for sym in all_symbols:
        if sym not in sol_dict:
            free_vars.add(sym)
        else:
            rhs = sol_dict[sym]
            for s in rhs.free_symbols:
                free_vars.add(s)
    free_vars_ordered = [s for s in all_symbols if s in free_vars]
    rep_structure = {}
    for g in gens:
        eta_g = etas[g]
        eta_g_sub = eta_g.subs(sol_dict)
        rep_structure[str(g)] = {
            'eta_solved': [
                [str(eta_g_sub[0, 0]), str(eta_g_sub[0, 1])],
                [str(eta_g_sub[1, 0]), str(eta_g_sub[1, 1])],
            ],
        }
    eta_T_solved = eta_T_mat.subs(sol_dict)[0, 0]
    return {
        'n_free_vars': len(free_vars),
        'free_vars': [str(s) for s in free_vars_ordered],
        'rep_structure': rep_structure,
        'eta_T_solved': str(eta_T_solved),
    }


def verify_phi_recovery(
    gens: Sequence[Gen], sol_struct: Dict[str, Any],
) -> Dict[str, Any]:
    r"""For each $V_g$, check that the solved $\eta_{V_g}$ matches
    the unipotent matrix exponential form
    $\begin{pmatrix} 1 & q_g \\ 0 & 1 \end{pmatrix}$ -- which is exactly
    $\exp(q_g E_{12}) = \Phi((0, \ldots, q_g, \ldots, 0))(V_g)$ from TC-1e.
    """
    matches = []
    expected_q_per_g = {g: f"q_{g[0]}_{g[1]}_{g[2]}" for g in gens}
    for g in gens:
        eta_solved = sol_struct['rep_structure'][str(g)]['eta_solved']
        ok = (
            eta_solved[0][0] == '1'
            and eta_solved[1][0] == '0'
            and eta_solved[1][1] == '1'
            and eta_solved[0][1] == expected_q_per_g[g]
        )
        matches.append({
            'g': list(g),
            'eta': eta_solved,
            'expected_q': expected_q_per_g[g],
            'match': ok,
        })
    all_match = all(m['match'] for m in matches)
    return {'all_match': all_match, 'per_rep': matches}


# =====================================================================
# TC-2b: SL_2 factor on the Peter--Weyl panel
# =====================================================================


def build_phi_decomposition() -> Tuple[Matrix, Matrix]:
    r"""Bit-exact $\Phi:\ V_{\mathrm{fund}} \otimes V_{\mathrm{fund}}
    \to \mathrm{Sym}^2 V_{\mathrm{fund}} \oplus V_{\mathrm{triv}}$.

    Source basis (Kronecker convention with outer index slow):
        $(e_1 \otimes e_1,\, e_1 \otimes e_2,\, e_2 \otimes e_1,\, e_2 \otimes e_2)$.
    Target basis:
        $(e_1^2,\, e_1 e_2,\, e_2^2,\, e_1 \wedge e_2)$,
    where $e_1 e_2 = e_1 \otimes e_2 + e_2 \otimes e_1$ (without
    $1/2$, matching ``geovac.tannakian._sl2_sym2_action``)
    and $e_1 \wedge e_2 = e_1 \otimes e_2 - e_2 \otimes e_1$.

    Returns
    -------
    Phi : Matrix (4x4)
    Phi_inv : Matrix (4x4)
    """
    half = Rational(1, 2)
    Phi = Matrix([
        [Integer(1), Integer(0),   Integer(0),  Integer(0)],
        [Integer(0), half,         half,        Integer(0)],
        [Integer(0), Integer(0),   Integer(0),  Integer(1)],
        [Integer(0), half,        -half,        Integer(0)],
    ])
    Phi_inv = Matrix([
        [Integer(1), Integer(0), Integer(0), Integer( 0)],
        [Integer(0), Integer(1), Integer(0), Integer( 1)],
        [Integer(0), Integer(1), Integer(0), Integer(-1)],
        [Integer(0), Integer(0), Integer(1), Integer( 0)],
    ])
    return Phi, Phi_inv


def run_sl2_panel_test() -> Dict[str, Any]:
    r"""Bit-exact reconstruction of $SL_2$ as $\mathrm{Aut}^\otimes(\omega)$
    on the PW panel.

    Returns a dict of structural verdicts (all should be bit-exact True
    / 0 / matching).
    """
    a, b, c, d = (Symbol(s) for s in ("a", "b", "c", "d"))
    eta_fund = Matrix([[a, b], [c, d]])

    # eta_{Sym^2} via the standard symmetric-square formula.
    eta_sym2 = _sl2_sym2_action(eta_fund)
    assert eta_sym2.rows == 3 and eta_sym2.cols == 3

    # eta_{V_fund} otimes eta_{V_fund}.
    eta_fund_tensor = _kron_q(eta_fund, eta_fund)

    Phi, Phi_inv = build_phi_decomposition()

    # Tensor-compat candidate (LHS): Phi (eta x eta) Phi^{-1}.
    LHS = (Phi * eta_fund_tensor * Phi_inv).expand()

    # A: top-left 3x3 block = eta_{Sym^2}.
    top_left = LHS[:3, :3]
    top_left_match = (top_left - eta_sym2).expand() == sp_zeros(3, 3)

    # B: bottom-right 1x1 block = det(eta_{V_fund}).
    bottom_right = LHS[3, 3]
    det_expected = eta_fund.det().expand()
    bottom_right_match = (bottom_right - det_expected).expand() == 0

    # C: off-diagonal blocks zero (no Sym^2 / V_triv mixing).
    off_top_right = LHS[:3, 3:]
    off_bottom_left = LHS[3:, :3]
    off_diagonal_zero = (
        all(off_top_right[i, j] == 0 for i in range(3) for j in range(1))
        and all(off_bottom_left[i, j] == 0 for i in range(1) for j in range(3))
    )

    # Unit normalisation eta_{V_triv} = 1 forces det = 1.
    det_constraint = (eta_fund.det() - Integer(1)).expand()

    # Variety dim via Jacobian rank: grad det = (d, -c, -b, a); at I it is
    # (1, 0, 0, 1), rank 1.
    grad_at_I = Matrix([[Integer(1), Integer(0), Integer(0), Integer(1)]])
    jacobian_rank_at_I = grad_at_I.rank()

    ambient_dim = 4
    codim = jacobian_rank_at_I
    variety_dim = ambient_dim - codim

    # Generic point eta = [[2, 1], [1, 1]] (det = 1): gradient (1, -1, -1, 2).
    grad_at_generic = Matrix([[Integer(1), Integer(-1), Integer(-1), Integer(2)]])
    jacobian_rank_at_generic = grad_at_generic.rank()

    return {
        "top_left_eq_sym2_eta": bool(top_left_match),
        "bottom_right_eq_det_eta": bool(bottom_right_match),
        "off_diagonal_blocks_zero": bool(off_diagonal_zero),
        "det_constraint": str(det_constraint),
        "jacobian_rank_at_identity": int(jacobian_rank_at_I),
        "jacobian_rank_at_generic": int(jacobian_rank_at_generic),
        "ambient_dim": ambient_dim,
        "codim": int(codim),
        "variety_dim": int(variety_dim),
        "predicted_dim": 3,
        "match": variety_dim == 3,
    }


def run_combined_sanity_check(n_max: int = 2) -> Dict[str, Any]:
    r"""Verify a generic combined $\eta = \eta_{V_g} \otimes \eta_{V_{\mathrm{PW}}}$
    with $\eta_{V_g} = \exp(q_g E_{12})$ from TC-2a and
    $\eta_{V_{\mathrm{PW}}} \in SL_2(\mathbb{Q})$: (i) $\eta$ invertible,
    (ii) $H_{GV}$-side naturality bit-exact on $V_g \otimes V_{\mathrm{PW}}$,
    (iii) the $SL_2$-action residual recorded for transparency.
    Combined dimension $15 + 3 = 18$ at $n_{\max} = 2$ (Deligne--Milne 1982
    Thm 2.3, exterior tensor product).
    """
    gens = primitive_generators(n_max)
    g0 = gens[0]
    q_g = Rational(2, 3)
    E12 = Matrix([[Integer(0), Integer(1)], [Integer(0), Integer(0)]])
    eta_Vg = sp_eye(2) + q_g * E12  # exp truncates at first order on E_{12}.
    eta_PW = Matrix([[Integer(2), Integer(1)], [Integer(1), Integer(1)]])
    assert eta_PW.det() == 1, "PW element must be in SL_2"

    eta_combined = _kron_q(eta_Vg, eta_PW)

    invertibility = eta_combined.det() != 0

    X_g0_combined = _kron_q(E12, sp_eye(2))
    h_gv_naturality_residual = (
        eta_combined * X_g0_combined - X_g0_combined * eta_combined
    ).expand()
    h_gv_natural = (
        all(h_gv_naturality_residual[i, j] == 0
            for i in range(4) for j in range(4))
    )

    g_test = Matrix([[Integer(3), Integer(1)], [Integer(2), Integer(1)]])
    assert g_test.det() == 1
    g_action_combined = _kron_q(sp_eye(2), g_test)
    sl2_naturality_residual = (
        eta_combined * g_action_combined - g_action_combined * eta_combined
    ).expand()
    sl2_residual_norm = sum(
        sl2_naturality_residual[i, j]**2
        for i in range(4) for j in range(4)
    )

    return {
        "g0": list(g0),
        "q_g": str(q_g),
        "eta_combined_shape": [eta_combined.rows, eta_combined.cols],
        "invertibility_holds": bool(invertibility),
        "h_gv_naturality_bit_exact": bool(h_gv_natural),
        "sl2_action_eta_residual_norm_squared": str(sl2_residual_norm),
        "n_max_axis_dim_from_tc2a": 15,
        "sl2_axis_dim": 3,
        "combined_dim_predicted": 18,
        "exterior_tensor_product_basis": (
            "Deligne-Milne 1982 Thm 2.3 -- "
            "neutral Tannakian C1 (x) C2 has Aut^otimes = G1 x G2."
        ),
    }


# =====================================================================
# TC-2c: the TC-2a pipeline at higher cutoff
# =====================================================================


def run_at_cutoff(n_max: int) -> Dict[str, Any]:
    """Bit-exact TC-2a pipeline at the given cutoff."""
    t_start = time.time()
    gens, panel = build_witness_panel(n_max)
    n_gens = len(gens)
    predicted_dim = n_gens  # 3 N(n_max)

    etas, eta_T_mat, all_symbols = parameterize_eta(gens)
    constraints, n_morphisms_per_pair = collect_naturality_constraints(
        gens, panel, etas, eta_T_mat, n_max
    )
    n_total_morphisms = sum(n_morphisms_per_pair.values())
    add_unit_normalization(constraints, eta_T_mat)

    result = solve_linear_system(constraints, all_symbols)
    dim_solved = result["dim_solution_variety"]

    if dim_solved == predicted_dim:
        sol_struct = extract_solution_structure(
            constraints, all_symbols, gens, etas, eta_T_mat
        )
        phi_check = verify_phi_recovery(gens, sol_struct)
        n_free_vars = sol_struct.get("n_free_vars")
        eta_T_solved = sol_struct.get("eta_T_solved")
        phi_match = phi_check["all_match"]
    else:
        n_free_vars = None
        eta_T_solved = None
        phi_match = None

    elapsed = time.time() - t_start
    return {
        "n_max": n_max,
        "n_gens": n_gens,
        "predicted_dim_abelian": predicted_dim,
        "predicted_dim_combined": predicted_dim + 3,
        "computed_dim": dim_solved,
        "n_total_morphisms": n_total_morphisms,
        "n_constraints": result["n_constraints_kept"],
        "rank_A": result["rank_A"],
        "rank_aug": result["rank_aug"],
        "consistent": result["consistent"],
        "n_free_vars": n_free_vars,
        "eta_T_solved": eta_T_solved,
        "phi_recovery_all_match": phi_match,
        "abelian_match": dim_solved == predicted_dim,
        "wall_time_seconds": float(elapsed),
    }


# =====================================================================
# TC-2d: cofiltered coherence of the restriction maps
# =====================================================================


def restrict_parameter(
    t_dict_m: Dict[Gen, Any], gens_low: Sequence[Gen],
) -> Dict[Gen, Any]:
    r"""Restrict $t^{(m)}$ to the $k$-panel by dropping generators
    outside the lower cutoff.

    $t^{(m)} \in \mathbb{Q}^{3 N(m)}$ is a sparse dict mapping primitive
    generators to rationals; the restriction keeps only the entries indexed
    by generators in $P^{(k)}$ (``gens_low``).
    """
    gens_low_set = set(gens_low)
    return {g: v for g, v in t_dict_m.items() if g in gens_low_set}


def witness_rep_at_cutoff(g: Gen, n_max: int) -> FinDimRep:
    r"""The 2-dim witness rep $V_g$ at cutoff $n_{\max}$ activating only
    the generator $g$.
    """
    E12 = Matrix([[Integer(0), Integer(1)], [Integer(0), Integer(0)]])
    return FinDimRep(
        n_max=n_max, dim=2, endos={g: E12},
        label=f"V_{g[0]}_{g[1]}_{g[2]}@nmax={n_max}",
    )


def verify_restriction_on_Vg(
    t_dict_m: Dict[Gen, Any], g: Gen, k: int, m: int,
) -> bool:
    r"""Verify bit-exact that
    $\eta_{V_g}^{(m)}(t^{(m)}) = \eta_{V_g}^{(k)}(t^{(m)}|_{P^{(k)}})$
    for $g \in P^{(k)} \subset P^{(m)}$ (panel-level coherence).
    """
    if k > m:
        raise ValueError(f"k={k} must be <= m={m}")
    gens_low = primitive_generators(k)
    if g not in gens_low:
        raise ValueError(f"g={g} not in P^({k})")
    V_g_m = witness_rep_at_cutoff(g, m)
    eta_m = levi_unipotent_action(t_dict_m, V_g_m)
    t_dict_k = restrict_parameter(t_dict_m, gens_low)
    V_g_k = witness_rep_at_cutoff(g, k)
    eta_k = levi_unipotent_action(t_dict_k, V_g_k)
    return eta_m == eta_k


def verify_restriction_transitivity(
    t_dict_n: Dict[Gen, Any], k: int, m: int, n: int,
) -> bool:
    r"""Verify $\rho_{n, k}(t) = \rho_{m, k}(\rho_{n, m}(t))$ for
    $k \le m \le n$ (successive dict restrictions agree).
    """
    if not (k <= m <= n):
        raise ValueError(f"Need k <= m <= n; got k={k}, m={m}, n={n}")
    gens_k = primitive_generators(k)
    gens_m = primitive_generators(m)
    direct = restrict_parameter(t_dict_n, gens_k)
    via_m = restrict_parameter(restrict_parameter(t_dict_n, gens_m), gens_k)
    return direct == via_m


def verify_restriction_homomorphism(
    t1_dict_m: Dict[Gen, Any], t2_dict_m: Dict[Gen, Any],
    g: Gen, k: int, m: int,
) -> bool:
    r"""Verify on a witness $V_g$ that $\Phi(t_1 + t_2) = \Phi(t_1)\,\Phi(t_2)$
    bit-exactly (the unipotent factor is abelian), so the restriction is a
    group homomorphism.  (``k`` is carried for the caller's panel label; the
    check is made at cutoff ``m``, as in the TC-2d driver.)
    """
    t_sum = dict(t1_dict_m)
    for g_key, v in t2_dict_m.items():
        if g_key in t_sum:
            t_sum[g_key] = t_sum[g_key] + v
        else:
            t_sum[g_key] = v
    V_g_m = witness_rep_at_cutoff(g, m)
    eta_sum_m = levi_unipotent_action(t_sum, V_g_m)
    eta_1 = levi_unipotent_action(t1_dict_m, V_g_m)
    eta_2 = levi_unipotent_action(t2_dict_m, V_g_m)
    product = eta_1 * eta_2
    return (eta_sum_m - product).expand() == sp_zeros(2, 2)
