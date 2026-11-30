"""Equivalence guards for the 2026-11-29 speed changes: each faster path must
give what the path it replaced gave.

  * measurement_grouping.qwc_groups (vectorized bit masks) == the term-by-term
    greedy loop, group for group and in order;
  * noci_engine.boys_ladder (one hypergeometric call + downward recurrence) ==
    the per-order Boys function;
  * noci_engine.fit_sto_shape is cached, and a caller mutating its result must
    not change what the next caller gets.
"""
from __future__ import annotations

import random

import numpy as np
import pytest
from openfermion import QubitOperator

from geovac import measurement_grouping as M
from geovac import noci_engine as E


def _random_op(n_qubits: int, n_terms: int, seed: int) -> QubitOperator:
    rng = random.Random(seed)
    op = QubitOperator()
    for _ in range(n_terms):
        k = rng.randint(0, min(n_qubits, 6))
        qs = sorted(rng.sample(range(n_qubits), k))
        coeff = rng.choice([0.5, 0.5, 0.25, rng.random()])
        op += QubitOperator(tuple((q, rng.choice("XYZ")) for q in qs), coeff)
    return op


@pytest.mark.parametrize("n_qubits,n_terms,seed", [
    (1, 3, 0), (5, 200, 1), (64, 1500, 2), (65, 1500, 3), (130, 2500, 4),
])
def test_qwc_groups_matches_the_term_by_term_loop(n_qubits, n_terms, seed):
    op = _random_op(n_qubits, n_terms, seed)
    fast = M.qwc_groups(op)
    assert fast == M._qwc_groups_reference(op)
    # and it is a partition into qubitwise-commuting sets
    assert sum(len(g) for g in fast) == len(op.terms)
    for group in fast:
        for i, (a, _) in enumerate(group):
            for b, _ in group[i + 1:]:
                assert M.qwc_compatible(a, b)


def test_qwc_groups_empty_operator():
    assert M.qwc_groups(QubitOperator()) == []


def test_boys_ladder_matches_the_per_order_function():
    x = np.concatenate([[0.0, 1e-12, 1e-6, 1e-3], np.geomspace(1e-2, 400.0, 60)])
    for nmax in (0, 1, 4, 8, 12):
        ladder = E.boys_ladder(nmax, x)
        assert len(ladder) == nmax + 1
        for n in range(nmax + 1):
            assert np.allclose(ladder[n], E.boys(n, x), rtol=1e-11, atol=0.0), (nmax, n)


def test_fit_sto_shape_cache_returns_independent_copies():
    a1, d1, q1 = E.fit_sto_shape(0, 1, n_gauss=4)
    keep_a, keep_d = a1.copy(), d1.copy()
    a1[:] = -1.0
    d1[:] = -1.0
    a2, d2, q2 = E.fit_sto_shape(0, 1, n_gauss=4)
    assert np.array_equal(a2, keep_a) and np.array_equal(d2, keep_d) and q2 == q1


def test_r12_flint_solve_matches_mpmath_solve():
    """prolate_r12_mpf.solve_canonical_mpf: the python-flint backend gives the
    mpmath backend's energy, threshold and kept dimension on the (2,0) n = 18
    explicit-r12 H2 problem (cond(S) ~ 5e8)."""
    pytest.importorskip("flint")
    from geovac import prolate_r12_mpf as engine
    from geovac.prolate_r12_h2 import build_basis

    basis = build_basis(2, 0, p_set=(0, 1))
    S, H = engine.assemble_mixed(basis, 1.4011, 1.0, mpf_out=True)
    e_m, tol_m, kept_m = engine.solve_canonical_mpf(S, H, backend="mpmath")
    e_f, tol_f, kept_f = engine.solve_canonical_mpf(S, H, backend="flint")
    assert abs(e_f - e_m) < 1e-12 and (tol_f, kept_f) == (tol_m, kept_m)
    with pytest.raises(ValueError):
        engine.solve_canonical_mpf(S, H, backend="numpy")
