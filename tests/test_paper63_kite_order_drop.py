"""Paper 63 sec:density_ring and sec:conjecture: the kite's operator drops order at gamma = 1.

Backs the Slater falsifier ("... or if the correlated triangle's or its kite's operator kept its order at
gamma = 1") and the body sentence "The kite's operator in z has order six at gamma = 1/2, 3/2, 2 and 3 ... and
order two at gamma = 1".  Written as a separate guard step after /qa paper_63 FULL #6 found the earlier guard
(test_paper63_mg_mechanism) compared the stored operator data only with itself.  No debug/ import.
Data: tests/data/paper59_mg_2026_10_23.json (record MG, docs/predictions/2026-10-23_gamma1_mechanism.md) and
tests/data/paper59_ib_2026_10_24.json (record IB, the series-guessed gamma = 3/2 operator).

The kite phi(z) = Phi~(sqrt z) is evaluated independently from its double-bubble integral (the same integrand as
tests/test_paper63_density_ring.py::_kite).  theta_z^j phi is computed exactly through the integrand by truncated
Taylor arithmetic in eps, z = z0 e^eps, on the quadrature nodes (no finite differences).

Two guards.
(1) Each stored kite operator (gamma = 1/2, 1, 3/2, 2, 3) annihilates the kite at two z to 1e-9 of its largest
    term.  Wrong answer rejected: the same operator with one coefficient changed by 1/200 (must leave > 1e-6),
    and the gamma = 1 operator applied at gamma = 2.
(2) At gamma = 1 the order-two operator annihilates the kite, so the kite does not keep order six there: the
    minimal order is at most two.
Not shown here: that the minimal order at gamma != 1 is six.  That rests on record MG3's exact search (no
order five to degree 122, modulo a prime).  A floating-point search cannot stand in for it: a bounded order-two
search on these float64 values found a near-null vector at gamma = 1/2 (smallest normalised singular value
5e-17), the fake-low-order-fit failure of record AO (CLAUDE.md sec. 3), so it was not kept.
"""
from __future__ import annotations

import json
from math import factorial
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

u = sp.Symbol("u")
HERE = Path(__file__).parent
MG = json.loads((HERE / "data" / "paper59_mg_2026_10_23.json").read_text())
IB = json.loads((HERE / "data" / "paper59_ib_2026_10_24.json").read_text())
J = 7  # jet length: theta^0 .. theta^6


def _ops():
    ops = {g: MG["gammas"][g]["kite_Q"] for g in ("1/2", "1", "2", "3")}
    ops["3/2"] = IB["g32_guessed_Q"]
    out = {}
    for g, Q in ops.items():
        out[g] = [[float(c) for c in sp.Poly(sp.sympify(str(q).replace("^", "**")), u).all_coeffs()[::-1]]
                  for q in Q]
    return out


OPS = _ops()


# ---- truncated Taylor arithmetic on arrays (jets in eps) ----
def _mul(a, b):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(J)]


def _inv(a):
    r = [1 / a[0]]
    for k in range(1, J):
        r.append(-sum(a[i] * r[k - i] for i in range(1, k + 1)) / a[0])
    return r


def _sqrt(a):
    r = [np.sqrt(a[0])]
    for k in range(1, J):
        r.append((a[k] - sum(r[i] * r[k - i] for i in range(1, k))) / (2 * r[0]))
    return r


def _add(*xs):
    return [sum(x[k] for x in xs) for k in range(J)]


def _sc(c, a):
    return [c * x for x in a]


def _const(c, shape):
    return [np.full(shape, c, dtype=float)] + [np.zeros(shape) for _ in range(J - 1)]


def _theta_phi(z0, g, n=160):
    """[theta_z^j phi(z0)] for j = 0..J-1."""
    k = np.arange(1, n + 1)
    a = np.pi * k / (n + 1)
    uu, Wu = (1 - np.cos(a)) / 2, np.pi / (n + 1) * np.sin(a) ** 2 / 4  # Gauss-Chebyshev 2nd kind: sqrt(u(1-u))
    xg, wx = np.polynomial.legendre.leggauss(n)
    vv, Wv = (1 - xg) / 2, wx / 2
    U, Vv = np.meshgrid(uu, vv, indexing="ij")
    shape = U.shape
    zj = [np.full(shape, z0 / factorial(m)) for m in range(J)]          # z0 e^eps
    w, V, d = U * (1 - U), Vv * (1 - Vv), (U - Vv) ** 2
    one = _const(1.0, shape)
    M = _sqrt(_add(one, _sc(w, zj)))
    N = _sqrt(_add(_const(g * g, shape), _sc(V, zj)))
    s = _add(M, N)
    k2 = _sc(d, zj)
    s2 = _mul(s, s)
    iD = _inv(_add(s2, k2))
    iD2 = _mul(iD, iD)
    iD3 = _mul(iD2, iD)
    iD4 = _mul(iD3, iD)
    NN = _mul(N, N)
    MN = _mul(M, N)
    t1 = _sc(3.0, iD)
    t2 = _sc(6.0, _mul(s2, iD2))
    t3 = _sc(2.0, _mul(_mul(_add(NN, _sc(3.0, MN)), _add(_sc(3.0, s2), _sc(-1.0, k2))), iD3))
    t4 = _sc(24.0, _mul(_mul(_mul(MN, N), s), _mul(_add(s2, _sc(-1.0, k2)), iD4)))
    K = _add(t1, t2, t3, t4)
    iM = _inv(M)
    iN = _inv(N)
    den = _mul(_mul(_mul(iM, iM), iM), _mul(_mul(_mul(iN, iN), _mul(iN, iN)), iN))
    F = _sc(V, _mul(K, den))
    W = np.outer(Wu, Wv)
    return [2 * g * g * factorial(m) * float(np.sum(F[m] * W)) for m in range(J)]


def _residual(Q, th, z0):
    terms = [z0**i * sum(c * th[j] for j, c in enumerate(q)) for i, q in enumerate(Q)]
    return abs(sum(terms)) / max(abs(x) for x in terms)


def test_kite_normalisation_matches_the_ring_test():
    """Rejects a wrong integrand: at z -> 0 phi = 3 pi / 16 at gamma = 1 (position-space closed form, as in
    test_paper63_density_ring), and the jet's theta-derivative matches a finite difference of phi."""
    th = _theta_phi(1e-12, 1.0)
    assert abs(th[0] - 3 * np.pi / 16) < 1e-10
    h = 1e-4
    p, m = _theta_phi(0.7 * np.exp(h), 2.0)[0], _theta_phi(0.7 * np.exp(-h), 2.0)[0]
    assert abs((p - m) / (2 * h) - _theta_phi(0.7, 2.0)[1]) < 1e-6 * abs(_theta_phi(0.7, 2.0)[1])


@pytest.mark.parametrize("g", ["1/2", "1", "3/2", "2", "3"])
def test_stored_kite_operator_annihilates_the_kite(g):
    """Rejects a stored operator that does not annihilate the kite, and a guard that cannot tell: residual < 1e-9
    at two z, while one coefficient changed by 1/200 leaves > 1e-6."""
    Q = OPS[g]
    gv = float(sp.Rational(g))
    for z0 in (0.5, 2.0):
        th = _theta_phi(z0, gv)
        assert _residual(Q, th, z0) < 1e-9
        bad = [list(q) for q in Q]
        i = max(range(len(bad)), key=lambda r: abs(bad[r][-1]) * z0**r)
        bad[i][-1] *= 1 + 1 / 200
        assert _residual(bad, th, z0) > 1e-6


def test_kite_does_not_keep_order_six_at_gamma_one():
    """The falsifier's wrong answer ('the kite keeps its order at gamma = 1'): the order-two operator annihilates
    the kite at gamma = 1, so its minimal order there is at most two, while the stored operators at the other
    gamma have order six; and the gamma = 1 operator does not annihilate the kite at gamma = 2 (control)."""
    assert len(OPS["1"][0]) - 1 == 2 and all(len(OPS[g][0]) - 1 == 6 for g in ("1/2", "3/2", "2", "3"))
    for z0 in (0.5, 2.0):
        assert _residual(OPS["1"], _theta_phi(z0, 1.0), z0) < 1e-9
        assert _residual(OPS["1"], _theta_phi(z0, 2.0), z0) > 1e-4

