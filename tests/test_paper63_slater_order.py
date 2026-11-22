"""Guard for Paper 63 cor:slater_order (PI-approved 2026-11-21): the order bound of prop:tree_rung at every
s-type Slater weight P(L^2) Delta^{-(2m+1)}, deg P <= m, because each is an operator in nabla^2 and a d/da,
of degree <= 2 in d, applied to the fingerprint weight a^3 K0(a r)/(2 pi^2), the transform of Delta^{-3}.

Claims guarded:
  (a) L^{2i} Delta^{-(2m+1)}, i <= m <= 4, is a combination of Delta^{-(2k+1)}, 0 <= k <= m, with Laurent-polynomial
      coefficients in c (the second identity of eq:euler_weights);
  (b) Delta^{-(2k+1)}, k >= 1, is a polynomial in c d/dc applied to Delta^{-3} (the first identity);
  (c) Delta^{-1} = (1 + c L^2) Delta^{-3}, and Delta^{-1} is NOT in the C(c)-span of (c d/dc)^j Delta^{-3}, j <= 6
      (so the nabla^2 step is needed);
  (d) the 3-D transforms: a^3 K0(a r)/(2 pi^2) <-> Delta^{-3} and a constant times r K1(r) <-> Delta^{-5}, c = 1/a^2,
      numerically; nabla^2 K0 = K0 - K1/r and a^4 r K1(a r) = (3 - a d/da)(a^3 K0(a r)) symbolically;
  (e) the Slater chain of eq:chain_slater_slice: nabla^2(J/x) = -x K1 with J = 3 int_0^x K0 - 3 x K0 - x^2 K1, and
      x K1(t x) = -d/dt K0(t x).

Wrong answers rejected: r K1 as the transform of Delta^{-3}; Delta^{-1} reached by scale derivatives alone; a leaf
density other than x K1; an L^2 reduction leaving Delta powers above m.
"""
from __future__ import annotations

from pathlib import Path

import mpmath as mp
import pytest
import sympy as sp

PAPER = Path(__file__).resolve().parent.parent / "papers" / "group3_foundations" / "paper_63_density_graph_ladder.tex"

c, L = sp.symbols("c L", positive=True)
D = sp.sqrt(c * L ** 2 + 1)


def reduce_L2(i: int, m: int):
    """L^{2i} Delta^{-(2m+1)} -> {k: coeff(c)} via L^2 Delta^{-j} = c^{-1}(Delta^{-(j-2)} - Delta^{-j})."""
    terms = {2 * m + 1: sp.Integer(1)}
    for _ in range(i):
        new: dict = {}
        for j, q in terms.items():
            new[j - 2] = new.get(j - 2, 0) + q / c
            new[j] = new.get(j, 0) - q / c
        terms = new
    return {(j - 1) // 2: sp.simplify(q) for j, q in terms.items() if sp.simplify(q) != 0}


@pytest.mark.parametrize("m", range(1, 5))
def test_L2_reduction(m):
    for i in range(m + 1):
        red = reduce_L2(i, m)
        assert all(0 <= k <= m for k in red)
        for q in red.values():           # Laurent polynomial in c: c^(m+1) q is a polynomial
            assert sp.simplify(q * c ** (m + 1)).is_polynomial(c)
        lhs = L ** (2 * i) * D ** (-(2 * m + 1))
        rhs = sum(q * D ** (-(2 * k + 1)) for k, q in red.items())
        assert sp.simplify(lhs - rhs) == 0


def euler(f):
    return c * sp.diff(f, c)


@pytest.mark.parametrize("k", range(1, 6))
def test_odd_powers_from_delta3(k):
    f = D ** -3
    for mm in range(2, k + 1):           # Delta^{-(2mm+1)} = (1 + 2/(2mm-1) c d/dc) Delta^{-(2mm-1)}
        f = f + sp.Rational(2, 2 * mm - 1) * euler(f)
    assert sp.simplify(f - D ** (-(2 * k + 1))) == 0


def test_delta1_needs_the_laplacian():
    assert sp.simplify((1 + c * L ** 2) * D ** -3 - D ** -1) == 0
    # span of (c d/dc)^j Delta^{-3}, j <= 6, lies in span{Delta^{-3}, ..., Delta^{-15}}; Delta^{-1} is not in it.
    gens = [D ** -3]
    for _ in range(6):
        gens.append(sp.simplify(euler(gens[-1])))
    u = sp.symbols("u", positive=True)              # u = Delta
    cols = []
    for g in gens + [D ** -1]:
        e = sp.expand(sp.simplify(g.subs(L, sp.sqrt((u ** 2 - 1) / c))))
        cols.append(sp.Poly(sp.expand(e * u ** 15), u).all_coeffs()[::-1])
    width = max(len(col) for col in cols)
    M = sp.Matrix([[col[r] if r < len(col) else 0 for col in cols[:-1]] for r in range(width)])
    v = sp.Matrix([cols[-1][r] if r < len(cols[-1]) else 0 for r in range(width)])
    assert M.rank() < M.row_join(v).rank()


def _ft3(rho, p):
    """3-D Fourier transform of a radial density at |p|."""
    return mp.quad(lambda r: 4 * mp.pi * r ** 2 * rho(r) * mp.sin(p * r) / (p * r), [0, 1, 10, mp.inf])


def test_fingerprint_is_delta3_and_rK1_is_delta5():
    mp.mp.dps = 20
    try:
        for a in (mp.mpf(1), mp.mpf("1.7")):
            for p in (mp.mpf("0.3"), mp.mpf(1), mp.mpf("2.5")):
                fp = _ft3(lambda r: a ** 3 * mp.besselk(0, a * r) / (2 * mp.pi ** 2), p)
                assert abs(fp - (1 + p ** 2 / a ** 2) ** mp.mpf(-1.5)) < 1e-12
        ratios = [_ft3(lambda r: r * mp.besselk(1, r), p) * (1 + p ** 2) ** mp.mpf(2.5)
                  for p in (mp.mpf("0.3"), mp.mpf(1), mp.mpf("2.5"))]
        assert max(ratios) - min(ratios) < 1e-10 * abs(ratios[0])
        wrong = [_ft3(lambda r: r * mp.besselk(1, r), p) * (1 + p ** 2) ** mp.mpf(1.5)
                 for p in (mp.mpf("0.3"), mp.mpf("2.5"))]
        assert abs(wrong[0] - wrong[1]) > 1e-3
    finally:
        mp.mp.dps = 15


def test_position_space_identities():
    r, a, x, t = sp.symbols("r a x t", positive=True)
    K0 = sp.besselk(0, r)
    lap = sp.diff(K0, r, 2) + 2 * sp.diff(K0, r) / r
    assert sp.simplify(sp.expand_func(lap - (K0 - sp.besselk(1, r) / r))) == 0
    lhs = a ** 4 * r * sp.besselk(1, a * r)
    rhs = 3 * a ** 3 * sp.besselk(0, a * r) - a * sp.diff(a ** 3 * sp.besselk(0, a * r), a)
    assert sp.simplify(lhs - rhs) == 0
    assert sp.simplify(x * sp.besselk(1, t * x) + sp.diff(sp.besselk(0, t * x), t)) == 0


def test_slater_chain_leaf_density():
    x, s = sp.symbols("x s", positive=True)
    # J' and J'' from the definition (d/dx int_0^x K0 = K0)
    K0, K1 = sp.besselk(0, x), sp.besselk(1, x)
    dJ = 3 * K0 + sp.diff(-3 * x * K0 - x ** 2 * K1, x)
    d2J = sp.diff(dJ, x)
    # radial Laplacian of J/x is J''/x
    assert sp.simplify(d2J / x + x * K1) == 0
    mp.mp.dps = 20
    try:
        J = lambda y: 3 * mp.quad(lambda u: mp.besselk(0, u), [0, y]) - 3 * y * mp.besselk(0, y) - y ** 2 * mp.besselk(1, y)
        y0 = mp.mpf("1.3")
        f = lambda y: J(y) / y
        num = mp.diff(f, y0, 2) + 2 * mp.diff(f, y0) / y0
        assert abs(num + y0 * mp.besselk(1, y0)) < 1e-10
    finally:
        mp.mp.dps = 15


def test_paper_states_the_corollary():
    t = PAPER.read_text(encoding="utf-8")
    i = t.index(r"\label{cor:slater_order}")
    block = t[i:i + 2600]
    for s in (r"$P(L_v^2)\,\Delta_v^{-(2m+1)}$ with $\deg P\le m$", r"transform of $\Delta^{-3}$",
              r"$\Delta^{-1}=(1+cL^2)\Delta^{-3}$", r"$\nabla^2(J/x)=-xK_1$", "test\\_paper63\\_slater\\_order.py"):
        assert s in block, s
