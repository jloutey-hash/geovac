"""Guard for Paper 63 cor:cancelling_root (PI-approved 2026-11-21) and the Pi values the l > 0 passage of
sec:dictionary cites for prop:tree_attain_hom.

Claims guarded:
  (a) Pi = <P_0((n-1) w) prod_{v != 0} P_v(-w)> (sphere average, nabla^2 -> |xi|^2) of prop:tree_attain_hom is
      1/3 for the s root over two p_z leaves, 8/15 for the d root over a p_z middle and a p_z leaf, 0 for the
      cancelling root nabla^2 - (5/2) h_2, and 4/5 for the paper's mixed example (root 1 + d_z + d_z^2 over a leaf
      d_z + nabla^2/2 and a p_z leaf), whose principal-symbol integral is 0;
  (b) in the branch derivation of record P63L2 (ported in tests/test_paper63_attainment_l2.py), the eps^{-3/2}
      coefficient of the chain with root nabla^2 - beta h_2 is proportional to Pi(beta), with one nonzero
      constant, for several beta -- "its eps^{-3/2} term vanishes with Pi";
  (c) at beta = 5/2 the first surviving term is eps^{-1/2}, coefficient 3/(8 pi): the exponent the corollary's
      rule gives for n = 3 and the first nonzero top coefficient c_1, i.e. -((4 - n)/2 - j) - 1 at j = 1.

Wrong answers rejected: a nonzero Pi for the cancelling root; the principal-symbol integral in place of Pi; a
leading coefficient not proportional to Pi; a surviving exponent other than -1/2 (j = 2 would give +1/2).
"""
from __future__ import annotations

import importlib.util
from fractions import Fraction
from pathlib import Path

import pytest
import sympy as sp

HERE = Path(__file__).resolve().parent

wx, wy, wz = sp.symbols("w_x w_y w_z", real=True)
th, ph = sp.symbols("theta phi", real=True)


def sphere_avg(f: sp.Expr) -> sp.Expr:
    g = f.subs({wx: sp.sin(th) * sp.cos(ph), wy: sp.sin(th) * sp.sin(ph), wz: sp.cos(th)})
    return sp.simplify(sp.integrate(sp.integrate(sp.expand(g) * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi))
                       / (4 * sp.pi))


def lap(xi):
    return xi[0] ** 2 + xi[1] ** 2 + xi[2] ** 2


def h2(xi):
    return (3 * xi[2] ** 2 - lap(xi)) / 2


def Pi_value(P0, leaves, n: int) -> sp.Expr:
    w = (wx, wy, wz)
    root = P0(tuple((n - 1) * c for c in w))
    prod = sp.Integer(1)
    for P in leaves:
        prod *= P(tuple(-c for c in w))
    return sphere_avg(root * prod)


def principal(P, deg: int):
    """Top-degree part of P on the unit sphere, d -> -w, nabla^2 -> 1."""
    lam = sp.symbols("lam")
    w = (wx, wy, wz)
    e = sp.expand(P(tuple(-lam * c for c in w)))
    return sp.expand(e.coeff(lam, deg)).subs(wx ** 2 + wy ** 2 + wz ** 2, 1)


def pz(xi):
    return xi[2]


def one(xi):
    return sp.Integer(1)


def test_pi_s_root_two_pz_leaves():
    assert Pi_value(one, [pz, pz], 3) == sp.Rational(1, 3)


def test_pi_d_root_over_pz_pz():
    assert Pi_value(h2, [pz, pz], 3) == sp.Rational(8, 15)


def test_pi_cancelling_root_is_zero():
    def cancel(xi):
        return lap(xi) - sp.Rational(5, 2) * h2(xi)
    assert Pi_value(cancel, [pz, pz], 3) == 0
    # and only at 5/2
    def near(xi):
        return lap(xi) - sp.Rational(2) * h2(xi)
    assert Pi_value(near, [pz, pz], 3) != 0


def test_pi_mixed_example_differs_from_principal_integral():
    def root(xi):
        return 1 + xi[2] + xi[2] ** 2

    def leaf(xi):
        return xi[2] + lap(xi) / 2

    assert Pi_value(root, [leaf, pz], 3) == sp.Rational(4, 5)
    prin = principal(root, 2) * principal(leaf, 2) * principal(pz, 1)
    assert sp.simplify(sphere_avg(sp.expand(prin))) == 0


def _l2():
    spec = importlib.util.spec_from_file_location("_p63_l2", HERE / "test_paper63_attainment_l2.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def l2():
    return _l2()


def _leading(l2, beta: Fraction):
    old = l2.B2_COEF
    try:
        l2.B2_COEF = beta
        return l2.derive_B2()
    finally:
        l2.B2_COEF = old


def test_leading_coefficient_is_proportional_to_pi(l2):
    def Pi_beta(beta):
        def root(xi):
            return lap(xi) - sp.Rational(beta.numerator, beta.denominator) * h2(xi)
        return Pi_value(root, [pz, pz], 3)

    ratios = []
    for beta in (Fraction(0), Fraction(1), Fraction(2), Fraction(3)):
        pw = _leading(l2, beta)
        lead = pw.get(sp.Rational(-3, 2), 0)
        assert lead != 0
        ratios.append(sp.nsimplify(sp.simplify(lead / Pi_beta(beta))))
    assert all(sp.simplify(r - ratios[0]) == 0 for r in ratios), ratios
    assert ratios[0] != 0


def test_cancelling_root_first_surviving_exponent(l2):
    pw = _leading(l2, Fraction(5, 2))
    assert sp.Rational(-3, 2) not in pw
    lowest = min(pw)
    n, j = 3, 1
    assert lowest == -(sp.Rational(4 - n, 2) - j) - 1 == sp.Rational(-1, 2)
    assert sp.simplify(pw[lowest] - 3 / (8 * sp.pi)) == 0
