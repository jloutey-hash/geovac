"""H2 end to end on the native two-centre engine (Paper 58 Sec. II compose check).

PROMOTED 2026-11-27 from debug/step1_native_molecule.py, together with the four exact two-centre
helpers it took from debug/noci_n3b_census.py (``two_center_UV``, ``uv_is_zero``, ``uv_float``,
``norm_const``) and the radial/angular data they take from debug/compute_topos3_exact_meet.py
(``radial_poly_coeffs``, ``radial_norm_sq``, ``theta_norm_sq``, ``G_lm``, the prolate symbols).  The
logic is verbatim; type hints were added.  Two deliberate differences from the debug/ import chain:
the census module's import-time ``mpmath.mp.dps = 20`` is not reproduced (no quantity below depends on
the global mpmath precision -- every float here comes from a ``sympy.N(., 30)`` or from
``two_center_eri`` with its own precision; tests/test_paper58_headline_numbers.py pins the energy to
1e-9), and the debug/ sys.path insertions are gone.  The debug/ originals are left in place.

Backs tests/test_paper58_headline_numbers.py::test_paper58_native_h2_fci_energy, a SECOND route to the
H2 energy Paper 58 quotes (R = 1.4 bohr, 1s on each centre, native S + h + g -> FCI + V_NN =
-1.106556606091 Ha); the permanent first route is tests/test_paper58_qfd.py (geovac/qfd_assemble.py).

WHAT IS NATIVE HERE.  All three ingredients come from exact GeoVac machinery -- no Gaussian fits
anywhere in the native path:

  S   two-center overlap   exact Mulliken/Ruedenberg (``two_center_UV``),
                           value = e^{-p}(U e^{q} + V e^{-q}), U/V exact rationals
  h   one-electron         cross block by the hydrogenic eigen-trick
                           h_ab = E_b S_ab - Z_A <a|1/r_A|b>;
                           diagonal by E_a - Z_B <a|1/r_B|a>, the nuclear
                           attraction taken from two_center_eri.V_L_radial
  g   two-electron         all four classes:
                             (AA|AA),(BB|BB)  one-center, analytic for 1s
                             (AA|BB)          aabb_closed_form
                             (AA|AB) etc.     hybrid_closed_form
                             (AB|AB)          exchange_value, exact_xi=True

REFERENCE (``gaussian_reference``).  The identical basis evaluated through the Gaussian-fit pipeline
(10-primitive fits, <fit|STO> = 0.999999998).
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, factorial
from typing import Dict, Optional, Tuple

import numpy as np
import sympy as sp

from geovac import noci_engine as GE
from geovac.two_center_eri import (
    V_L_radial, aabb_closed_form, exchange_value, hybrid_closed_form,
    multipole_decomposition, r_s,
)

xi, eta = sp.symbols("xi eta", positive=False)


# ------------------------------------------------------------ radial / angular data
# (verbatim from debug/compute_topos3_exact_meet.py)

def radial_poly_coeffs(Z: Fraction, n: int, l: int) -> Tuple[Dict[int, sp.Rational], sp.Rational]:
    """Unnormalized hydrogenic radial:  R(r) = sum_k c_k r^k * e^{-Z r/n},
    c_k exact rationals (rho^l L^{2l+1}_{n-l-1}(rho), rho = 2Z r/n)."""
    lam = sp.Rational(2 * Z.numerator, Z.denominator * n)   # 2Z/n
    lag = [sp.Rational((-1) ** j * comb(n - l - 1 + 2 * l + 1, n - l - 1 - j),
                       factorial(j)) for j in range(n - l)]
    return {l + j: c * lam ** j for j, c in enumerate(lag)}, \
        sp.Rational(Z.numerator, Z.denominator * n)          # decay a = Z/n


def radial_norm_sq(Z: Fraction, n: int, l: int) -> sp.Rational:
    """Exact  int_0^inf R(r)^2 r^2 dr  for the unnormalized radial above."""
    coeffs, a = radial_poly_coeffs(Z, n, l)
    total = sp.Integer(0)
    for k1, c1 in coeffs.items():
        for k2, c2 in coeffs.items():
            k = k1 + k2 + 2
            total += c1 * c2 * sp.factorial(k) / (2 * a) ** (k + 1)
    return sp.nsimplify(total)


def theta_norm_sq(l: int, m: int) -> sp.Rational:
    """int_{-1}^1 P_l^m(x)^2 dx = 2 (l+m)! / ((2l+1)(l-m)!)."""
    return sp.Rational(2 * factorial(l + m), (2 * l + 1) * factorial(l - m))


def G_lm(l: int, m: int, x: sp.Expr) -> sp.Expr:
    """Polynomial part of the associated Legendre:  d^m/dx^m P_l(x)."""
    t = sp.Symbol("_t")
    return sp.diff(sp.legendre(l, t), t, m).subs(t, x)


# ------------------------------------------------------- exact two-center
# (verbatim from debug/noci_n3b_census.py)

def two_center_UV(Z1: Fraction, n1: int, l1: int,
                  Z2: Fraction, n2: int, l2: int,
                  m: int, R: Fraction, kernel: Optional[str] = None) -> tuple:
    """Exact unnormalized two-center integral
        <phi_{n1 l1 m}(0, Z1) | K | phi_{n2 l2 m}(R zhat, Z2)>
    for K in {1 (overlap), 1/r_A ('inv_ra'), 1/r_B ('inv_rb')}.

    Returns (p, q, U, V):  value = e^{-p} (U e^{q} + V e^{-q})  [q != 0]
    or (p, 0, U, None):    value = e^{-p} U                      [q == 0].
    Generalizes compute_topos3_exact_meet.overlap_UV by the kernel factor,
    which cancels against the volume element -- cancellation asserted.
    """
    m = abs(m)
    Rs = sp.Rational(R.numerator, R.denominator)
    half = Rs / 2
    c1, a = radial_poly_coeffs(Z1, n1, l1)
    c2, b = radial_poly_coeffs(Z2, n2, l2)
    ra = half * (xi + eta)
    rb = half * (xi - eta)
    ct_a = (1 + xi * eta) / (xi + eta)
    ct_b = (xi * eta - 1) / (xi - eta)
    Rad1 = sum(c * ra ** k for k, c in c1.items())
    Rad2 = sum(c * rb ** k for k, c in c2.items())
    s2 = (xi ** 2 - 1) * (1 - eta ** 2)
    ang = (s2 ** m / ((xi + eta) * (xi - eta)) ** m
           * G_lm(l1, m, ct_a) * G_lm(l2, m, ct_b))
    vol = half ** 3 * (xi ** 2 - eta ** 2)
    if kernel == "inv_ra":
        ker = 2 / (Rs * (xi + eta))
    elif kernel == "inv_rb":
        ker = 2 / (Rs * (xi - eta))
    elif kernel is None:
        ker = sp.Integer(1)
    else:
        raise ValueError(kernel)
    expr = sp.cancel(sp.together(Rad1 * Rad2 * ang * vol * ker))
    num, den = sp.fraction(expr)
    assert den == 1, f"classical cancellation FAILED ({kernel}): den = {den}"
    poly = sp.Poly(sp.expand(num), xi, eta)
    p = (a + b) * Rs / 2
    q = (a - b) * Rs / 2

    max_i = max(mon[0] for mon in poly.monoms())
    max_j = max(mon[1] for mon in poly.monoms())
    a_coef = {0: 1 / p}
    for i in range(1, max_i + 1):
        a_coef[i] = (1 + i * a_coef[i - 1]) / p
    if q != 0:
        u = {0: 1 / q}
        v = {0: -1 / q}
        for j in range(1, max_j + 1):
            u[j] = sp.Rational((-1) ** j, 1) / q + j * u[j - 1] / q
            v[j] = sp.Rational(-1, 1) / q + j * v[j - 1] / q
        U = sp.Integer(0)
        V = sp.Integer(0)
        for (i, j), c in zip(poly.monoms(), poly.coeffs()):
            U += c * a_coef[i] * u[j]
            V += c * a_coef[i] * v[j]
        return sp.nsimplify(p), sp.nsimplify(q), sp.nsimplify(U), sp.nsimplify(V)
    U = sp.Integer(0)
    for (i, j), c in zip(poly.monoms(), poly.coeffs()):
        if j % 2 == 0:
            U += c * a_coef[i] * sp.Rational(2, j + 1)
    return sp.nsimplify(p), sp.Integer(0), sp.nsimplify(U), None


def uv_is_zero(U: sp.Expr, V: Optional[sp.Expr]) -> bool:
    return (U == 0) if V is None else (U == 0 and V == 0)


def uv_float(p: sp.Expr, q: sp.Expr, U: sp.Expr, V: Optional[sp.Expr]) -> float:
    if V is None:
        return float(sp.N(sp.exp(-p) * U, 30))
    return float(sp.N(sp.exp(-p) * (U * sp.exp(q) + V * sp.exp(-q)), 30))


def norm_const(Z: Fraction, n: int, l: int, m: int) -> sp.Expr:
    """Normalization of the unnormalized orbital used in two_center_UV
    (azimuthal 1/sqrt(2pi) factors cancel in m-diagonal entries)."""
    return sp.sqrt(radial_norm_sq(Z, n, l) * theta_norm_sq(l, abs(m)))


# ------------------------------------------------------------ the molecule
# (verbatim from debug/step1_native_molecule.py)

Z = Fraction(1)                     # H2: both centres Z = 1
RF = Fraction(7, 5)                 # R = 1.4 bohr
RV = float(RF)
ORB = (1, 0, 0)                     # 1s on each centre -> M = 2
CEN = ["A", "B"]


def _uv(kernel: Optional[str]) -> float:
    """Normalised <1s_A | K | 1s_B> from the exact rational route."""
    p, q, U, V = two_center_UV(Z, 1, 0, Z, 1, 0, 0, RF, kernel=kernel)
    if uv_is_zero(U, V):
        return 0.0
    NN = norm_const(Z, 1, 0, 0) * norm_const(Z, 1, 0, 0)
    return uv_float(p, q, U, V) / float(sp.N(NN, 30))


def nuclear_attraction_same_centre() -> float:
    """<1s_A | 1/r_B | 1s_A> from two_center_eri.V_L_radial.

    The density |1s_A|^2 is one-centre, so its potential at distance R is the
    L = 0 multipole evaluated there. Cross-checked against the closed form
    (1/R)[1 - e^{-2R}(1 + R)] for a unit-exponent 1s.
    """
    terms = multipole_decomposition(Z, 1, 0, 0, Z, 1, 0, 0)
    L, M, g, rad, b = terms[0]
    val = float(sp.re(sp.N(
        g * V_L_radial(rad, b, L).subs(r_s, sp.nsimplify(RV))
        / sp.sqrt(4 * sp.pi), 30)))
    closed = (1.0 / RV) * (1 - np.exp(-2 * RV) * (1 + RV))
    assert abs(val - closed) < 1e-12, f"V_ne: {val} vs closed {closed}"
    return val


def build_S_h() -> Tuple[np.ndarray, np.ndarray]:
    S = np.eye(2)
    S[0, 1] = S[1, 0] = _uv(None)
    E1s = -float(Z) ** 2 / 2
    v_other = nuclear_attraction_same_centre()
    h = np.zeros((2, 2))
    h[0, 0] = h[1, 1] = E1s - float(Z) * v_other
    # cross block, ket trick: h_ab = E_b S_ab - Z_A <a|1/r_A|b>
    h[0, 1] = h[1, 0] = E1s * S[0, 1] - float(Z) * _uv("inv_ra")
    return S, h


def one_centre_1s() -> float:
    """(1s 1s | 1s 1s) on one centre = 5Z/8, exact."""
    return 5.0 * float(Z) / 8.0


def build_g(verbose: bool = True) -> np.ndarray:
    g = np.zeros((2, 2, 2, 2))
    seen = {}
    for p in range(2):
        for q in range(2):
            for r in range(2):
                for s in range(2):
                    cs = (CEN[p], CEN[q], CEN[r], CEN[s])
                    key = cs
                    if key in seen:
                        g[p, q, r, s] = seen[key]
                        continue
                    lhs, rhs = {cs[0], cs[1]}, {cs[2], cs[3]}
                    if len(set(cs)) == 1:                       # one-centre
                        v, tag = one_centre_1s(), "one-centre"
                    elif len(lhs) == 1 and len(rhs) == 1:       # (AA|BB)
                        ZA_, ZB_ = Z, Z
                        v = float(sp.re(sp.N(aabb_closed_form(
                            ZA_, ORB, ORB, ZB_, ORB, ORB,
                            sp.nsimplify(RV)), 30)))
                        tag = "(AA|BB) 1c"
                    elif len(lhs) == 1 or len(rhs) == 1:        # hybrid
                        v = float(sp.re(sp.N(hybrid_closed_form(
                            Z, ORB, ORB, ORB, Z, ORB, sp.nsimplify(RV)), 30)))
                        tag = "hybrid  2"
                    else:                                       # exchange
                        v = exchange_value(Z, ORB, ORB, Z, ORB, ORB, RV,
                                           tau_max=8, exact_xi=True)
                        tag = "exchange 3b+3e"
                    seen[key] = v
                    g[p, q, r, s] = v
                    if verbose:
                        print(f"    ({cs[0]}{cs[1]}|{cs[2]}{cs[3]})  {v: .12f}"
                              f"   [{tag}]")
    return g


def gaussian_reference() -> tuple:
    """The same basis through the Gaussian-fit pipeline: (S, h, g, fit quality)."""
    shapes = {}
    arr, dco, q = GE.fit_sto_shape(0, 1, n_gauss=10)
    shapes["1s"] = (arr, dco)
    pa, pb = np.array([0., 0., 0.]), np.array([0., 0., RV])
    orbs = [GE.sto_shape_basis(pa, "1s", float(Z), shapes, (0, 0, 0)),
            GE.sto_shape_basis(pb, "1s", float(Z), shapes, (0, 0, 0))]
    nuc = [(pa, float(Z)), (pb, float(Z))]
    return GE.integral_set_md(orbs, nuc) + (q,)


def solve(S: np.ndarray, h: np.ndarray, g: np.ndarray) -> float:
    """Loewdin-orthogonalized two-electron FCI ground state + V_NN (Ha)."""
    X = GE.lowdin_orbitals(S)
    ht, gt = GE.transform_integrals(X, h, g)
    return GE.fci_ground(ht, gt, 2) + float(Z) ** 2 / RV
