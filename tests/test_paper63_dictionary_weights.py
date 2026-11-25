"""Paper 63 prop:rung, fibre clause: the weight of an s-type two-center density is an odd polynomial in 1/Delta.

Claim (prop:rung proof). Feynman-parametrizing the two Yukawa transforms of a 1s density on lines of exponents a, b
gives, at coincident centers and fixed Feynman parameter u, the weight 2*pi / (M * Delta), with
M^2 = (1-u) a^2 + u b^2, c = u(1-u)/M^2 and Delta = sqrt(c L^2 + 1), L the momentum transfer. An s-type orbital
s^j e^{-zeta s} is (-d/dzeta)^(j+1) of the Yukawa (Lemma orbital), so an s-type density's weight is a- and
b-derivatives of the 1s weight. Each derivative either hits a prefactor or brings d/dc, and
d/dc (L^2k Delta^-(2m+1)) = -(m + 1/2) L^(2k+2) Delta^-(2m+3) keeps deg P <= m: the weight is a sum of
P(L^2) Delta^-(2m+1) with deg P <= m, i.e. an ODD polynomial in t = 1/Delta with no negative powers.

ONE definition of the 1s weight, `W_SYM` below, feeds every check, so the structure test cannot drift from the
formula the Fourier comparison pins.

Guards, each naming the wrong answer it rejects:
(1) the u-integral of W_SYM equals the direct Fourier transform of e^{-(a+b)s}/s^2, 4 pi arctan(L/sigma)/L.
    Rejects c = u(1-u) without the 1/M^2, a missing 1/M, a Delta^-3 seed, and the 2 pi off by 2.
(2) a- and b-derivatives of W_SYM, total order 1..4, are odd polynomials in t (no even, no negative power).
    Rejects a Delta^-2 seed (even powers appear).
(3) an independent end-to-end case: the density g_a * (s e^{-b s}) = e^{-sigma s}, whose transform is
    8 pi sigma/(L^2+sigma^2)^2, equals (d/db)^2 of the u-integral of W_SYM, at three momenta. Rejects a first instead
    of a second b-derivative, and any wrong W_SYM that (1) rejects.
"""
from __future__ import annotations

import mpmath as mp
import pytest
import sympy as sp

mp.mp.dps = 30

A, B, U, L2 = sp.symbols("a b u L2", positive=True)
M2 = (1 - U) * A ** 2 + U * B ** 2
C = U * (1 - U) / M2
DELTA = sp.sqrt(C * L2 + 1)
W_SYM = 2 * sp.pi * M2 ** sp.Rational(-1, 2) * DELTA ** -1  # the 1s density weight at the fibre, fixed u

_W_NUM = sp.lambdify((A, B, U, L2), W_SYM, modules="mpmath")


def _weight_feynman(a, b, q):
    """int_0^1 du W_SYM(a, b, u; L = q)."""
    return mp.quad(lambda u: _W_NUM(a, b, u, q ** 2), [0, 1])


def _weight_direct(a, b, q):
    """3-D Fourier transform of e^{-(a+b)s}/s^2."""
    sigma = a + b
    return 4 * mp.pi * mp.atan(q / sigma) / q


@pytest.mark.parametrize("a,b,q", [(1.0, 1.0, 0.7), (1.0, 2.5, 1.3), (0.6, 1.9, 4.0)])
def test_feynman_form_of_the_1s_density_weight(a: float, b: float, q: float) -> None:
    lhs = _weight_feynman(mp.mpf(a), mp.mpf(b), mp.mpf(q))
    rhs = _weight_direct(mp.mpf(a), mp.mpf(b), mp.mpf(q))
    assert abs(lhs / rhs - 1) < mp.mpf("1e-20")


def _derivative_is_odd_polynomial_in_t(alpha: int, beta: int, weight: sp.Expr = W_SYM) -> bool:
    """d_a^alpha d_b^beta [weight] written in t = 1/Delta: odd powers >= 1 only?"""
    t = sp.symbols("t", positive=True)
    expr = sp.diff(weight, A, alpha, B, beta)
    # exact rational sample point (the structure is pointwise in a, b, u), then L2 = (t^-2 - 1)/c, so Delta = 1/t
    point = {A: sp.Rational(3, 4), B: sp.Rational(7, 5), U: sp.Rational(2, 7)}
    c0 = C.subs(point)
    expr_t = sp.expand(expr.subs(point).subs(L2, (t ** -2 - 1) / c0))
    for term in sp.Add.make_args(expr_t):
        if term.has(L2):
            return False
        pt = term.as_powers_dict().get(t, 0)
        if not (pt.is_integer and pt >= 1 and pt % 2 == 1):
            return False
    return True


@pytest.mark.parametrize("alpha,beta", [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (2, 1), (3, 1), (2, 2)])
def test_s_type_weights_are_odd_polynomials_in_inverse_delta(alpha: int, beta: int) -> None:
    assert _derivative_is_odd_polynomial_in_t(alpha, beta)


def test_even_seed_power_is_rejected() -> None:
    """The structure test discriminates: a Delta^-2 seed produces even powers of t."""
    assert not _derivative_is_odd_polynomial_in_t(1, 1, weight=2 * sp.pi * M2 ** sp.Rational(-1, 2) * DELTA ** -2)


@pytest.mark.parametrize("q", [0.4, 1.7, 5.0])
def test_two_s_type_density_end_to_end(q: float) -> None:
    """g_a * (s e^{-b s}) = e^{-(a+b)s}; s e^{-bs} = (-d/db)^2 (e^{-bs}/s)."""
    a, b = mp.mpf("0.8"), mp.mpf("1.6")
    q = mp.mpf(q)
    feyn = mp.diff(lambda bb: _weight_feynman(a, bb, q), b, 2)
    sigma = a + b
    direct = 8 * mp.pi * sigma / (q ** 2 + sigma ** 2) ** 2
    assert abs(feyn / direct - 1) < mp.mpf("1e-12")


# ---------------------------------------------------------------------------------------------------------------
# lem:orbital for every l: Y_lm(r - A) s^j e^{-zeta s} = Y_lm(-nabla_A) (-d_zeta)^(j+1) (zeta^-1 d_zeta)^l g_zeta.
# By Hobson's theorem Y_lm(-nabla_A) F(s) = Y_lm(r - A) (s^-1 d_s)^l F(s), so the identity is
# (s^-1 d_s)^l [(-d_zeta)^(j+1) (zeta^-1 d_zeta)^l g] = s^j e^{-zeta s}, which this guard checks exactly.
# Rejects (zeta^-1 d_zeta)^(l-1) in place of ^l, and (-d_zeta)^j in place of ^(j+1).
# ---------------------------------------------------------------------------------------------------------------
def _orbital_radial_identity_holds(ell: int, j: int, zeta_power: int = 0, extra: int = 1) -> bool:
    s, z = sp.symbols("s zeta", positive=True)
    g = sp.exp(-z * s) / s
    f = g
    for _ in range(ell + zeta_power):
        f = sp.diff(f, z) / z
    f = (-1) ** (j + extra) * sp.diff(f, z, j + extra)
    for _ in range(ell):
        f = sp.diff(f, s) / s
    return sp.expand(sp.powsimp(sp.expand((f - s ** j * sp.exp(-z * s)) * sp.exp(z * s)))) == 0


@pytest.mark.parametrize("ell", [1, 2, 3, 4])
@pytest.mark.parametrize("j", [0, 1, 2, 3])
def test_orbital_identity_every_l(ell: int, j: int) -> None:
    assert _orbital_radial_identity_holds(ell, j)


def test_orbital_identity_rejects_wrong_powers() -> None:
    assert not _orbital_radial_identity_holds(2, 1, zeta_power=-1)
    assert not _orbital_radial_identity_holds(2, 1, extra=0)


# ---------------------------------------------------------------------------------------------------------------
# lem:orbital in full 3-D (added after the L3 review, 2026-11-25): the radial check above assumes Hobson's step,
# that a degree-l solid harmonic pairs with exactly l factors of s^-1 d_s. Here Y(-nabla_A) is applied literally as
# derivatives in the centre coordinates and compared with Y(r - A) s^j e^{-zeta s} at an exact rational point.
# Rejects a shifted Hobson power ((zeta^-1 d_zeta)^(l+1) paired with (s^-1 d_s)^(l+1)), which the radial test accepts.
# ---------------------------------------------------------------------------------------------------------------
def _orbital_identity_3d(poly, ell: int, j: int, zeta_power: int = 0) -> bool:
    x, y, z, ax, ay, az = sp.symbols("x y z A_x A_y A_z", real=True)
    zeta, s = sp.symbols("zeta s", positive=True)
    f = sp.exp(-zeta * s) / s
    for _ in range(ell + zeta_power):
        f = sp.diff(f, zeta) / zeta
    f = (-1) ** (j + 1) * sp.diff(f, zeta, j + 1)
    dist = sp.sqrt((x - ax) ** 2 + (y - ay) ** 2 + (z - az) ** 2)
    F = f.subs(s, dist)
    lhs = 0
    for (i, k, m), coeff in sp.Poly(poly(x, y, z), x, y, z).terms():
        t = F
        if i:
            t = sp.diff(t, ax, i)
        if k:
            t = sp.diff(t, ay, k)
        if m:
            t = sp.diff(t, az, m)
        lhs += coeff * (-1) ** (i + k + m) * t
    rhs = poly(x - ax, y - ay, z - az) * dist ** j * sp.exp(-zeta * dist)
    pt = {x: sp.Rational(3, 7), y: sp.Rational(-2, 5), z: sp.Rational(5, 3),
          ax: sp.Rational(1, 4), ay: sp.Rational(2, 9), az: sp.Rational(-1, 2), zeta: sp.Rational(6, 5)}
    return abs(sp.N((lhs - rhs).subs(pt), 40)) < sp.Float("1e-30")


_HARMONICS = [
    (lambda x, y, z: 2 * z ** 2 - x ** 2 - y ** 2, 2),
    (lambda x, y, z: x * y, 2),
    (lambda x, y, z: x * y * z, 3),
    (lambda x, y, z: 2 * z ** 3 - 3 * z * (x ** 2 + y ** 2), 3),
]


@pytest.mark.parametrize("idx", [0, 1, 2, 3])
@pytest.mark.parametrize("j", [0, 1, 2, 3])
def test_orbital_identity_full_3d(idx: int, j: int) -> None:
    poly, ell = _HARMONICS[idx]
    assert _orbital_identity_3d(poly, ell, j)


def test_orbital_identity_3d_rejects_shifted_hobson_power() -> None:
    poly, ell = _HARMONICS[0]
    assert not _orbital_identity_3d(poly, ell, 0, zeta_power=1)
