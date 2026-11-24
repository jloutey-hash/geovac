"""Guard for Paper 59 sec:reduction, the subordination identity (the sentence after eq:pf):

    M(D1, D2) = 1/(2 sqrt(pi)) * int_0^inf int_0^inf ds1 ds2 (s1 s2)^(-1/2)
                * exp(-D1^2/(4 s1) - s1 - D2^2/(4 s2) - s2) / sqrt(s1 c1 + s2 c2),

with M the two-mass Bessel moment of eq:besselmoment,
M = 2/(pi sqrt(c1 c2)) int_0^inf db K0(a1 sqrt(p1^2+b^2)) K0(a2 sqrt(p2^2+b^2)), a_i = 1/sqrt(c_i), p_i = D_i sqrt(c_i).
The paper writes the identity with "proportional to"; the constant 1/(2 sqrt(pi)) follows from the subordination
K0(z) = (1/2) int dt/t exp(-t - z^2/(4t)) and the Gaussian b-integral.

Independent routes: the left side is a one-dimensional Bessel integral, the right side a two-dimensional integral of
elementary functions; neither is computed from the other.

Wrong answers rejected (fire-tested): the constant 1/sqrt(pi) (off by 2); the scales attached to the wrong
Schwinger parameter, sqrt(s1 c2 + s2 c1) (c1 != c2 at every point); a single shared scale sqrt((s1 + s2) c1) (the
genus-zero diagonal). A swap of D1 and D2 alone is caught by points 2 and 3 only (point 1 has D1 = D2).
The u-window [-12, 5] is safe because every point has D_i >= 0.5; a D2 = 0 point (the N(D) slice) would need the
lower edge near -40 (reviewed 2026-11-23: off by 3e-3 there with the current window).
"""
import math

import numpy as np
import pytest
from scipy import integrate, special

POINTS = [(0.2, 0.1, 1.0, 1.0), (0.24, 0.05, 0.7, 1.5), (0.15, 0.22, 2.0, 0.5)]
CONST = 1.0 / (2.0 * math.sqrt(math.pi))


def bessel_moment(c1, c2, D1, D2):
    a1, a2 = 1 / math.sqrt(c1), 1 / math.sqrt(c2)
    p1, p2 = D1 * math.sqrt(c1), D2 * math.sqrt(c2)
    f = lambda b: special.k0(a1 * math.hypot(p1, b)) * special.k0(a2 * math.hypot(p2, b))
    val, _ = integrate.quad(f, 0, np.inf, epsabs=0, epsrel=1e-13, limit=400)
    return 2 / (math.pi * math.sqrt(c1 * c2)) * val


def scale(s1, s2, c1, c2):
    return math.sqrt(s1 * c1 + s2 * c2)


def subordination(c1, c2, D1, D2):
    # s = e^u removes the 1/sqrt(s) endpoint behaviour: ds s^(-1/2) = e^(u/2) du
    def g(u2, u1):
        s1, s2 = math.exp(u1), math.exp(u2)
        e = -D1 * D1 / (4 * s1) - s1 - D2 * D2 / (4 * s2) - s2
        return math.exp(0.5 * (u1 + u2) + e) / scale(s1, s2, c1, c2)
    val, _ = integrate.dblquad(g, -12, 5, -12, 5, epsabs=0, epsrel=1e-11)
    return CONST * val


@pytest.mark.parametrize("c1,c2,D1,D2", POINTS)
def test_subordination_identity_matches_bessel_moment(c1, c2, D1, D2):
    lhs = bessel_moment(c1, c2, D1, D2)
    rhs = subordination(c1, c2, D1, D2)
    assert abs(lhs - rhs) / abs(lhs) < 1e-8, (lhs, rhs)
