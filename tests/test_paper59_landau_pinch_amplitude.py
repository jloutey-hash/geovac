"""Guard for Paper 59's "Unequal bond lengths" subsection (sec. water passage): the size of the bond-angle
singularity of (XY|XZ) over Slater 1s functions at unequal bond lengths is the Landau collinear-pinch average Phi,
not the endpoint value.  Record: docs/predictions/2026-10-28_water_landau_gaussian_fresh.md, Part L (gate L GO);
derivation in docs/predictions/2026-10-28_water_landau_unequal.md (WL, STOP on a control; its derivation and its
extraction rule are the ones scored in the fresh record).  Written 2026-11-22 as a separate step after /qa paper_59
FULL #5 found the claim with no backing test (CLAUDE.md sec. 9).

Claim, as the paper states it: at x* = (D1^2 + D2^2)/(2 D1 D2) the leading bond-angle term is
Phi (2 D1 D2)^(7/2) (x* - x)^(7/2), with
    Phi = (pi^2/630) 24 zH^2 NH^2 NX^2 int int_{s,u>=0, s+u<=1} s u exp(-zX (R1(s) + R2(u))) ds du,
    R1(s)^2 = (1-s) D1^2 + s D2^2,  R2(u)^2 = (1-u) D2^2 + u D1^2,  N = sqrt(z^3/pi);
"the leading size matches Phi to 3.2e-5 in four cases registered before computing ... the endpoint value is off by
6.5 to 25%".

What is recomputed here (nothing imported from debug/, no debug/data read):
  * Phi by mpmath 2-D quadrature on the unit square (u = (1-s) v, Jacobian 1-s), not the record's nested simplex
    quadrature; the naive (endpoint s = u = 0) value zH^5 zX^3 exp(-zX (D1 + D2))/630.  Both checked against the
    record's printed table to its printed digits, all four cases; Phi = naive exactly at D1 = D2.
  * The exact Legendre coefficients of (x* - x)^a by the Rodrigues form (l-fold integration by parts: a positive,
    non-oscillating integrand), not the record's direct quadrature against P_l; one entry is cross-checked
    against the direct quadrature.
  * F_l by the channel formula of tests/test_paper59_water_bond_angle.py at grid level 3, evaluated only at the
    thirteen l the extraction uses (same _G and _tanh_sinh, same grids; the per-l sum is independent of the other l,
    and the subset routine is checked equal to F_coeffs to round-off at level 0).
  * The record's extraction, unchanged: linear least squares of F_l onto the coefficients of (x* - x)^(7/2 + j),
    j = 0..nb-1, l = 16, 18, ..., 40, rows divided by the j = 0 coefficient; A = the j = 0 coefficient over
    Phi (2 D1 D2)^(7/2); scored at nb = 5.

Measured here (level 3, nb = 5): A - 1 = +2.59e-5 (P), -3.15e-5 (Q), -2.17e-5 (R), +2.42e-5 (S); the record's
A5 values 1.0000259, 0.9999685, 0.9999783, 1.0000242 are reproduced to its seven printed decimals.  Tolerance
|A - 1| < 5e-5: the paper's 3.2e-5 with a margin of 1.5, and a factor 1300 below the smallest naive error (6.5%).
The record's registered bound was 1e-3; this guard is tighter because the F_l are deterministic (same grid, same
code), so the measured value, not the noise budget, is what is pinned.  Naive rejected: |A Phi/naive - 1| > 5% in
every case (measured 6.5% to 25.2%).

Scope: 1s Slater functions, oxygen exponents 3 and 4, the four registered geometries; the subleading powers are
fitted nuisances, not derived.  The fast tier runs case Q plus the cheap checks; all four cases are under
@pytest.mark.slow.  Q, not P, is the fast amplitude case because P has zH = 1, where a wrong power of zH in Phi
or in the naive value is invisible (separate guard review, 2026-11-22: such plants survived case P).

Fire-test log: the comment block at the end of this file.
"""
from __future__ import annotations

from typing import Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss
from scipy.special import spherical_jn

from test_paper59_water_bond_angle import F_coeffs, _G, _tanh_sinh

# record Part L, table "Fresh cases": zX, zH, D1, D2
CASES: Dict[str, Tuple[str, str, str, str]] = {
    'P': ('4', '1.0', '1.6', '2.2'),
    'Q': ('3', '1.5', '2.0', '1.5'),
    'R': ('3', '1.24', '1.5', '2.1'),
    'S': ('4', '1.5', '2.1', '1.6'),
}
# typed from the record's table (Phi, naive, x*), not read from any debug/ file
PHI_REC: Dict[str, str] = {'P': '3.18633105060983e-8', 'Q': '9.54576814901055e-6',
                           'R': '2.81467987214106e-6', 'S': '3.365406376737e-7'}
NAIVE_REC: Dict[str, str] = {'P': '2.5442706004598e-8', 'Q': '8.96163909641325e-6',
                             'R': '2.56301551974454e-6', 'S': '2.88228809305434e-7'}
XSTAR_REC: Dict[str, str] = {'P': '1.0511364', 'Q': '1.0416667', 'R': '1.0571429', 'S': '1.0372024'}
# record disposition, "A, nb = 5" row (seven decimals printed)
A5_REC: Dict[str, float] = {'P': 1.0000259, 'Q': 0.9999685, 'R': 0.9999783, 'S': 1.0000242}

BRANCH = mp.mpf(7) / 2          # leading exponent of the bond-angle term
LS: List[int] = list(range(16, 41, 2))
NB = 5
LEVEL = 3
TOL_A = 5e-5                    # paper: 3.2e-5 worst case
NAIVE_MIN_ERR = 0.05            # record: 6.5% to 25%

mp.mp.dps = 30


@pytest.fixture(autouse=True)
def _dps30():
    """Every test runs at dps 30: another module on the same worker may have lowered the global precision."""
    with mp.workdps(30):
        yield


def _sig_digits(s: str) -> int:
    mant = s.lower().split('e')[0].replace('.', '').replace('-', '').lstrip('0')
    return len(mant)


def phi(zX: str, zH: str, D1: str, D2: str) -> mp.mpf:
    """Landau pinch average: the cusp functions averaged along the H-H segment (2-D quadrature, unit square)."""
    zX_, zH_, D1_, D2_ = (mp.mpf(v) for v in (zX, zH, D1, D2))
    norm2 = (zH_ ** 3 / mp.pi) * (zX_ ** 3 / mp.pi)

    def R1(s: mp.mpf) -> mp.mpf:
        return mp.sqrt((1 - s) * D1_ ** 2 + s * D2_ ** 2)

    def R2(u: mp.mpf) -> mp.mpf:
        return mp.sqrt((1 - u) * D2_ ** 2 + u * D1_ ** 2)

    def f(s: mp.mpf, v: mp.mpf) -> mp.mpf:
        u = (1 - s) * v
        return s * u * mp.exp(-zX_ * (R1(s) + R2(u))) * (1 - s)

    integral = mp.quad(f, [0, 1], [0, 1])
    return mp.pi ** 2 / 630 * 24 * zH_ ** 2 * norm2 * integral


def naive(zX: str, zH: str, D1: str, D2: str) -> mp.mpf:
    """Endpoint value s = u = 0 (WA5's C carried over unchanged)."""
    zX_, zH_, D1_, D2_ = (mp.mpf(v) for v in (zX, zH, D1, D2))
    return zH_ ** 5 * zX_ ** 3 * mp.exp(-zX_ * (D1_ + D2_)) / 630


def xstar(D1: str, D2: str) -> mp.mpf:
    D1_, D2_ = mp.mpf(D1), mp.mpf(D2)
    return (D1_ ** 2 + D2_ ** 2) / (2 * D1_ * D2_)


def leg_power(xs: mp.mpf, a: mp.mpf, l: int) -> mp.mpf:
    """Legendre coefficient of (x* - x)^a by Rodrigues (l integrations by parts):
    c_l = (2l+1)/2 / (2^l l!) * Gamma(a+1)/Gamma(a+1-l) * int (1-x^2)^l (x*-x)^(a-l) dx  (the (-1)^l of
    d^l/dx^l (x*-x)^a cancels the (-1)^l of the integration by parts)."""
    pref = (2 * l + 1) / mp.mpf(2) / (mp.mpf(2) ** l * mp.factorial(l)) * mp.gamma(a + 1) / mp.gamma(a + 1 - l)
    integral = mp.quad(lambda x: (1 - x * x) ** l * (xs - x) ** (a - l), mp.linspace(-1, 1, 9))
    return pref * integral


def leg_direct(xs: mp.mpf, a: mp.mpf, l: int) -> mp.mpf:
    """Direct projection, for the cross-check of leg_power only."""
    return (2 * l + 1) / mp.mpf(2) * mp.quad(lambda x: (xs - x) ** a * mp.legendre(l, x),
                                              mp.linspace(-1, 1, 2 * l // 3 + 3))


def F_at(D1: float, D2: float, zX: float, zH: float, ls: Sequence[int], level: int) -> Dict[int, float]:
    """F_coeffs' channel sum at the listed l only (identical grids and kernel)."""
    t, wt = _tanh_sinh(60 * 2 ** level, 0.07 / 2 ** level)
    u, wu = leggauss(400 * 2 ** level)
    u, wu = 0.5 * (u + 1), 0.5 * wu
    k = 3.0 * u / (1 - u)
    wk = wu * 3.0 / (1 - u) ** 2
    G1 = _G(k[:, None], t[None, :], D1, zX, zH)
    G2 = _G(k[:, None], t[None, :], D2, zX, zH)
    out: Dict[int, float] = {}
    for l in ls:
        A1 = (spherical_jn(l, np.outer(k, t) * D1) * G1) @ wt
        A2 = (spherical_jn(l, np.outer(k, t) * D2) * G2) @ wt
        out[l] = float(2 * (2 * l + 1) / np.pi * np.sum(wk * A1 * A2))
    return out


def extract(F: Dict[int, float], xs: mp.mpf, nb: int) -> mp.mpf:
    """Record's rule: least squares onto (x*-x)^(7/2+j), j < nb, rows divided by the j = 0 coefficient."""
    B = {l: [leg_power(xs, BRANCH + j, l) for j in range(nb)] for l in LS}
    M = mp.matrix([[B[l][j] / B[l][0] for j in range(nb)] for l in LS])
    y = mp.matrix([mp.mpf(F[l]) / B[l][0] for l in LS])
    return mp.lu_solve(M.T * M, M.T * y)[0]


def amplitude(name: str, nb: int = NB, level: int = LEVEL) -> Tuple[float, float]:
    """(A, A_naive) for a registered case."""
    zX, zH, D1, D2 = CASES[name]
    F = F_at(float(D1), float(D2), float(zX), float(zH), LS, level)
    c0 = extract(F, xstar(D1, D2), nb)
    scale = (2 * mp.mpf(D1) * mp.mpf(D2)) ** BRANCH
    P, N = phi(*CASES[name]), naive(*CASES[name])
    A = c0 / (P * scale)
    return float(A), float(A * P / N)


# ---------------------------------------------------------------- fast tier

@pytest.mark.parametrize('name', sorted(CASES))
def test_phi_and_naive_match_the_record_table(name: str) -> None:
    zX, zH, D1, D2 = CASES[name]
    P, N = phi(zX, zH, D1, D2), naive(zX, zH, D1, D2)
    for got, rec in ((P, PHI_REC[name]), (N, NAIVE_REC[name])):
        tol = mp.mpf(10) ** (1 - _sig_digits(rec))          # one unit in the last printed digit
        assert abs(got / mp.mpf(rec) - 1) < tol, (name, mp.nstr(got, 16), rec)
    assert abs(xstar(D1, D2) - mp.mpf(XSTAR_REC[name])) < 5e-8
    assert abs(P / N - 1) > NAIVE_MIN_ERR                   # the two sizes are far apart in every case


def test_phi_equals_endpoint_value_at_equal_lengths() -> None:
    """At D1 = D2 the segment collapses onto the cone at fixed radius: Phi = C (WA6) exactly."""
    for args in (('1', '1', '1.809', '1.809'), ('4', '1.5', '2.1', '2.1')):
        assert abs(phi(*args) / naive(*args) - 1) < mp.mpf('1e-25'), args


def test_rodrigues_legendre_coefficients_match_direct_projection() -> None:
    """The direct projection cancels ~16 digits at l = 40 (coefficient ~1e-15 of a function ~10), so the bound is
    1e-14 (measured 4e-18 at dps 30); the extraction needs ~1e-10."""
    with mp.workdps(30):  # the module sets dps 30 at import; another module on the same worker may lower it
        xs = xstar('1.6', '2.2')
        for a, l in ((BRANCH, 16), (BRANCH + 2, 40)):
            assert abs(leg_power(xs, a, l) / leg_direct(xs, a, l) - 1) < mp.mpf('1e-14'), (a, l)


def test_subset_channel_sum_equals_F_coeffs() -> None:
    ref = F_coeffs(1.6, 2.2, 4.0, 1.0, 40, level=0)
    sub = F_at(1.6, 2.2, 4.0, 1.0, LS, level=0)
    for l in LS:
        assert abs(sub[l] / ref[l] - 1) < 1e-12, l


def test_pinch_amplitude_case_Q() -> None:
    A, A_naive = amplitude('Q')                              # zH = 1.5: sees the zH dependence of Phi and naive
    assert abs(A - 1) < TOL_A, A
    assert abs(A - A5_REC['Q']) < 1e-6, A                   # record's seven printed decimals
    assert abs(A_naive - 1) > NAIVE_MIN_ERR, A_naive


# ---------------------------------------------------------------- slow tier

@pytest.mark.slow
@pytest.mark.parametrize('name', sorted(CASES))
def test_pinch_amplitude_all_registered_cases(name: str) -> None:
    A, A_naive = amplitude(name)
    assert abs(A - 1) < TOL_A, (name, A)
    assert abs(A - A5_REC[name]) < 1e-6, (name, A)
    assert abs(A_naive - 1) > NAIVE_MIN_ERR, (name, A_naive)


# Fire-test log (2026-11-22, separate step after the file was written; python debug/qa/fire_test.py <this file>
# --plant "OLD=>NEW" -k <selector>; every plant restored, all ten FIRED):
#   1a  A divided by the naive endpoint value instead of Phi        (-k case_P)        FIRED
#   1b  Phi's integrand at the endpoint, exp(-zX (D1 + D2))         (-k record_table)  FIRED
#   2   branch exponent 7/2 -> 9/2                                  (-k case_P)        FIRED
#   3a  pinch weight 24 -> 12                                       (-k record_table)  FIRED
#   3a' pinch weight 24 -> 12                                       (-k case_P)        FIRED
#   3b  pi^2/630 -> pi/630                                          (-k "record_table or case_P")  FIRED
#   4   TOL_A 5e-5 -> 0.3 together with the naive value in A        (-k case_P)        FIRED (record A5 pin)
#   5   channel-sum prefactor (2l+1) -> (2l+3) in F_at              (-k subset)        FIRED
#   6   Rodrigues prefactor Gamma(a+1-l) -> Gamma(a+2-l)            (-k rodrigues)     FIRED
#   7   R2 perturbed by u(1-u) (segment no longer on the cone)      (-k equal_lengths) FIRED
# (Plants above that name -k case_P were run when the fast amplitude case was P; it is now Q, see below.)
# Separate guard review (2026-11-22): twelve further plants; ten FIRED.  The two that SURVIVED case P were a wrong
# power of zH in the naive value (zH^5 -> zH^4) and in Phi (zH^2 -> zH^1), invisible at zH = 1; the fast case was
# moved to Q (zH = 1.5) and both were re-fired against the fast tier (PM, 2026-11-22):
#   Phi zH^2 -> zH^1                                                 (-k case_Q)        FIRED
#   naive zH^5 -> zH^4                                               (-k case_Q)        survived (the naive value
#       feeds only the >5% rejection, which a 1.5x error still passes)
#   naive zH^5 -> zH^4                                               (-k "equal_lengths or record_table")  FIRED
#       (the equal-length check compares the naive formula to an independent Phi quadrature at zH = 1.5)
