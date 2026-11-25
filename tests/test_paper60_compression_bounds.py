"""Paper 60, sec:molecular -- the every-n compression bounds ([SYMBOLIC], 2026-11-24, PI-approved upgrade).

In the sine basis on (0, pi) the Shibuya--Wulfman cross block C is the compression (finite section) of
multiplication by j0(kR cot(chi/2)); hence I - C and I + C are the compressions of f = 1 - j0 and of 1 + j0,
and the band preconditioner P = tri(1,2,1) is the compression of g = 2 + 2 cos(chi) (its Hankel part vanishes).
All three live on the same n-dimensional subspace, so for any vector u of that subspace
    u.(I-C)u / u.Pu = int f|u|^2 / int g|u|^2  in  [inf r, sup r],   r = f / g,
which gives, at EVERY n (not only in the limit):
  (B1) every eigenvalue of the pencil (I - C, P) lies in [inf r, sup r], so cond(G) <= sup r / inf r,
       G = P^-1/2 (I - C) P^-1/2;
  (B2) inf r * lmin(P) <= 1 - sigma_max <= sup r * lmin(P), lmin(P) = 4 sin^2(pi / (2(n+1))):
       the conditioning exponent is 2 at every n (a two-sided bound); only the constant is a reading;
  (B3) cond(I + C) <= (1 + max j0) / (1 + min j0) = 2 / (1 + min j0) = 2.555041...

WRONG ANSWERS THIS FILE EXCLUDES
  (a) "the bound constant is r at chi = pi, i.e. inf r = (kR)^2 / 24": false away from small kR; at kR = 4
      the pencil's smallest eigenvalue sits far below (kR)^2/24, so that bound would be violated.
  (b) "the bounds are vacuous": cond(G) at n = 80 must come within 1% of sup r / inf r at kR = 2, and
      1 - sigma_max must sit inside a bracket whose ends differ by a bounded factor.
  (c) "cond(I + C) reaches or exceeds the limit at finite n": it stays strictly below 2/(1 + min j0).

r is computed here on its own grid (2e6 points plus the analytic endpoint values (kR)^2/24 at chi -> pi and
1/4 at chi -> 0); nothing is read from the paper.
"""
import numpy as np
import pytest
from scipy.linalg import eigh

from geovac.sturmian_sigma_law import sw_cross_block

_NS = (10, 40, 80)
_TOL = 1e-6  # relative slack for the trapezoid quadrature inside sw_cross_block


def _one_minus_j0(s: np.ndarray) -> np.ndarray:
    """1 - sin(s)/s without the cancellation near s = 0 (series below 1e-2)."""
    out = np.empty_like(s)
    small = s < 1e-2
    t = s[small] ** 2
    out[small] = t / 6 - t ** 2 / 120 + t ** 3 / 5040 - t ** 4 / 362880
    out[~small] = 1.0 - np.sin(s[~small]) / s[~small]
    return out


def _r_range(kR: float) -> tuple:
    """inf and sup of r = (1 - j0(s)) (s^2 + kR^2) / (4 s^2), s = kR cot(chi/2) in (0, inf); the chi-grid form
    of r loses ~1e-3 relative accuracy near chi = pi to cancellation, so r is evaluated in s."""
    s = np.concatenate([np.logspace(-8, -2, 20001), np.linspace(1e-2, 400.0, 2_000_001)])
    r = _one_minus_j0(s) * (s ** 2 + kR ** 2) / (4.0 * s ** 2)
    lo = min(r.min(), kR ** 2 / 24.0, 0.25)
    hi = max(r.max(), kR ** 2 / 24.0, 0.25)
    return lo, hi


def _min_j0() -> float:
    x = np.linspace(1e-9, 60.0, 6_000_001)
    return float((np.sin(x) / x).min())


def _blocks(kR: float, n: int):
    C = sw_cross_block(kR, n)
    A = np.eye(n) - C
    P = 2.0 * np.eye(n) + np.eye(n, k=1) + np.eye(n, k=-1)
    return C, A, P


@pytest.mark.parametrize("kR", [0.5, 2.0, 4.0])
def test_pencil_inside_ratio_range_every_n(kR: float) -> None:
    """(B1): the pencil spectrum lies in [inf r, sup r] at every n tested; cond(G) <= sup r / inf r."""
    lo, hi = _r_range(kR)
    for n in _NS:
        _, A, P = _blocks(kR, n)
        lam = eigh(A, P, eigvals_only=True)
        assert lam.min() >= lo * (1 - _TOL), (kR, n, lam.min(), lo)
        assert lam.max() <= hi * (1 + _TOL), (kR, n, lam.max(), hi)
        assert lam.max() / lam.min() <= (hi / lo) * (1 + 2 * _TOL)


@pytest.mark.parametrize("kR", [0.5, 2.0, 4.0])
def test_one_minus_sigma_max_two_sided_n_squared(kR: float) -> None:
    """(B2): inf r * lmin(P) <= 1 - sigma_max <= sup r * lmin(P) at every n tested."""
    lo, hi = _r_range(kR)
    for n in _NS:
        C, _, _ = _blocks(kR, n)
        oms = 1.0 - np.linalg.svd(C, compute_uv=False).max()
        lminP = 4.0 * np.sin(np.pi / (2.0 * (n + 1))) ** 2
        assert lo * lminP * (1 - _TOL) <= oms <= hi * lminP * (1 + _TOL), (kR, n, oms, lo * lminP, hi * lminP)


@pytest.mark.parametrize("kR", [0.5, 2.0, 4.0])
def test_gerade_bounded_every_n(kR: float) -> None:
    """(B3) and wrong answer (c): cond(I + C) stays strictly below 2/(1 + min j0) at every n tested."""
    bound = 2.0 / (1.0 + _min_j0())
    assert abs(bound - 2.555040778552597) < 1e-6
    for n in _NS:
        C, _, _ = _blocks(kR, n)
        ev = np.linalg.eigvalsh(np.eye(n) + C)
        assert ev.max() / ev.min() < bound, (kR, n, ev.max() / ev.min(), bound)


def test_wrong_constant_r_at_pi_is_violated() -> None:
    """Wrong answer (a): taking inf r = (kR)^2/24 (the chi = pi value) fails at kR = 4."""
    kR, n = 4.0, 40
    _, A, P = _blocks(kR, n)
    lam = eigh(A, P, eigvals_only=True)
    assert lam.min() < 0.5 * kR ** 2 / 24.0, lam.min()
    lo, _ = _r_range(kR)
    assert lo < 0.5 * kR ** 2 / 24.0


def test_bounds_not_vacuous_at_kR2() -> None:
    """Wrong answer (b): at kR = 2 cond(G) at n = 80 is within 1% of the bound, and the B2 bracket is tight
    to a bounded factor (sup r / inf r)."""
    kR, n = 2.0, 80
    lo, hi = _r_range(kR)
    _, A, P = _blocks(kR, n)
    lam = eigh(A, P, eigvals_only=True)
    assert lam.max() / lam.min() > 0.995 * hi / lo
    # the paper prints the kR = 2 bound as 2.230 (= sup r / inf r = 2.229792, inf r = 1/6 attained at chi = pi)
    assert abs(hi / lo - 2.2298) < 5e-4, hi / lo
    assert abs(lo - 1.0 / 6.0) < 1e-9, lo


def test_cross_block_is_the_compression_integral() -> None:
    """Independent route: sw_cross_block's entries equal (2/pi) int_0^pi sin(a chi) sin(b chi) j0(kR cot(chi/2))
    evaluated by adaptive quadrature in s = kR cot(chi/2) (chi = 2 arccot(s/kR), dchi = -2 kR ds/(s^2+kR^2))."""
    from scipy.integrate import quad

    kR, n = 2.0, 6
    C = sw_cross_block(kR, n)

    def entry(a: int, b: int) -> float:
        def integrand(s: float) -> float:
            chi = 2.0 * np.arctan2(kR, s)
            j0 = np.sin(s) / s if s > 0 else 1.0
            return np.sin(a * chi) * np.sin(b * chi) * j0 * 2.0 * kR / (s * s + kR * kR)
        val, _ = quad(integrand, 0.0, np.inf, limit=4000, epsabs=1e-12, epsrel=1e-10)
        return (2.0 / np.pi) * val

    for a, b in ((1, 1), (1, 5), (3, 4), (6, 6)):
        assert abs(C[a - 1, b - 1] - entry(a, b)) < 1e-7, (a, b, C[a - 1, b - 1], entry(a, b))
