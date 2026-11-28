"""Paper 40: a tapered central amplitude on SU(3) has moment O(1/Lambda), the Fejer one does not.

Backs the [MEASURED] sentence in Paper 40 (Theorem thm:main_intro discussion,
"tapered amplitude ... for general G"): for G = SU(3) the moment
gamma(a) = int_G d(e, g) |sum_pi a_pi chi_pi(g)|^2 dg / sum_pi a_pi^2
of the Cesaro-tapered amplitude a_pi = sqrt(dim pi) (1 - sqrt(Cas pi)/Lambda)_+
satisfies Lambda * gamma bounded (doubling differences halve), while the Fejer
amplitude a_pi = sqrt(dim pi) of Definition def:central_fejer_general has
Lambda * gamma growing like a constant times log Lambda (doubling differences
plateau near 1.10).  Cutoffs Lambda = 4, 8, 16, 32, 64 (default-collected:
Lambda <= 32).

Conventions (stated, not hidden): Cas(p, q) = (p^2 + q^2 + pq + 3p + 3q)/3,
window Cas <= Lambda^2; d = geodesic distance of <X, Y> = -2 tr(XY), i.e.
sqrt(2 sum x_i^2) over the minimal traceless lift x of the eigen-angles.  This is
Paper 40's dual-Coxeter normalisation (Cas(ad) = h^vee = 3; on SU(2) it is the
rotation angle).  Rescaling changes the constants, not the O(1/Lambda) vs
log-Lambda distinction this test pins.

Route: Weyl integration int_G f dg = (1/6) <f |A_rho|^2>_T, so
|sum a chi|^2 |A_rho|^2 = |sum a A_{lambda+rho}|^2, a trigonometric polynomial
evaluated exactly on the torus grid by a 2-D FFT.  Anchors: unit mass
(Parseval) and the SU(2) reduction of the same routine against Paper 38's
closed-form sum rule (tests/test_p38_tapered_amplitude.py, Cesaro 6.35 at n = 25).

Rejected wrong answers:
  * "a taper does not change the rate on SU(3)" -- then the Cesaro doubling
    differences would plateau like the Fejer ones (fire-tested by replacing the
    taper with 0.75 taper + 0.25 Fejer amplitude);
  * "the taper is no better than Fejer" -- then gamma(taper) >= gamma(Fejer);
  * "the Fejer moment is also O(1/Lambda) on SU(3)" -- then its doubling
    differences would shrink instead of staying near 1.10.
"""
from __future__ import annotations

import math
from typing import Dict, Tuple

import numpy as np
import pytest

_PERMS = [((0, 1, 2), 1), ((1, 0, 2), -1), ((0, 2, 1), -1),
          ((2, 1, 0), -1), ((1, 2, 0), 1), ((2, 0, 1), 1)]

TAPER_MIX = 1.0  # weight of the taper in the "tapered" amplitude (1.0 = pure taper)


def _dist_grid(n: int) -> np.ndarray:
    t = 2 * np.pi * np.arange(n) / n
    t = np.where(t > np.pi, t - 2 * np.pi, t)
    t1, t2 = np.meshgrid(t, t, indexing="ij")
    t3 = -t1 - t2
    best = np.full(t1.shape, np.inf)
    for k1 in range(-2, 3):
        for k2 in range(-2, 3):
            k3 = -k1 - k2
            x1 = t1 + 2 * np.pi * k1
            x2 = t2 + 2 * np.pi * k2
            x3 = t3 + 2 * np.pi * k3
            best = np.minimum(best, x1 * x1 + x2 * x2 + x3 * x3)
    return np.sqrt(2 * best)  # metric <X, Y> = -2 tr(XY): Cas(ad) = h^vee = 3


def _cas(p: int, q: int) -> float:
    return (p * p + q * q + p * q + 3 * p + 3 * q) / 3.0


def _dim(p: int, q: int) -> float:
    return (p + 1) * (q + 1) * (p + q + 2) / 2.0


def _amps(lam: int, taper: bool) -> Dict[Tuple[int, int], float]:
    out = {}
    for p in range(0, 4 * lam):
        for q in range(0, 4 * lam):
            c = _cas(p, q)
            if c <= lam * lam:
                fej = math.sqrt(_dim(p, q))
                if taper:
                    tap = fej * max(0.0, 1 - math.sqrt(c) / lam)
                    out[(p, q)] = TAPER_MIX * tap + (1 - TAPER_MIX) * fej
                else:
                    out[(p, q)] = fej
    return out


def _gamma_su3(amps: Dict[Tuple[int, int], float], n: int, d: np.ndarray) -> Tuple[float, float]:
    """(moment, mass) of |sum a chi|^2 / sum a^2 on SU(3)."""
    coef = np.zeros((n, n), dtype=complex)
    z = 0.0
    for (p, q), a in amps.items():
        mu = (p + q + 2, q + 1, 0)  # lambda + rho in the e_i basis
        for perm, s in _PERMS:
            m = [mu[perm[i]] for i in range(3)]
            coef[(m[0] - m[2]) % n, (m[1] - m[2]) % n] += s * a
        z += a * a
    w = np.abs(np.fft.ifft2(coef) * n * n) ** 2
    return float((d * w).mean() / 6 / z), float(w.mean() / 6 / z)


_GRID = {}


def _t(lam: int, taper: bool) -> float:
    """Lambda * gamma at cutoff Lambda."""
    n = 512 if lam <= 16 else 1024
    if n not in _GRID:
        _GRID[n] = _dist_grid(n)
    g, mass = _gamma_su3(_amps(lam, taper), n, _GRID[n])
    assert mass == pytest.approx(1.0, abs=1e-9)  # Parseval: unit-mass kernel
    return lam * g


def _gamma_su2_same_route(nmax: int) -> float:
    """SU(2) reduction of the same Weyl-numerator route, Cesaro taper, dual-Coxeter
    distance (rotation angle 2|phi|), shell index n = 2j + 1 = 1..nmax."""
    n = 8192
    phi = 2 * np.pi * np.arange(n) / n
    phi = np.where(phi > np.pi, phi - 2 * np.pi, phi)
    k = np.arange(1, nmax + 1, dtype=float)
    a = np.sqrt(k) * np.clip(1 - (k - 1) / (nmax + 1), 0.0, None)
    num = (a[None, :] * (2j * np.sin(np.outer(phi, k)))).sum(axis=1)
    w = np.abs(num) ** 2
    return float((2 * np.abs(phi) * w).mean() / 2 / float((a ** 2).sum()))


def test_su2_reduction_matches_paper38_sum_rule() -> None:
    assert 25 * _gamma_su2_same_route(25) == pytest.approx(6.35, abs=0.01)


def test_taper_beats_fejer_su3() -> None:
    for lam in (4, 8, 16):
        assert _t(lam, True) < _t(lam, False)


def test_su3_taper_doubling_differences_halve() -> None:
    t = {lam: _t(lam, True) for lam in (4, 8, 16, 32)}
    d = [t[2 * lam] - t[lam] for lam in (4, 8, 16)]
    for d0, d1 in zip(d, d[1:]):
        assert 0 < d1 < 0.6 * d0, d
    assert d[-1] < 0.08
    # printed values (Paper 40): 6.27, 6.53, 6.66, 6.73 at Lambda = 4, 8, 16, 32
    for lam, v in ((4, 6.2735), (8, 6.5304), (16, 6.6632), (32, 6.7326)):
        assert t[lam] == pytest.approx(v, abs=0.002)


def test_su3_fejer_doubling_differences_plateau() -> None:
    t = {lam: _t(lam, False) for lam in (8, 16, 32)}
    d = [t[16] - t[8], t[32] - t[16]]
    for x in d:
        assert 0.95 < x < 1.25, d


@pytest.mark.slow
def test_su3_taper_lambda_64() -> None:
    assert _t(64, True) - _t(32, True) < 0.045
    assert _t(64, True) == pytest.approx(6.7684, abs=0.002)
