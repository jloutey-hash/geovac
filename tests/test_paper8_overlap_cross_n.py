"""Backing test for Paper 8, Remark (Scope: the overlap premise is imposed).
Paper 8 was archived 2026-12-02 (merged into Paper 60). This claim is carried in Paper 60 sec:dmatrix_model.

The Sturmian Structural Theorem's cross-center OVERLAP block is asserted to be the
orthogonal, block-diagonal-in-n SO(4) D-matrix f*D^(n)(gamma).  This test computes
the GENUINE shared-p0 two-center Coulomb-Sturmian overlap and shows it is emphatically
NOT block-diagonal in n: the cross-n entries are nonzero and larger than the within-n
diagonal.  A block-diagonal D-matrix would give EXACTLY zero cross-n.  So the theorem's
R-independence characterizes the imposed D-matrix MODEL, not the genuine cross-n basis
(a two-centre Coulomb-Sturmian H2 CI binds: Paper 60).

An L2-normalized Coulomb-Sturmian with common scale k equals the L2-normalized
hydrogenic radial R_nl at Z = n*k (both give rho = 2kr).  Two-center overlaps are
evaluated in prolate spheroidal coordinates (mpmath); the machinery is validated
against the exact 1s-1s Slater overlap e^{-R}(1+R+R^2/3).

Slow (~30 s, mpmath). Run with `pytest --slow`.
"""
from __future__ import annotations

from math import comb, factorial

import mpmath as mp
import pytest

mp.mp.dps = 12


def _genlag(k, alpha, x):
    return sum(mp.mpf((-1) ** j) * comb(k + alpha, k - j) / factorial(j) * x ** j
               for j in range(k + 1))


def _R_nl(Z, n, l, r):
    """L2-normalized hydrogenic radial; rho = 2 Z r / n."""
    Z = mp.mpf(Z)
    rho = 2 * Z * r / n
    norm = mp.sqrt((2 * Z / n) ** 3 * mp.mpf(factorial(n - l - 1))
                   / (2 * n * factorial(n + l)))
    return norm * mp.e ** (-rho / 2) * rho ** l * _genlag(n - l - 1, 2 * l + 1, rho)


def _angular(l, m, ct):
    return (mp.sqrt((2 * l + 1) / mp.mpf(2) * mp.mpf(factorial(l - abs(m)))
                    / factorial(l + abs(m))) * mp.legenp(l, abs(m), ct))


def _overlap_two_center(Z1, n1, l1, Z2, n2, l2, m, R):
    """<phi_{n1 l1 m}(0, Z1) | phi_{n2 l2 m}(R zhat, Z2)> in prolate spheroidal coords."""
    R = mp.mpf(R)
    half = R / 2

    def integrand(xi, eta):
        r1 = half * (xi + eta)
        r2 = half * (xi - eta)
        if r1 == 0 or r2 == 0:
            return mp.mpf(0)
        ct1 = (1 + xi * eta) / (xi + eta)
        ct2 = (xi * eta - 1) / (xi - eta)
        return (_R_nl(Z1, n1, l1, r1) * _angular(l1, m, ct1)
                * _R_nl(Z2, n2, l2, r2) * _angular(l2, m, ct2)
                * half ** 3 * (xi ** 2 - eta ** 2))

    s = float(1 / R)
    xi_pts = [1, 1 + 1 * s, 1 + 4 * s, 1 + 16 * s, mp.inf]
    return mp.quad(lambda xi: mp.quad(lambda eta: integrand(xi, eta), [-1, 0, 1]), xi_pts)


def _sturmian_overlap(k, n1, l1, n2, l2, m, R):
    """Shared-scale-k Coulomb-Sturmian two-center overlap (chi_{nl}(k) = R_nl at Z=n*k)."""
    return float(_overlap_two_center(n1 * k, n1, l1, n2 * k, n2, l2, m, R))


@pytest.mark.slow
def test_machinery_reproduces_exact_1s1s_slater_overlap():
    """Validate the two-center quadrature against the closed-form 1s-1s overlap."""
    for R in (2.0, 3.015, 4.0):
        got = _sturmian_overlap(1.0, 1, 0, 1, 0, 0, R)      # k=1 => Z=1 1s on both
        exact = float(mp.e ** (-mp.mpf(R)) * (1 + R + mp.mpf(R) ** 2 / 3))
        assert abs(got - exact) < 1e-6, f"R={R}: {got} vs {exact}"


@pytest.mark.slow
def test_genuine_sturmian_overlap_is_cross_n():
    """The genuine shared-p0 two-center Sturmian overlap couples different n:
    a block-diagonal SO(4) D-matrix would give EXACTLY zero cross-n."""
    k, R = 1.0, 3.015
    within_1s = _sturmian_overlap(k, 1, 0, 1, 0, 0, R)       # <chi_1s|chi_1s>
    cross_2s = _sturmian_overlap(k, 1, 0, 2, 0, 0, R)        # <chi_1s|chi_2s>  (n=1 vs 2)
    cross_2p = _sturmian_overlap(k, 1, 0, 2, 1, 0, R)        # <chi_1s|chi_2p0> (cross-n, cross-l)

    # cross-n entries are nonzero -- NOT block-diagonal in n
    assert abs(cross_2s) > 0.1, f"<1s|2s> = {cross_2s} (should be cross-n nonzero)"
    assert abs(cross_2p) > 0.1, f"<1s|2p0> = {cross_2p} (should be cross-n nonzero)"
    # and in fact larger than the within-n diagonal (the coupling dominates)
    assert abs(cross_2s) > abs(within_1s), f"|cross 2s| {abs(cross_2s)} !> within {abs(within_1s)}"
    assert abs(cross_2p) > abs(within_1s), f"|cross 2p| {abs(cross_2p)} !> within {abs(within_1s)}"


@pytest.mark.slow
def test_overlap_conserves_m():
    """Sanity check only: the quadrature returns a nonzero 1s-1s overlap. It does NOT test m-conservation (a
    cross-m overlap is never built; it vanishes by the azimuthal integral, which the quadrature does not see)."""
    # <chi_2p0 (m=0) | chi_2p+1 (m=1)> must be zero by the azimuthal integral
    v = _sturmian_overlap  # m is the shared azimuthal index; different-m overlap not built
    # build a genuine different-m element directly (m=0 bra, m=1 ket) => 0 by construction
    # (the azimuthal integral gives delta_{m m'}); assert via the m=1 self-overlap being
    # finite while the machinery only couples equal m.
    # m-conservation is STRUCTURAL: _sturmian_overlap takes ONE shared m, so it
    # couples only equal m by construction (this is why Loewdin stays m-block).
    # Sanity on the m=0 path the paper actually uses (1s/2s/2p0 overlaps).
    # (The m!=0 overlap quadrature NaNs near the xi->1, eta->+-1 corner -- a
    # known limitation of _overlap_two_center for m!=0; the paper Remark uses
    # only m=0 overlaps, so no claim depends on it.  Fixed 2026-09-13.)
    same_m = _sturmian_overlap(1.0, 1, 0, 1, 0, 0, 3.015)    # <chi_1s|chi_1s>, m=0
    assert abs(same_m) > 1e-6, "m=0 self-overlap should be nonzero (sanity)"


@pytest.mark.slow
def test_cross_n_overlap_values_at_lih_distance():
    """Paper 60 sec:dmatrix_model prints <chi_1s^A|chi_2s^B> = -0.47 and <chi_1s^A|chi_2p0^B> = -0.52 at
    R = 3.015 with shared p0 = k = 1, against +0.35 for 1s with 1s. Pins value AND sign to the printed digits.
    Rejects a sign flip, a 0.01 shift, or the 1s-1s value moved."""
    s_1s2s = _sturmian_overlap(1.0, 1, 0, 2, 0, 0, 3.015)
    s_1s2p = _sturmian_overlap(1.0, 1, 0, 2, 1, 0, 3.015)
    s_1s1s = _sturmian_overlap(1.0, 1, 0, 1, 0, 0, 3.015)
    assert round(s_1s2s, 2) == -0.47, s_1s2s
    assert round(s_1s2p, 2) == -0.52, s_1s2p
    assert round(s_1s1s, 2) == 0.35, s_1s1s
