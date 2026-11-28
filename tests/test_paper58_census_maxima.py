"""Paper 58 abstract / Sec. census: the cross-center census maxima.

Claim (abstract; Sec. census "Second, cross-center magnitudes reach bond scale"):
on the census configuration (Z_A = 3, Z_B = 1, R = 3, n_max = 2) the largest
cross-center overlap is 0.52, the largest cross-center one-body entry is
0.80 Ha, and the smallest overlap is 0.011, on the (2p0, 2p0) pair.

Route: the exact two-center machinery of test_paper58_abelian_residue
(prolate-spheroidal polynomial integrals, U/V exact), normalized here by the
exact radial and angular norms, with h = E_a S - Z_B I_B (the certified
eigen-trick).  The published figures were not read back from anywhere.

Wrong answers this rejects: the retired range reading 0.19-0.80 (a 0.19 or 0.08
maximum), unnormalized magnitudes (off by the norms), and a maximum taken over a
subset of the matching-m pairs.
"""
from __future__ import annotations

import math

import pytest

sp = pytest.importorskip("sympy")

import test_paper58_abelian_residue as t  # noqa: E402  (shared exact machinery)


def _value(UV, Z1, n1, Z2, n2, Rs):
    U, V = UV
    a = sp.Rational(Z1.numerator, Z1.denominator * n1)
    b = sp.Rational(Z2.numerator, Z2.denominator * n2)
    p = (a + b) * Rs / 2
    q = (a - b) * Rs / 2
    if V is None:
        return float(sp.exp(-p) * U)
    return float(sp.exp(-p) * (U * sp.exp(q) + V * sp.exp(-q)))


def _census_cross_blocks():
    ZA, ZB, R = t._CENSUS_ZA, t._CENSUS_ZB, t._CENSUS_R
    Rs = sp.Rational(R.numerator, R.denominator)
    rows = []
    for (n1, l1, m1), (n2, l2, m2) in t._matching_m_pairs():
        m = abs(m1)
        nrm = math.sqrt(float(
            t._radial_norm_sq(ZA, n1, l1) * t._theta_norm_sq(l1, m)
            * t._radial_norm_sq(ZB, n2, l2) * t._theta_norm_sq(l2, m)))
        S = _value(t._two_center_UV(ZA, n1, l1, ZB, n2, l2, m1, R, "S"),
                   ZA, n1, ZB, n2, Rs) / nrm
        IB = _value(t._two_center_UV(ZA, n1, l1, ZB, n2, l2, m1, R, "1/rB"),
                    ZA, n1, ZB, n2, Rs) / nrm
        h = float(t._hydrogenic_E(ZA, n1)) * S - float(ZB) * IB
        rows.append(((n1, l1, m1), (n2, l2, m2), S, h))
    return rows


def test_paper58_census_cross_center_maxima():
    """Scope: the AB blocks (bra on A, ket on B).  The BA blocks are the
    transpose (S) and Hermitian conjugate (h), so their maxima are the same.
    'Between orbitals on different centers' -- NOT the off-center nuclear
    attraction inside the same-center h block (which reaches ~0.98 Ha)."""
    rows = _census_cross_blocks()
    assert len(rows) == 11
    s_row = max(rows, key=lambda r: abs(r[2]))
    h_row = max(rows, key=lambda r: abs(r[3]))
    min_row = min(rows, key=lambda r: abs(r[2]))
    # values (exact machinery; independent 2-D scipy quadrature gave the same to 4 digits)
    assert abs(abs(s_row[2]) - 0.5213) < 1e-3, s_row
    assert abs(abs(h_row[3]) - 0.8038) < 1e-3, h_row
    assert abs(abs(min_row[2]) - 0.0109) < 1e-4, min_row
    # the published two-figure values
    assert round(abs(s_row[2]), 2) == 0.52 and round(abs(h_row[3]), 2) == 0.80
    # which pairs carry them
    assert (s_row[0], s_row[1]) == ((2, 0, 0), (2, 1, 0)), s_row
    assert (h_row[0], h_row[1]) == ((1, 0, 0), (2, 1, 0)), h_row
    assert (min_row[0], min_row[1]) == ((2, 1, 0), (2, 1, 0)), min_row
