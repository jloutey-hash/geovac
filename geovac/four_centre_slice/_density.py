"""Legendre multipole of the two-centre 1s density e^{-zX r - zY |r - Y|} about X (records NA / AB).

Promoted verbatim from ``debug/aabc_exact.py`` (type hints added; no computation changed) for the guard
``tests/test_paper63_four_centre_matched.py`` (Paper 63 sec:four_centre; record
docs/predictions/2026-11-17_four_centre_recurrence.md).  The debug script stays as the sprint record.
"""
from __future__ import annotations

from typing import Any

from fractions import Fraction



def _put(d: Any, e0: Any, b: Any, n: Any, v: Any) -> Any:
    dd = d.setdefault((Fraction(e0), Fraction(b)), {})
    dd[n] = dd[n] + v if n in dd else v


def _ksum(K: Any, tab: Any, arg: Any) -> Any:
    return sum((K.pw(arg, -j) * v for j, v in tab.items()), K(0))


def density(L: Any, inner: Any, D1: Any, zH: Any, it: Any, kt: Any, K: Any) -> Any:
    """na_exact's density factor (G_L / -2 without e^{-zX r}) as {(e0, b): {n: coef}}: e^{e0} r^n e^{b r}."""
    d = {}
    if inner:
        y = zH * D1
        kL, kL1 = _ksum(K, kt[L], y), _ksum(K, kt[L + 1], y)
        for s in (1, -1):
            for j, v in it[L][s].items():
                _put(d, -y, s * zH, -j, K.pw(zH, -j) * v * (K(2 * L + 1) * kL - K(y) * kL1))
            for j, v in it[L + 1][s].items():
                _put(d, -y, s * zH, 1 - j, K.pw(zH, 1 - j) * v * kL)
    else:
        x = zH * D1
        for s in (1, -1):
            iL = sum((K.pw(x, -j) * v for j, v in it[L][s].items()), K(0))
            iL1 = sum((K.pw(x, -j) * v for j, v in it[L + 1][s].items()), K(0))
            for j, v in kt[L].items():
                _put(d, s * x, -zH, -j, K.pw(zH, -j) * v * (K(2 * L + 1) * iL + K(x) * iL1))
            for j, v in kt[L + 1].items():
                _put(d, s * x, -zH, 1 - j, -K.pw(zH, 1 - j) * v * iL)
    return d
