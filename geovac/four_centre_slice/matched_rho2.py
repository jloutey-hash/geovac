"""Closed form of the far-density multipole rho2_L(r) on the matched slice: exp and E1(zZ u) terms only.
API: params(case) (raises off the slice), rho2_split(case, r, L), rho2_value(split, case, mp).

Promoted verbatim from ``debug/fx_engine.py`` (type hints added; no computation changed) for the guard
``tests/test_paper63_four_centre_matched.py`` (Paper 63 sec:four_centre; record
docs/predictions/2026-11-17_four_centre_recurrence.md).  The debug script stays as the sprint record.
"""
from __future__ import annotations

from typing import Any

from fractions import Fraction



MATCHED = {
    # kappa = 1/2: a = 1, b = 4, zW = zZ/2.  X, Y as FC's G2.
    'M1': dict(a='1', b='4', D1='6/5', zX='13/10', zY='1', zZ='6/5', zW='3/5'),
    # kappa = 2/3: a = 4/5, b = 9/5, zW = 2 zZ/3; D1 between a and b.
    'M2': dict(a='4/5', b='9/5', D1='6/5', zX='13/10', zY='1', zZ='3/2', zW='1'),
}


def params(case: Any) -> Any:
    d = MATCHED[case] if isinstance(case, str) else case
    p = {k: Fraction(v) for k, v in d.items()}
    k2 = p['a'] / p['b']
    kap = _qsqrt(k2)
    if kap is None or p['zW'] != kap * p['zZ']:
        raise ValueError('not a rational matched slice: need sqrt(a/b) rational and zW = sqrt(a/b) zZ')
    p['kappa'] = kap
    return p


def _qsqrt(q: Any) -> Any:
    q = Fraction(q)
    from math import isqrt
    n, d = isqrt(q.numerator), isqrt(q.denominator)
    return Fraction(n, d) if n * n == q.numerator and d * d == q.denominator else None


def _poly_mul(A: Any, B: Any) -> Any:
    out = {}
    for i, x in A.items():
        for j, y in B.items():
            out[i + j] = out.get(i + j, 0) + x * y
    return {k: v for k, v in out.items() if v != 0}


def laurent_h(p: Any, r: Any, L: Any) -> Any:
    """{n: coef} of h(u) = P_L(mu(u)) (u - gamma^2 u^-3)/4 at rational r (exact)."""
    a, b = p['a'], p['b']
    g = (b - a) * (r * r - a * b) / b
    # s^2 = (u^2 + 2 g + g^2 u^-2)/4 ; mu = (r^2 + a^2 - s^2)/(2 r a)
    c = 1 / (2 * r * a)
    mu = {2: -c / 4, 0: c * (r * r + a * a - g / 2), -2: -c * g * g / 4}
    mu = {k: v for k, v in mu.items() if v != 0}
    P0, P1 = {0: Fraction(1)}, mu
    if L == 0:
        PL = P0
    else:
        for l in range(1, L):
            t = _poly_mul(mu, P1)
            nxt = {k: Fraction(2 * l + 1, l + 1) * v for k, v in t.items()}
            for k, v in P0.items():
                nxt[k] = nxt.get(k, 0) - Fraction(l, l + 1) * v
            P0, P1 = P1, {k: v for k, v in nxt.items() if v != 0}
        PL = P1
    return _poly_mul(PL, {1: Fraction(1, 4), -3: -g * g / 4})


def rho2_split(case: Any, r: Any, L: Any) -> Any:
    """Exact split of rho2_L(r) at rational r: {('e', u): q} for q e^{-zZ u}, {('E1', u): q} for q E1(zZ u)."""
    p = params(case)
    r = Fraction(r)
    a, b, kap, z = p['a'], p['b'], p['kappa'], p['zZ']
    um = abs(r - a) + kap * abs(r - b)
    up = (r + a) + kap * (r + b)
    h = laurent_h(p, r, L)
    pref = Fraction(2 * L + 1) / (2 * r * a)
    out = {}

    def put(k: Any, v: Any) -> Any:
        if v != 0:
            out[k] = out.get(k, 0) + v

    for n, c in h.items():
        c = c * pref
        if n >= 0:
            # int e^{-zu} u^n = G(u2) - G(u1), G = -e^{-zu} sum_k n!/(n-k)! u^{n-k} / z^{k+1}
            for (u, sgn) in ((up, 1), (um, -1)):
                fac, s = Fraction(1), Fraction(0)
                for k in range(n + 1):
                    s += fac * u ** (n - k) / z ** (k + 1)
                    fac *= (n - k)
                put(('e', u), -sgn * c * s)
        else:
            m = -n
            # int_{u1}^{u2} e^{-zu} u^-m = u1^{1-m} E_m(z u1) - u2^{1-m} E_m(z u2)
            for (u, sgn) in ((um, 1), (up, -1)):
                x = z * u
                al, be = Fraction(1), Fraction(0)          # E_1 = 1*E1 + 0*e^{-x}
                for j in range(1, m):
                    al, be = -x * al / j, (1 - x * be) / j
                w = sgn * c * u ** (1 - m)
                put(('E1', u), w * al)
                put(('e', u), w * be)
    return {k: v for k, v in out.items() if v != 0}


def rho2_value(split: Any, case: Any, mp: Any) -> Any:
    z = params(case)['zZ']
    zz = mp.mpf(z.numerator) / z.denominator
    s = mp.mpf(0)
    for (kind, u), q in split.items():
        uu = zz * mp.mpf(u.numerator) / u.denominator
        s += (mp.mpf(q.numerator) / q.denominator) * (mp.exp(-uu) if kind == 'e' else mp.e1(uu))
    return s
