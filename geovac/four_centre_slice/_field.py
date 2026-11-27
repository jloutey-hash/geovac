"""Pluggable exact field (fmpq, or nmod mod a prime) and modified spherical Bessel tables (record NA).

Promoted verbatim from ``debug/na_exact.py`` (type hints added; no computation changed) for the guard
``tests/test_paper63_four_centre_matched.py`` (Paper 63 sec:four_centre; record
docs/predictions/2026-11-17_four_centre_recurrence.md).  The debug script stays as the sprint record.
"""
from __future__ import annotations

from typing import Any

from fractions import Fraction

import flint



class Field:
    def __init__(self, p: Any = None) -> None:
        self.p = p

    def __call__(self, q: Any) -> Any:
        q = Fraction(q)
        if self.p is None:
            return flint.fmpq(q.numerator, q.denominator)
        return flint.nmod(q.numerator, self.p) / flint.nmod(q.denominator, self.p)

    def zero(self) -> Any:
        return self(0)

    def pw(self, q: Any, k: Any) -> Any:
        """q^k in the field (cached powers; no big-fraction arithmetic)."""
        q = Fraction(q)
        if k == 0:
            return self(1)
        c = self.__dict__.setdefault('_pw', {})
        if q not in c:
            base = self(q)
            c[q] = ([self(1)], [self(1)], base, (self(1) / base) if q != 0 else None)
        pos, neg, base, inv = c[q]
        lst, mult = (pos, base) if k > 0 else (neg, inv)
        while len(lst) <= abs(k):
            lst.append(lst[-1] * mult)
        return lst[abs(k)]

    def ifact(self, n: Any) -> Any:
        """1/n! in the field (cached)."""
        c = self.__dict__.setdefault('_if', [self(1)])
        while len(c) <= n:
            c.append(c[-1] / self(len(c)))
        return c[n]


def bessel_tables(K: Any, Lmax: Any) -> Any:
    """i[L] = {sigma: {j: coef}} for e^{sigma x} x^{-j};  k[L] = {j: coef} for e^{-x} x^{-j}; L = 0..Lmax."""
    h = K(Fraction(1, 2))
    i = [{1: {1: h}, -1: {1: -h}}, {1: {1: h, 2: -h}, -1: {1: h, 2: h}}]
    k = [{1: K(1)}, {1: K(1), 2: K(1)}]
    for L in range(1, Lmax):
        c = K(2 * L + 1)
        new = {}
        for s in (1, -1):
            d = dict(i[L - 1][s])
            for j, v in i[L][s].items():
                d[j + 1] = d.get(j + 1, K(0)) - c * v
            new[s] = d
        i.append(new)
        d = dict(k[L - 1])
        for j, v in k[L].items():
            d[j + 1] = d.get(j + 1, K(0)) + c * v
        k.append(d)
    return i, k


def add(d: Any, key: Any, v: Any) -> Any:
    d[key] = d[key] + v if key in d else v
