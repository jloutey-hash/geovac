"""Part A of debug/lit_scan/2026-11-18_zhou_matuzas_checks_memo.md.

(1) Zhou (arXiv:1911.04141) relations among IKM(a,b;m) = int_0^oo I0^a K0^b t^m dt, by plain
    mpmath quadrature at 50 digits: Eqs. (1.4)-(1.8), (1.13)-(1.16), and the BBBG rule
    45 IKM(2,3;5) = 228 IKM(2,3;3) - 16 IKM(2,3;1).
(2) Borwein-Salvy recurrence (Zhou Eq. 1.2/1.3) on the EVEN moments c_{n,2k} (n = 5, 6), the
    parity class Paper 63's F_n(1) = c_{n,0} lives in.
(3) Paper 63's operator of F_n (tests/test_paper63_four_density_rung._t_ode) evaluated at t = 1:
    the jet theta^j F_n(1) is a rational combination of c_{n,2k}; the linear form the operator
    imposes is printed symbolically and evaluated numerically.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))

mp.mp.dps = 50
PTS = [0, mp.mpf(1) / 4, 1, 2, 4, 8, 16, 32, 64, mp.inf]
_cache = {}


def IKM(a: int, b: int, m: int):
    key = (a, b, m)
    if key not in _cache:
        f = lambda t: mp.besseli(0, t)**a * mp.besselk(0, t)**b * t**m
        _cache[key] = mp.quad(f, PTS)
    return _cache[key]


def rel(lhs, rhs, scale):
    return mp.nstr(abs(lhs - rhs) / scale, 5)


out = {}
t0 = time.time()

# ---- (1) Zhou's stated relations
def poly_moment(a, b, coeffs):          # int I0^a K0^b t (c0 + c1 t^2 + c2 t^4)
    terms = [c * IKM(a, b, 2 * k + 1) for k, c in enumerate(coeffs)]
    return sum(terms), sum(abs(x) for x in terms)

checks = []
for label, a, b, cf, rhs in [
        ("(1.4) I0 K0^4", 1, 4, (16, -228, 45), 0),
        ("(1.5) K0^5", 0, 5, (16, -228, 45), 24),
        ("(1.6) I0^2 K0^4", 2, 4, (2, -85, 72), 0),
        ("(1.7) I0 K0^5", 1, 5, (2, -85, 72), 0),
        ("(1.8) K0^6", 0, 6, (2, -85, 72), mp.mpf(15) / 2),
        ("BBBG I0^2 K0^3", 2, 3, (16, -228, 45), 0),
        ("(1.14) I0^2 K0^6 EXCEPTIONAL", 2, 6, (1, -72), 0),
        ("(1.13) I0^3 K0^5", 3, 5, (1, -72), -5 * mp.pi**2 / 12),
        ("(1.15) I0 K0^7", 1, 7, (1, -72), 7 * mp.pi**4 / 48)]:
    val, sc = poly_moment(a, b, cf)
    checks.append((label, rel(val, rhs, sc)))
    print(label, "rel residual", checks[-1][1], flush=True)
# control: the exceptional coefficient 72 is not generic -- same form on (1,7) and (3,5) without rhs
val, sc = poly_moment(1, 7, (1, -72)); print("control (1,7) without rhs:", mp.nstr(abs(val) / sc, 5))
val, sc = poly_moment(2, 6, (1, -71)); print("control (2,6) with 71:", mp.nstr(abs(val) / sc, 5))
lhs = 7 * mp.pi**4 * IKM(2, 6, 1) - 6912 * (IKM(1, 7, 1) * IKM(2, 6, 5) - IKM(1, 7, 5) * IKM(2, 6, 1))
sc = 7 * mp.pi**4 * IKM(2, 6, 1) + 6912 * (IKM(1, 7, 1) * IKM(2, 6, 5) + IKM(1, 7, 5) * IKM(2, 6, 1))
checks.append(("(1.16) nonlinear", rel(lhs, 45 * mp.pi**6 / 16, sc)))
print(checks[-1], flush=True)
out["zhou_relations"] = checks
print("t", time.time() - t0, flush=True)

# ---- (2) Borwein-Salvy recurrence, even moments (k = 0) and odd (k = 1)
x = sp.Symbol("x")
P = {5: [x**6, 35 * x**4 + 42 * x**2 + 3, 259 * x**2 + 104, sp.Integer(225)],
     6: [x**7, x * (56 * x**4 + 112 * x**2 + 24), x * (784 * x**2 + 944), 2304 * x]}
bs = []
for n in (5, 6):
    for k in (0, 1, 2):
        terms = [(-1)**j * int(P[n][j].subs(x, j + k + 1)) * IKM(0, n, 2 * j + k) for j in range(4)]
        r = mp.nstr(abs(sum(terms)) / sum(abs(t) for t in terms), 5)
        bs.append((n, k, [int((-1)**j * P[n][j].subs(x, j + k + 1)) for j in range(4)], r))
        print("B-S n", n, "k", k, bs[-1][2], "rel residual", r, flush=True)
out["borwein_salvy"] = bs

# ---- (3) Paper 63's F_n operator at t = 1, in terms of even moments
import test_paper63_four_density_rung as FD   # noqa: E402

u = FD.u
jet = []
for n in range(3, 9):
    Q = FD._t_ode(n)
    J = max(sp.Poly(q, u).degree() for q in Q)
    al, be = [sp.Integer(1)], [sp.Integer(0)]
    for _ in range(J):
        a_, b_ = al[-1], be[-1]
        al.append(sp.expand(u * sp.diff(a_, u) - u**2 * b_))
        be.append(sp.expand(u * sp.diff(b_, u) - a_))
    kmax = J // 2
    c = sp.symbols("c0:%d" % (kmax + 1))

    def thF(j):                      # theta^j F_n at t = 1 as a rational form in c_{n,2k}
        e = sp.Integer(0)
        for (d,), cf in sp.Poly(al[j], u).terms():
            e += cf * c[d // 2]
        if be[j] != 0:
            for (d,), cf in sp.Poly(be[j], u).terms():
                e += cf * sp.Rational(d + 1, n) * c[d // 2]
        return e
    span = [thF(j) for j in range(n)]
    rank = sp.Matrix([[s.coeff(ci) for ci in c] for s in span]).rank()
    form = sp.expand(sum(cf * thF(d) for q in Q for (d,), cf in sp.Poly(q, u).terms()))
    form_p = sp.primitive(form)[1] if form != 0 else form
    num = sum(mp.mpf(sp.Rational(form.coeff(ci)).p) / sp.Rational(form.coeff(ci)).q * IKM(0, n, 2 * i)
              for i, ci in enumerate(c))
    sc = sum(abs(mp.mpf(sp.Rational(form.coeff(ci)).p) / sp.Rational(form.coeff(ci)).q) * IKM(0, n, 2 * i)
             for i, ci in enumerate(c)) or mp.mpf(1)
    row = dict(n=n, order=J, jet_rank=int(rank), zhou_bs_bound=(n + 1) // 2,
               form_at_t1=str(form_p), numeric_rel=mp.nstr(abs(num) / sc, 5))
    jet.append(row)
    print(row, flush=True)
out["jet_at_t1"] = jet
print("t", time.time() - t0)
(ROOT / "debug" / "data" / "lit_scan_zhou_check.json").write_text(json.dumps(out, indent=1, default=str))
