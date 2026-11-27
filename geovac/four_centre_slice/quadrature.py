"""Independent arb angular quadrature of rho2_L(r) for the four-centre 1s integral (record FC engine, the
rho2 stage only).  API: rho2_point(case, r, Lmax, level); ``ctx`` is flint's global precision context.

Promoted verbatim from ``debug/fc_engine.py`` (type hints added; no computation changed) for the guard
``tests/test_paper63_four_centre_matched.py`` (Paper 63 sec:four_centre; record
docs/predictions/2026-11-17_four_centre_recurrence.md).  The debug script stays as the sprint record.
"""
from __future__ import annotations

from typing import Any

from fractions import Fraction

from flint import arb, arb_mat, ctx



CASES = {
    'G1': dict(a='1', b='9/4', D1='8/5', zX='13/10', zY='1', zZ='6/5', zW='1'),
    'G2': dict(a='1', b='4', D1='6/5', zX='13/10', zY='1', zZ='6/5', zW='7/10'),
    # K4 reduction: AB case A1 mapped (X = B, Y = C, Z = W = A at D2, zZ + zW = mu = 2 zeta_A = 9/5)
    'K4A1': dict(a='13/5', b='13/5', D1='9/5', zX='13/10', zY='1', zZ='1', zW='4/5'),
}

LEVELS = {
    'A': dict(prec=340, th_w=8, n_u=100, n_g=64, q=Fraction(5, 4), wmax=2, n_r=40, m_sub=12, r_hi=40, r0='1/20'),
    'B': dict(prec=440, th_w=10, n_u=112, n_g=80, q=Fraction(6, 5), wmax=Fraction(3, 2), n_r=48, m_sub=16,
              r_hi=44, r0='1/25'),
}


def params(case: Any) -> Any:
    if isinstance(case, dict):
        return {k: Fraction(v) for k, v in case.items()}
    return {k: Fraction(v) for k, v in CASES[case].items()}



def A(q: Any) -> Any:
    q = Fraction(q)
    return arb(q.numerator) / q.denominator


_GL = {}


def gl(n: Any) -> Any:
    key = (n, ctx.prec)
    if key not in _GL:
        out = []
        for k in range(n):
            x, w = arb.legendre_p_root(n, k, weight=True)
            out.append((arb(x.mid()), arb(w.mid())))
        _GL[key] = out
    return _GL[key]


def panel(lo: Any, hi: Any, n: Any) -> Any:
    lo, hi = (v if isinstance(v, arb) else A(v) for v in (lo, hi))
    m, h = (lo + hi) / 2, (hi - lo) / 2
    return [(m + h * x, h * w) for x, w in gl(n)]



# ---------------------------------------------------------------- rho2_L (angular quadrature)
def theta_grid(p: Any, r_nodes: Any, lev: Any) -> Any:
    pi = arb.pi()
    w = pi / lev['th_w']
    pts = []
    for j in range(1, lev['th_w']):
        pts.extend(panel(w * j, w * (j + 1), lev['n_u']))
    a, b = float(p['a']), float(p['b'])
    eps = min(min(abs(float(r) - a) / (float(r) * a) ** 0.5, abs(float(r) - b) / (float(r) * b) ** 0.5)
              for r, _ in r_nodes)
    th_min = max(eps / 2, 1e-30)
    hi = w
    while True:
        lo = hi / 2
        pts.extend(panel(lo, hi, lev['n_g']))
        hi = lo
        if float(hi) < th_min:
            break
    pts.extend(panel(arb(0), hi, lev['n_g']))
    return pts


def legendre_matrix(th: Any, Lmax: Any) -> Any:
    n = len(th)
    P = arb_mat(Lmax + 1, n)
    for k, (t, _) in enumerate(th):
        mu = t.cos()
        p0, p1 = arb(1), mu
        P[0, k] = p0
        if Lmax >= 1:
            P[1, k] = p1
        for L in range(1, Lmax):
            p0, p1 = p1, ((2 * L + 1) * mu * p1 - L * p0) / (L + 1)
            P[L + 1, k] = p1
    return P


def rho2_matrix(p: Any, r_list: Any, Lmax: Any, th: Any, P: Any = None, chunk: Any = 150) -> Any:
    """rho2_L(r_j) for L = 0..Lmax as a list of lists [j][L] (arb)."""
    if P is None:
        P = legendre_matrix(th, Lmax)
    a, b, zZ, zW = A(p['a']), A(p['b']), A(p['zZ']), A(p['zW'])
    S = [((t / 2).sin()) ** 2 for t, _ in th]
    wt = [w * t.sin() for t, w in th]
    n = len(th)
    out = []
    for c0 in range(0, len(r_list), chunk):
        rs = r_list[c0:c0 + chunk]
        V = arb_mat(n, len(rs))
        for jj, r in enumerate(rs):
            da2, db2 = (r - a) ** 2, (r - b) ** 2
            fa, fb = 4 * r * a, 4 * r * b
            for k in range(n):
                s = (da2 + fa * S[k]).sqrt()
                t = (db2 + fb * S[k]).sqrt()
                V[k, jj] = wt[k] * (-(zZ * s + zW * t)).exp()
        M = P * V
        for jj in range(len(rs)):
            out.append([arb((M[L, jj] * (2 * L + 1) / 2).mid()) for L in range(Lmax + 1)])
    return out


def rho2_point(case: Any, r: Any, Lmax: Any, level: Any = 'A') -> Any:
    """rho2_L at a single radius (for controls), on the theta grid the engine would use for that r alone."""
    lev = LEVELS[level]
    p = params(case)
    rr = A(r) if not isinstance(r, arb) else r
    th = theta_grid(p, [(rr, None)], lev)
    return rho2_matrix(p, [rr], Lmax, th)[0]
